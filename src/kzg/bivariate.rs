use ark_bls12_381::{Bls12_381, Fr, G1Affine, G1Projective};
use ark_ec::{pairing::Pairing, AffineRepr, CurveGroup, VariableBaseMSM};
use ark_ff::Zero;
use ark_poly::{DenseUVPolynomial, Polynomial, univariate::DensePolynomial};

use crate::bivariate_poly::BivariatePoly;
use super::srs::SRS;
use super::univariate::compute_quotient_poly;

/// Commitment to a bivariate polynomial.
#[derive(Clone, Copy, Debug)]
pub struct BiKzgCommitment(pub G1Affine);

/// Opening proof for a bivariate polynomial at (tau_x, tau_y).
///
/// m(X,Y) - v = q_xy(X,Y) · (X - tau_x) + r(Y)
/// r(Y)       = q_y(Y) · (Y - tau_y)       (remainder is 0 since r(tau_y) = m(tau_x, tau_y) - v = 0)
#[derive(Clone, Copy, Debug)]
pub struct BiKzgProof {
    /// Commitment to quotient q_xy(X,Y)
    pub pi_xy: G1Affine,
    /// Commitment to quotient q_y(Y)
    pub pi_y: G1Affine,
}

/// Commit to a bivariate polynomial using the 2D SRS grid.
///
/// C = Σ_{i,j} c_{i,j} · g1^{tau_x^i · tau_y^j}
pub fn commit(srs: &SRS, poly: &BivariatePoly<Fr>) -> BiKzgCommitment {
    let scalars_flat = poly.flatten_coeffs(srs.max_deg_y);
    assert!(
        scalars_flat.len() <= srs.powers_of_tau_xy_g1.len(),
        "Polynomial exceeds SRS size"
    );

    let commitment =
        G1Projective::msm(&srs.powers_of_tau_xy_g1[..scalars_flat.len()], &scalars_flat).unwrap();
    BiKzgCommitment(commitment.into_affine())
}

/// Open a bivariate polynomial at (tau_x, tau_y), producing a proof.
///
/// Performs two-step division:
/// 1. m(X,Y) - v = q_xy(X,Y) · (X - tau_x) + r(Y)
/// 2. r(Y) = q_y(Y) · (Y - tau_y) + 0  (remainder must be 0)
pub fn open(
    srs: &SRS,
    poly: &BivariatePoly<Fr>,
    tau_x: Fr,
    tau_y: Fr,
) -> (Fr, BiKzgProof) {
    let value = poly.evaluate(&tau_x, &tau_y);

    // Subtract value from constant term
    let mut poly_minus_v = poly.clone();
    if poly_minus_v.coeffs_x.is_empty() {
        poly_minus_v.coeffs_x.push(DensePolynomial::from_coefficients_vec(vec![-value]));
    } else {
        let c0 = poly_minus_v.coeffs_x[0].coeffs().to_vec();
        let mut new_c0 = c0;
        if new_c0.is_empty() {
            new_c0.push(-value);
        } else {
            new_c0[0] -= value;
        }
        poly_minus_v.coeffs_x[0] = DensePolynomial::from_coefficients_vec(new_c0);
    }

    // Step 1: Divide by (X - tau_x)
    let (q_xy, r_y) = poly_minus_v.divide_by_x_minus_tau(&tau_x);

    // Step 2: Divide r(Y) by (Y - tau_y)
    let r_at_tau_y = r_y.evaluate(&tau_y);
    debug_assert!(
        r_at_tau_y.is_zero(),
        "Remainder r(tau_y) should be 0 but got {:?}",
        r_at_tau_y
    );
    let q_y = compute_quotient_poly(&r_y, tau_y, Fr::zero());

    // Commit to q_xy using 2D SRS, commit to q_y using Y SRS
    let pi_xy = {
        let scalars_flat = q_xy.flatten_coeffs(srs.max_deg_y);
        if scalars_flat.is_empty() || scalars_flat.iter().all(|c| c.is_zero()) {
            G1Affine::zero()
        } else {
            G1Projective::msm(&srs.powers_of_tau_xy_g1[..scalars_flat.len()], &scalars_flat)
                .unwrap()
                .into_affine()
        }
    };

    let pi_y = {
        let coeffs = q_y.coeffs();
        if coeffs.is_empty() {
            G1Affine::zero()
        } else {
            G1Projective::msm(&srs.powers_of_tau_y_g1[..coeffs.len()], coeffs)
                .unwrap()
                .into_affine()
        }
    };

    (value, BiKzgProof { pi_xy, pi_y })
}

/// Verify a bivariate KZG opening proof.
///
/// Checks: e(π_xy, [τ_x]g2 - [tau_x]g2) + e(π_y, [τ_y]g2 - [tau_y]g2) == e(C - [v]g1, g2)
///
/// Rearranged for multi_pairing:
/// e(C - v·g1, g2) · e(-π_xy, τ_x_g2 - tau_x·g2) · e(-π_y, τ_y_g2 - tau_y·g2) == 1
pub fn verify(
    srs: &SRS,
    commitment: &BiKzgCommitment,
    tau_x: Fr,
    tau_y: Fr,
    value: Fr,
    proof: &BiKzgProof,
) -> bool {
    let c_minus_v: G1Affine =
        (commitment.0.into_group() - srs.g1.into_group() * value).into_affine();

    let tau_x_minus_point_g2 =
        (srs.tau_x_g2.into_group() - srs.g2.into_group() * tau_x).into_affine();
    let tau_y_minus_point_g2 =
        (srs.tau_y_g2.into_group() - srs.g2.into_group() * tau_y).into_affine();

    let neg_pi_xy: G1Affine = (-proof.pi_xy.into_group()).into_affine();
    let neg_pi_y: G1Affine = (-proof.pi_y.into_group()).into_affine();

    let result = Bls12_381::multi_pairing(
        [c_minus_v, neg_pi_xy, neg_pi_y],
        [srs.g2, tau_x_minus_point_g2, tau_y_minus_point_g2],
    );
    result.is_zero()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bivariate_poly::BivariatePoly;
    use ark_poly::EvaluationDomain;
    use ark_poly::Radix2EvaluationDomain;
    use ark_std::{test_rng, UniformRand};

    #[test]
    fn test_bivariate_commit_open_verify() {
        let rng = &mut test_rng();
        let l = 4usize;
        let n = 4usize;
        let srs = SRS::setup(l - 1, n - 1, rng);

        let domain_x = Radix2EvaluationDomain::<Fr>::new(l).unwrap();
        let domain_y = Radix2EvaluationDomain::<Fr>::new(n).unwrap();

        let evals: Vec<Vec<Fr>> = (0..l)
            .map(|_| (0..n).map(|_| Fr::rand(rng)).collect())
            .collect();
        let poly = BivariatePoly::from_evaluations(&domain_x, &domain_y, &evals);

        let commitment = commit(&srs, &poly);
        let tau_x = Fr::rand(rng);
        let tau_y = Fr::rand(rng);
        let (value, proof) = open(&srs, &poly, tau_x, tau_y);

        assert!(verify(&srs, &commitment, tau_x, tau_y, value, &proof));

        // Wrong value should fail
        assert!(!verify(
            &srs,
            &commitment,
            tau_x,
            tau_y,
            value + Fr::from(1u64),
            &proof
        ));
    }
}
