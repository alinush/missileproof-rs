use ark_bls12_381::{Bls12_381, Fr, G1Affine, G1Projective};
use ark_ec::{pairing::Pairing, AffineRepr, CurveGroup, VariableBaseMSM};
use ark_ff::Zero;
use ark_poly::{DenseUVPolynomial, Polynomial, univariate::DensePolynomial};

use super::srs::SRS;

/// Which variable's SRS powers to use for univariate commitments.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Variable {
    X,
    Y,
}

/// Commitment to a univariate polynomial.
#[derive(Clone, Copy, Debug)]
pub struct UniKzgCommitment(pub G1Affine);

/// Opening proof for a univariate polynomial.
#[derive(Clone, Copy, Debug)]
pub struct UniKzgProof(pub G1Affine);

/// Commit to a univariate polynomial using the appropriate SRS powers.
///
/// For Variable::X, uses powers_of_tau_x_g1.
/// For Variable::Y, uses powers_of_tau_y_g1.
pub fn commit(srs: &SRS, poly: &DensePolynomial<Fr>, var: Variable) -> UniKzgCommitment {
    let bases = match var {
        Variable::X => &srs.powers_of_tau_x_g1,
        Variable::Y => &srs.powers_of_tau_y_g1,
    };
    let coeffs = poly.coeffs();
    assert!(
        coeffs.len() <= bases.len(),
        "Polynomial degree {} exceeds SRS size {}",
        coeffs.len() - 1,
        bases.len() - 1,
    );
    let commitment = G1Projective::msm(&bases[..coeffs.len()], coeffs).unwrap();
    UniKzgCommitment(commitment.into_affine())
}

/// Compute a KZG opening proof for poly at point.
///
/// Returns the proof π = [q(τ)]_1 where q(X) = (poly(X) - poly(point)) / (X - point).
pub fn open(srs: &SRS, poly: &DensePolynomial<Fr>, point: Fr, var: Variable) -> UniKzgProof {
    let value = poly.evaluate(&point);
    let quotient = compute_quotient_poly(poly, point, value);
    let bases = match var {
        Variable::X => &srs.powers_of_tau_x_g1,
        Variable::Y => &srs.powers_of_tau_y_g1,
    };
    let coeffs = quotient.coeffs();
    if coeffs.is_empty() {
        return UniKzgProof(G1Affine::zero());
    }
    let proof = G1Projective::msm(&bases[..coeffs.len()], coeffs).unwrap();
    UniKzgProof(proof.into_affine())
}

/// Verify a KZG opening proof.
///
/// Checks: e(C - [v]g1, g2) == e(π, [τ]g2 - [point]g2)
///
/// Equivalently: e(C - [v]g1, g2) · e(-π, [τ]g2 - [point]g2) == 1
pub fn verify(
    srs: &SRS,
    commitment: &UniKzgCommitment,
    point: Fr,
    value: Fr,
    proof: &UniKzgProof,
    var: Variable,
) -> bool {
    let tau_g2 = match var {
        Variable::X => srs.tau_x_g2,
        Variable::Y => srs.tau_y_g2,
    };

    // C - v * g1
    let c_minus_v: G1Projective = commitment.0.into_group() - srs.g1.into_group() * value;

    // tau_g2 - point * g2
    let tau_minus_point_g2 = tau_g2.into_group() - srs.g2.into_group() * point;

    // e(C - v*g1, g2) == e(π, tau_g2 - point*g2)
    // i.e., e(C - v*g1, g2) * e(-π, tau_g2 - point*g2) == 1
    let result = Bls12_381::multi_pairing(
        [c_minus_v.into_affine(), (-proof.0.into_group()).into_affine()],
        [srs.g2, tau_minus_point_g2.into_affine()],
    );
    result.is_zero()
}

/// Compute quotient polynomial q(X) = (f(X) - value) / (X - point).
pub fn compute_quotient_poly(
    poly: &DensePolynomial<Fr>,
    point: Fr,
    value: Fr,
) -> DensePolynomial<Fr> {
    // f(X) - value
    let mut numerator = poly.coeffs().to_vec();
    if numerator.is_empty() {
        numerator.push(-value);
    } else {
        numerator[0] -= value;
    }

    // Synthetic division by (X - point)
    let n = numerator.len();
    if n <= 1 {
        return DensePolynomial::zero();
    }

    // coeffs are low-to-high: numerator[0] = constant, numerator[n-1] = leading
    // Synthetic division from highest degree down:
    let mut q = vec![Fr::zero(); n - 1];
    q[n - 2] = numerator[n - 1]; // leading coeff of quotient = leading coeff of numerator
    for i in (0..n - 2).rev() {
        q[i] = numerator[i + 1] + point * q[i + 1];
    }

    // The remainder should be zero: numerator[0] + point * q[0] == 0
    debug_assert!(
        (numerator[0] + point * q[0]).is_zero(),
        "Polynomial is not divisible by (X - point)"
    );

    DensePolynomial::from_coefficients_vec(q)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ark_ff::One;
    use ark_std::{test_rng, UniformRand};

    #[test]
    fn test_commit_open_verify() {
        let rng = &mut test_rng();
        let max_deg = 16;
        let srs = SRS::setup(max_deg, max_deg, rng);

        // Random polynomial of degree 10
        let coeffs: Vec<Fr> = (0..11).map(|_| Fr::rand(rng)).collect();
        let poly = DensePolynomial::from_coefficients_vec(coeffs);

        let commitment = commit(&srs, &poly, Variable::X);
        let point = Fr::rand(rng);
        let value = poly.evaluate(&point);
        let proof = open(&srs, &poly, point, Variable::X);

        assert!(verify(&srs, &commitment, point, value, &proof, Variable::X));

        // Wrong value should fail
        assert!(!verify(
            &srs,
            &commitment,
            point,
            value + Fr::one(),
            &proof,
            Variable::X
        ));
    }

    #[test]
    fn test_variable_y() {
        let rng = &mut test_rng();
        let max_deg = 16;
        let srs = SRS::setup(max_deg, max_deg, rng);

        let coeffs: Vec<Fr> = (0..8).map(|_| Fr::rand(rng)).collect();
        let poly = DensePolynomial::from_coefficients_vec(coeffs);

        let commitment = commit(&srs, &poly, Variable::Y);
        let point = Fr::rand(rng);
        let value = poly.evaluate(&point);
        let proof = open(&srs, &poly, point, Variable::Y);

        assert!(verify(&srs, &commitment, point, value, &proof, Variable::Y));
    }
}
