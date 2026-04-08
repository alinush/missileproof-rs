use ark_bls12_381::{Bls12_381, Fr, G1Projective};
use ark_ec::{pairing::Pairing, AffineRepr, CurveGroup, VariableBaseMSM};
use ark_ff::{batch_inversion, Field, One, Zero};
use ark_poly::{
    DenseUVPolynomial, EvaluationDomain, Polynomial, Radix2EvaluationDomain,
    univariate::DensePolynomial,
};
use ark_std::rand::Rng;
use ark_std::UniformRand;

use crate::bivariate_poly::BivariatePoly;
use crate::kzg::{self, BiKzgCommitment, BiKzgProof, SRS, UniKzgCommitment, UniKzgProof};
use crate::kzg::univariate::Variable;
use crate::transcript::MissileProofTranscript;

/// Public parameters for MissileProof.
pub struct Params {
    pub l: usize,                              // vector length (power of 2)
    pub n: usize,                              // bit range (power of 2), values in [0, 2^n)
    pub srs: SRS,
    pub domain_l: Radix2EvaluationDomain<Fr>,  // H_l
    pub domain_n: Radix2EvaluationDomain<Fr>,  // H_n
    pub p_y: DensePolynomial<Fr>,              // p(Y): interpolation of {2^j} over H_n
    pub cm_p: UniKzgCommitment,                // precomputed commitment to p(Y)
}

impl Params {
    /// Create parameters for given vector length l and bit range n.
    pub fn setup<R: Rng>(l: usize, n: usize, rng: &mut R) -> Self {
        assert!(l.is_power_of_two(), "l must be a power of 2");
        assert!(n.is_power_of_two(), "n must be a power of 2");

        let domain_l = Radix2EvaluationDomain::<Fr>::new(l).unwrap();
        let domain_n = Radix2EvaluationDomain::<Fr>::new(n).unwrap();

        // p(Y) interpolates {2^0, 2^1, ..., 2^{n-1}} over H_n
        let p_evals: Vec<Fr> = (0..n).map(|j| Fr::from(1u64 << j)).collect();
        let p_y_coeffs = domain_n.ifft(&p_evals);
        let p_y = DensePolynomial::from_coefficients_vec(p_y_coeffs);

        // SRS needs to support:
        // - Bivariate m(X,Y): deg l-1 in X, n-1 in Y
        // - Bivariate u(X,Y): deg l-1 in X, n-2 in Y
        // - Bivariate q_xy from opening: deg l-2 in X, n-2 in Y (at most)
        // - Univariate e(X): deg l-2 in X
        // - Univariate q(Y), g(Y): deg ~3n in Y
        //
        // For the bivariate commitments, max_deg_x = l-1, max_deg_y = n-1 suffices.
        // For univariate Y commitments (q, g), we need up to ~3n-3 in Y.
        // We set max_deg_y = 3*n to be safe.
        let max_deg_x = l - 1;
        let max_deg_y = 3 * n;
        let srs = SRS::setup(max_deg_x, max_deg_y, rng);

        // Precompute commitment to p(Y)
        let cm_p = kzg::univariate::commit(&srs, &p_y, Variable::Y);

        Params {
            l,
            n,
            srs,
            domain_l,
            domain_n,
            p_y,
            cm_p,
        }
    }
}

/// A MissileProof: proves that all elements of a committed vector lie in [0, 2^n).
///
/// The vector commitment cm_f (= commitment to f(X)) is the statement, not part of the proof.
/// It is passed separately to `verify()`.
///
/// Opening proofs are batched by evaluation point:
///   - proof_bi: batched bivariate opening of (m + α_bi·u) at (τ_x, τ_y)
///   - proof_x:  batched univariate opening of (f + α_x·e) at τ_x
///   - proof_y:  batched univariate opening of (q + α_y·g + α_y²·p) at τ_y
pub struct MissileProof {
    // Commitments
    pub cm_m: BiKzgCommitment,      // commitment to m(X,Y)
    pub cm_u: BiKzgCommitment,      // commitment to u(X,Y)
    pub cm_e: UniKzgCommitment,     // commitment to e(X)
    pub cm_q: UniKzgCommitment,     // commitment to q(Y)
    pub cm_g: UniKzgCommitment,     // commitment to g(Y)

    // Scalar value sent by prover
    pub mu_mstar: Fr,               // M*'(τ_r, τ_x)

    // Evaluations at (τ_x, τ_y)
    pub val_m: Fr,                  // m(τ_x, τ_y)
    pub val_u: Fr,                  // u(τ_x, τ_y)
    pub val_f: Fr,                  // f(τ_x)
    pub val_e: Fr,                  // e(τ_x)
    pub val_q: Fr,                  // q(τ_y)
    pub val_g: Fr,                  // g(τ_y)
    pub val_p: Fr,                  // p(τ_y)

    // Batched opening proofs (3 proofs instead of 7)
    pub proof_bi: BiKzgProof,       // batched opening of m + α_bi·u at (τ_x, τ_y)
    pub proof_x: UniKzgProof,       // batched opening of f + α_x·e at τ_x
    pub proof_y: UniKzgProof,       // batched opening of q + α_y·g + α_y²·p at τ_y
}

/// Commit to a vector, producing the vector commitment (the statement).
pub fn commit(params: &Params, v: &[u64]) -> UniKzgCommitment {
    let f_evals: Vec<Fr> = v.iter().map(|&vi| Fr::from(vi)).collect();
    let f_coeffs = params.domain_l.ifft(&f_evals);
    let f_poly = DensePolynomial::from_coefficients_vec(f_coeffs);
    kzg::univariate::commit(&params.srs, &f_poly, Variable::X)
}

/// Generate a MissileProof for vector v, proving each element is in [0, 2^n).
///
/// `cm_f` is the vector commitment (the statement), previously obtained from `commit()`.
pub fn prove(params: &Params, cm_f: &UniKzgCommitment, v: &[u64]) -> MissileProof {
    let l = params.l;
    let n = params.n;
    assert_eq!(v.len(), l);
    assert!(n <= 64, "n > 64 not supported (values are u64)");
    if n < 64 {
        let max_val = 1u64 << n;
        for (i, &vi) in v.iter().enumerate() {
            assert!(vi < max_val, "v[{}] = {} is not in [0, 2^{})", i, vi, n);
        }
    }

    // === Phase 1: Decompose and interpolate ===

    // Build evaluation matrix M[i][j] = v_{i,j} * 2^j where v_{i,j} is j-th bit of v_i
    let mut evals_m: Vec<Vec<Fr>> = Vec::with_capacity(l);
    for &vi in v {
        let mut row = Vec::with_capacity(n);
        for j in 0..n {
            let bit = (vi >> j) & 1;
            row.push(Fr::from(bit * (1u64 << j)));
        }
        evals_m.push(row);
    }

    // Bivariate polynomial m(X,Y) via 2D IFFT
    let m_poly = BivariatePoly::from_evaluations(&params.domain_l, &params.domain_n, &evals_m);

    // Univariate f(X) via IFFT of v over H_l
    let f_evals: Vec<Fr> = v.iter().map(|&vi| Fr::from(vi)).collect();
    let f_coeffs = params.domain_l.ifft(&f_evals);
    let f_poly = DensePolynomial::from_coefficients_vec(f_coeffs);

    // === Phase 2: Compute u(X,Y) = (m(X,Y) - f(X)/n) / Y ===

    let n_inv = Fr::from(n as u64).inverse().unwrap();

    // f(X)/n as a univariate
    let f_over_n: DensePolynomial<Fr> = DensePolynomial::from_coefficients_vec(
        f_poly.coeffs().iter().map(|c| *c * n_inv).collect(),
    );

    // m(X,Y) - f(X)/n: subtract f_i/n from the Y^0 coefficient of each X^i
    let m_minus_fn = m_poly.sub_univariate_x_from_y0(&f_over_n);

    // Divide by Y (shift Y-coefficients down by 1)
    let u_poly = m_minus_fn.divide_by_y();

    // === Commit to m, u ===

    let cm_m = kzg::bivariate::commit(&params.srs, &m_poly);
    let cm_u = kzg::bivariate::commit(&params.srs, &u_poly);

    // === Fiat-Shamir: derive τ_r ===

    let mut transcript = new_transcript();
    transcript.append_g1(b"cm_m", &cm_m.0);
    transcript.append_g1(b"cm_u", &cm_u.0);
    transcript.append_g1(b"cm_f", &cm_f.0);
    let tau_r = transcript.challenge_scalar(b"tau_r");

    // === Phase 3: ZeroTest ===

    // Compute M*(X,Y) = m(X,Y) · (m(X,Y) - p(Y))
    let m_minus_p = m_poly.sub_univariate_y(&params.p_y);
    #[cfg(debug_assertions)]
    {
        eprintln!(
            "[MissileProof] bivariate multiply: m is {}×{}, m-p is {}×{} → product will be {}×{}",
            m_poly.coeffs_x.len(), m_poly.deg_y() + 1,
            m_minus_p.coeffs_x.len(), m_minus_p.deg_y() + 1,
            m_poly.coeffs_x.len() + m_minus_p.coeffs_x.len() - 1,
            (m_poly.deg_y() + m_minus_p.deg_y()) + 1,
        );
    }
    let mfrak = {
        #[cfg(debug_assertions)]
        let _start = std::time::Instant::now();
        let result = m_poly.mul(&m_minus_p);
        #[cfg(debug_assertions)]
        eprintln!(
            "[MissileProof] bivariate multiply took {:?}, result is {}×{}",
            _start.elapsed(),
            result.coeffs_x.len(),
            result.deg_y() + 1,
        );
        result
    };

    // Compute M*'(τ_r, X) = Σ_{b ∈ H_n} M*(X, b) · r(τ_r, b)
    // where r(τ_r, b) = (τ_r^n - b^n) / (τ_r - b) = (τ_r^n - 1) / (τ_r - b)
    //   since b ∈ H_n means b^n = 1.

    let tau_r_n = tau_r.pow([n as u64]);
    let tau_r_n_minus_1 = tau_r_n - Fr::one();

    let hn_elements: Vec<Fr> = params.domain_n.elements().collect();

    // Compute r(τ_r, b) for each b ∈ H_n using batch inversion
    let mut denoms: Vec<Fr> = hn_elements.iter().map(|b| tau_r - b).collect();
    batch_inversion(&mut denoms);
    let r_values: Vec<Fr> = denoms.iter().map(|inv| tau_r_n_minus_1 * inv).collect();

    // M*'(τ_r, X) = Σ_{b ∈ H_n} M*(X, b) · r(τ_r, b)
    //
    // For each X-degree i, mfrak contributes coeffs_x[i](b) for b ∈ H_n.
    // Evaluating coeffs_x[i](Y) at all b ∈ H_n is an FFT of size n.
    //
    // But mfrak has Y-degree 2(n-1), which exceeds n-1. To evaluate a
    // degree-d polynomial at n-th roots of unity via size-n FFT, we first
    // reduce mod (Y^n - 1): fold coefficients c_j += c_{j+n} + c_{j+2n} + ...
    // Then FFT the reduced (length-n) polynomial.

    let num_x = mfrak.coeffs_x.len();
    let mut mstar_x_coeffs: Vec<Fr> = vec![Fr::zero(); num_x];
    for (i, poly_y) in mfrak.coeffs_x.iter().enumerate() {
        // Reduce mod Y^n - 1: fold coefficients
        let c = poly_y.coeffs();
        let mut reduced = vec![Fr::zero(); n];
        for (j, &cj) in c.iter().enumerate() {
            reduced[j % n] += cj;
        }

        // FFT over domain_n to get evaluations at all b ∈ H_n
        let y_evals = params.domain_n.fft(&reduced);

        // Inner product: Σ_b y_evals[b] · r_values[b]
        let mut sum = Fr::zero();
        for (val, r) in y_evals.iter().zip(&r_values) {
            sum += *val * r;
        }
        mstar_x_coeffs[i] = sum;
    }
    let mstar_x = DensePolynomial::from_coefficients_vec(mstar_x_coeffs);

    // e(X) = M*'(τ_r, X) / z_{H_l}(X)
    // z_{H_l}(X) = X^l - 1
    let (e_poly, remainder) = divide_by_vanishing_poly(&mstar_x, &params.domain_l);
    debug_assert!(
        remainder.coeffs().iter().all(|c| c.is_zero()),
        "M*' should be divisible by z_{{H_l}}"
    );

    let cm_e = kzg::univariate::commit(&params.srs, &e_poly, Variable::X);

    // === Fiat-Shamir: derive τ_x ===

    transcript.append_g1(b"cm_e", &cm_e.0);
    let tau_x = transcript.challenge_scalar(b"tau_x");

    // Now compute μ_{M*} = M*'(τ_r, τ_x)
    let mu_mstar = mstar_x.evaluate(&tau_x);
    transcript.append_scalar(b"mu_mstar", &mu_mstar);

    // === Phase 3b: SumCheck ===
    // Prove μ_{M*} = Σ_{b ∈ H_n} M*(τ_x, b) · r(τ_r, b)

    // h(Y) = M*(τ_x, Y) · r(τ_r, Y)
    // M*(τ_x, Y) = mfrak evaluated at X=τ_x → univariate in Y
    let mfrak_at_tau_x = mfrak.evaluate_at_x(&tau_x);

    // r(τ_r, Y) = Σ_{k=0}^{n-1} τ_r^{n-1-k} · Y^k
    let mut r_poly_coeffs = Vec::with_capacity(n);
    for k in 0..n {
        r_poly_coeffs.push(tau_r.pow([(n - 1 - k) as u64]));
    }
    let r_poly = DensePolynomial::from_coefficients_vec(r_poly_coeffs);

    // h(Y) = mfrak_at_tau_x(Y) · r(τ_r, Y)
    let h_y = poly_mul(&mfrak_at_tau_x, &r_poly);

    // Divide h(Y) by z_{H_n}(Y) = Y^n - 1
    let (q_poly, h_remainder) = divide_by_vanishing_poly(&h_y, &params.domain_n);

    // h_remainder(Y) = Y · g(Y) + μ_{M*}/n
    // So g(Y) = (h_remainder(Y) - μ_{M*}/n) / Y
    let mu_mstar_over_n = mu_mstar * n_inv;
    let h_rem_coeffs = h_remainder.coeffs();
    let g_numerator = if h_rem_coeffs.is_empty() {
        vec![-mu_mstar_over_n]
    } else {
        let mut v = h_rem_coeffs.to_vec();
        v[0] -= mu_mstar_over_n;
        v
    };
    debug_assert!(
        g_numerator[0].is_zero(),
        "After subtracting μ_{{M*}}/n, Y^0 term should be 0, got {:?}",
        g_numerator[0]
    );

    // Divide by Y: shift down
    let g_coeffs: Vec<Fr> = if g_numerator.len() > 1 {
        g_numerator[1..].to_vec()
    } else {
        vec![]
    };
    let g_poly = DensePolynomial::from_coefficients_vec(g_coeffs);

    let cm_q = kzg::univariate::commit(&params.srs, &q_poly, Variable::Y);
    let cm_g = kzg::univariate::commit(&params.srs, &g_poly, Variable::Y);

    // === Fiat-Shamir: derive τ_y ===

    transcript.append_g1(b"cm_q", &cm_q.0);
    transcript.append_g1(b"cm_g", &cm_g.0);
    let tau_y = transcript.challenge_scalar(b"tau_y");

    // === Compute evaluations ===

    let val_m = m_poly.evaluate(&tau_x, &tau_y);
    let val_u = u_poly.evaluate(&tau_x, &tau_y);
    let val_f = f_poly.evaluate(&tau_x);
    let val_e = e_poly.evaluate(&tau_x);
    let val_q = q_poly.evaluate(&tau_y);
    let val_g = g_poly.evaluate(&tau_y);
    let val_p = params.p_y.evaluate(&tau_y);

    // === Derive batching challenges for opening proofs ===
    // Bind all evaluations to transcript before deriving batching challenges.
    transcript.append_scalar(b"val_m", &val_m);
    transcript.append_scalar(b"val_u", &val_u);
    transcript.append_scalar(b"val_f", &val_f);
    transcript.append_scalar(b"val_e", &val_e);
    transcript.append_scalar(b"val_q", &val_q);
    transcript.append_scalar(b"val_g", &val_g);
    transcript.append_scalar(b"val_p", &val_p);

    let alpha_bi = transcript.challenge_scalar(b"alpha_bi");
    let alpha_x = transcript.challenge_scalar(b"alpha_x");
    let alpha_y = transcript.challenge_scalar(b"alpha_y");

    // === Compute batched opening proofs ===

    // Group A: bivariate open of (m + α_bi · u) at (τ_x, τ_y)
    let combined_bi = m_poly.add_scaled(&alpha_bi, &u_poly);
    let (_, proof_bi) = kzg::bivariate::open(&params.srs, &combined_bi, tau_x, tau_y);

    // Group B: univariate open of (f + α_x · e) at τ_x
    let combined_x = add_poly_scaled(&f_poly, &alpha_x, &e_poly);
    let proof_x = kzg::univariate::open(&params.srs, &combined_x, tau_x, Variable::X);

    // Group C: univariate open of (q + α_y · g + α_y² · p) at τ_y
    let alpha_y2 = alpha_y * alpha_y;
    let combined_y = {
        let tmp = add_poly_scaled(&q_poly, &alpha_y, &g_poly);
        add_poly_scaled(&tmp, &alpha_y2, &params.p_y)
    };
    let proof_y = kzg::univariate::open(&params.srs, &combined_y, tau_y, Variable::Y);

    MissileProof {
        cm_m,
        cm_u,
        cm_e,
        cm_q,
        cm_g,
        mu_mstar,
        val_m,
        val_u,
        val_f,
        val_e,
        val_q,
        val_g,
        val_p,
        proof_bi,
        proof_x,
        proof_y,
    }
}

/// Verify a MissileProof.
///
/// `cm_f` is the vector commitment (the statement).
pub fn verify<R: Rng>(params: &Params, cm_f: &UniKzgCommitment, proof: &MissileProof, rng: &mut R) -> bool {
    let n = params.n;
    let n_inv = Fr::from(n as u64).inverse().unwrap();

    // === Reconstruct Fiat-Shamir challenges ===

    let mut transcript = new_transcript();
    transcript.append_g1(b"cm_m", &proof.cm_m.0);
    transcript.append_g1(b"cm_u", &proof.cm_u.0);
    transcript.append_g1(b"cm_f", &cm_f.0);
    let tau_r = transcript.challenge_scalar(b"tau_r");

    transcript.append_g1(b"cm_e", &proof.cm_e.0);
    let tau_x = transcript.challenge_scalar(b"tau_x");

    transcript.append_scalar(b"mu_mstar", &proof.mu_mstar);

    transcript.append_g1(b"cm_q", &proof.cm_q.0);
    transcript.append_g1(b"cm_g", &proof.cm_g.0);
    let tau_y = transcript.challenge_scalar(b"tau_y");

    // === Verify PIOP equations ===

    // Phase 2 (SumCheck): val_m == tau_y · val_u + (1/n) · val_f
    let sumcheck_lhs = proof.val_m;
    let sumcheck_rhs = tau_y * proof.val_u + n_inv * proof.val_f;
    if sumcheck_lhs != sumcheck_rhs {
        return false;
    }

    // Phase 3a (ZeroTest): val_e · z_{H_l}(tau_x) == mu_mstar
    let z_hl_at_tau_x = params.domain_l.evaluate_vanishing_polynomial(tau_x);
    if proof.val_e * z_hl_at_tau_x != proof.mu_mstar {
        return false;
    }

    // Phase 3b (SumCheck):
    // val_m · (val_m - val_p) · r(tau_r, tau_y) == val_q · z_{H_n}(tau_y) + tau_y · val_g + mu_mstar/n
    // val_p is verified via KZG opening proof against the precomputed commitment cm_p.
    let val_p = proof.val_p;
    let r_tau_r_tau_y = {
        let tau_r_n = tau_r.pow([n as u64]);
        let tau_y_n = tau_y.pow([n as u64]);
        (tau_r_n - tau_y_n) * (tau_r - tau_y).inverse().unwrap()
    };
    let z_hn_at_tau_y = params.domain_n.evaluate_vanishing_polynomial(tau_y);

    let check3_lhs = proof.val_m * (proof.val_m - val_p) * r_tau_r_tau_y;
    let check3_rhs =
        proof.val_q * z_hn_at_tau_y + tau_y * proof.val_g + proof.mu_mstar * n_inv;
    if check3_lhs != check3_rhs {
        return false;
    }

    // === Derive batching challenges (must match prover) ===
    transcript.append_scalar(b"val_m", &proof.val_m);
    transcript.append_scalar(b"val_u", &proof.val_u);
    transcript.append_scalar(b"val_f", &proof.val_f);
    transcript.append_scalar(b"val_e", &proof.val_e);
    transcript.append_scalar(b"val_q", &proof.val_q);
    transcript.append_scalar(b"val_g", &proof.val_g);
    transcript.append_scalar(b"val_p", &proof.val_p);

    let alpha_bi = transcript.challenge_scalar(b"alpha_bi");
    let alpha_x = transcript.challenge_scalar(b"alpha_x");
    let alpha_y = transcript.challenge_scalar(b"alpha_y");
    let alpha_y2 = alpha_y * alpha_y;

    // === Verify 3 batched KZG opening proofs ===
    //
    // The prover batched openings by evaluation point:
    //   proof_bi: opening of (m + α_bi·u) at (τ_x, τ_y)      [bivariate]
    //   proof_x:  opening of (f + α_x·e)  at τ_x              [univariate X]
    //   proof_y:  opening of (q + α_y·g + α_y²·p) at τ_y      [univariate Y]
    //
    // The verifier reconstructs the combined commitments and values from the
    // individual ones, then verifies the 3 opening proofs.
    //
    // Combined commitments (in G1, via small MSMs):
    //   C_bi = cm_m + α_bi · cm_u
    //   C_x  = cm_f + α_x  · cm_e
    //   C_y  = cm_q + α_y  · cm_g + α_y² · cm_p
    //
    // Combined values (in Fr):
    //   v_bi = val_m + α_bi · val_u
    //   v_x  = val_f + α_x  · val_e
    //   v_y  = val_q + α_y  · val_g + α_y² · val_p
    //
    // Then the 3 checks (bivariate + 2 univariate) have the same structure
    // as before and are combined into one multi_pairing with 3 G2 buckets,
    // using random γ for the pairing batching.

    let v_bi = proof.val_m + alpha_bi * proof.val_u;
    let v_x = proof.val_f + alpha_x * proof.val_e;
    let v_y = proof.val_q + alpha_y * proof.val_g + alpha_y2 * proof.val_p;

    let srs = &params.srs;

    // Reconstruct combined commitments via small MSMs
    let c_bi = G1Projective::msm(
        &[proof.cm_m.0, proof.cm_u.0],
        &[Fr::one(), alpha_bi],
    ).unwrap();
    let c_x = G1Projective::msm(
        &[cm_f.0, proof.cm_e.0],
        &[Fr::one(), alpha_x],
    ).unwrap();
    let c_y = G1Projective::msm(
        &[proof.cm_q.0, proof.cm_g.0, params.cm_p.0],
        &[Fr::one(), alpha_y, alpha_y2],
    ).unwrap();

    // Now we have 3 opening proofs to verify:
    //   1. (C_bi, v_bi, proof_bi) at (τ_x, τ_y) — bivariate: 3 pairing terms
    //   2. (C_x,  v_x,  proof_x)  at τ_x         — univariate X: 2 pairing terms
    //   3. (C_y,  v_y,  proof_y)  at τ_y         — univariate Y: 2 pairing terms
    //
    // Batch into one multi_pairing with random γ (verifier-local randomness).

    let gamma = Fr::rand(rng);
    let g2 = srs.g2;
    let s_x = (srs.tau_x_g2.into_group() - g2.into_group() * tau_x).into_affine();
    let s_y = (srs.tau_y_g2.into_group() - g2.into_group() * tau_y).into_affine();

    // Bucket 0: paired with g2
    //   (C_bi - v_bi·g1) + γ·(C_x - v_x·g1) + γ²·(C_y - v_y·g1)
    //   = C_bi + γ·C_x + γ²·C_y - (v_bi + γ·v_x + γ²·v_y)·g1
    let gamma2 = gamma * gamma;
    let combined_val = v_bi + gamma * v_x + gamma2 * v_y;
    let bucket_g2 = G1Projective::msm(
        &[c_bi.into_affine(), c_x.into_affine(), c_y.into_affine(), srs.g1],
        &[Fr::one(), gamma, gamma2, -combined_val],
    ).unwrap();

    // Bucket 1: paired with S_x = [τ_x]g2 - τ_x·g2
    //   -proof_bi.pi_xy - γ·proof_x
    let bucket_sx = G1Projective::msm(
        &[proof.proof_bi.pi_xy, proof.proof_x.0],
        &[-Fr::one(), -gamma],
    ).unwrap();

    // Bucket 2: paired with S_y = [τ_y]g2 - τ_y·g2
    //   -proof_bi.pi_y - γ²·proof_y
    let bucket_sy = G1Projective::msm(
        &[proof.proof_bi.pi_y, proof.proof_y.0],
        &[-Fr::one(), -gamma2],
    ).unwrap();

    let result = Bls12_381::multi_pairing(
        [bucket_g2.into_affine(), bucket_sx.into_affine(), bucket_sy.into_affine()],
        [g2, s_x, s_y],
    );

    result.is_zero()
}

fn new_transcript() -> MissileProofTranscript {
    MissileProofTranscript::new(b"MissileProof-v1")
}

/// Compute a + scalar * b for univariate polynomials.
fn add_poly_scaled(a: &DensePolynomial<Fr>, scalar: &Fr, b: &DensePolynomial<Fr>) -> DensePolynomial<Fr> {
    let max_len = a.coeffs().len().max(b.coeffs().len());
    let mut result = vec![Fr::zero(); max_len];
    for (j, c) in a.coeffs().iter().enumerate() {
        result[j] += c;
    }
    for (j, c) in b.coeffs().iter().enumerate() {
        result[j] += *scalar * c;
    }
    DensePolynomial::from_coefficients_vec(result)
}

/// Multiply two univariate polynomials using FFT.
fn poly_mul(a: &DensePolynomial<Fr>, b: &DensePolynomial<Fr>) -> DensePolynomial<Fr> {
    let ac = a.coeffs();
    let bc = b.coeffs();
    if ac.is_empty() || bc.is_empty() {
        return DensePolynomial::zero();
    }
    let result_len = ac.len() + bc.len() - 1;
    let domain = Radix2EvaluationDomain::<Fr>::new(result_len).unwrap();
    let mut a_padded = ac.to_vec();
    a_padded.resize(domain.size(), Fr::zero());
    let mut b_padded = bc.to_vec();
    b_padded.resize(domain.size(), Fr::zero());
    let a_evals = domain.fft(&a_padded);
    let b_evals = domain.fft(&b_padded);
    let c_evals: Vec<Fr> = a_evals.iter().zip(&b_evals).map(|(a, b)| *a * b).collect();
    let c_coeffs = domain.ifft(&c_evals);
    DensePolynomial::from_coefficients_vec(c_coeffs[..result_len].to_vec())
}

/// Divide polynomial f by the vanishing polynomial of a domain (X^n - 1).
/// Returns (quotient, remainder).
fn divide_by_vanishing_poly(
    f: &DensePolynomial<Fr>,
    domain: &Radix2EvaluationDomain<Fr>,
) -> (DensePolynomial<Fr>, DensePolynomial<Fr>) {
    let n = domain.size();
    let coeffs = f.coeffs();

    if coeffs.len() <= n {
        // f has degree < n, so quotient is 0, remainder is f
        return (DensePolynomial::zero(), f.clone());
    }

    // Divide by X^n - 1 using the identity:
    // f(X) = q(X) · (X^n - 1) + r(X)
    // where deg(r) < n
    //
    // Working from highest degree down:
    // q[i] = f[i + n] + q[i + n] (if exists)
    // But simpler: iterate from top, subtract.

    let mut remainder = coeffs.to_vec();
    let deg_f = coeffs.len() - 1;
    let deg_q = deg_f - n;
    let mut quotient = vec![Fr::zero(); deg_q + 1];

    // From highest degree down
    for i in (0..=deg_q).rev() {
        quotient[i] = remainder[i + n];
        remainder[i + n] -= quotient[i]; // Should become 0
        remainder[i] += quotient[i]; // Because X^n - 1: subtract (-1)*quotient[i] from degree i
    }

    // Truncate remainder to degree < n
    remainder.truncate(n);

    (
        DensePolynomial::from_coefficients_vec(quotient),
        DensePolynomial::from_coefficients_vec(remainder),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use ark_std::{test_rng, UniformRand};

    #[test]
    fn test_prove_verify_small() {
        let rng = &mut test_rng();
        let l = 2;
        let n = 4;
        let params = Params::setup(l, n, rng);

        // Vector [15, 6], both in [0, 16)
        let v = vec![15u64, 6u64];
        let cm_f = commit(&params, &v);
        let proof = prove(&params, &cm_f, &v);
        assert!(verify(&params, &cm_f, &proof, rng), "Proof should verify");
    }

    #[test]
    fn test_prove_verify_larger() {
        let rng = &mut test_rng();
        let l = 8;
        let n = 8;
        let params = Params::setup(l, n, rng);

        let v = vec![0, 1, 127, 255, 128, 64, 32, 200];
        let cm_f = commit(&params, &v);
        let proof = prove(&params, &cm_f, &v);
        assert!(verify(&params, &cm_f, &proof, rng), "Proof should verify");
    }

    #[test]
    fn test_prove_verify_zeros() {
        let rng = &mut test_rng();
        let l = 4;
        let n = 4;
        let params = Params::setup(l, n, rng);

        let v = vec![0, 0, 0, 0];
        let cm_f = commit(&params, &v);
        let proof = prove(&params, &cm_f, &v);
        assert!(verify(&params, &cm_f, &proof, rng), "Proof should verify for all-zeros");
    }

    #[test]
    fn test_prove_verify_max_values() {
        let rng = &mut test_rng();
        let l = 4;
        let n = 4;
        let params = Params::setup(l, n, rng);

        // Max value is 2^4 - 1 = 15
        let v = vec![15, 15, 15, 15];
        let cm_f = commit(&params, &v);
        let proof = prove(&params, &cm_f, &v);
        assert!(verify(&params, &cm_f, &proof, rng), "Proof should verify for max values");
    }

    #[test]
    #[should_panic(expected = "is not in [0, 2^")]
    fn test_prove_out_of_range() {
        let rng = &mut test_rng();
        let l = 2;
        let n = 4;
        let params = Params::setup(l, n, rng);

        // 16 is NOT in [0, 16)
        let v = vec![16u64, 6u64];
        let cm_f = commit(&params, &v);
        let _ = prove(&params, &cm_f, &v);
    }

    #[test]
    fn test_divide_by_vanishing_poly() {
        let domain = Radix2EvaluationDomain::<Fr>::new(4).unwrap();

        // f(X) = X^5 + 2X^4 + 3X^3 + 4X^2 + 5X + 6
        let f = DensePolynomial::from_coefficients_vec(vec![
            Fr::from(6u64),
            Fr::from(5u64),
            Fr::from(4u64),
            Fr::from(3u64),
            Fr::from(2u64),
            Fr::from(1u64),
        ]);

        let (q, r) = divide_by_vanishing_poly(&f, &domain);

        // Verify: q(X) * (X^4 - 1) + r(X) == f(X)
        let rng = &mut test_rng();
        let x = Fr::rand(rng);
        let z = x.pow([4u64]) - Fr::one();
        assert_eq!(q.evaluate(&x) * z + r.evaluate(&x), f.evaluate(&x));
    }

    #[test]
    fn test_prove_verify_l16_n8() {
        let rng = &mut test_rng();
        let l = 16;
        let n = 8;
        let params = Params::setup(l, n, rng);

        let v: Vec<u64> = (0..16).map(|i| i * 15 % 256).collect(); // values in [0, 256)
        let cm_f = commit(&params, &v);
        let proof = prove(&params, &cm_f, &v);
        assert!(verify(&params, &cm_f, &proof, rng));
    }

    #[test]
    #[ignore]
    fn print_proof_size() {
        // MissileProof is constant-size (independent of l and n).
        //
        // Proof elements:
        //   Commitments (G1):
        //     cm_m, cm_u, cm_e, cm_q, cm_g                  = 5 G1
        //     (cm_f is the statement, not part of the proof)
        //   Batched bivariate opening proof (pi_xy + pi_y):
        //     proof_bi                                        = 2 G1
        //   Batched univariate opening proofs:
        //     proof_x, proof_y                                = 2 G1
        //   ────────────────────────────────────────────────
        //   Total G1:                                         14
        //
        //   Scalar field elements (Fr):
        //     mu_mstar                                       = 1 Fr
        //     val_m, val_u, val_f, val_e, val_q, val_g      = 6 Fr
        //     val_p                                           = 1 Fr
        //   ────────────────────────────────────────────────
        //   Total Fr:                                         8
        //
        //   G2 elements:                                      0
        //
        //   Note: p(Y) is a public polynomial committed in the SRS.
        //   The prover provides val_p and proof_p (opening proof),
        //   verified by the verifier via the batched pairing check.

        // BLS12-381 sizes (compressed):
        const G1_COMPRESSED_BYTES: usize = 48;
        const FR_BYTES: usize = 32;

        const NUM_G1: usize = 5 + 2 + 2; // 9 (5 commits + 2 bivariate proof + 2 uni proofs)
        const NUM_FR: usize = 1 + 6 + 1; // 8 (mu_mstar + 6 evaluations + val_p)
        const NUM_G2: usize = 0;

        let proof_size = NUM_G1 * G1_COMPRESSED_BYTES + NUM_FR * FR_BYTES;

        println!();
        println!("=== MissileProof proof size (constant, independent of l and n) ===");
        println!();
        println!("  G1 elements:  {} x {} bytes = {} bytes", NUM_G1, G1_COMPRESSED_BYTES, NUM_G1 * G1_COMPRESSED_BYTES);
        println!("  Fr elements:  {} x {} bytes = {} bytes", NUM_FR, FR_BYTES, NUM_FR * FR_BYTES);
        println!("  G2 elements:  {}", NUM_G2);
        println!();
        println!("  Total proof size: {} bytes", proof_size);
    }

    #[test]
    #[ignore]
    fn test_scaling_bivariate_multiply() {
        let rng = &mut test_rng();
        for (l, n) in [(4, 8), (16, 8), (64, 16), (256, 32), (512, 32), (1024, 64), (2048, 64)] {
            let params = Params::setup(l, n, rng);
            let v: Vec<u64> = if n >= 64 {
                (0..l as u64).collect()
            } else {
                let max = 1u64 << n;
                (0..l as u64).map(|i| i % max).collect()
            };
            let cm_f = commit(&params, &v);
            let start = std::time::Instant::now();
            let proof = prove(&params, &cm_f, &v);
            let prove_time = start.elapsed();
            let start = std::time::Instant::now();
            assert!(verify(&params, &cm_f, &proof, rng));
            let verify_time = start.elapsed();
            eprintln!("l={:>4}, n={:>2}: prove={:>10.2?}, verify={:>10.2?}", l, n, prove_time, verify_time);
        }
    }

    #[test]
    fn test_tampered_proof_fails() {
        let rng = &mut test_rng();
        let l = 4;
        let n = 4;
        let params = Params::setup(l, n, rng);

        let v = vec![3, 7, 12, 1];
        let cm_f = commit(&params, &v);
        let mut proof = prove(&params, &cm_f, &v);

        // Tamper with a claimed evaluation
        proof.val_m += Fr::one();
        assert!(!verify(&params, &cm_f, &proof, rng), "Tampered proof should not verify");
    }
}
