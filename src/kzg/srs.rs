use ark_bls12_381::{Fr, G1Affine, G1Projective, G2Affine, G2Projective};
use ark_ec::{CurveGroup, PrimeGroup};
use ark_ff::One;
use ark_std::rand::Rng;
use ark_std::UniformRand;

/// Structured Reference String for univariate and bivariate KZG.
///
/// Contains powers of secret trapdoors α_x, α_y in G1 and G2.
pub struct SRS {
    /// g1^{α_x^i} for i = 0, ..., max_deg_x
    pub powers_of_tau_x_g1: Vec<G1Affine>,
    /// g1^{α_y^j} for j = 0, ..., max_deg_y
    pub powers_of_tau_y_g1: Vec<G1Affine>,
    /// g1^{α_x^i · α_y^j} laid out as [i * (max_deg_y+1) + j]
    /// for i = 0..=max_deg_x, j = 0..=max_deg_y
    pub powers_of_tau_xy_g1: Vec<G1Affine>,
    /// g2^{α_x}
    pub tau_x_g2: G2Affine,
    /// g2^{α_y}
    pub tau_y_g2: G2Affine,
    /// g1 generator
    pub g1: G1Affine,
    /// g2 generator
    pub g2: G2Affine,
    /// Max degrees
    pub max_deg_x: usize,
    pub max_deg_y: usize,
}

impl SRS {
    /// Generate SRS with random trapdoor (trusted setup).
    pub fn setup<R: Rng>(max_deg_x: usize, max_deg_y: usize, rng: &mut R) -> Self {
        let tau_x = Fr::rand(rng);
        let tau_y = Fr::rand(rng);

        let g1_gen = G1Projective::generator();
        let g2_gen = G2Projective::generator();

        // Powers of tau_x in G1: [g1, g1*tau_x, g1*tau_x^2, ...]
        let mut powers_of_tau_x_g1_proj = Vec::with_capacity(max_deg_x + 1);
        let mut tau_x_pow = Fr::one();
        for _ in 0..=max_deg_x {
            powers_of_tau_x_g1_proj.push(g1_gen * tau_x_pow);
            tau_x_pow *= tau_x;
        }

        // Powers of tau_y in G1: [g1, g1*tau_y, g1*tau_y^2, ...]
        let mut powers_of_tau_y_g1_proj = Vec::with_capacity(max_deg_y + 1);
        let mut tau_y_pow = Fr::one();
        for _ in 0..=max_deg_y {
            powers_of_tau_y_g1_proj.push(g1_gen * tau_y_pow);
            tau_y_pow *= tau_y;
        }

        // 2D powers: g1^{tau_x^i * tau_y^j}
        let grid_size = (max_deg_x + 1) * (max_deg_y + 1);
        let mut powers_of_tau_xy_g1_proj = Vec::with_capacity(grid_size);
        let mut tau_x_pow = Fr::one();
        for _i in 0..=max_deg_x {
            let mut tau_y_pow = Fr::one();
            for _j in 0..=max_deg_y {
                powers_of_tau_xy_g1_proj.push(g1_gen * (tau_x_pow * tau_y_pow));
                tau_y_pow *= tau_y;
            }
            tau_x_pow *= tau_x;
        }

        // G2 elements
        let tau_x_g2_proj = g2_gen * tau_x;
        let tau_y_g2_proj = g2_gen * tau_y;

        // Batch normalize to affine
        let powers_of_tau_x_g1 = G1Projective::normalize_batch(&powers_of_tau_x_g1_proj);
        let powers_of_tau_y_g1 = G1Projective::normalize_batch(&powers_of_tau_y_g1_proj);
        let powers_of_tau_xy_g1 = G1Projective::normalize_batch(&powers_of_tau_xy_g1_proj);

        SRS {
            powers_of_tau_x_g1,
            powers_of_tau_y_g1,
            powers_of_tau_xy_g1,
            tau_x_g2: tau_x_g2_proj.into_affine(),
            tau_y_g2: tau_y_g2_proj.into_affine(),
            g1: g1_gen.into_affine(),
            g2: g2_gen.into_affine(),
            max_deg_x,
            max_deg_y,
        }
    }

    /// Stride for the 2D grid: max_deg_y + 1
    pub fn grid_stride(&self) -> usize {
        self.max_deg_y + 1
    }
}
