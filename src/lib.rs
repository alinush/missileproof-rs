pub mod bivariate_poly;
pub mod kzg;
pub mod protocol;
pub mod transcript;

use ark_bls12_381::{Bls12_381, Fr, G1Affine, G1Projective, G2Affine, G2Projective};
use ark_ec::pairing::Pairing;

pub type E = Bls12_381;
pub type ScalarField = Fr;
pub type G1P = G1Projective;
pub type G1A = G1Affine;
pub type G2P = G2Projective;
pub type G2A = G2Affine;
pub type Gt = <E as Pairing>::TargetField;
