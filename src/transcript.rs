use ark_bls12_381::Fr;
use ark_ff::PrimeField;
use ark_serialize::CanonicalSerialize;
use merlin::Transcript;

/// Fiat-Shamir transcript wrapper for MissileProof.
pub struct MissileProofTranscript {
    inner: Transcript,
}

impl MissileProofTranscript {
    pub fn new(label: &'static [u8]) -> Self {
        Self {
            inner: Transcript::new(label),
        }
    }

    /// Append a G1 affine point to the transcript.
    pub fn append_g1(&mut self, label: &'static [u8], point: &ark_bls12_381::G1Affine) {
        let mut buf = Vec::new();
        point.serialize_compressed(&mut buf).unwrap();
        self.inner.append_message(label, &buf);
    }

    /// Append a scalar field element to the transcript.
    pub fn append_scalar(&mut self, label: &'static [u8], scalar: &Fr) {
        let mut buf = Vec::new();
        scalar.serialize_compressed(&mut buf).unwrap();
        self.inner.append_message(label, &buf);
    }

    /// Derive a challenge scalar from the transcript.
    pub fn challenge_scalar(&mut self, label: &'static [u8]) -> Fr {
        let mut buf = [0u8; 64];
        self.inner.challenge_bytes(label, &mut buf);
        Fr::from_le_bytes_mod_order(&buf)
    }
}
