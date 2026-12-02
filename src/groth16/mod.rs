//! Groth16 proof verification.
//!
//! A proof `(A, B, C)` for public inputs `x₁ … xₙ` is accepted iff
//!
//! ```text
//! e(A, B) = e(α, β) · e(L, γ) · e(C, δ)       where   L = IC₀ + Σ xᵢ · ICᵢ
//! ```
//!
//! which is checked as a single product of three Miller loops and one final
//! exponentiation:
//!
//! ```text
//! e(A, B) · e(L, −γ) · e(C, −δ) = e(α, β)
//! ```
//!
//! [`PreparedVerifyingKey`] caches `e(α, β)` and the line coefficients of
//! `−γ` and `−δ`, so each verification only pays for the Miller loop of `B`.
//!
//! # Trust model
//!
//! The verifying key is trusted. The proof and the public inputs are not: the
//! proof points are checked to lie on the curve and in the prime-order
//! subgroup when they are constructed (every constructor and decoder in this
//! crate enforces this), and public inputs are field elements, so they are
//! canonical by construction.

use crate::curve::{G1Affine, G1Projective, G2Affine};
use crate::error::Error;
use crate::field::Fr;
use crate::pairing::{multi_miller_loop, pairing, G2Prepared, Gt};
use alloc::vec::Vec;

/// A Groth16 proof: two G1 points and one G2 point.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Proof {
    /// `A ∈ G1`.
    pub a: G1Affine,
    /// `B ∈ G2`.
    pub b: G2Affine,
    /// `C ∈ G1`.
    pub c: G1Affine,
}

impl Proof {
    /// Size of the byte encoding.
    pub const BYTES: usize = 256;

    /// Decodes `A ‖ B ‖ C` in the EVM encoding (64 + 128 + 64 bytes), which is
    /// also the ABI layout of the `(uint[2] a, uint[2][2] b, uint[2] c)`
    /// arguments of a Solidity Groth16 verifier.
    pub fn from_bytes(bytes: &[u8; 256]) -> Result<Self, Error> {
        Ok(Proof {
            a: G1Affine::from_bytes(bytes[..64].try_into().expect("64 bytes"))?,
            b: G2Affine::from_bytes(bytes[64..192].try_into().expect("128 bytes"))?,
            c: G1Affine::from_bytes(bytes[192..].try_into().expect("64 bytes"))?,
        })
    }

    /// Encodes as `A ‖ B ‖ C` (see [`Proof::from_bytes`]).
    pub fn to_bytes(&self) -> [u8; 256] {
        let mut out = [0u8; 256];
        out[..64].copy_from_slice(&self.a.to_bytes());
        out[64..192].copy_from_slice(&self.b.to_bytes());
        out[192..].copy_from_slice(&self.c.to_bytes());
        out
    }
}

/// A Groth16 verifying key.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct VerifyingKey {
    alpha_g1: G1Affine,
    beta_g2: G2Affine,
    gamma_g2: G2Affine,
    delta_g2: G2Affine,
    ic: Vec<G1Affine>,
}

impl VerifyingKey {
    /// Assembles a verifying key.
    ///
    /// `ic` (called `gamma_abc_g1` by arkworks and `IC` by snarkjs) holds one
    /// point for the constant term followed by one point per public input, so
    /// it must not be empty.
    pub fn new(
        alpha_g1: G1Affine,
        beta_g2: G2Affine,
        gamma_g2: G2Affine,
        delta_g2: G2Affine,
        ic: Vec<G1Affine>,
    ) -> Result<Self, Error> {
        if ic.is_empty() {
            return Err(Error::InvalidVerifyingKey(
                "IC must contain at least the constant-term point",
            ));
        }
        Ok(Self {
            alpha_g1,
            beta_g2,
            gamma_g2,
            delta_g2,
            ic,
        })
    }

    /// `α ∈ G1`.
    pub fn alpha_g1(&self) -> &G1Affine {
        &self.alpha_g1
    }

    /// `β ∈ G2`.
    pub fn beta_g2(&self) -> &G2Affine {
        &self.beta_g2
    }

    /// `γ ∈ G2`.
    pub fn gamma_g2(&self) -> &G2Affine {
        &self.gamma_g2
    }

    /// `δ ∈ G2`.
    pub fn delta_g2(&self) -> &G2Affine {
        &self.delta_g2
    }

    /// The input-commitment points `IC₀ … ICₙ`.
    pub fn ic(&self) -> &[G1Affine] {
        &self.ic
    }

    /// The number of public inputs a proof for this key takes.
    pub fn num_public_inputs(&self) -> usize {
        self.ic.len() - 1
    }

    /// Precomputes everything that does not depend on the proof.
    pub fn prepare(&self) -> PreparedVerifyingKey {
        PreparedVerifyingKey {
            alpha_g1_beta_g2: pairing(&self.alpha_g1, &self.beta_g2),
            neg_gamma_g2: G2Prepared::from(-self.gamma_g2),
            neg_delta_g2: G2Prepared::from(-self.delta_g2),
            ic: self.ic.clone(),
        }
    }

    /// Verifies a proof. Prefer [`PreparedVerifyingKey::verify`] when the same
    /// key checks more than one proof.
    pub fn verify(&self, proof: &Proof, public_inputs: &[Fr]) -> Result<(), Error> {
        self.prepare().verify(proof, public_inputs)
    }
}

/// A verifying key with its proof-independent pairing work done ahead of time.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PreparedVerifyingKey {
    alpha_g1_beta_g2: Gt,
    neg_gamma_g2: G2Prepared,
    neg_delta_g2: G2Prepared,
    ic: Vec<G1Affine>,
}

impl PreparedVerifyingKey {
    /// The number of public inputs a proof for this key takes.
    pub fn num_public_inputs(&self) -> usize {
        self.ic.len() - 1
    }

    /// The precomputed `e(α, β)`.
    pub fn alpha_g1_beta_g2(&self) -> &Gt {
        &self.alpha_g1_beta_g2
    }

    /// Computes `L = IC₀ + Σ xᵢ · ICᵢ`.
    pub fn prepare_inputs(&self, public_inputs: &[Fr]) -> Result<G1Affine, Error> {
        let expected = self.num_public_inputs();
        if public_inputs.len() != expected {
            return Err(Error::PublicInputCount {
                expected,
                actual: public_inputs.len(),
            });
        }
        let acc = G1Projective::multi_mul_vartime(&self.ic[1..], public_inputs);
        Ok((acc + self.ic[0]).to_affine())
    }

    /// Verifies a proof against the given public inputs.
    ///
    /// Returns `Ok(())` for a valid proof, [`Error::InvalidProof`] if the
    /// pairing equation does not hold and [`Error::PublicInputCount`] if the
    /// number of inputs does not match the key.
    pub fn verify(&self, proof: &Proof, public_inputs: &[Fr]) -> Result<(), Error> {
        let inputs = self.prepare_inputs(public_inputs)?;
        let b = G2Prepared::from(proof.b);
        let lhs = multi_miller_loop(&[
            (&proof.a, &b),
            (&inputs, &self.neg_gamma_g2),
            (&proof.c, &self.neg_delta_g2),
        ])
        .final_exponentiation();

        if lhs == self.alpha_g1_beta_g2 {
            Ok(())
        } else {
            Err(Error::InvalidProof)
        }
    }
}

impl From<&VerifyingKey> for PreparedVerifyingKey {
    fn from(vk: &VerifyingKey) -> Self {
        vk.prepare()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_utils::TestRng;
    use alloc::vec;

    /// Builds a Groth16-shaped instance straight from the verification
    /// equation: with all trapdoor exponents known, pick random `a` and `b`
    /// and solve for `c` so that `a·b = α·β + l·γ + c·δ` holds in the exponent.
    fn simulated_instance(rng: &mut TestRng, n: usize) -> (VerifyingKey, Proof, Vec<Fr>) {
        let g1 = G1Affine::GENERATOR;
        let g2 = G2Affine::GENERATOR;
        let (alpha, beta, gamma, delta) = (rng.fr(), rng.fr(), rng.fr(), rng.fr());
        let ic_scalars: Vec<Fr> = (0..=n).map(|_| rng.fr()).collect();
        let inputs: Vec<Fr> = (0..n).map(|_| rng.fr()).collect();

        let l = inputs
            .iter()
            .zip(&ic_scalars[1..])
            .fold(ic_scalars[0], |acc, (x, s)| acc + *x * *s);
        let (a, b) = (rng.fr(), rng.fr());
        // a·b = α·β + l·γ + c·δ  ⇒  c = (a·b − α·β − l·γ) / δ
        let c = (a * b - alpha * beta - l * gamma) * delta.invert().unwrap();

        let vk = VerifyingKey::new(
            (g1 * alpha).to_affine(),
            (g2 * beta).to_affine(),
            (g2 * gamma).to_affine(),
            (g2 * delta).to_affine(),
            ic_scalars.iter().map(|s| (g1 * *s).to_affine()).collect(),
        )
        .unwrap();
        let proof = Proof {
            a: (g1 * a).to_affine(),
            b: (g2 * b).to_affine(),
            c: (g1 * c).to_affine(),
        };
        (vk, proof, inputs)
    }

    #[test]
    fn accepts_valid_and_rejects_tampered_proofs() {
        let mut rng = TestRng::new(0x67_726f_7468);
        for n in [0, 1, 3] {
            let (vk, proof, inputs) = simulated_instance(&mut rng, n);
            let pvk = vk.prepare();
            assert_eq!(pvk.num_public_inputs(), n);
            assert_eq!(pvk.verify(&proof, &inputs), Ok(()));
            assert_eq!(vk.verify(&proof, &inputs), Ok(()));

            let swapped = Proof {
                a: proof.c,
                c: proof.a,
                ..proof
            };
            assert_eq!(pvk.verify(&swapped, &inputs), Err(Error::InvalidProof));

            let shifted = Proof {
                c: (proof.c.to_projective() + G1Affine::GENERATOR).to_affine(),
                ..proof
            };
            assert_eq!(pvk.verify(&shifted, &inputs), Err(Error::InvalidProof));

            if n > 0 {
                let mut wrong = inputs.clone();
                wrong[n - 1] += Fr::ONE;
                assert_eq!(pvk.verify(&proof, &wrong), Err(Error::InvalidProof));
            }
            assert_eq!(
                pvk.verify(&proof, &vec![Fr::ONE; n + 1]),
                Err(Error::PublicInputCount {
                    expected: n,
                    actual: n + 1
                })
            );
        }
    }

    #[test]
    fn identity_proof_is_rejected() {
        let mut rng = TestRng::new(5);
        let (vk, _, inputs) = simulated_instance(&mut rng, 2);
        let proof = Proof {
            a: G1Affine::IDENTITY,
            b: G2Affine::IDENTITY,
            c: G1Affine::IDENTITY,
        };
        assert_eq!(vk.verify(&proof, &inputs), Err(Error::InvalidProof));
    }

    #[test]
    fn proof_byte_round_trip() {
        let mut rng = TestRng::new(6);
        let (vk, proof, inputs) = simulated_instance(&mut rng, 1);
        let bytes = proof.to_bytes();
        let decoded = Proof::from_bytes(&bytes).unwrap();
        assert_eq!(decoded, proof);
        assert_eq!(vk.verify(&decoded, &inputs), Ok(()));

        let mut corrupted = bytes;
        corrupted[100] ^= 1;
        assert!(Proof::from_bytes(&corrupted).is_err());
    }

    #[test]
    fn empty_ic_is_rejected() {
        let g1 = G1Affine::GENERATOR;
        let g2 = G2Affine::GENERATOR;
        assert!(matches!(
            VerifyingKey::new(g1, g2, g2, g2, Vec::new()),
            Err(Error::InvalidVerifyingKey(_))
        ));
    }
}
