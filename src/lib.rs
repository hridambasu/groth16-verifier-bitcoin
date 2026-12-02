//! # grail
//!
//! A Groth16 verifier for the BN254 (alt_bn128) curve, written from scratch:
//! the field tower, the curve groups, the optimal ate pairing and the
//! verifier itself are all implemented in this crate, with no runtime
//! dependencies and `no_std` support.
//!
//! It accepts proofs from any Groth16 prover for BN254 (the test suite uses
//! proofs made by snarkjs and by arkworks), reads snarkjs JSON files, and
//! speaks the EVM byte encoding used by the `ecPairing` precompile and by
//! Solidity verifier contracts.
//!
//! ## Verifying a proof
//!
//! ```
//! use grail::{Fr, G1Affine, G2Affine, Proof, VerifyingKey};
//! # fn instance() -> (VerifyingKey, Proof, Vec<Fr>) {
//! #     // A Groth16-shaped instance built from known trapdoor exponents.
//! #     let (g1, g2) = (G1Affine::GENERATOR, G2Affine::GENERATOR);
//! #     let s = |n: u64| Fr::from_u64(n);
//! #     let (alpha, beta, gamma, delta, ic0, ic1, x) = (s(2), s(3), s(5), s(7), s(11), s(13), s(17));
//! #     let (a, b) = (s(19), s(23));
//! #     let c = (a * b - alpha * beta - (ic0 + x * ic1) * gamma) * delta.invert().unwrap();
//! #     let vk = VerifyingKey::new(
//! #         (g1 * alpha).to_affine(), (g2 * beta).to_affine(), (g2 * gamma).to_affine(),
//! #         (g2 * delta).to_affine(), vec![(g1 * ic0).to_affine(), (g1 * ic1).to_affine()],
//! #     ).unwrap();
//! #     let proof = Proof { a: (g1 * a).to_affine(), b: (g2 * b).to_affine(), c: (g1 * c).to_affine() };
//! #     (vk, proof, vec![x])
//! # }
//! let (vk, proof, public_inputs) = instance();
//!
//! // Prepare once (precomputes e(α, β) and the Miller-loop lines of γ and δ)...
//! let pvk = vk.prepare();
//!
//! // ...then verify as many proofs as needed.
//! pvk.verify(&proof, &public_inputs)?;
//! # Ok::<(), grail::Error>(())
//! ```
//!
//! Keys, proofs and inputs can be read from snarkjs JSON files with the
//! `snarkjs` module (feature `json`), or from EVM-encoded bytes with
//! [`Proof::from_bytes`], [`G1Affine::from_bytes`], [`G2Affine::from_bytes`]
//! and [`Fr::from_be_bytes`].
//!
//! ## Modules
//!
//! - [`field`]: `Fp`, `Fp2`, `Fp6`, `Fp12` and the scalar field `Fr`.
//! - [`curve`]: G1 and G2 in affine and Jacobian coordinates.
//! - [`pairing`](mod@pairing): Miller loop, final exponentiation and GT.
//! - [`groth16`]: verifying keys, proofs and verification.
//! - `snarkjs`: parsers for snarkjs JSON files (feature `json`).
//!
//! ## Feature flags
//!
//! - `std` (default): implements `std::error::Error` for [`Error`].
//! - `json`: the `snarkjs` module.
//! - `cli`: the `grail` command-line verifier.
//!
//! ## Security
//!
//! Verification only touches public data, so the arithmetic is deliberately
//! variable time; do not reuse it for operations on secrets. The crate has
//! not been audited.

#![cfg_attr(not(feature = "std"), no_std)]
#![cfg_attr(docsrs, feature(doc_cfg))]
#![forbid(unsafe_code)]
#![warn(missing_docs, rust_2018_idioms, unreachable_pub)]

extern crate alloc;

mod arithmetic;
pub mod curve;
mod error;
pub mod field;
pub mod groth16;
pub mod pairing;
#[cfg(feature = "json")]
#[cfg_attr(docsrs, doc(cfg(feature = "json")))]
pub mod snarkjs;

pub use curve::{G1Affine, G1Projective, G2Affine, G2Projective};
pub use error::Error;
pub use field::Fr;
pub use groth16::{PreparedVerifyingKey, Proof, VerifyingKey};
pub use pairing::{pairing, Gt};

#[cfg(test)]
mod test_utils;
