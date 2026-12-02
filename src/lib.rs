//! # grail
//!
//! A Groth16 verifier for the BN254 (alt_bn128) curve, written from scratch.
//!
//! This layer provides the arithmetic the verifier is built on: the field
//! tower, the curve groups and the optimal ate pairing, with no runtime
//! dependencies and `no_std` support.
//!
//! ## Modules
//!
//! - [`field`]: `Fp`, `Fp2`, `Fp6`, `Fp12` and the scalar field `Fr`.
//! - [`curve`]: G1 and G2 in affine and Jacobian coordinates.
//! - [`pairing`](mod@pairing): Miller loop, final exponentiation and GT.
//!
//! ## Security
//!
//! The arithmetic is deliberately variable time, as it is meant for
//! verification on public data; do not reuse it for operations on secrets.
//! The crate has not been audited.

#![cfg_attr(not(feature = "std"), no_std)]
#![cfg_attr(docsrs, feature(doc_cfg))]
#![forbid(unsafe_code)]
#![warn(missing_docs, rust_2018_idioms, unreachable_pub)]

extern crate alloc;

mod arithmetic;
pub mod curve;
mod error;
pub mod field;
pub mod pairing;

pub use curve::{G1Affine, G1Projective, G2Affine, G2Projective};
pub use error::Error;
pub use field::Fr;
pub use pairing::{pairing, Gt};

#[cfg(test)]
mod test_utils;
