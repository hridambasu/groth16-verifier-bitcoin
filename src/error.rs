//! The error type shared by parsing and verification.

use alloc::string::String;
use core::fmt;

/// Everything that can go wrong while decoding inputs or verifying a proof.
///
/// Decoding errors (non-canonical encodings, invalid points, malformed files)
/// are kept distinct from [`Error::InvalidProof`], which is the only variant
/// that means "the proof was well formed but does not verify".
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum Error {
    /// An encoded field element is not below the field modulus.
    NonCanonicalFieldElement,
    /// A point does not satisfy the curve equation.
    NotOnCurve,
    /// A point is on the curve but outside the prime-order subgroup.
    NotInSubgroup,
    /// The verifying key is structurally invalid.
    InvalidVerifyingKey(&'static str),
    /// The number of public inputs does not match the verifying key.
    PublicInputCount {
        /// Inputs expected by the verifying key.
        expected: usize,
        /// Inputs supplied.
        actual: usize,
    },
    /// The proof is well formed but does not satisfy the verification equation.
    InvalidProof,
    /// A snarkjs JSON document could not be parsed or has unsupported parameters.
    Format(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::NonCanonicalFieldElement => {
                f.write_str("field element is not canonical (not below the modulus)")
            }
            Error::NotOnCurve => f.write_str("point is not on the curve"),
            Error::NotInSubgroup => f.write_str("point is not in the prime-order subgroup"),
            Error::InvalidVerifyingKey(reason) => write!(f, "invalid verifying key: {reason}"),
            Error::PublicInputCount { expected, actual } => write!(
                f,
                "wrong number of public inputs: expected {expected}, got {actual}"
            ),
            Error::InvalidProof => f.write_str("proof does not satisfy the verification equation"),
            Error::Format(reason) => write!(f, "malformed input: {reason}"),
        }
    }
}

#[cfg(feature = "std")]
impl std::error::Error for Error {}
