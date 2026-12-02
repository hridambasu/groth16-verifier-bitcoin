//! G1: the BN254 curve `y² = x³ + 3` over `Fp`.

use super::{sealed, Affine, CurveParams, Projective};
use crate::error::Error;
use crate::field::Fp;

/// Marker type for the BN254 G1 curve `y² = x³ + 3` over `Fp`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct G1Params;

impl sealed::Sealed for G1Params {}

impl CurveParams for G1Params {
    type Base = Fp;
    const B: Fp = Fp::from_u64(3);
    const GENERATOR_X: Fp = Fp::from_u64(1);
    const GENERATOR_Y: Fp = Fp::from_u64(2);

    /// `E(Fp)` has prime order `r`, so every point on the curve is in G1.
    fn is_in_subgroup(_point: &Projective<Self>) -> bool {
        true
    }
}

/// A G1 point in affine coordinates.
pub type G1Affine = Affine<G1Params>;
/// A G1 point in Jacobian coordinates.
pub type G1Projective = Projective<G1Params>;

impl Affine<G1Params> {
    /// Decodes the 64-byte big-endian `x ‖ y` encoding used by the EVM
    /// `ecAdd`/`ecMul`/`ecPairing` precompiles (EIP-196). All zeros encodes
    /// the point at infinity.
    ///
    /// Rejects non-canonical coordinates and points off the curve.
    pub fn from_bytes(bytes: &[u8; 64]) -> Result<Self, Error> {
        if bytes.iter().all(|&b| b == 0) {
            return Ok(Self::IDENTITY);
        }
        let (x, y) = bytes.split_at(32);
        let x = Fp::from_be_bytes(x.try_into().expect("32 bytes"))
            .ok_or(Error::NonCanonicalFieldElement)?;
        let y = Fp::from_be_bytes(y.try_into().expect("32 bytes"))
            .ok_or(Error::NonCanonicalFieldElement)?;
        Self::from_xy(x, y)
    }

    /// Encodes as 64 big-endian bytes `x ‖ y` (EIP-196); all zeros for infinity.
    pub fn to_bytes(&self) -> [u8; 64] {
        let mut out = [0u8; 64];
        if let Some((x, y)) = self.xy() {
            out[..32].copy_from_slice(&x.to_be_bytes());
            out[32..].copy_from_slice(&y.to_be_bytes());
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curve::tests::check_group_law;
    use crate::field::Fr;

    #[test]
    fn group_law() {
        check_group_law::<G1Params>();
    }

    #[test]
    fn encoding_round_trip() {
        let p = (G1Affine::GENERATOR * Fr::from_u64(12345)).to_affine();
        assert_eq!(G1Affine::from_bytes(&p.to_bytes()), Ok(p));
        assert_eq!(
            G1Affine::from_bytes(&G1Affine::IDENTITY.to_bytes()),
            Ok(G1Affine::IDENTITY)
        );

        let mut generator = [0u8; 64];
        generator[31] = 1;
        generator[63] = 2;
        assert_eq!(G1Affine::from_bytes(&generator), Ok(G1Affine::GENERATOR));
    }

    #[test]
    fn encoding_rejects_invalid_points() {
        let mut off_curve = [0u8; 64];
        off_curve[31] = 1;
        off_curve[63] = 3;
        assert_eq!(G1Affine::from_bytes(&off_curve), Err(Error::NotOnCurve));

        // x = p is not canonical even though x ≡ 0.
        let mut non_canonical = G1Affine::GENERATOR.to_bytes();
        non_canonical[..32].copy_from_slice(&crate::arithmetic::limbs_to_be_bytes(&Fp::MODULUS));
        assert_eq!(
            G1Affine::from_bytes(&non_canonical),
            Err(Error::NonCanonicalFieldElement)
        );
    }

    #[test]
    fn from_xy_validates() {
        assert!(G1Affine::from_xy(Fp::from_u64(1), Fp::from_u64(2)).is_ok());
        assert_eq!(
            G1Affine::from_xy(Fp::from_u64(1), Fp::from_u64(3)),
            Err(Error::NotOnCurve)
        );
    }
}
