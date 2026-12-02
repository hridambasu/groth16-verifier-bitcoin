//! G2: the order-`r` subgroup of the sextic D-twist `y² = x³ + 3/(9 + u)`
//! over `Fp2`.

use super::{sealed, Affine, CurveParams, Projective};
use crate::error::Error;
use crate::field::{Fp, Fp2, Fr};

/// Marker type for the BN254 twist `y² = x³ + 3/(9 + u)` over `Fp2`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct G2Params;

impl sealed::Sealed for G2Params {}

impl CurveParams for G2Params {
    type Base = Fp2;

    /// `b' = 3 / ξ` with `ξ = 9 + u`.
    const B: Fp2 = Fp2::from_decimals(
        "19485874751759354771024239261021720505790618469301721065564631296452457478373",
        "266929791119991161246907387137283842545076965332900288569378510910307636690",
    );

    /// The generator fixed by EIP-197 (and used by snarkjs, arkworks, gnark).
    const GENERATOR_X: Fp2 = Fp2::from_decimals(
        "10857046999023057135944570762232829481370756359578518086990519993285655852781",
        "11559732032986387107991004021392285783925812861821192530917403151452391805634",
    );
    const GENERATOR_Y: Fp2 = Fp2::from_decimals(
        "8495653923123431417604973247489272438418190587263600148770280649306958101930",
        "4082367875863433681332203403145435568316851327593401208105741076214120093531",
    );

    /// The twist has a large cofactor, so membership is checked as `[r]P = O`.
    fn is_in_subgroup(point: &Projective<Self>) -> bool {
        point.mul_vartime(&Fr::MODULUS).is_identity()
    }
}

/// A G2 point in affine coordinates.
pub type G2Affine = Affine<G2Params>;
/// A G2 point in Jacobian coordinates.
pub type G2Projective = Projective<G2Params>;

/// `ξ^((p − 1)/3)`: scales x under the untwist–Frobenius–twist map.
const PSI_COEFF_X: Fp2 = Fp2::from_decimals(
    "21575463638280843010398324269430826099269044274347216827212613867836435027261",
    "10307601595873709700152284273816112264069230130616436755625194854815875713954",
);

/// `ξ^((p − 1)/2)`: scales y under the untwist–Frobenius–twist map.
const PSI_COEFF_Y: Fp2 = Fp2::from_decimals(
    "2821565182194536844548159561693502659359617185244120367078079554186484126554",
    "3505843767911556378687030309984248845540243509899259641013678093033130930403",
);

impl Affine<G2Params> {
    /// The endomorphism `ψ = twist ∘ Frobenius ∘ untwist`.
    ///
    /// On G2 it acts as multiplication by `p` (equivalently by `6x² = p − r`).
    pub(crate) fn psi(&self) -> Self {
        match self.xy() {
            None => *self,
            Some((x, y)) => {
                Self::from_xy_unchecked(x.conjugate() * PSI_COEFF_X, y.conjugate() * PSI_COEFF_Y)
            }
        }
    }

    /// Decodes the 128-byte big-endian encoding used by the EVM `ecPairing`
    /// precompile (EIP-197): `x.c1 ‖ x.c0 ‖ y.c1 ‖ y.c0`, i.e. the imaginary
    /// part of each coordinate comes first. All zeros encodes the point at
    /// infinity.
    ///
    /// Rejects non-canonical coordinates, points off the curve and points
    /// outside the prime-order subgroup.
    pub fn from_bytes(bytes: &[u8; 128]) -> Result<Self, Error> {
        if bytes.iter().all(|&b| b == 0) {
            return Ok(Self::IDENTITY);
        }
        let fp = |i: usize| {
            Fp::from_be_bytes(bytes[32 * i..32 * (i + 1)].try_into().expect("32 bytes"))
                .ok_or(Error::NonCanonicalFieldElement)
        };
        let x = Fp2::new(fp(1)?, fp(0)?);
        let y = Fp2::new(fp(3)?, fp(2)?);
        Self::from_xy(x, y)
    }

    /// Encodes as 128 big-endian bytes `x.c1 ‖ x.c0 ‖ y.c1 ‖ y.c0` (EIP-197).
    pub fn to_bytes(&self) -> [u8; 128] {
        let mut out = [0u8; 128];
        if let Some((x, y)) = self.xy() {
            for (i, limb) in [x.c1, x.c0, y.c1, y.c0].iter().enumerate() {
                out[32 * i..32 * (i + 1)].copy_from_slice(&limb.to_be_bytes());
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curve::tests::check_group_law;
    use crate::field::Field;
    use crate::test_utils::TestRng;

    /// `6x² = p − r` as little-endian limbs.
    const SIX_X_SQUARED: [u64; 2] = [0xf83e_9682_e87c_fd46, 0x6f4d_8248_eeb8_59fb];

    /// Finds a random point on the twist by try-and-increment. With
    /// overwhelming probability it is *not* in G2 (the cofactor is ≈ 2²⁵⁴).
    fn twist_point(rng: &mut TestRng) -> G2Affine {
        loop {
            let x = rng.fp2();
            if let Some(y) = sqrt_fp2(&(x.square() * x + G2Params::B)) {
                return G2Affine::from_xy_unchecked(x, y);
            }
        }
    }

    /// Square root in Fp2 (complex method), `None` if `a` is a non-residue.
    fn sqrt_fp2(a: &Fp2) -> Option<Fp2> {
        // p ≡ 3 (mod 4), so sqrt in Fp is x^((p + 1)/4).
        let p_plus_1_over_4 = {
            let (sum, _) = crate::arithmetic::add_with_carry(&Fp::MODULUS, &[1, 0, 0, 0]);
            [
                (sum[0] >> 2) | (sum[1] << 62),
                (sum[1] >> 2) | (sum[2] << 62),
                (sum[2] >> 2) | (sum[3] << 62),
                sum[3] >> 2,
            ]
        };
        let sqrt_fp = |x: Fp| {
            let s = x.pow_vartime(&p_plus_1_over_4);
            (s.square() == x).then_some(s)
        };
        if a.c1.is_zero() {
            return match sqrt_fp(a.c0) {
                Some(s) => Some(Fp2::new(s, Fp::ZERO)),
                None => sqrt_fp(-a.c0).map(|s| Fp2::new(Fp::ZERO, s)),
            };
        }
        // |a| = sqrt(c0² + c1²); then x0² = (c0 ± |a|)/2, x1 = c1 / (2·x0)
        let norm = sqrt_fp(a.c0.square() + a.c1.square())?;
        let half = Fp::from_u64(2).invert().unwrap();
        let x0 = sqrt_fp((a.c0 + norm) * half).or_else(|| sqrt_fp((a.c0 - norm) * half))?;
        let x1 = a.c1 * x0.double().invert()?;
        let root = Fp2::new(x0, x1);
        (root.square() == *a).then_some(root)
    }

    #[test]
    fn group_law() {
        check_group_law::<G2Params>();
    }

    #[test]
    fn psi_acts_as_multiplication_by_p() {
        let mut rng = TestRng::new(22);
        for _ in 0..4 {
            let q = (G2Affine::GENERATOR * rng.fr()).to_affine();
            assert_eq!(q.psi().to_projective(), q.mul_vartime(&SIX_X_SQUARED));
        }
    }

    #[test]
    fn subgroup_check_rejects_twist_points() {
        let mut rng = TestRng::new(23);
        for _ in 0..4 {
            let p = twist_point(&mut rng);
            assert!(p.is_on_curve());
            assert!(!p.is_in_subgroup());
            assert_eq!(G2Affine::from_xy(p.x, p.y), Err(Error::NotInSubgroup));
        }
    }

    #[test]
    fn encoding_round_trip() {
        let q = (G2Affine::GENERATOR * Fr::from_u64(987_654_321)).to_affine();
        assert_eq!(G2Affine::from_bytes(&q.to_bytes()), Ok(q));
        assert_eq!(G2Affine::from_bytes(&[0u8; 128]), Ok(G2Affine::IDENTITY));
        // Swapping the real and imaginary parts yields an invalid point.
        let mut swapped = G2Affine::GENERATOR.to_bytes();
        swapped[..64].rotate_left(32);
        assert!(G2Affine::from_bytes(&swapped).is_err());
    }
}
