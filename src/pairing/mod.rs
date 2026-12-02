//! The optimal ate pairing `e: G1 × G2 → GT` on BN254.
//!
//! ```
//! use grail::curve::{G1Affine, G2Affine};
//! use grail::field::Fr;
//! use grail::pairing::pairing;
//!
//! let (a, b) = (Fr::from_u64(6), Fr::from_u64(7));
//! let lhs = pairing(&(G1Affine::GENERATOR * a).to_affine(), &(G2Affine::GENERATOR * b).to_affine());
//! let rhs = pairing(&G1Affine::GENERATOR, &G2Affine::GENERATOR).pow_vartime(&(a * b));
//! assert_eq!(lhs, rhs);
//! ```

mod final_exp;
mod miller_loop;

pub use miller_loop::{multi_miller_loop, G2Prepared, MillerLoopResult};

use crate::curve::{G1Affine, G2Affine};
use crate::field::{Fp12, Fr};
use core::ops::{Mul, MulAssign};

/// An element of the target group GT: the order-`r` subgroup of `Fp12*`.
///
/// The group is written multiplicatively.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Gt(pub(crate) Fp12);

impl Gt {
    /// The identity element.
    pub const IDENTITY: Gt = Gt(Fp12::ONE);

    /// Returns `true` for the identity element.
    pub fn is_identity(&self) -> bool {
        self.0 == Fp12::ONE
    }

    /// Returns the underlying `Fp12` element.
    pub fn as_fp12(&self) -> &Fp12 {
        &self.0
    }

    /// Returns the inverse (the `Fp12` conjugate, since GT has norm one).
    pub fn invert(&self) -> Gt {
        Gt(self.0.conjugate())
    }

    /// Raises to a scalar with cyclotomic square-and-multiply; variable time.
    pub fn pow_vartime(&self, exp: &Fr) -> Gt {
        let mut acc = Fp12::ONE;
        for bit in crate::arithmetic::bits_msb_first(&exp.to_canonical_limbs()) {
            acc = acc.cyclotomic_square();
            if bit {
                acc *= self.0;
            }
        }
        Gt(acc)
    }
}

impl Mul for Gt {
    type Output = Gt;
    fn mul(self, rhs: Gt) -> Gt {
        Gt(self.0 * rhs.0)
    }
}

impl MulAssign for Gt {
    fn mul_assign(&mut self, rhs: Gt) {
        self.0 *= rhs.0;
    }
}

/// Computes the optimal ate pairing `e(p, q)`.
///
/// For several pairings whose product is needed, use [`multi_miller_loop`]
/// followed by a single [`MillerLoopResult::final_exponentiation`].
pub fn pairing(p: &G1Affine, q: &G2Affine) -> Gt {
    multi_miller_loop(&[(p, &G2Prepared::from(*q))]).final_exponentiation()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::Field;
    use crate::test_utils::TestRng;

    fn g1(s: Fr) -> G1Affine {
        (G1Affine::GENERATOR * s).to_affine()
    }

    fn g2(s: Fr) -> G2Affine {
        (G2Affine::GENERATOR * s).to_affine()
    }

    #[test]
    fn non_degenerate_and_in_gt() {
        let e = pairing(&G1Affine::GENERATOR, &G2Affine::GENERATOR);
        assert!(!e.is_identity());
        let r = Fr::MODULUS;
        assert_eq!(e.0.pow_vartime(&r), Fp12::ONE, "e(G1, G2) has order r");
    }

    #[test]
    fn identity_inputs() {
        assert!(pairing(&G1Affine::IDENTITY, &G2Affine::GENERATOR).is_identity());
        assert!(pairing(&G1Affine::GENERATOR, &G2Affine::IDENTITY).is_identity());
        assert!(multi_miller_loop(&[]).final_exponentiation().is_identity());
    }

    #[test]
    fn bilinearity() {
        let mut rng = TestRng::new(31);
        let base = pairing(&G1Affine::GENERATOR, &G2Affine::GENERATOR);
        for _ in 0..3 {
            let (a, b, c) = (rng.fr(), rng.fr(), rng.fr());
            let e_ab = pairing(&g1(a), &g2(b));
            assert_eq!(e_ab, base.pow_vartime(&(a * b)));
            assert_eq!(e_ab, pairing(&g1(a * b), &G2Affine::GENERATOR));
            assert_eq!(e_ab, pairing(&G1Affine::GENERATOR, &g2(a * b)));
            assert_eq!(pairing(&g1(a + c), &g2(b)), e_ab * pairing(&g1(c), &g2(b)));
            assert_eq!(pairing(&-g1(a), &g2(b)), e_ab.invert());
        }
    }

    #[test]
    fn multi_miller_loop_is_product_of_pairings() {
        let mut rng = TestRng::new(32);
        let points: [(G1Affine, G2Affine); 3] =
            core::array::from_fn(|_| (g1(rng.fr()), g2(rng.fr())));
        let prepared: [G2Prepared; 3] = core::array::from_fn(|i| points[i].1.into());

        let terms: [(&G1Affine, &G2Prepared); 4] = [
            (&points[0].0, &prepared[0]),
            (&points[1].0, &prepared[1]),
            (&G1Affine::IDENTITY, &prepared[2]),
            (&points[2].0, &prepared[2]),
        ];
        let product = points
            .iter()
            .fold(Gt::IDENTITY, |acc, (p, q)| acc * pairing(p, q));
        assert_eq!(multi_miller_loop(&terms).final_exponentiation(), product);
    }

    #[test]
    fn pairing_check_cancels() {
        // e(aP, Q) · e(−P, aQ) = 1, the shape of every on-chain pairing check.
        let a = Fr::from_u64(0xdead_beef);
        let p = g1(Fr::from_u64(3));
        let q = g2(Fr::from_u64(5));
        let aq = (q * a).to_affine();
        let result = multi_miller_loop(&[(&(p * a).to_affine(), &q.into()), (&-p, &aq.into())])
            .final_exponentiation();
        assert!(result.is_identity());
    }
}
