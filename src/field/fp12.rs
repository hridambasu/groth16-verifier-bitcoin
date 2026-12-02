//! The quadratic extension `Fp12 = Fp6[w] / (w² − v)`, home of the pairing
//! target group GT.

use super::{impl_derived_ops, Field, Fp2, Fp6};
use core::ops::{Add, Mul, Neg, Sub};

/// An element `c0 + c1·w` of `Fp12`, where `w² = v`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct Fp12 {
    /// The coefficient of `1`.
    pub c0: Fp6,
    /// The coefficient of `w`.
    pub c1: Fp6,
}

/// `ξ^((p^i − 1)/6)` for `i = 0..12`: Frobenius twist of the `w` coefficient.
const FROBENIUS_COEFF_C1: [Fp2; 12] = [
    Fp2::from_decimals("1", "0"),
    Fp2::from_decimals(
        "8376118865763821496583973867626364092589906065868298776909617916018768340080",
        "16469823323077808223889137241176536799009286646108169935659301613961712198316",
    ),
    Fp2::from_decimals(
        "21888242871839275220042445260109153167277707414472061641714758635765020556617",
        "0",
    ),
    Fp2::from_decimals(
        "11697423496358154304825782922584725312912383441159505038794027105778954184319",
        "303847389135065887422783454877609941456349188919719272345083954437860409601",
    ),
    Fp2::from_decimals(
        "21888242871839275220042445260109153167277707414472061641714758635765020556616",
        "0",
    ),
    Fp2::from_decimals(
        "3321304630594332808241809054958361220322477375291206261884409189760185844239",
        "5722266937896532885780051958958348231143373700109372999374820235121374419868",
    ),
    Fp2::from_decimals(
        "21888242871839275222246405745257275088696311157297823662689037894645226208582",
        "0",
    ),
    Fp2::from_decimals(
        "13512124006075453725662431877630910996106405091429524885779419978626457868503",
        "5418419548761466998357268504080738289687024511189653727029736280683514010267",
    ),
    Fp2::from_decimals(
        "2203960485148121921418603742825762020974279258880205651966",
        "0",
    ),
    Fp2::from_decimals(
        "10190819375481120917420622822672549775783927716138318623895010788866272024264",
        "21584395482704209334823622290379665147239961968378104390343953940207365798982",
    ),
    Fp2::from_decimals(
        "2203960485148121921418603742825762020974279258880205651967",
        "0",
    ),
    Fp2::from_decimals(
        "18566938241244942414004596690298913868373833782006617400804628704885040364344",
        "16165975933942742336466353786298926857552937457188450663314217659523851788715",
    ),
];

impl Fp12 {
    /// The additive identity.
    pub const ZERO: Self = Self::new(Fp6::ZERO, Fp6::ZERO);
    /// The multiplicative identity.
    pub const ONE: Self = Self::new(Fp6::ONE, Fp6::ZERO);

    /// Builds `c0 + c1·w`.
    #[inline]
    pub const fn new(c0: Fp6, c1: Fp6) -> Self {
        Self { c0, c1 }
    }

    /// Returns `true` if this element is zero.
    #[inline]
    pub fn is_zero(&self) -> bool {
        self.c0.is_zero() && self.c1.is_zero()
    }

    /// Returns `c0 − c1·w`, which equals `self^(p⁶)`.
    ///
    /// On the cyclotomic subgroup (norm 1 over `Fp6`), this is the inverse.
    #[inline]
    pub fn conjugate(&self) -> Self {
        Self::new(self.c0, -self.c1)
    }

    /// Applies the Frobenius endomorphism `x ↦ x^(p^power)`.
    pub fn frobenius_map(&self, power: usize) -> Self {
        let coeff = &FROBENIUS_COEFF_C1[power % 12];
        Self::new(
            self.c0.frobenius_map(power),
            self.c1.frobenius_map(power).mul_by_fp2(coeff),
        )
    }

    /// Multiplies by the sparse element `c0 + (c3 + c4·v)·w`.
    ///
    /// Line functions of the Miller loop have exactly this shape for a
    /// D-type sextic twist, so this saves most of a full multiplication.
    pub fn mul_by_034(&self, c0: &Fp2, c3: &Fp2, c4: &Fp2) -> Self {
        let a = self.c0.mul_by_fp2(c0);
        let b = self.c1.mul_by_01(c3, c4);
        let e = (self.c0 + self.c1).mul_by_01(&(*c0 + *c3), c4);
        Self::new(b.mul_by_nonresidue() + a, e - a - b)
    }

    /// Returns `self²`.
    pub fn square(&self) -> Self {
        // (a + b·w)² = (a² + v·b²) + 2ab·w, with a² + v·b² = (a + b)(a + v·b) − ab − v·ab
        let ab = self.c0 * self.c1;
        let c0 = (self.c0 + self.c1) * (self.c0 + self.c1.mul_by_nonresidue())
            - ab
            - ab.mul_by_nonresidue();
        Self::new(c0, ab.double())
    }

    /// Squares an element of the cyclotomic subgroup `{x : x^(p⁶+1) = 1}`.
    ///
    /// Granger–Scott, "Faster Squaring in the Cyclotomic Subgroup of Sixth
    /// Degree Extensions" (PKC 2010). Writing `Fp12 = Fp4[w] / (w³ − t)` with
    /// `Fp4 = Fp2[t] / (t² − ξ)` and `t = w³`, an element is `A + B·w + C·w²`
    /// and its square is
    ///
    /// ```text
    /// A' = 3A² − 2·conj(A)    B' = 3t·C² + 2·conj(B)    C' = 3B² − 2·conj(C)
    /// ```
    ///
    /// The result is only correct for inputs in the cyclotomic subgroup.
    pub fn cyclotomic_square(&self) -> Self {
        // Fp4 coordinates of A, B and C.
        let (a0, a1) = (self.c0.c0, self.c1.c1);
        let (b0, b1) = (self.c1.c0, self.c0.c2);
        let (c0, c1) = (self.c0.c1, self.c1.c2);

        // (x0 + x1·t)² = (x0² + ξ·x1²) + 2·x0·x1·t
        let fp4_square = |x0: Fp2, x1: Fp2| {
            let prod = x0 * x1;
            let re = (x0 + x1) * (x1.mul_by_nonresidue() + x0) - prod - prod.mul_by_nonresidue();
            (re, prod.double())
        };
        let (aa0, aa1) = fp4_square(a0, a1);
        let (bb0, bb1) = fp4_square(b0, b1);
        let (cc0, cc1) = fp4_square(c0, c1);

        // 3x − 2y and 3x + 2y
        let three_minus_two = |x: Fp2, y: Fp2| (x - y).double() + x;
        let three_plus_two = |x: Fp2, y: Fp2| (x + y).double() + x;

        let a0 = three_minus_two(aa0, a0);
        let a1 = three_plus_two(aa1, a1);
        // t·C² = ξ·cc1 + cc0·t
        let b0 = three_plus_two(cc1.mul_by_nonresidue(), b0);
        let b1 = three_minus_two(cc0, b1);
        let c0 = three_minus_two(bb0, c0);
        let c1 = three_plus_two(bb1, c1);

        Self::new(Fp6::new(a0, c0, b1), Fp6::new(b0, a1, c1))
    }

    /// Raises an element of the cyclotomic subgroup to a 64-bit exponent.
    pub fn cyclotomic_pow(&self, exp: u64) -> Self {
        let mut acc = Self::ONE;
        for bit in crate::arithmetic::bits_msb_first(&[exp]) {
            acc = acc.cyclotomic_square();
            if bit {
                acc *= *self;
            }
        }
        acc
    }

    /// Returns `2 · self`.
    #[inline]
    pub fn double(&self) -> Self {
        Self::new(self.c0.double(), self.c1.double())
    }

    /// Returns the inverse, or `None` for zero.
    ///
    /// `(a + b·w)⁻¹ = (a − b·w) / (a² − v·b²)`
    pub fn invert(&self) -> Option<Self> {
        let norm = self.c0.square() - self.c1.square().mul_by_nonresidue();
        norm.invert()
            .map(|inv| Self::new(self.c0 * inv, -(self.c1 * inv)))
    }
}

impl Add for Fp12 {
    type Output = Fp12;
    #[inline]
    fn add(self, rhs: Fp12) -> Fp12 {
        Fp12::new(self.c0 + rhs.c0, self.c1 + rhs.c1)
    }
}

impl Sub for Fp12 {
    type Output = Fp12;
    #[inline]
    fn sub(self, rhs: Fp12) -> Fp12 {
        Fp12::new(self.c0 - rhs.c0, self.c1 - rhs.c1)
    }
}

impl Mul for Fp12 {
    type Output = Fp12;
    /// Karatsuba over `Fp6`: three `Fp6` multiplications.
    fn mul(self, rhs: Fp12) -> Fp12 {
        let aa = self.c0 * rhs.c0;
        let bb = self.c1 * rhs.c1;
        let c1 = (self.c0 + self.c1) * (rhs.c0 + rhs.c1) - aa - bb;
        Fp12::new(aa + bb.mul_by_nonresidue(), c1)
    }
}

impl Neg for Fp12 {
    type Output = Fp12;
    #[inline]
    fn neg(self) -> Fp12 {
        Fp12::new(-self.c0, -self.c1)
    }
}

impl_derived_ops!(Fp12);

impl Field for Fp12 {
    const ZERO: Self = Fp12::ZERO;
    const ONE: Self = Fp12::ONE;

    #[inline]
    fn is_zero(&self) -> bool {
        Fp12::is_zero(self)
    }
    #[inline]
    fn square(&self) -> Self {
        Fp12::square(self)
    }
    #[inline]
    fn double(&self) -> Self {
        Fp12::double(self)
    }
    fn invert(&self) -> Option<Self> {
        Fp12::invert(self)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::tests::check_field_axioms;
    use crate::field::Fp;
    use crate::test_utils::TestRng;

    /// Maps a random element into the cyclotomic subgroup: `x^((p⁶ − 1)(p² + 1))`.
    fn cyclotomic(x: Fp12) -> Fp12 {
        let t = x.conjugate() * x.invert().unwrap();
        t.frobenius_map(2) * t
    }

    #[test]
    fn axioms() {
        check_field_axioms(|rng| rng.fp12());
    }

    #[test]
    fn w_squared_is_v() {
        let w = Fp12::new(Fp6::ZERO, Fp6::ONE);
        let v = Fp12::new(Fp6::new(Fp2::ZERO, Fp2::ONE, Fp2::ZERO), Fp6::ZERO);
        assert_eq!(w.square(), v);
    }

    #[test]
    fn sparse_multiplication() {
        let mut rng = TestRng::new(12);
        for _ in 0..32 {
            let a = rng.fp12();
            let (c0, c3, c4) = (rng.fp2(), rng.fp2(), rng.fp2());
            let sparse = Fp12::new(
                Fp6::new(c0, Fp2::ZERO, Fp2::ZERO),
                Fp6::new(c3, c4, Fp2::ZERO),
            );
            assert_eq!(a.mul_by_034(&c0, &c3, &c4), a * sparse);
        }
    }

    #[test]
    fn frobenius() {
        let mut rng = TestRng::new(13);
        for _ in 0..2 {
            let a = rng.fp12();
            let mut iterated = a;
            for power in 1..=12 {
                iterated = iterated.frobenius_map(1);
                assert_eq!(a.frobenius_map(power), iterated);
            }
            assert_eq!(iterated, a, "Frobenius has order 12 on Fp12");
            assert_eq!(a.frobenius_map(1), a.pow_vartime(&Fp::MODULUS));
            assert_eq!(a.frobenius_map(6), a.conjugate());
        }
    }

    #[test]
    fn cyclotomic_operations() {
        let mut rng = TestRng::new(14);
        for _ in 0..16 {
            let a = cyclotomic(rng.fp12());
            // Norm one over Fp6: the conjugate is the inverse.
            assert_eq!(a * a.conjugate(), Fp12::ONE);
            assert_eq!(a.cyclotomic_square(), a.square());
            let e = rng.next_u64();
            assert_eq!(a.cyclotomic_pow(e), a.pow_vartime(&[e]));
        }
    }
}
