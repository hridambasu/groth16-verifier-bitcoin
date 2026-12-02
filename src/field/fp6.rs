//! The cubic extension `Fp6 = Fp2[v] / (v³ − ξ)` with `ξ = 9 + u`.

use super::{impl_derived_ops, Field, Fp2};
use core::ops::{Add, Mul, Neg, Sub};

/// An element `c0 + c1·v + c2·v²` of `Fp6`, where `v³ = ξ = 9 + u`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct Fp6 {
    /// The coefficient of `1`.
    pub c0: Fp2,
    /// The coefficient of `v`.
    pub c1: Fp2,
    /// The coefficient of `v²`.
    pub c2: Fp2,
}

/// `ξ^((p^i − 1)/3)` for `i = 0..6`: Frobenius twist of the `v` coefficient.
const FROBENIUS_COEFF_C1: [Fp2; 6] = [
    Fp2::from_decimals("1", "0"),
    Fp2::from_decimals(
        "21575463638280843010398324269430826099269044274347216827212613867836435027261",
        "10307601595873709700152284273816112264069230130616436755625194854815875713954",
    ),
    Fp2::from_decimals(
        "21888242871839275220042445260109153167277707414472061641714758635765020556616",
        "0",
    ),
    Fp2::from_decimals(
        "3772000881919853776433695186713858239009073593817195771773381919316419345261",
        "2236595495967245188281701248203181795121068902605861227855261137820944008926",
    ),
    Fp2::from_decimals(
        "2203960485148121921418603742825762020974279258880205651966",
        "0",
    ),
    Fp2::from_decimals(
        "18429021223477853657660792034369865839114504446431234726392080002137598044644",
        "9344045779998320333812420223237981029506012124075525679208581902008406485703",
    ),
];

/// `ξ^((2p^i − 2)/3)` for `i = 0..6`: Frobenius twist of the `v²` coefficient.
const FROBENIUS_COEFF_C2: [Fp2; 6] = [
    Fp2::from_decimals("1", "0"),
    Fp2::from_decimals(
        "2581911344467009335267311115468803099551665605076196740867805258568234346338",
        "19937756971775647987995932169929341994314640652964949448313374472400716661030",
    ),
    Fp2::from_decimals(
        "2203960485148121921418603742825762020974279258880205651966",
        "0",
    ),
    Fp2::from_decimals(
        "5324479202449903542726783395506214481928257762400643279780343368557297135718",
        "16208900380737693084919495127334387981393726419856888799917914180988844123039",
    ),
    Fp2::from_decimals(
        "21888242871839275220042445260109153167277707414472061641714758635765020556616",
        "0",
    ),
    Fp2::from_decimals(
        "13981852324922362344252311234282257507216387789820983642040889267519694726527",
        "7629828391165209371577384193250820201684255241773809077146787135900891633097",
    ),
];

impl Fp6 {
    /// The additive identity.
    pub const ZERO: Self = Self::new(Fp2::ZERO, Fp2::ZERO, Fp2::ZERO);
    /// The multiplicative identity.
    pub const ONE: Self = Self::new(Fp2::ONE, Fp2::ZERO, Fp2::ZERO);

    /// Builds `c0 + c1·v + c2·v²`.
    #[inline]
    pub const fn new(c0: Fp2, c1: Fp2, c2: Fp2) -> Self {
        Self { c0, c1, c2 }
    }

    /// Returns `true` if this element is zero.
    #[inline]
    pub fn is_zero(&self) -> bool {
        self.c0.is_zero() && self.c1.is_zero() && self.c2.is_zero()
    }

    /// Multiplies by `v`, the non-residue that defines `Fp12`:
    /// `(c0 + c1·v + c2·v²)·v = ξ·c2 + c0·v + c1·v²`.
    #[inline]
    pub fn mul_by_nonresidue(&self) -> Self {
        Self::new(self.c2.mul_by_nonresidue(), self.c0, self.c1)
    }

    /// Multiplies every coefficient by an element of `Fp2`.
    #[inline]
    pub fn mul_by_fp2(&self, rhs: &Fp2) -> Self {
        Self::new(self.c0 * *rhs, self.c1 * *rhs, self.c2 * *rhs)
    }

    /// Multiplies by the sparse element `b0 + b1·v`.
    pub fn mul_by_01(&self, b0: &Fp2, b1: &Fp2) -> Self {
        let a_a = self.c0 * *b0;
        let b_b = self.c1 * *b1;

        let c0 = ((self.c1 + self.c2) * *b1 - b_b).mul_by_nonresidue() + a_a;
        let c1 = (self.c0 + self.c1) * (*b0 + *b1) - a_a - b_b;
        let c2 = (self.c0 + self.c2) * *b0 - a_a + b_b;
        Self::new(c0, c1, c2)
    }

    /// Multiplies by the sparse element `b1·v`.
    pub fn mul_by_1(&self, b1: &Fp2) -> Self {
        Self::new(
            (self.c2 * *b1).mul_by_nonresidue(),
            self.c0 * *b1,
            self.c1 * *b1,
        )
    }

    /// Applies the Frobenius endomorphism `x ↦ x^(p^power)`.
    pub fn frobenius_map(&self, power: usize) -> Self {
        Self::new(
            self.c0.frobenius_map(power),
            self.c1.frobenius_map(power) * FROBENIUS_COEFF_C1[power % 6],
            self.c2.frobenius_map(power) * FROBENIUS_COEFF_C2[power % 6],
        )
    }

    /// Returns `self²` (Chung–Hasan SQR2).
    pub fn square(&self) -> Self {
        let s0 = self.c0.square();
        let s1 = (self.c0 * self.c1).double();
        let s2 = (self.c0 - self.c1 + self.c2).square();
        let s3 = (self.c1 * self.c2).double();
        let s4 = self.c2.square();

        Self::new(
            s0 + s3.mul_by_nonresidue(),
            s1 + s4.mul_by_nonresidue(),
            s1 + s2 + s3 - s0 - s4,
        )
    }

    /// Returns `2 · self`.
    #[inline]
    pub fn double(&self) -> Self {
        Self::new(self.c0.double(), self.c1.double(), self.c2.double())
    }

    /// Returns the inverse, or `None` for zero.
    pub fn invert(&self) -> Option<Self> {
        let t0 = self.c0.square() - (self.c1 * self.c2).mul_by_nonresidue();
        let t1 = self.c2.square().mul_by_nonresidue() - self.c0 * self.c1;
        let t2 = self.c1.square() - self.c0 * self.c2;

        let norm = self.c0 * t0 + (self.c2 * t1 + self.c1 * t2).mul_by_nonresidue();
        norm.invert()
            .map(|inv| Self::new(t0 * inv, t1 * inv, t2 * inv))
    }
}

impl Add for Fp6 {
    type Output = Fp6;
    #[inline]
    fn add(self, rhs: Fp6) -> Fp6 {
        Fp6::new(self.c0 + rhs.c0, self.c1 + rhs.c1, self.c2 + rhs.c2)
    }
}

impl Sub for Fp6 {
    type Output = Fp6;
    #[inline]
    fn sub(self, rhs: Fp6) -> Fp6 {
        Fp6::new(self.c0 - rhs.c0, self.c1 - rhs.c1, self.c2 - rhs.c2)
    }
}

impl Mul for Fp6 {
    type Output = Fp6;
    /// Karatsuba-style multiplication: six `Fp2` multiplications.
    fn mul(self, rhs: Fp6) -> Fp6 {
        let a_a = self.c0 * rhs.c0;
        let b_b = self.c1 * rhs.c1;
        let c_c = self.c2 * rhs.c2;

        let c0 = ((self.c1 + self.c2) * (rhs.c1 + rhs.c2) - b_b - c_c).mul_by_nonresidue() + a_a;
        let c1 = (self.c0 + self.c1) * (rhs.c0 + rhs.c1) - a_a - b_b + c_c.mul_by_nonresidue();
        let c2 = (self.c0 + self.c2) * (rhs.c0 + rhs.c2) - a_a - c_c + b_b;
        Fp6::new(c0, c1, c2)
    }
}

impl Neg for Fp6 {
    type Output = Fp6;
    #[inline]
    fn neg(self) -> Fp6 {
        Fp6::new(-self.c0, -self.c1, -self.c2)
    }
}

impl_derived_ops!(Fp6);

impl Field for Fp6 {
    const ZERO: Self = Fp6::ZERO;
    const ONE: Self = Fp6::ONE;

    #[inline]
    fn is_zero(&self) -> bool {
        Fp6::is_zero(self)
    }
    #[inline]
    fn square(&self) -> Self {
        Fp6::square(self)
    }
    #[inline]
    fn double(&self) -> Self {
        Fp6::double(self)
    }
    fn invert(&self) -> Option<Self> {
        Fp6::invert(self)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::tests::check_field_axioms;
    use crate::field::Fp;
    use crate::test_utils::TestRng;

    #[test]
    fn axioms() {
        check_field_axioms(|rng| rng.fp6());
    }

    #[test]
    fn v_cubed_is_xi() {
        let v = Fp6::new(Fp2::ZERO, Fp2::ONE, Fp2::ZERO);
        let xi = Fp2::new(Fp::from_u64(9), Fp::ONE);
        assert_eq!(v * v * v, Fp6::new(xi, Fp2::ZERO, Fp2::ZERO));
    }

    #[test]
    fn sparse_multiplication() {
        let mut rng = TestRng::new(6);
        for _ in 0..32 {
            let a = rng.fp6();
            let (b0, b1) = (rng.fp2(), rng.fp2());
            assert_eq!(a.mul_by_01(&b0, &b1), a * Fp6::new(b0, b1, Fp2::ZERO));
            assert_eq!(a.mul_by_1(&b1), a * Fp6::new(Fp2::ZERO, b1, Fp2::ZERO));
            assert_eq!(
                a.mul_by_nonresidue(),
                a * Fp6::new(Fp2::ZERO, Fp2::ONE, Fp2::ZERO)
            );
            assert_eq!(a.mul_by_fp2(&b0), a * Fp6::new(b0, Fp2::ZERO, Fp2::ZERO));
        }
    }

    #[test]
    fn frobenius() {
        let mut rng = TestRng::new(7);
        for _ in 0..4 {
            let a = rng.fp6();
            let mut iterated = a;
            for power in 1..=6 {
                iterated = iterated.frobenius_map(1);
                assert_eq!(a.frobenius_map(power), iterated);
            }
            assert_eq!(iterated, a, "Frobenius has order 6 on Fp6");
            assert_eq!(a.frobenius_map(1), a.pow_vartime(&Fp::MODULUS));
        }
    }
}
