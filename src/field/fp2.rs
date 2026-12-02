//! The quadratic extension `Fp2 = Fp[u] / (u² + 1)`.

use super::{impl_derived_ops, Field, Fp};
use core::ops::{Add, Mul, Neg, Sub};

/// An element `c0 + c1·u` of `Fp2`, where `u² = −1`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub struct Fp2 {
    /// The coefficient of `1`.
    pub c0: Fp,
    /// The coefficient of `u`.
    pub c1: Fp,
}

impl Fp2 {
    /// The additive identity.
    pub const ZERO: Self = Self::new(Fp::ZERO, Fp::ZERO);
    /// The multiplicative identity.
    pub const ONE: Self = Self::new(Fp::ONE, Fp::ZERO);

    /// Builds `c0 + c1·u`.
    #[inline]
    pub const fn new(c0: Fp, c1: Fp) -> Self {
        Self { c0, c1 }
    }

    /// Builds a constant from two decimal strings. Panics on invalid input.
    pub(crate) const fn from_decimals(c0: &str, c1: &str) -> Self {
        Self::new(Fp::from_decimal(c0), Fp::from_decimal(c1))
    }

    /// Returns `true` if this element is zero.
    #[inline]
    pub fn is_zero(&self) -> bool {
        self.c0.is_zero() && self.c1.is_zero()
    }

    /// Returns the conjugate `c0 − c1·u`, which equals `self^p`.
    #[inline]
    pub fn conjugate(&self) -> Self {
        Self::new(self.c0, -self.c1)
    }

    /// Applies the Frobenius endomorphism `x ↦ x^(p^power)`.
    #[inline]
    pub fn frobenius_map(&self, power: usize) -> Self {
        if power % 2 == 1 {
            self.conjugate()
        } else {
            *self
        }
    }

    /// Multiplies by an element of the base field.
    #[inline]
    pub fn mul_by_fp(&self, rhs: &Fp) -> Self {
        Self::new(self.c0 * *rhs, self.c1 * *rhs)
    }

    /// Multiplies by the non-residue `ξ = 9 + u` that defines `Fp6`.
    ///
    /// `(c0 + c1·u)(9 + u) = (9·c0 − c1) + (c0 + 9·c1)·u`
    #[inline]
    pub fn mul_by_nonresidue(&self) -> Self {
        let nine_c0 = self.c0.double().double().double() + self.c0;
        let nine_c1 = self.c1.double().double().double() + self.c1;
        Self::new(nine_c0 - self.c1, self.c0 + nine_c1)
    }

    /// Returns `self²` using `(c0 + c1)(c0 − c1)` for the real part.
    #[inline]
    pub fn square(&self) -> Self {
        let a = self.c0 + self.c1;
        let b = self.c0 - self.c1;
        let c = self.c0 * self.c1;
        Self::new(a * b, c.double())
    }

    /// Returns `2 · self`.
    #[inline]
    pub fn double(&self) -> Self {
        Self::new(self.c0.double(), self.c1.double())
    }

    /// Returns the inverse, or `None` for zero.
    ///
    /// `(c0 + c1·u)⁻¹ = (c0 − c1·u) / (c0² + c1²)`
    pub fn invert(&self) -> Option<Self> {
        let norm = self.c0.square() + self.c1.square();
        norm.invert()
            .map(|inv| Self::new(self.c0 * inv, -(self.c1 * inv)))
    }
}

impl Add for Fp2 {
    type Output = Fp2;
    #[inline]
    fn add(self, rhs: Fp2) -> Fp2 {
        Fp2::new(self.c0 + rhs.c0, self.c1 + rhs.c1)
    }
}

impl Sub for Fp2 {
    type Output = Fp2;
    #[inline]
    fn sub(self, rhs: Fp2) -> Fp2 {
        Fp2::new(self.c0 - rhs.c0, self.c1 - rhs.c1)
    }
}

impl Mul for Fp2 {
    type Output = Fp2;
    /// Karatsuba: three base-field multiplications.
    #[inline]
    fn mul(self, rhs: Fp2) -> Fp2 {
        let v0 = self.c0 * rhs.c0;
        let v1 = self.c1 * rhs.c1;
        let c1 = (self.c0 + self.c1) * (rhs.c0 + rhs.c1) - v0 - v1;
        Fp2::new(v0 - v1, c1)
    }
}

impl Neg for Fp2 {
    type Output = Fp2;
    #[inline]
    fn neg(self) -> Fp2 {
        Fp2::new(-self.c0, -self.c1)
    }
}

impl_derived_ops!(Fp2);

impl Field for Fp2 {
    const ZERO: Self = Fp2::ZERO;
    const ONE: Self = Fp2::ONE;

    #[inline]
    fn is_zero(&self) -> bool {
        Fp2::is_zero(self)
    }
    #[inline]
    fn square(&self) -> Self {
        Fp2::square(self)
    }
    #[inline]
    fn double(&self) -> Self {
        Fp2::double(self)
    }
    fn invert(&self) -> Option<Self> {
        Fp2::invert(self)
    }
}

impl From<Fp> for Fp2 {
    fn from(c0: Fp) -> Self {
        Fp2::new(c0, Fp::ZERO)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::tests::check_field_axioms;

    #[test]
    fn axioms() {
        check_field_axioms(|rng| rng.fp2());
    }

    #[test]
    fn u_squared_is_minus_one() {
        let u = Fp2::new(Fp::ZERO, Fp::ONE);
        assert_eq!(u.square(), -Fp2::ONE);
    }

    #[test]
    fn nonresidue_and_frobenius() {
        let mut rng = crate::test_utils::TestRng::new(2);
        let xi = Fp2::new(Fp::from_u64(9), Fp::ONE);
        for _ in 0..16 {
            let a = rng.fp2();
            assert_eq!(a.mul_by_nonresidue(), a * xi);
            assert_eq!(a.frobenius_map(1), a.pow_vartime(&Fp::MODULUS));
            assert_eq!(a.frobenius_map(2), a);
        }
    }
}
