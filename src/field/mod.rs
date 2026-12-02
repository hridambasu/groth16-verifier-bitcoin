//! The BN254 field tower.
//!
//! ```text
//! Fp                      base field, 254-bit prime p
//! Fp2  = Fp[u]  / (u² + 1)
//! Fp6  = Fp2[v] / (v³ − ξ)   with ξ = 9 + u
//! Fp12 = Fp6[w] / (w² − v)
//! Fr                      scalar field, 254-bit prime r = #G1
//! ```
//!
//! `Fp` and `Fr` use 4×64-bit limbs in Montgomery form. All arithmetic is
//! variable time: a verifier only handles public data, so none of these types
//! should be reused for computations on secrets.

mod fp;
mod fp12;
mod fp2;
mod fp6;
mod fr;

pub use fp::Fp;
pub use fp12::Fp12;
pub use fp2::Fp2;
pub use fp6::Fp6;
pub use fr::Fr;

use core::fmt::Debug;
use core::ops::{Add, AddAssign, Mul, MulAssign, Neg, Sub, SubAssign};

/// Arithmetic shared by every field in the tower.
pub trait Field:
    Sized
    + Copy
    + Eq
    + Debug
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Neg<Output = Self>
    + AddAssign
    + SubAssign
    + MulAssign
{
    /// The additive identity.
    const ZERO: Self;
    /// The multiplicative identity.
    const ONE: Self;

    /// Returns `true` if this element is zero.
    #[inline]
    fn is_zero(&self) -> bool {
        *self == Self::ZERO
    }

    /// Returns `self²`.
    #[inline]
    fn square(&self) -> Self {
        *self * *self
    }

    /// Returns `2 · self`.
    #[inline]
    fn double(&self) -> Self {
        *self + *self
    }

    /// Returns the multiplicative inverse, or `None` for zero.
    fn invert(&self) -> Option<Self>;

    /// Raises `self` to an exponent given as little-endian 64-bit limbs.
    ///
    /// Square-and-multiply; the running time depends on the exponent.
    fn pow_vartime(&self, exp: &[u64]) -> Self {
        let mut acc = Self::ONE;
        for bit in crate::arithmetic::bits_msb_first(exp) {
            acc = acc.square();
            if bit {
                acc *= *self;
            }
        }
        acc
    }
}

/// Derives the compound-assignment operators and the `T op &T` forms from the
/// by-value `Add`, `Sub` and `Mul` implementations of a `Copy` type.
macro_rules! impl_derived_ops {
    ($t:ty) => {
        impl core::ops::AddAssign for $t {
            #[inline]
            fn add_assign(&mut self, rhs: $t) {
                *self = *self + rhs;
            }
        }
        impl core::ops::SubAssign for $t {
            #[inline]
            fn sub_assign(&mut self, rhs: $t) {
                *self = *self - rhs;
            }
        }
        impl core::ops::MulAssign for $t {
            #[inline]
            fn mul_assign(&mut self, rhs: $t) {
                *self = *self * rhs;
            }
        }
        impl<'a> core::ops::Add<&'a $t> for $t {
            type Output = $t;
            #[inline]
            fn add(self, rhs: &'a $t) -> $t {
                self + *rhs
            }
        }
        impl<'a> core::ops::Sub<&'a $t> for $t {
            type Output = $t;
            #[inline]
            fn sub(self, rhs: &'a $t) -> $t {
                self - *rhs
            }
        }
        impl<'a> core::ops::Mul<&'a $t> for $t {
            type Output = $t;
            #[inline]
            fn mul(self, rhs: &'a $t) -> $t {
                self * *rhs
            }
        }
    };
}
pub(crate) use impl_derived_ops;

/// Defines a prime field of at most 254 bits in Montgomery form.
///
/// Only the modulus is written down; `R = 2²⁵⁶ mod m`, `R²`, `R³` and
/// `-m⁻¹ mod 2⁶⁴` are all computed by `const fn` at compile time.
macro_rules! prime_field {
    (
        $(#[$attr:meta])*
        $name:ident, modulus = $modulus:expr
    ) => {
        $(#[$attr])*
        #[derive(Clone, Copy, PartialEq, Eq, Hash, Default)]
        pub struct $name([u64; 4]);

        const _: () = assert!(
            $name::MODULUS[3] < (1u64 << 62),
            "the modulus must be below 2^254 so that sums never overflow 256 bits"
        );

        impl $name {
            /// The modulus as little-endian 64-bit limbs.
            pub const MODULUS: [u64; 4] = $modulus;

            const INV: u64 = $crate::arithmetic::neg_inv_mod_2_64($modulus[0]);
            const R: [u64; 4] = $crate::arithmetic::pow2_mod(256, &$modulus);
            const R2: [u64; 4] = $crate::arithmetic::pow2_mod(512, &$modulus);
            const R3: [u64; 4] = $crate::arithmetic::pow2_mod(768, &$modulus);
            const MODULUS_MINUS_TWO: [u64; 4] =
                $crate::arithmetic::sub_with_borrow(&$modulus, &[2, 0, 0, 0]).0;

            /// The additive identity.
            pub const ZERO: Self = Self([0; 4]);
            /// The multiplicative identity.
            pub const ONE: Self = Self(Self::R);

            /// Converts a small integer into the field.
            pub const fn from_u64(value: u64) -> Self {
                Self(Self::mont_mul(&[value, 0, 0, 0], &Self::R2))
            }

            /// Converts a canonical integer (little-endian limbs, `< MODULUS`).
            ///
            /// Returns `None` if the integer is not reduced.
            pub const fn from_canonical_limbs(limbs: [u64; 4]) -> Option<Self> {
                if $crate::arithmetic::geq(&limbs, &Self::MODULUS) {
                    None
                } else {
                    Some(Self(Self::mont_mul(&limbs, &Self::R2)))
                }
            }

            /// Returns the canonical integer representative as little-endian limbs.
            pub const fn to_canonical_limbs(&self) -> [u64; 4] {
                let a = &self.0;
                Self::montgomery_reduce([a[0], a[1], a[2], a[3], 0, 0, 0, 0])
            }

            /// Parses a canonical 32-byte big-endian encoding.
            ///
            /// Returns `None` if the encoded integer is not below the modulus.
            pub const fn from_be_bytes(bytes: &[u8; 32]) -> Option<Self> {
                Self::from_canonical_limbs($crate::arithmetic::limbs_from_be_bytes(bytes))
            }

            /// Returns the canonical 32-byte big-endian encoding.
            pub const fn to_be_bytes(&self) -> [u8; 32] {
                $crate::arithmetic::limbs_to_be_bytes(&self.to_canonical_limbs())
            }

            /// Parses a canonical decimal string, as used by snarkjs and circom.
            ///
            /// Returns `None` for empty input, non-digit characters or values
            /// that are not below the modulus.
            pub const fn from_decimal_str(s: &str) -> Option<Self> {
                match $crate::arithmetic::parse_decimal(s) {
                    Some(limbs) => Self::from_canonical_limbs(limbs),
                    None => None,
                }
            }

            /// Like [`Self::from_decimal_str`] but panics, for compile-time constants.
            #[allow(dead_code)]
            pub(crate) const fn from_decimal(s: &str) -> Self {
                match Self::from_decimal_str(s) {
                    Some(v) => v,
                    None => panic!("invalid field constant"),
                }
            }

            /// Reduces a 512-bit little-endian integer modulo the modulus.
            pub const fn from_u512(limbs: [u64; 8]) -> Self {
                // lo + hi · 2^256  =  mont(lo · R²) + mont(hi · R³)
                let lo = Self::mont_mul(&[limbs[0], limbs[1], limbs[2], limbs[3]], &Self::R2);
                let hi = Self::mont_mul(&[limbs[4], limbs[5], limbs[6], limbs[7]], &Self::R3);
                Self(lo).add_mod(&Self(hi))
            }

            /// Returns `true` if this element is zero.
            #[inline]
            pub const fn is_zero(&self) -> bool {
                self.0[0] == 0 && self.0[1] == 0 && self.0[2] == 0 && self.0[3] == 0
            }

            /// Returns `self²`.
            #[inline]
            pub const fn square(&self) -> Self {
                Self(Self::mont_mul(&self.0, &self.0))
            }

            /// Returns `2 · self`.
            #[inline]
            pub const fn double(&self) -> Self {
                self.add_mod(self)
            }

            /// Returns the multiplicative inverse (via Fermat), or `None` for zero.
            pub fn invert(&self) -> Option<Self> {
                if self.is_zero() {
                    None
                } else {
                    Some($crate::field::Field::pow_vartime(self, &Self::MODULUS_MINUS_TWO))
                }
            }

            #[inline(always)]
            const fn add_mod(&self, rhs: &Self) -> Self {
                // Both inputs are below m < 2^254, so the sum cannot overflow.
                let (sum, _) = $crate::arithmetic::add_with_carry(&self.0, &rhs.0);
                Self(Self::subtract_modulus_if_needed(sum))
            }

            #[inline(always)]
            const fn sub_mod(&self, rhs: &Self) -> Self {
                let (diff, borrow) = $crate::arithmetic::sub_with_borrow(&self.0, &rhs.0);
                if borrow == 0 {
                    Self(diff)
                } else {
                    Self($crate::arithmetic::add_with_carry(&diff, &Self::MODULUS).0)
                }
            }

            #[inline(always)]
            const fn neg_mod(&self) -> Self {
                if self.is_zero() {
                    *self
                } else {
                    Self($crate::arithmetic::sub_with_borrow(&Self::MODULUS, &self.0).0)
                }
            }

            #[inline(always)]
            const fn subtract_modulus_if_needed(a: [u64; 4]) -> [u64; 4] {
                if $crate::arithmetic::geq(&a, &Self::MODULUS) {
                    $crate::arithmetic::sub_with_borrow(&a, &Self::MODULUS).0
                } else {
                    a
                }
            }

            /// Montgomery multiplication: returns `a · b · R⁻¹ mod m`.
            ///
            /// Schoolbook product followed by word-by-word reduction.
            #[inline(always)]
            const fn mont_mul(a: &[u64; 4], b: &[u64; 4]) -> [u64; 4] {
                use $crate::arithmetic::mac;

                let (r0, carry) = mac(0, a[0], b[0], 0);
                let (r1, carry) = mac(0, a[0], b[1], carry);
                let (r2, carry) = mac(0, a[0], b[2], carry);
                let (r3, r4) = mac(0, a[0], b[3], carry);

                let (r1, carry) = mac(r1, a[1], b[0], 0);
                let (r2, carry) = mac(r2, a[1], b[1], carry);
                let (r3, carry) = mac(r3, a[1], b[2], carry);
                let (r4, r5) = mac(r4, a[1], b[3], carry);

                let (r2, carry) = mac(r2, a[2], b[0], 0);
                let (r3, carry) = mac(r3, a[2], b[1], carry);
                let (r4, carry) = mac(r4, a[2], b[2], carry);
                let (r5, r6) = mac(r5, a[2], b[3], carry);

                let (r3, carry) = mac(r3, a[3], b[0], 0);
                let (r4, carry) = mac(r4, a[3], b[1], carry);
                let (r5, carry) = mac(r5, a[3], b[2], carry);
                let (r6, r7) = mac(r6, a[3], b[3], carry);

                Self::montgomery_reduce([r0, r1, r2, r3, r4, r5, r6, r7])
            }

            /// Returns `t · R⁻¹ mod m` for `t < m · 2²⁵⁶`.
            #[inline(always)]
            const fn montgomery_reduce(t: [u64; 8]) -> [u64; 4] {
                use $crate::arithmetic::{adc, mac};
                let m = &Self::MODULUS;

                let k = t[0].wrapping_mul(Self::INV);
                let (_, carry) = mac(t[0], k, m[0], 0);
                let (r1, carry) = mac(t[1], k, m[1], carry);
                let (r2, carry) = mac(t[2], k, m[2], carry);
                let (r3, carry) = mac(t[3], k, m[3], carry);
                let (r4, carry2) = adc(t[4], 0, carry);

                let k = r1.wrapping_mul(Self::INV);
                let (_, carry) = mac(r1, k, m[0], 0);
                let (r2, carry) = mac(r2, k, m[1], carry);
                let (r3, carry) = mac(r3, k, m[2], carry);
                let (r4, carry) = mac(r4, k, m[3], carry);
                let (r5, carry2) = adc(t[5], carry2, carry);

                let k = r2.wrapping_mul(Self::INV);
                let (_, carry) = mac(r2, k, m[0], 0);
                let (r3, carry) = mac(r3, k, m[1], carry);
                let (r4, carry) = mac(r4, k, m[2], carry);
                let (r5, carry) = mac(r5, k, m[3], carry);
                let (r6, carry2) = adc(t[6], carry2, carry);

                let k = r3.wrapping_mul(Self::INV);
                let (_, carry) = mac(r3, k, m[0], 0);
                let (r4, carry) = mac(r4, k, m[1], carry);
                let (r5, carry) = mac(r5, k, m[2], carry);
                let (r6, carry) = mac(r6, k, m[3], carry);
                // The result is below 2m < 2^256, so the final carry is zero.
                let (r7, _) = adc(t[7], carry2, carry);

                Self::subtract_modulus_if_needed([r4, r5, r6, r7])
            }
        }

        impl $crate::field::Field for $name {
            const ZERO: Self = $name::ZERO;
            const ONE: Self = $name::ONE;

            #[inline]
            fn is_zero(&self) -> bool {
                $name::is_zero(self)
            }
            #[inline]
            fn square(&self) -> Self {
                $name::square(self)
            }
            #[inline]
            fn double(&self) -> Self {
                $name::double(self)
            }
            fn invert(&self) -> Option<Self> {
                $name::invert(self)
            }
        }

        impl core::ops::Add for $name {
            type Output = $name;
            #[inline]
            fn add(self, rhs: $name) -> $name {
                self.add_mod(&rhs)
            }
        }

        impl core::ops::Sub for $name {
            type Output = $name;
            #[inline]
            fn sub(self, rhs: $name) -> $name {
                self.sub_mod(&rhs)
            }
        }

        impl core::ops::Mul for $name {
            type Output = $name;
            #[inline]
            fn mul(self, rhs: $name) -> $name {
                $name(Self::mont_mul(&self.0, &rhs.0))
            }
        }

        impl core::ops::Neg for $name {
            type Output = $name;
            #[inline]
            fn neg(self) -> $name {
                self.neg_mod()
            }
        }

        $crate::field::impl_derived_ops!($name);

        impl From<u64> for $name {
            fn from(value: u64) -> Self {
                Self::from_u64(value)
            }
        }

        impl core::fmt::Debug for $name {
            fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
                write!(f, "{}(0x", stringify!($name))?;
                for byte in self.to_be_bytes() {
                    write!(f, "{:02x}", byte)?;
                }
                write!(f, ")")
            }
        }

        impl core::fmt::Display for $name {
            fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
                write!(f, "0x")?;
                for byte in self.to_be_bytes() {
                    write!(f, "{:02x}", byte)?;
                }
                Ok(())
            }
        }
    };
}
pub(crate) use prime_field;

#[cfg(test)]
pub(crate) mod tests {
    use super::Field;
    use crate::test_utils::TestRng;

    /// Checks the field axioms on random elements produced by `sample`.
    #[allow(clippy::eq_op)]
    pub(crate) fn check_field_axioms<F: Field>(mut sample: impl FnMut(&mut TestRng) -> F) {
        let mut rng = TestRng::new(0x67_7261_696c);
        for _ in 0..64 {
            let a = sample(&mut rng);
            let b = sample(&mut rng);
            let c = sample(&mut rng);

            assert_eq!(a + b, b + a);
            assert_eq!(a * b, b * a);
            assert_eq!((a + b) + c, a + (b + c));
            assert_eq!((a * b) * c, a * (b * c));
            assert_eq!(a * (b + c), a * b + a * c);
            assert_eq!(a + F::ZERO, a);
            assert_eq!(a * F::ONE, a);
            assert_eq!(a - a, F::ZERO);
            assert_eq!(a + (-a), F::ZERO);
            assert_eq!(a - b, a + (-b));
            assert_eq!(a.square(), a * a);
            assert_eq!(a.double(), a + a);
            assert_eq!(a * F::ZERO, F::ZERO);
            assert_eq!(a.pow_vartime(&[0]), F::ONE);
            assert_eq!(a.pow_vartime(&[1]), a);
            assert_eq!(a.pow_vartime(&[5]), a * a * a * a * a);

            if !a.is_zero() {
                let inv = a.invert().unwrap();
                assert_eq!(a * inv, F::ONE);
            }
        }
        assert!(F::ZERO.invert().is_none());
        assert_eq!(F::ONE.invert(), Some(F::ONE));
        assert_eq!(-F::ZERO, F::ZERO);
    }
}
