//! Short Weierstrass curves `y² = x³ + b` and the two BN254 source groups.
//!
//! [`Affine`] and [`Projective`] are generic over the curve so that G1 (over
//! `Fp`) and G2 (over `Fp2`, on the sextic twist) share one implementation.
//! Projective points use Jacobian coordinates: `(X, Y, Z)` represents
//! `(X/Z², Y/Z³)` and `Z = 0` is the point at infinity.

mod g1;
mod g2;

pub use g1::{G1Affine, G1Params, G1Projective};
pub use g2::{G2Affine, G2Params, G2Projective};

use crate::error::Error;
use crate::field::{Field, Fr};
use core::fmt;
use core::ops::{Add, AddAssign, Mul, Neg, Sub, SubAssign};

mod sealed {
    pub trait Sealed {}
}

/// Parameters of a curve `y² = x³ + b` with a prime-order subgroup of order `r`.
///
/// Sealed: implemented only by [`G1Params`] and [`G2Params`].
pub trait CurveParams: sealed::Sealed + Copy + Eq + fmt::Debug + 'static {
    /// The field the coordinates live in.
    type Base: Field;
    /// The constant `b` of the curve equation.
    const B: Self::Base;
    /// The x-coordinate of the standard generator.
    const GENERATOR_X: Self::Base;
    /// The y-coordinate of the standard generator.
    const GENERATOR_Y: Self::Base;

    /// Returns `true` if `point` (assumed on the curve) has order dividing `r`.
    fn is_in_subgroup(point: &Projective<Self>) -> bool;
}

/// A point in affine coordinates, or the point at infinity.
///
/// Values obtained through [`Affine::from_xy`] or any decoding function of
/// this crate are always on the curve and in the prime-order subgroup.
pub struct Affine<C: CurveParams> {
    x: C::Base,
    y: C::Base,
    infinity: bool,
}

/// A point in Jacobian coordinates.
pub struct Projective<C: CurveParams> {
    x: C::Base,
    y: C::Base,
    z: C::Base,
}

impl<C: CurveParams> Affine<C> {
    /// The point at infinity.
    pub const IDENTITY: Self = Self {
        x: <C::Base as Field>::ZERO,
        y: <C::Base as Field>::ONE,
        infinity: true,
    };

    /// The standard generator of the prime-order subgroup.
    pub const GENERATOR: Self = Self {
        x: C::GENERATOR_X,
        y: C::GENERATOR_Y,
        infinity: false,
    };

    /// Builds a point from coordinates, checking that it lies on the curve and
    /// in the prime-order subgroup.
    pub fn from_xy(x: C::Base, y: C::Base) -> Result<Self, Error> {
        let point = Self::from_xy_unchecked(x, y);
        if !point.is_on_curve() {
            return Err(Error::NotOnCurve);
        }
        if !point.is_in_subgroup() {
            return Err(Error::NotInSubgroup);
        }
        Ok(point)
    }

    /// Builds a point from coordinates without any validation.
    ///
    /// The caller is responsible for ensuring that the point is on the curve
    /// and in the prime-order subgroup; group and pairing operations on
    /// invalid points produce meaningless results.
    pub const fn from_xy_unchecked(x: C::Base, y: C::Base) -> Self {
        Self {
            x,
            y,
            infinity: false,
        }
    }

    /// Returns the affine coordinates, or `None` for the point at infinity.
    pub fn xy(&self) -> Option<(C::Base, C::Base)> {
        (!self.infinity).then_some((self.x, self.y))
    }

    /// Returns `true` for the point at infinity.
    #[inline]
    pub fn is_identity(&self) -> bool {
        self.infinity
    }

    /// Returns `true` if the point satisfies `y² = x³ + b` (or is the identity).
    pub fn is_on_curve(&self) -> bool {
        self.infinity || self.y.square() == self.x.square() * self.x + C::B
    }

    /// Returns `true` if the point lies in the prime-order subgroup.
    pub fn is_in_subgroup(&self) -> bool {
        C::is_in_subgroup(&self.to_projective())
    }

    /// Converts to Jacobian coordinates.
    #[inline]
    pub fn to_projective(&self) -> Projective<C> {
        if self.infinity {
            Projective::IDENTITY
        } else {
            Projective {
                x: self.x,
                y: self.y,
                z: <C::Base as Field>::ONE,
            }
        }
    }

    /// Multiplies by a scalar given as little-endian 64-bit limbs.
    ///
    /// Double-and-add with mixed additions; variable time.
    pub fn mul_vartime(&self, scalar: &[u64]) -> Projective<C> {
        let mut acc = Projective::IDENTITY;
        for bit in crate::arithmetic::bits_msb_first(scalar) {
            acc = acc.double();
            if bit {
                acc = acc.add_affine(self);
            }
        }
        acc
    }
}

impl<C: CurveParams> Projective<C> {
    /// The point at infinity.
    pub const IDENTITY: Self = Self {
        x: <C::Base as Field>::ONE,
        y: <C::Base as Field>::ONE,
        z: <C::Base as Field>::ZERO,
    };

    /// The standard generator of the prime-order subgroup.
    pub const GENERATOR: Self = Self {
        x: C::GENERATOR_X,
        y: C::GENERATOR_Y,
        z: <C::Base as Field>::ONE,
    };

    /// Returns `true` for the point at infinity.
    #[inline]
    pub fn is_identity(&self) -> bool {
        self.z.is_zero()
    }

    /// Returns `true` if the point satisfies `Y² = X³ + b·Z⁶`.
    pub fn is_on_curve(&self) -> bool {
        if self.is_identity() {
            return true;
        }
        let z2 = self.z.square();
        let z6 = z2.square() * z2;
        self.y.square() == self.x.square() * self.x + C::B * z6
    }

    /// Converts to affine coordinates (one field inversion).
    pub fn to_affine(&self) -> Affine<C> {
        match self.z.invert() {
            None => Affine::IDENTITY,
            Some(z_inv) => {
                let z_inv2 = z_inv.square();
                Affine {
                    x: self.x * z_inv2,
                    y: self.y * z_inv2 * z_inv,
                    infinity: false,
                }
            }
        }
    }

    /// Returns `2 · self` (`dbl-2009-l`, 2M + 5S for `a = 0`).
    pub fn double(&self) -> Self {
        if self.is_identity() {
            return *self;
        }
        let a = self.x.square();
        let b = self.y.square();
        let c = b.square();
        let d = ((self.x + b).square() - a - c).double();
        let e = a.double() + a;
        let f = e.square();

        let x3 = f - d.double();
        let y3 = e * (d - x3) - c.double().double().double();
        let z3 = (self.y * self.z).double();
        Self {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    /// Adds an affine point (`madd-2007-bl`, 7M + 4S).
    pub fn add_affine(&self, rhs: &Affine<C>) -> Self {
        if rhs.infinity {
            return *self;
        }
        if self.is_identity() {
            return rhs.to_projective();
        }

        let z1z1 = self.z.square();
        let u2 = rhs.x * z1z1;
        let s2 = rhs.y * self.z * z1z1;

        if self.x == u2 {
            return if self.y == s2 {
                self.double()
            } else {
                Self::IDENTITY
            };
        }

        let h = u2 - self.x;
        let hh = h.square();
        let i = hh.double().double();
        let j = h * i;
        let r = (s2 - self.y).double();
        let v = self.x * i;

        let x3 = r.square() - j - v.double();
        let y3 = r * (v - x3) - (self.y * j).double();
        let z3 = (self.z + h).square() - z1z1 - hh;
        Self {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    /// Adds a projective point (`add-2007-bl`, 11M + 5S).
    fn add_projective(&self, rhs: &Self) -> Self {
        if self.is_identity() {
            return *rhs;
        }
        if rhs.is_identity() {
            return *self;
        }

        let z1z1 = self.z.square();
        let z2z2 = rhs.z.square();
        let u1 = self.x * z2z2;
        let u2 = rhs.x * z1z1;
        let s1 = self.y * rhs.z * z2z2;
        let s2 = rhs.y * self.z * z1z1;

        if u1 == u2 {
            return if s1 == s2 {
                self.double()
            } else {
                Self::IDENTITY
            };
        }

        let h = u2 - u1;
        let i = h.double().square();
        let j = h * i;
        let r = (s2 - s1).double();
        let v = u1 * i;

        let x3 = r.square() - j - v.double();
        let y3 = r * (v - x3) - (s1 * j).double();
        let z3 = ((self.z + rhs.z).square() - z1z1 - z2z2) * h;
        Self {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    /// Multiplies by a scalar given as little-endian 64-bit limbs.
    ///
    /// Double-and-add; variable time.
    pub fn mul_vartime(&self, scalar: &[u64]) -> Self {
        let mut acc = Self::IDENTITY;
        for bit in crate::arithmetic::bits_msb_first(scalar) {
            acc = acc.double();
            if bit {
                acc = acc.add_projective(self);
            }
        }
        acc
    }

    /// Computes `Σ scalars[i] · bases[i]` with interleaved double-and-add
    /// (Straus/Shamir), sharing one doubling chain across all terms.
    ///
    /// # Panics
    ///
    /// Panics if the slices have different lengths.
    pub fn multi_mul_vartime(bases: &[Affine<C>], scalars: &[Fr]) -> Self {
        assert_eq!(bases.len(), scalars.len(), "length mismatch");
        let limbs: alloc::vec::Vec<[u64; 4]> = scalars.iter().map(Fr::to_canonical_limbs).collect();
        let max_bits = limbs
            .iter()
            .map(|l| {
                l.iter()
                    .rposition(|&w| w != 0)
                    .map_or(0, |i| 64 * i + 64 - l[i].leading_zeros() as usize)
            })
            .max()
            .unwrap_or(0);

        let mut acc = Self::IDENTITY;
        for bit in (0..max_bits).rev() {
            acc = acc.double();
            for (base, scalar) in bases.iter().zip(&limbs) {
                if (scalar[bit / 64] >> (bit % 64)) & 1 == 1 {
                    acc = acc.add_affine(base);
                }
            }
        }
        acc
    }
}

// --- trait impls -------------------------------------------------------------

impl<C: CurveParams> Clone for Affine<C> {
    fn clone(&self) -> Self {
        *self
    }
}
impl<C: CurveParams> Copy for Affine<C> {}

impl<C: CurveParams> Clone for Projective<C> {
    fn clone(&self) -> Self {
        *self
    }
}
impl<C: CurveParams> Copy for Projective<C> {}

impl<C: CurveParams> Default for Affine<C> {
    fn default() -> Self {
        Self::IDENTITY
    }
}

impl<C: CurveParams> Default for Projective<C> {
    fn default() -> Self {
        Self::IDENTITY
    }
}

impl<C: CurveParams> PartialEq for Affine<C> {
    fn eq(&self, other: &Self) -> bool {
        match (self.infinity, other.infinity) {
            (true, true) => true,
            (false, false) => self.x == other.x && self.y == other.y,
            _ => false,
        }
    }
}
impl<C: CurveParams> Eq for Affine<C> {}

impl<C: CurveParams> PartialEq for Projective<C> {
    fn eq(&self, other: &Self) -> bool {
        match (self.is_identity(), other.is_identity()) {
            (true, true) => true,
            (false, false) => {
                // (X1/Z1², Y1/Z1³) == (X2/Z2², Y2/Z2³)
                let z1z1 = self.z.square();
                let z2z2 = other.z.square();
                self.x * z2z2 == other.x * z1z1
                    && self.y * z2z2 * other.z == other.y * z1z1 * self.z
            }
            _ => false,
        }
    }
}
impl<C: CurveParams> Eq for Projective<C> {}

impl<C: CurveParams> fmt::Debug for Affine<C> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.infinity {
            f.write_str("Affine(infinity)")
        } else {
            f.debug_struct("Affine")
                .field("x", &self.x)
                .field("y", &self.y)
                .finish()
        }
    }
}

impl<C: CurveParams> fmt::Debug for Projective<C> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Debug::fmt(&self.to_affine(), f)
    }
}

impl<C: CurveParams> From<Affine<C>> for Projective<C> {
    fn from(p: Affine<C>) -> Self {
        p.to_projective()
    }
}

impl<C: CurveParams> From<Projective<C>> for Affine<C> {
    fn from(p: Projective<C>) -> Self {
        p.to_affine()
    }
}

impl<C: CurveParams> Neg for Affine<C> {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            x: self.x,
            y: -self.y,
            infinity: self.infinity,
        }
    }
}

impl<C: CurveParams> Neg for Projective<C> {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            x: self.x,
            y: -self.y,
            z: self.z,
        }
    }
}

impl<C: CurveParams> Add for Projective<C> {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        self.add_projective(&rhs)
    }
}

impl<C: CurveParams> Add<Affine<C>> for Projective<C> {
    type Output = Self;
    fn add(self, rhs: Affine<C>) -> Self {
        self.add_affine(&rhs)
    }
}

impl<C: CurveParams> Sub for Projective<C> {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        self.add_projective(&-rhs)
    }
}

impl<C: CurveParams> AddAssign for Projective<C> {
    fn add_assign(&mut self, rhs: Self) {
        *self = self.add_projective(&rhs);
    }
}

impl<C: CurveParams> AddAssign<Affine<C>> for Projective<C> {
    fn add_assign(&mut self, rhs: Affine<C>) {
        *self = self.add_affine(&rhs);
    }
}

impl<C: CurveParams> SubAssign for Projective<C> {
    fn sub_assign(&mut self, rhs: Self) {
        *self = self.add_projective(&-rhs);
    }
}

impl<C: CurveParams> Mul<Fr> for Projective<C> {
    type Output = Self;
    fn mul(self, scalar: Fr) -> Self {
        self.mul_vartime(&scalar.to_canonical_limbs())
    }
}

impl<C: CurveParams> Mul<Fr> for Affine<C> {
    type Output = Projective<C>;
    fn mul(self, scalar: Fr) -> Projective<C> {
        self.mul_vartime(&scalar.to_canonical_limbs())
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;
    use crate::test_utils::TestRng;

    /// Group-law checks shared by G1 and G2.
    #[allow(clippy::eq_op)]
    pub(crate) fn check_group_law<C: CurveParams>() {
        let mut rng = TestRng::new(0x63_7572_7665);
        let g = Projective::<C>::GENERATOR;
        let ga = Affine::<C>::GENERATOR;
        assert!(ga.is_on_curve());
        assert!(ga.is_in_subgroup());

        // r · G = O and (r − 1) · G = −G
        let r = Fr::MODULUS;
        assert!(g.mul_vartime(&r).is_identity());
        let r_minus_one = crate::arithmetic::sub_with_borrow(&r, &[1, 0, 0, 0]).0;
        assert_eq!(g.mul_vartime(&r_minus_one), -g);

        let id = Projective::<C>::IDENTITY;
        assert_eq!(g + id, g);
        assert_eq!(id + g, g);
        assert_eq!(g - g, id);
        assert_eq!(g + g, g.double());
        assert_eq!(g.add_affine(&ga), g.double());
        assert_eq!(id.add_affine(&ga), g);
        assert_eq!(g.add_affine(&(-ga)), id);
        assert_eq!(id.double(), id);
        assert_eq!(id.to_affine(), Affine::IDENTITY);

        for _ in 0..8 {
            let (a, b) = (rng.fr(), rng.fr());
            let pa = g * a;
            let pb = g * b;
            assert!(pa.is_on_curve());
            assert_eq!(pa + pb, g * (a + b));
            assert_eq!(pa + pb, pb + pa);
            assert_eq!(pa.to_affine().to_projective(), pa);
            assert_eq!(pa + pb.to_affine(), pa + pb);
            assert_eq!(pa.to_affine() * b, g * (a * b));
            assert_eq!((pa + pb) + g, pa + (pb + g));
            assert_eq!(pa.double(), pa + pa);
            assert!(pa.to_affine().is_in_subgroup());

            let bases = [pa.to_affine(), pb.to_affine(), ga];
            let scalars = [b, a, a * b];
            let expected = pa * b + pb * a + g * (a * b);
            assert_eq!(Projective::multi_mul_vartime(&bases, &scalars), expected);
        }
        assert_eq!(Projective::<C>::multi_mul_vartime(&[], &[]), id);
        assert_eq!(Projective::multi_mul_vartime(&[ga], &[Fr::ZERO]), id);
    }
}
