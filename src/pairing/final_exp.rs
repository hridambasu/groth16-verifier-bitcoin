//! Final exponentiation.
//!
//! The exponent `(p¹² − 1)/r` factors as
//!
//! ```text
//! (p⁶ − 1) · (p² + 1) · (p⁴ − p² + 1)/r
//!  └──── easy part ───┘  └── hard part ──┘
//! ```
//!
//! The easy part costs one inversion and a few Frobenius maps and lands in the
//! cyclotomic subgroup, where inversion is conjugation and squaring is cheap.
//!
//! The hard part follows Fuentes-Castañeda, Knapp and Rodríguez-Henríquez,
//! "Faster Hashing to G2" (SAC 2011): instead of `(p⁴ − p² + 1)/r` it raises
//! to `m · (p⁴ − p² + 1)/r` with `m = 2x(6x² + 3x + 1)`, which has a short
//! addition chain in `x` and `p`:
//!
//! ```text
//! λ₀ = 12x³ + 12x² + 6x + 1     λ₂ = 12x³ + 6x² + 6x
//! λ₁ = 12x³ +  6x² + 4x         λ₃ = 12x³ + 6x² + 4x − 1
//! f^(λ₀ + λ₁·p + λ₂·p² + λ₃·p³)
//! ```
//!
//! Since `gcd(m, r) = 1` the result is still a non-degenerate bilinear
//! pairing. It is the same map arkworks computes, which the differential tests
//! in `tests/arkworks.rs` rely on.

use crate::field::Fp12;

/// The BN254 curve parameter `x` (often written `u` or `z`).
const BN_X: u64 = 4_965_661_367_192_848_881;

/// Returns `f^(−x)` for `f` in the cyclotomic subgroup.
#[inline]
fn exp_by_neg_x(f: &Fp12) -> Fp12 {
    f.cyclotomic_pow(BN_X).conjugate()
}

/// Maps a Miller loop output to GT.
///
/// A zero input (impossible for valid points) maps to zero, which is not an
/// element of GT and therefore never compares equal to a real pairing value.
pub(crate) fn final_exponentiation(f: &Fp12) -> Fp12 {
    // Easy part: f^((p⁶ − 1)(p² + 1)).
    let f_inv = f.invert().unwrap_or(Fp12::ZERO);
    let f = f.conjugate() * f_inv; // f^(p⁶ − 1)
    let r = f.frobenius_map(2) * f; // f^((p⁶ − 1)(p² + 1))

    // Hard part, with z = −x so that exp_by_neg_x computes t ↦ t^z.
    let y0 = exp_by_neg_x(&r); //                              r^z
    let y1 = y0.cyclotomic_square(); //                        r^(2z)
    let y2 = y1.cyclotomic_square(); //                        r^(4z)
    let y3 = y2 * y1; //                                       r^(6z)
    let y4 = exp_by_neg_x(&y3); //                             r^(6z²)
    let y5 = y4.cyclotomic_square(); //                        r^(12z²)
    let y6 = exp_by_neg_x(&y5).conjugate(); //                 r^(−12z³)
    let y3 = y3.conjugate(); //                                r^(−6z)
    let y7 = y6 * y4; //                                       r^(−12z³ + 6z²)
    let y8 = y7 * y3; //                                       r^(−12z³ + 6z² − 6z)  = λ₂
    let y9 = y8 * y1; //                                       r^(−12z³ + 6z² − 4z)  = λ₁
    let y10 = y8 * y4; //                                      r^(−12z³ + 12z² − 6z)
    let y11 = y10 * r; //                                      r^(λ₀)
    let y13 = y9.frobenius_map(1) * y11; //                    r^(λ₀ + λ₁·p)
    let y14 = y8.frobenius_map(2) * y13; //                    r^(λ₀ + λ₁·p + λ₂·p²)
    let y15 = (r.conjugate() * y9).frobenius_map(3); //        r^(λ₃·p³)
    y15 * y14
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bn_x_generates_the_curve() {
        // r = 36x⁴ + 36x³ + 18x² + 6x + 1, checked on the low 128 bits.
        let x = BN_X as u128;
        let r_low = 36u128
            .wrapping_mul(x.wrapping_pow(4))
            .wrapping_add(36u128.wrapping_mul(x.wrapping_pow(3)))
            .wrapping_add(18u128.wrapping_mul(x * x))
            .wrapping_add(6 * x)
            .wrapping_add(1);
        let r = crate::field::Fr::MODULUS;
        assert_eq!(r_low, (r[0] as u128) | ((r[1] as u128) << 64));
    }

    #[test]
    fn zero_maps_to_zero() {
        assert_eq!(final_exponentiation(&Fp12::ZERO), Fp12::ZERO);
    }
}
