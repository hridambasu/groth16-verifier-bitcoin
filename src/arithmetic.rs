//! Multi-precision helpers on little-endian arrays of 64-bit limbs.
//!
//! Everything here is a `const fn` so that field constants (Montgomery `R`,
//! `R²`, the inverse of the modulus, and every hard-coded curve or Frobenius
//! constant) can be derived at compile time from the modulus alone.

/// Computes `a + b + carry`, returning the low word and the carry.
#[inline(always)]
pub(crate) const fn adc(a: u64, b: u64, carry: u64) -> (u64, u64) {
    let t = (a as u128) + (b as u128) + (carry as u128);
    (t as u64, (t >> 64) as u64)
}

/// Computes `a - b - borrow`, returning the low word and the borrow (0 or 1).
#[inline(always)]
pub(crate) const fn sbb(a: u64, b: u64, borrow: u64) -> (u64, u64) {
    let t = (a as u128).wrapping_sub((b as u128) + (borrow as u128));
    (t as u64, (t >> 127) as u64)
}

/// Computes `a + b * c + carry`, returning the low word and the carry.
#[inline(always)]
pub(crate) const fn mac(a: u64, b: u64, c: u64, carry: u64) -> (u64, u64) {
    let t = (a as u128) + (b as u128) * (c as u128) + (carry as u128);
    (t as u64, (t >> 64) as u64)
}

/// Returns `true` if `a >= b`.
#[inline(always)]
pub(crate) const fn geq(a: &[u64; 4], b: &[u64; 4]) -> bool {
    let mut i = 4;
    while i > 0 {
        i -= 1;
        if a[i] != b[i] {
            return a[i] > b[i];
        }
    }
    true
}

/// Computes `a - b`, returning the difference and the final borrow.
#[inline(always)]
pub(crate) const fn sub_with_borrow(a: &[u64; 4], b: &[u64; 4]) -> ([u64; 4], u64) {
    let (d0, borrow) = sbb(a[0], b[0], 0);
    let (d1, borrow) = sbb(a[1], b[1], borrow);
    let (d2, borrow) = sbb(a[2], b[2], borrow);
    let (d3, borrow) = sbb(a[3], b[3], borrow);
    ([d0, d1, d2, d3], borrow)
}

/// Computes `a + b`, returning the sum and the final carry.
#[inline(always)]
pub(crate) const fn add_with_carry(a: &[u64; 4], b: &[u64; 4]) -> ([u64; 4], u64) {
    let (d0, carry) = adc(a[0], b[0], 0);
    let (d1, carry) = adc(a[1], b[1], carry);
    let (d2, carry) = adc(a[2], b[2], carry);
    let (d3, carry) = adc(a[3], b[3], carry);
    ([d0, d1, d2, d3], carry)
}

/// Computes `2a mod m` for `a < m`.
const fn double_mod(a: &[u64; 4], m: &[u64; 4]) -> [u64; 4] {
    let (d, carry) = add_with_carry(a, a);
    if carry != 0 || geq(&d, m) {
        sub_with_borrow(&d, m).0
    } else {
        d
    }
}

/// Computes `2^k mod m` by repeated doubling. Only used at compile time.
pub(crate) const fn pow2_mod(k: u32, m: &[u64; 4]) -> [u64; 4] {
    let mut acc = [1, 0, 0, 0];
    let mut i = 0;
    while i < k {
        acc = double_mod(&acc, m);
        i += 1;
    }
    acc
}

/// Computes `-m⁻¹ mod 2⁶⁴` for odd `m0` with Newton's iteration.
///
/// `m0 * m0 ≡ 1 (mod 8)` for any odd `m0`, so the starting value is correct
/// to three bits and five iterations take it past 64 bits.
pub(crate) const fn neg_inv_mod_2_64(m0: u64) -> u64 {
    let mut inv = m0;
    let mut i = 0;
    while i < 5 {
        inv = inv.wrapping_mul(2u64.wrapping_sub(m0.wrapping_mul(inv)));
        i += 1;
    }
    inv.wrapping_neg()
}

/// Parses a non-empty string of ASCII decimal digits into a 256-bit integer.
///
/// Returns `None` on an empty string, a non-digit character or overflow.
pub(crate) const fn parse_decimal(s: &str) -> Option<[u64; 4]> {
    let bytes = s.as_bytes();
    if bytes.is_empty() {
        return None;
    }
    let mut acc = [0u64; 4];
    let mut i = 0;
    while i < bytes.len() {
        let c = bytes[i];
        if c < b'0' || c > b'9' {
            return None;
        }
        // acc = acc * 10 + digit
        let (l0, carry) = mac((c - b'0') as u64, acc[0], 10, 0);
        let (l1, carry) = mac(0, acc[1], 10, carry);
        let (l2, carry) = mac(0, acc[2], 10, carry);
        let (l3, carry) = mac(0, acc[3], 10, carry);
        if carry != 0 {
            return None;
        }
        acc = [l0, l1, l2, l3];
        i += 1;
    }
    Some(acc)
}

/// Reads 32 big-endian bytes into little-endian limbs.
#[inline]
pub(crate) const fn limbs_from_be_bytes(bytes: &[u8; 32]) -> [u64; 4] {
    let mut limbs = [0u64; 4];
    let mut i = 0;
    while i < 4 {
        let mut word = 0u64;
        let mut j = 0;
        while j < 8 {
            word = (word << 8) | bytes[(3 - i) * 8 + j] as u64;
            j += 1;
        }
        limbs[i] = word;
        i += 1;
    }
    limbs
}

/// Writes little-endian limbs as 32 big-endian bytes.
#[inline]
pub(crate) const fn limbs_to_be_bytes(limbs: &[u64; 4]) -> [u8; 32] {
    let mut bytes = [0u8; 32];
    let mut i = 0;
    while i < 4 {
        let word = limbs[i].to_be_bytes();
        let mut j = 0;
        while j < 8 {
            bytes[(3 - i) * 8 + j] = word[j];
            j += 1;
        }
        i += 1;
    }
    bytes
}

/// Iterates over the bits of a little-endian limb array from the most
/// significant set bit down to bit 0.
pub(crate) fn bits_msb_first(limbs: &[u64]) -> impl Iterator<Item = bool> + '_ {
    let total = limbs.len() * 64;
    let leading = limbs
        .iter()
        .rev()
        .position(|&l| l != 0)
        .map_or(total, |idx| {
            idx * 64 + limbs[limbs.len() - 1 - idx].leading_zeros() as usize
        });
    (0..total - leading)
        .rev()
        .map(move |i| (limbs[i / 64] >> (i % 64)) & 1 == 1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use alloc::vec::Vec;

    #[test]
    fn neg_inv_is_correct() {
        let m0: u64 = 0x3c20_8c16_d87c_fd47;
        assert_eq!(m0.wrapping_mul(neg_inv_mod_2_64(m0)), u64::MAX);
    }

    #[test]
    fn decimal_parsing() {
        assert_eq!(parse_decimal("0"), Some([0, 0, 0, 0]));
        assert_eq!(parse_decimal("18446744073709551616"), Some([0, 1, 0, 0]));
        assert_eq!(parse_decimal(""), None);
        assert_eq!(parse_decimal("12a"), None);
        assert_eq!(parse_decimal("-1"), None);
        // 2^256 overflows
        assert_eq!(
            parse_decimal(
                "115792089237316195423570985008687907853269984665640564039457584007913129639936"
            ),
            None
        );
        assert_eq!(
            parse_decimal(
                "115792089237316195423570985008687907853269984665640564039457584007913129639935"
            ),
            Some([u64::MAX; 4])
        );
    }

    #[test]
    fn byte_round_trip() {
        let limbs = [
            0x0102030405060708,
            0x1112131415161718,
            0x2122232425262728,
            0x3132333435363738,
        ];
        let bytes = limbs_to_be_bytes(&limbs);
        assert_eq!(bytes[0], 0x31);
        assert_eq!(bytes[31], 0x08);
        assert_eq!(limbs_from_be_bytes(&bytes), limbs);
    }

    #[test]
    fn msb_first_bits() {
        let bits: Vec<bool> = bits_msb_first(&[0b1011, 0]).collect();
        assert_eq!(bits, [true, false, true, true]);
        let bits: Vec<bool> = bits_msb_first(&[0, 1]).collect();
        assert_eq!(bits.len(), 65);
        assert!(bits[0] && bits[1..].iter().all(|b| !b));
        assert_eq!(bits_msb_first(&[0, 0]).count(), 0);
    }
}
