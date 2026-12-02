//! The BN254 base field.

use super::prime_field;

prime_field! {
    /// An element of the BN254 base field `Fp`, where
    ///
    /// `p = 21888242871839275222246405745257275088696311157297823662689037894645226208583`.
    ///
    /// Stored in Montgomery form and always fully reduced, so equality on the
    /// internal representation is equality of field elements.
    Fp, modulus = [
        0x3c20_8c16_d87c_fd47,
        0x9781_6a91_6871_ca8d,
        0xb850_45b6_8181_585d,
        0x3064_4e72_e131_a029,
    ]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::field::tests::check_field_axioms;
    use crate::field::Field;

    #[test]
    fn axioms() {
        check_field_axioms(|rng| rng.fp());
    }

    #[test]
    fn modulus_matches_decimal() {
        let p_minus_one = Fp::from_decimal_str(
            "21888242871839275222246405745257275088696311157297823662689037894645226208582",
        )
        .unwrap();
        assert_eq!(p_minus_one + Fp::ONE, Fp::ZERO);
        assert!(Fp::from_decimal_str(
            "21888242871839275222246405745257275088696311157297823662689037894645226208583"
        )
        .is_none());
    }

    #[test]
    fn canonical_encodings() {
        let x = Fp::from_u64(0x1234_5678);
        assert_eq!(x.to_canonical_limbs(), [0x1234_5678, 0, 0, 0]);
        assert_eq!(Fp::from_be_bytes(&x.to_be_bytes()), Some(x));
        let mut max = [0xff; 32];
        assert!(Fp::from_be_bytes(&max).is_none());
        max[0] = 0;
        assert!(Fp::from_be_bytes(&max).is_some());
        assert_eq!(Fp::from_canonical_limbs(Fp::MODULUS), None);
    }

    #[test]
    fn wide_reduction() {
        // 2^256 mod p computed two ways.
        let two_pow_256 = Fp::from_u512([0, 0, 0, 0, 1, 0, 0, 0]);
        assert_eq!(two_pow_256, Fp::from_u64(2).pow_vartime(&[256]));
        let all_ones = Fp::from_u512([u64::MAX; 8]);
        assert_eq!(all_ones + Fp::ONE, Fp::from_u64(2).pow_vartime(&[512]));
    }

    #[test]
    fn fermat() {
        let a = Fp::from_u64(7);
        // a^(p-1) = 1
        let p_minus_one = crate::arithmetic::sub_with_borrow(&Fp::MODULUS, &[1, 0, 0, 0]).0;
        assert_eq!(a.pow_vartime(&p_minus_one), Fp::ONE);
    }
}
