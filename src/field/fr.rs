//! The BN254 scalar field.

use super::prime_field;

prime_field! {
    /// An element of the BN254 scalar field `Fr`, where
    ///
    /// `r = 21888242871839275222246405745257275088548364400416034343698204186575808495617`
    ///
    /// is the order of G1, G2 and GT. Groth16 public inputs are elements of
    /// this field; every parser in this crate rejects non-canonical values
    /// (`≥ r`) instead of reducing them, which rules out input aliasing.
    Fr, modulus = [
        0x43e1_f593_f000_0001,
        0x2833_e848_79b9_7091,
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
        check_field_axioms(|rng| rng.fr());
    }

    #[test]
    fn modulus_matches_decimal() {
        let r_minus_one = Fr::from_decimal_str(
            "21888242871839275222246405745257275088548364400416034343698204186575808495616",
        )
        .unwrap();
        assert_eq!(r_minus_one + Fr::ONE, Fr::ZERO);
        assert!(Fr::from_decimal_str(
            "21888242871839275222246405745257275088548364400416034343698204186575808495617"
        )
        .is_none());
    }

    #[test]
    fn two_adicity() {
        // r - 1 = 2^28 · t, so a generator of the 2^28-th roots of unity exists.
        let root = Fr::from_u64(5).pow_vartime(&[
            0x9b9709143e1f593f,
            0x181585d2833e8487,
            0x131a029b85045b68,
            0x000000030644e72e,
        ]);
        assert_eq!(root.pow_vartime(&[1 << 28]), Fr::ONE);
        assert_ne!(root.pow_vartime(&[1 << 27]), Fr::ONE);
    }
}
