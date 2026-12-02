//! Reading the JSON files produced by [snarkjs](https://github.com/iden3/snarkjs).
//!
//! | file                     | produced by                              | parsed with                |
//! |--------------------------|------------------------------------------|----------------------------|
//! | `verification_key.json`  | `snarkjs zkey export verificationkey`    | [`parse_verifying_key`]    |
//! | `proof.json`             | `snarkjs groth16 prove` / `fullprove`    | [`parse_proof`]            |
//! | `public.json`            | `snarkjs groth16 prove` / `fullprove`    | [`parse_public_inputs`]    |
//!
//! Points are written as decimal strings in projective form with `z = 1`
//! (`z = 0` for the point at infinity), and `Fp2` elements as `[c0, c1]`
//! meaning `c0 + c1·u`. Every coordinate must be canonical and every point
//! must be on the curve and in the prime-order subgroup; public inputs must be
//! canonical elements of `Fr` (strictly below `r`).
//!
//! ```no_run
//! # fn main() -> Result<(), grail::Error> {
//! use grail::snarkjs;
//!
//! let vk = snarkjs::parse_verifying_key(&std::fs::read_to_string("verification_key.json").unwrap())?;
//! let proof = snarkjs::parse_proof(&std::fs::read_to_string("proof.json").unwrap())?;
//! let inputs = snarkjs::parse_public_inputs(&std::fs::read_to_string("public.json").unwrap())?;
//!
//! vk.prepare().verify(&proof, &inputs)?;
//! # Ok(())
//! # }
//! ```

use crate::curve::{Affine, CurveParams, G1Affine, G2Affine};
use crate::error::Error;
use crate::field::{Fp, Fp2, Fr};
use crate::groth16::{Proof, VerifyingKey};
use alloc::format;
use alloc::string::{String, ToString};
use alloc::vec::Vec;
use serde::Deserialize;

type G1Json = [String; 3];
type G2Json = [[String; 2]; 3];

#[derive(Deserialize)]
struct VerifyingKeyJson {
    protocol: String,
    curve: String,
    #[serde(rename = "nPublic")]
    n_public: usize,
    vk_alpha_1: G1Json,
    vk_beta_2: G2Json,
    vk_gamma_2: G2Json,
    vk_delta_2: G2Json,
    #[serde(rename = "IC")]
    ic: Vec<G1Json>,
}

#[derive(Deserialize)]
struct ProofJson {
    pi_a: G1Json,
    pi_b: G2Json,
    pi_c: G1Json,
    #[serde(default)]
    protocol: Option<String>,
    #[serde(default)]
    curve: Option<String>,
}

/// Parses a snarkjs `verification_key.json` for a Groth16 circuit over BN254.
pub fn parse_verifying_key(json: &str) -> Result<VerifyingKey, Error> {
    let vk: VerifyingKeyJson = serde_json::from_str(json).map_err(json_error)?;
    check_protocol(&vk.protocol)?;
    check_curve(&vk.curve)?;
    if vk.ic.len() != vk.n_public + 1 {
        return Err(Error::Format(format!(
            "nPublic is {} but IC has {} points (expected nPublic + 1)",
            vk.n_public,
            vk.ic.len()
        )));
    }

    let ic = vk.ic.iter().map(g1).collect::<Result<Vec<_>, _>>()?;
    VerifyingKey::new(
        g1(&vk.vk_alpha_1)?,
        g2(&vk.vk_beta_2)?,
        g2(&vk.vk_gamma_2)?,
        g2(&vk.vk_delta_2)?,
        ic,
    )
}

/// Parses a snarkjs Groth16 `proof.json`.
pub fn parse_proof(json: &str) -> Result<Proof, Error> {
    let proof: ProofJson = serde_json::from_str(json).map_err(json_error)?;
    if let Some(protocol) = &proof.protocol {
        check_protocol(protocol)?;
    }
    if let Some(curve) = &proof.curve {
        check_curve(curve)?;
    }
    Ok(Proof {
        a: g1(&proof.pi_a)?,
        b: g2(&proof.pi_b)?,
        c: g1(&proof.pi_c)?,
    })
}

/// Parses a snarkjs `public.json`: a JSON array of decimal strings.
pub fn parse_public_inputs(json: &str) -> Result<Vec<Fr>, Error> {
    let values: Vec<String> = serde_json::from_str(json).map_err(json_error)?;
    values
        .iter()
        .enumerate()
        .map(|(i, s)| {
            Fr::from_decimal_str(s).ok_or_else(|| {
                Error::Format(format!(
                    "public input {i} is not a canonical scalar field element: {s:?}"
                ))
            })
        })
        .collect()
}

fn json_error(err: serde_json::Error) -> Error {
    Error::Format(err.to_string())
}

fn check_protocol(protocol: &str) -> Result<(), Error> {
    if protocol == "groth16" {
        Ok(())
    } else {
        Err(Error::Format(format!(
            "unsupported protocol {protocol:?} (expected \"groth16\")"
        )))
    }
}

fn check_curve(curve: &str) -> Result<(), Error> {
    match curve.to_ascii_lowercase().as_str() {
        "bn128" | "bn254" | "alt_bn128" => Ok(()),
        _ => Err(Error::Format(format!(
            "unsupported curve {curve:?} (expected \"bn128\")"
        ))),
    }
}

fn fp(s: &str) -> Result<Fp, Error> {
    Fp::from_decimal_str(s).ok_or(Error::NonCanonicalFieldElement)
}

fn fp2([c0, c1]: &[String; 2]) -> Result<Fp2, Error> {
    Ok(Fp2::new(fp(c0)?, fp(c1)?))
}

/// Interprets projective coordinates restricted to `z ∈ {0, 1}`.
fn point<C: CurveParams>(x: C::Base, y: C::Base, z: C::Base) -> Result<Affine<C>, Error> {
    use crate::field::Field;
    if z.is_zero() {
        Ok(Affine::IDENTITY)
    } else if z == C::Base::ONE {
        Affine::from_xy(x, y)
    } else {
        Err(Error::Format(
            "only normalized points (z = 1, or z = 0 for infinity) are supported".into(),
        ))
    }
}

fn g1([x, y, z]: &G1Json) -> Result<G1Affine, Error> {
    point(fp(x)?, fp(y)?, fp(z)?)
}

fn g2([x, y, z]: &G2Json) -> Result<G2Affine, Error> {
    point(fp2(x)?, fp2(y)?, fp2(z)?)
}

#[cfg(test)]
mod tests {
    use super::*;

    const G1_GEN: &str = r#"["1", "2", "1"]"#;

    #[test]
    fn parses_points() {
        let g: G1Json = serde_json::from_str(G1_GEN).unwrap();
        assert_eq!(g1(&g), Ok(G1Affine::GENERATOR));

        let inf: G1Json = serde_json::from_str(r#"["0", "1", "0"]"#).unwrap();
        assert_eq!(g1(&inf), Ok(G1Affine::IDENTITY));

        let off: G1Json = serde_json::from_str(r#"["1", "3", "1"]"#).unwrap();
        assert_eq!(g1(&off), Err(Error::NotOnCurve));

        let scaled: G1Json = serde_json::from_str(r#"["4", "16", "2"]"#).unwrap();
        assert!(matches!(g1(&scaled), Err(Error::Format(_))));

        let p: G1Json = serde_json::from_str(
            r#"["21888242871839275222246405745257275088696311157297823662689037894645226208583", "2", "1"]"#,
        )
        .unwrap();
        assert_eq!(g1(&p), Err(Error::NonCanonicalFieldElement));
    }

    #[test]
    fn public_inputs_must_be_canonical() {
        assert_eq!(
            parse_public_inputs(r#"["0", "33"]"#),
            Ok(alloc::vec![Fr::ZERO, Fr::from_u64(33)])
        );
        assert_eq!(parse_public_inputs("[]"), Ok(Vec::new()));
        // r itself aliases 0 and must be rejected.
        let r =
            r#"["21888242871839275222246405745257275088548364400416034343698204186575808495617"]"#;
        assert!(matches!(parse_public_inputs(r), Err(Error::Format(_))));
        assert!(matches!(
            parse_public_inputs(r#"["-1"]"#),
            Err(Error::Format(_))
        ));
        assert!(matches!(
            parse_public_inputs(r#"[1]"#),
            Err(Error::Format(_))
        ));
    }

    #[test]
    fn rejects_other_protocols_and_curves() {
        assert!(check_protocol("plonk").is_err());
        assert!(check_curve("bls12381").is_err());
        assert!(check_curve("BN128").is_ok());
    }
}
