//! Interoperability with snarkjs.
//!
//! `tests/fixtures/snarkjs/*` were produced end to end by snarkjs 0.7.6
//! (powers of tau, circuit-specific setup, proving), and
//! `tests/fixtures/arkworks/*` by arkworks and then accepted by
//! `snarkjs groth16 verify`. See `tests/fixtures/generate.sh`.

use grail::{snarkjs, Error, Fr, Proof, VerifyingKey};
use serde_json::Value;
use std::path::PathBuf;

const FIXTURES: [&str; 3] = ["snarkjs/cubic", "snarkjs/affine", "arkworks/product"];

fn read(fixture: &str, file: &str) -> String {
    let path: PathBuf = [env!("CARGO_MANIFEST_DIR"), "tests/fixtures", fixture, file]
        .iter()
        .collect();
    std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
}

fn load(fixture: &str) -> (VerifyingKey, Proof, Vec<Fr>) {
    (
        snarkjs::parse_verifying_key(&read(fixture, "verification_key.json")).unwrap(),
        snarkjs::parse_proof(&read(fixture, "proof.json")).unwrap(),
        snarkjs::parse_public_inputs(&read(fixture, "public.json")).unwrap(),
    )
}

/// Applies `edit` to a fixture file's JSON and returns the modified text.
fn edited(fixture: &str, file: &str, edit: impl FnOnce(&mut Value)) -> String {
    let mut value: Value = serde_json::from_str(&read(fixture, file)).unwrap();
    edit(&mut value);
    value.to_string()
}

#[test]
fn fixtures_verify() {
    for fixture in FIXTURES {
        let (vk, proof, inputs) = load(fixture);
        assert_eq!(vk.num_public_inputs(), inputs.len(), "{fixture}");
        assert_eq!(vk.prepare().verify(&proof, &inputs), Ok(()), "{fixture}");
    }
}

#[test]
fn public_signals_are_bound() {
    let (vk, proof, inputs) = load("snarkjs/cubic");
    assert_eq!(inputs, [Fr::from_u64(35)]); // 3³ + 3 + 5
    let pvk = vk.prepare();
    assert_eq!(
        pvk.verify(&proof, &[Fr::from_u64(36)]),
        Err(Error::InvalidProof)
    );

    let (vk, proof, inputs) = load("snarkjs/affine");
    // [out, a, b] with out = a·x + b for a private x.
    assert_eq!(inputs, [102, 7, 11].map(Fr::from_u64));
    let pvk = vk.prepare();
    for i in 0..3 {
        let mut wrong = inputs.clone();
        wrong[i] += Fr::ONE;
        assert_eq!(pvk.verify(&proof, &wrong), Err(Error::InvalidProof));
    }
    let reordered = [inputs[0], inputs[2], inputs[1]];
    assert_eq!(pvk.verify(&proof, &reordered), Err(Error::InvalidProof));
    assert_eq!(
        pvk.verify(&proof, &inputs[..2]),
        Err(Error::PublicInputCount {
            expected: 3,
            actual: 2
        })
    );
}

#[test]
fn proofs_do_not_transfer_between_circuits() {
    let (cubic_vk, _, _) = load("snarkjs/cubic");
    let (_, affine_proof, _) = load("snarkjs/affine");
    assert_eq!(
        cubic_vk.verify(&affine_proof, &[Fr::from_u64(35)]),
        Err(Error::InvalidProof)
    );
}

#[test]
fn aliased_public_input_is_rejected() {
    // 35 + r would be accepted by a verifier that reduces inputs mod r.
    let aliased =
        r#"["21888242871839275222246405745257275088548364400416034343698204186575808495652"]"#;
    assert!(matches!(
        snarkjs::parse_public_inputs(aliased),
        Err(Error::Format(_))
    ));
}

#[test]
fn malformed_proofs_are_rejected() {
    // Off-curve A.
    let json = edited("snarkjs/cubic", "proof.json", |v| v["pi_a"][1] = "1".into());
    assert_eq!(snarkjs::parse_proof(&json), Err(Error::NotOnCurve));

    // B with the two halves of each Fp2 coordinate swapped (a classic EVM
    // encoding mix-up): not a point of G2.
    let json = edited("snarkjs/cubic", "proof.json", |v| {
        for coord in 0..2 {
            let pair = v["pi_b"][coord].as_array_mut().unwrap();
            pair.swap(0, 1);
        }
    });
    assert!(matches!(
        snarkjs::parse_proof(&json),
        Err(Error::NotOnCurve | Error::NotInSubgroup)
    ));

    // Coordinate equal to p.
    let json = edited("snarkjs/cubic", "proof.json", |v| {
        v["pi_c"][0] =
            "21888242871839275222246405745257275088696311157297823662689037894645226208583".into()
    });
    assert_eq!(
        snarkjs::parse_proof(&json),
        Err(Error::NonCanonicalFieldElement)
    );

    let json = edited("snarkjs/cubic", "proof.json", |v| {
        v["protocol"] = "plonk".into()
    });
    assert!(matches!(snarkjs::parse_proof(&json), Err(Error::Format(_))));

    assert!(matches!(
        snarkjs::parse_proof("{\"pi_a\": []}"),
        Err(Error::Format(_))
    ));
}

#[test]
fn malformed_verifying_keys_are_rejected() {
    let json = edited("snarkjs/affine", "verification_key.json", |v| {
        v["nPublic"] = 2.into()
    });
    assert!(matches!(
        snarkjs::parse_verifying_key(&json),
        Err(Error::Format(_))
    ));

    let json = edited("snarkjs/affine", "verification_key.json", |v| {
        v["curve"] = "bls12381".into()
    });
    assert!(matches!(
        snarkjs::parse_verifying_key(&json),
        Err(Error::Format(_))
    ));

    let json = edited("snarkjs/affine", "verification_key.json", |v| {
        v["IC"][1][0] = "5".into()
    });
    assert_eq!(snarkjs::parse_verifying_key(&json), Err(Error::NotOnCurve));
}

/// Parses `snarkjs zkey export soliditycalldata` output into 32-byte words.
fn calldata_words(fixture: &str) -> Vec<[u8; 32]> {
    read(fixture, "calldata.txt")
        .split(|c: char| !c.is_ascii_alphanumeric())
        .filter_map(|token| token.strip_prefix("0x"))
        .map(|hex| {
            assert_eq!(hex.len(), 64);
            let mut word = [0u8; 32];
            for (i, byte) in word.iter_mut().enumerate() {
                *byte = u8::from_str_radix(&hex[2 * i..2 * i + 2], 16).unwrap();
            }
            word
        })
        .collect()
}

#[test]
fn solidity_calldata_matches_evm_encoding() {
    for fixture in ["snarkjs/cubic", "snarkjs/affine"] {
        let (vk, proof, inputs) = load(fixture);
        let words = calldata_words(fixture);
        assert_eq!(words.len(), 8 + inputs.len());

        // a (2 words) ‖ b (4 words, imaginary parts first) ‖ c (2 words)
        let proof_bytes: [u8; 256] = words[..8].concat().try_into().unwrap();
        let decoded = Proof::from_bytes(&proof_bytes).unwrap();
        assert_eq!(decoded, proof);
        assert_eq!(decoded.to_bytes(), proof_bytes);

        let decoded_inputs: Vec<Fr> = words[8..]
            .iter()
            .map(|w| Fr::from_be_bytes(w).unwrap())
            .collect();
        assert_eq!(decoded_inputs, inputs);
        assert_eq!(vk.verify(&decoded, &decoded_inputs), Ok(()));
    }
}
