//! Verifies a directory containing snarkjs `verification_key.json`,
//! `proof.json` and `public.json`, then prints the proof in the EVM encoding
//! expected by Solidity verifier contracts.
//!
//! ```text
//! cargo run --release --features json --example verify_snarkjs -- tests/fixtures/snarkjs/affine
//! ```

use grail::snarkjs;
use std::path::PathBuf;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let dir = PathBuf::from(
        std::env::args()
            .nth(1)
            .unwrap_or_else(|| "tests/fixtures/snarkjs/affine".into()),
    );
    let read = |name: &str| std::fs::read_to_string(dir.join(name));

    let vk = snarkjs::parse_verifying_key(&read("verification_key.json")?)?;
    let proof = snarkjs::parse_proof(&read("proof.json")?)?;
    let inputs = snarkjs::parse_public_inputs(&read("public.json")?)?;

    let pvk = vk.prepare();
    pvk.verify(&proof, &inputs)?;
    println!(
        "{}: valid proof for {} public input(s)",
        dir.display(),
        inputs.len()
    );

    let hex: String = proof
        .to_bytes()
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    println!("proof as EVM calldata (a ‖ b ‖ c): 0x{hex}");
    Ok(())
}
