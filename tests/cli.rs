//! End-to-end tests of the `grail` binary.

use std::path::PathBuf;
use std::process::{Command, Output};

fn fixture(path: &str) -> PathBuf {
    [env!("CARGO_MANIFEST_DIR"), "tests/fixtures", path]
        .iter()
        .collect()
}

fn verify(dir: &str, public: PathBuf) -> Output {
    Command::new(env!("CARGO_BIN_EXE_grail"))
        .arg("verify")
        .arg("--vk")
        .arg(fixture(&format!("{dir}/verification_key.json")))
        .arg("--proof")
        .arg(fixture(&format!("{dir}/proof.json")))
        .arg("--public")
        .arg(public)
        .output()
        .expect("failed to run grail")
}

#[test]
fn valid_proof_exits_zero() {
    let out = verify("snarkjs/affine", fixture("snarkjs/affine/public.json"));
    assert_eq!(out.status.code(), Some(0));
    let stdout = String::from_utf8(out.stdout).unwrap();
    assert!(stdout.starts_with("valid"), "{stdout}");
}

#[test]
fn invalid_proof_exits_one() {
    let dir = std::env::temp_dir().join(format!("grail-cli-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let public = dir.join("public.json");
    std::fs::write(&public, r#"["36"]"#).unwrap();

    let out = verify("snarkjs/cubic", public);
    assert_eq!(out.status.code(), Some(1));
    assert!(String::from_utf8(out.stdout)
        .unwrap()
        .starts_with("invalid"));
    std::fs::remove_dir_all(dir).ok();
}

#[test]
fn unreadable_input_exits_two() {
    let out = verify("snarkjs/cubic", fixture("does/not/exist.json"));
    assert_eq!(out.status.code(), Some(2));
    let stderr = String::from_utf8(out.stderr).unwrap();
    assert!(stderr.contains("exist.json"), "{stderr}");
}

#[test]
fn wrong_input_count_exits_two() {
    // The affine key expects three public signals; the cubic file has one.
    let out = verify("snarkjs/affine", fixture("snarkjs/cubic/public.json"));
    assert_eq!(out.status.code(), Some(2));
    let stderr = String::from_utf8(out.stderr).unwrap();
    assert!(stderr.contains("expected 3, got 1"), "{stderr}");
}
