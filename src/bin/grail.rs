//! `grail`: verify snarkjs Groth16 proofs from the command line.
//!
//! ```text
//! grail verify --vk verification_key.json --proof proof.json --public public.json
//! ```
//!
//! Exit status: 0 if the proof is valid, 1 if it is invalid, 2 if the input
//! files could not be read or parsed.

use clap::{Parser, Subcommand};
use grail::{snarkjs, Error};
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::Instant;

#[derive(Parser)]
#[command(name = "grail", version, about = "Verify Groth16 proofs over BN254")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Verify a snarkjs proof against a snarkjs verifying key.
    Verify {
        /// Verifying key (`snarkjs zkey export verificationkey`).
        #[arg(long, short = 'k', value_name = "FILE")]
        vk: PathBuf,
        /// Proof (`proof.json` from `snarkjs groth16 prove`).
        #[arg(long, short = 'p', value_name = "FILE")]
        proof: PathBuf,
        /// Public signals (`public.json` from `snarkjs groth16 prove`).
        #[arg(long, short = 'i', value_name = "FILE", visible_alias = "inputs")]
        public: PathBuf,
        /// Report the result only through the exit status.
        #[arg(long, short)]
        quiet: bool,
    },
}

/// A failure while reading inputs, labelled with the file it came from.
struct InputError {
    path: PathBuf,
    message: String,
}

fn load<T>(path: &Path, parse: impl Fn(&str) -> Result<T, Error>) -> Result<T, InputError> {
    let fail = |message: String| InputError {
        path: path.to_owned(),
        message,
    };
    let text = std::fs::read_to_string(path).map_err(|e| fail(e.to_string()))?;
    parse(&text).map_err(|e| fail(e.to_string()))
}

fn main() -> ExitCode {
    let Command::Verify {
        vk,
        proof,
        public,
        quiet,
    } = Cli::parse().command;

    let inputs = load(&vk, snarkjs::parse_verifying_key).and_then(|vk| {
        Ok((
            vk,
            load(&proof, snarkjs::parse_proof)?,
            load(&public, snarkjs::parse_public_inputs)?,
        ))
    });
    let (vk, proof, public_inputs) = match inputs {
        Ok(inputs) => inputs,
        Err(InputError { path, message }) => {
            eprintln!("error: {}: {message}", path.display());
            return ExitCode::from(2);
        }
    };

    let start = Instant::now();
    let result = vk.prepare().verify(&proof, &public_inputs);
    let elapsed = start.elapsed();

    match result {
        Ok(()) => {
            if !quiet {
                println!(
                    "valid: proof verified with {} public input(s) in {:.2?}",
                    public_inputs.len(),
                    elapsed
                );
            }
            ExitCode::SUCCESS
        }
        Err(Error::InvalidProof) => {
            if !quiet {
                println!("invalid: {}", Error::InvalidProof);
            }
            ExitCode::from(1)
        }
        Err(err) => {
            if !quiet {
                eprintln!("error: {err}");
            }
            ExitCode::from(2)
        }
    }
}
