# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses
[Semantic Versioning](https://semver.org/).

## [0.1.0] - 2026-12-02

First complete release. It replaces the 2024 assembly sketches with a working
Rust implementation.

### Added

- BN254 field tower: `Fp` and `Fr` in Montgomery form with compile-time
  constants, `Fp2`, `Fp6` and `Fp12` with Frobenius maps and Granger–Scott
  cyclotomic squaring.
- G1 and G2 arithmetic in affine and Jacobian coordinates, with curve and
  subgroup validation and Straus multi-scalar multiplication.
- Optimal ate pairing: NAF Miller loop with cached line coefficients
  (`G2Prepared`), shared multi-Miller loop, final exponentiation.
- Groth16 verification with prepared verifying keys.
- EVM (EIP-196/197) byte encodings for points and proofs.
- snarkjs JSON parsers (`json` feature) and the `grail` CLI (`cli` feature).
- Differential tests against arkworks, interoperability fixtures produced by
  snarkjs, criterion benchmarks and CI.
