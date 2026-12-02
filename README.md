# grail

[![CI](https://github.com/hridambasu/grail/actions/workflows/ci.yml/badge.svg)](https://github.com/hridambasu/grail/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

**A Groth16 verifier for BN254, built from first principles in Rust.**

grail implements everything a Groth16 verifier needs, with no cryptography
dependencies: Montgomery arithmetic for the 254-bit base and scalar fields, the
`Fp2 → Fp6 → Fp12` extension tower, G1 and G2 group arithmetic, the optimal
ate pairing, and the verifier itself. It reads keys and proofs written by
[snarkjs](https://github.com/iden3/snarkjs), uses the same byte encoding as the
EVM precompiles and Solidity verifier contracts, and ships a small CLI.

```console
$ grail verify --vk verification_key.json --proof proof.json --public public.json
valid: proof verified with 3 public input(s) in 2.20ms
```

## Highlights

- **From scratch, zero runtime dependencies.** The core crate is `no_std` +
  `alloc` with `#![forbid(unsafe_code)]`. Field constants (`R`, `R²`, `−p⁻¹`, all
  Frobenius coefficients) are derived or parsed at compile time by `const fn`.
- **Checked against independent implementations.** The pairing is
  bit-identical to arkworks on random inputs. The suite verifies proofs
  produced end to end by snarkjs 0.7, and proofs produced by arkworks 0.6
  that snarkjs also accepts. Solidity calldata from
  `snarkjs zkey export soliditycalldata` decodes to the same proof.
- **Strict about untrusted input.** Coordinates and public inputs must be
  canonical (no reduction mod `p` or `r`, so no input aliasing), points must
  be on the curve, and G2 points must be in the prime-order subgroup.
  Malformed input and a failed pairing check are reported as distinct errors.
- **Reasonably fast.** About 1.2 ms per verification with a prepared key,
  on par with arkworks computing the same pairing product (see
  [Benchmarks](#benchmarks)).

## Usage

### Library

```toml
[dependencies]
grail = { git = "https://github.com/hridambasu/grail", features = ["json"] }
```

```rust
use grail::snarkjs;

let vk = snarkjs::parse_verifying_key(&std::fs::read_to_string("verification_key.json")?)?;
let proof = snarkjs::parse_proof(&std::fs::read_to_string("proof.json")?)?;
let inputs = snarkjs::parse_public_inputs(&std::fs::read_to_string("public.json")?)?;

// Precompute e(α, β) and the Miller-loop lines of −γ and −δ once...
let pvk = vk.prepare();
// ...then verify any number of proofs.
pvk.verify(&proof, &inputs)?; // Ok(()) or Err(grail::Error::InvalidProof)
```

Proofs and inputs that arrive as EVM calldata decode directly:

```rust
use grail::{Fr, Proof};

let proof = Proof::from_bytes(&calldata[..256].try_into()?)?; // a ‖ b ‖ c, 32-byte big-endian words
let input = Fr::from_be_bytes(&calldata[256..288].try_into()?).ok_or("input ≥ r")?;
```

Lower layers are public too: `grail::field` (`Fp`, `Fp2`, `Fp6`, `Fp12`,
`Fr`), `grail::curve` (G1/G2 in affine and Jacobian coordinates) and
`grail::pairing` (`pairing`, `multi_miller_loop`, `G2Prepared`, `Gt`).

### Command line

```console
$ cargo install --git https://github.com/hridambasu/grail --features cli
$ grail verify --vk verification_key.json --proof proof.json --public public.json
```

Exit status is `0` for a valid proof, `1` for an invalid one and `2` when an
input file is missing or malformed. `--quiet` suppresses output.

### Feature flags

| Feature | Default | Enables |
|---------|---------|---------|
| `std`   | yes     | `std::error::Error` for `grail::Error` |
| `json`  | no      | `grail::snarkjs` (adds `serde`, `serde_json`) |
| `cli`   | no      | the `grail` binary (adds `clap`) |

## How it works

| Layer | Module | Notes |
|-------|--------|-------|
| `Fp`, `Fr` | `field` | 4×64-bit Montgomery form; constants derived at compile time |
| `Fp2 = Fp[u]/(u²+1)` | `field` | Karatsuba multiplication |
| `Fp6 = Fp2[v]/(v³−(9+u))` | `field` | Karatsuba, Chung–Hasan squaring, sparse products |
| `Fp12 = Fp6[w]/(w²−v)` | `field` | Frobenius maps, Granger–Scott cyclotomic squaring |
| G1, G2 | `curve` | Jacobian coordinates, mixed addition, Straus multi-scalar multiplication |
| Pairing | `pairing` | Optimal ate pairing, NAF loop over `6x+2`, cached line coefficients, shared multi-Miller loop, Fuentes-Castañeda final exponentiation |
| Groth16 | `groth16` | `e(A,B)·e(L,−γ)·e(C,−δ) = e(α,β)` as one multi-pairing |

[`docs/DESIGN.md`](docs/DESIGN.md) walks through the maths and the
implementation choices in more detail.

## Security considerations

- **Trust model.** The verifying key is trusted. The proof and the public
  inputs are not, and are validated as described above.
- **Variable time.** Verification only involves public data, so the arithmetic
  is deliberately not constant time. Do not reuse it for operations on secrets.
- **Not audited.** Treat this as a well-tested reference implementation,
  not as production-hardened infrastructure.

## Testing

```console
$ cargo test --all-features
```

| Suite | What it covers |
|-------|----------------|
| unit tests | field axioms, tower identities (`u² = −1`, `v³ = ξ`, `w² = v`), Frobenius maps against `x^p`, cyclotomic squaring, group law, subgroup checks, ψ, bilinearity, non-degeneracy, Groth16 accept/reject |
| `tests/arkworks.rs` | differential tests against arkworks for every field, curve arithmetic, pairing outputs (bit for bit) and full Groth16 proofs, including re-randomised and tampered proofs |
| `tests/snarkjs.rs` | proofs generated end to end by snarkjs, input binding, aliasing, malformed points and keys, Solidity calldata decoding |
| `tests/cli.rs` | exit codes and messages of the binary |

The fixtures in `tests/fixtures/` come from snarkjs 0.7.6 (powers of tau,
circuit-specific setup and proving) and from arkworks. They can be regenerated
with `tests/fixtures/generate.sh`, which also runs `snarkjs groth16 verify` on
every one of them.

## Benchmarks

`cargo bench` on a 2-vCPU Intel Xeon @ 2.30 GHz cloud VM, single-threaded,
Rust 1.97. Indicative only.

| Operation | Time |
|-----------|------|
| `Fp` multiplication | 18 ns |
| `Fp12` multiplication | 1.5 µs |
| Miller loop, one pair, prepared G2 | 0.23 ms |
| Final exponentiation | 0.44 ms |
| Pairing from affine points | 0.79 ms |
| G2 subgroup check | 0.22 ms |
| **Groth16 verify**, prepared key, 1 public input | **1.19 ms** |
| Groth16 verify, prepared key, 16 public inputs | 1.83 ms |
| Groth16 decode proof bytes (incl. subgroup check) + verify, 1 input | 1.68 ms |
| *Reference: arkworks 0.6, same three-pair pairing product* | *1.18 ms* |

## Project layout

```text
src/
├── arithmetic.rs     const-fn limb arithmetic
├── field/            Fp, Fr, Fp2, Fp6, Fp12
├── curve/            generic y² = x³ + b arithmetic, G1, G2
├── pairing/          Miller loop, final exponentiation, GT
├── groth16/          verifying keys, proofs, verification
├── snarkjs.rs        JSON parsers            (feature "json")
└── bin/grail.rs      command-line verifier   (feature "cli")
tests/                arkworks, snarkjs and CLI suites + fixtures
benches/verifier.rs   criterion benchmarks
examples/             verify_snarkjs.rs
docs/DESIGN.md        design notes
```

## References

- J. Groth. *On the Size of Pairing-Based Non-interactive Arguments.* EUROCRYPT 2016.
- P. Barreto, M. Naehrig. *Pairing-Friendly Elliptic Curves of Prime Order.* SAC 2005.
- F. Vercauteren. *Optimal Pairings.* IEEE Transactions on Information Theory, 2010.
- C. Costello, T. Lange, M. Naehrig. *Faster Pairing Computations on Curves with High-Degree Twists.* PKC 2010.
- D. Aranha, K. Karabina, P. Longa, C. Gebotys, J. López. *Faster Explicit Formulas for Computing Pairings over Ordinary Curves.* EUROCRYPT 2011.
- J.-L. Beuchat et al. *High-Speed Software Implementation of the Optimal Ate Pairing over Barreto–Naehrig Curves.* Pairing 2010.
- R. Granger, M. Scott. *Faster Squaring in the Cyclotomic Subgroup of Sixth Degree Extensions.* PKC 2010.
- L. Fuentes-Castañeda, E. Knapp, F. Rodríguez-Henríquez. *Faster Hashing to G2.* SAC 2011.
- J. Chung, M. A. Hasan. *Asymmetric Squaring Formulae.* ARITH 2007.
- [EIP-196](https://eips.ethereum.org/EIPS/eip-196) and [EIP-197](https://eips.ethereum.org/EIPS/eip-197): BN254 precompiles and encodings.
- [Explicit-Formulas Database](https://hyperelliptic.org/EFD/g1p/auto-shortw-jacobian-0.html): Jacobian formulas for `a = 0`.

## License

[MIT](LICENSE) © Hridam Basu
