#!/usr/bin/env bash
# Regenerates the test fixtures:
#
#   snarkjs/{cubic,affine}  keys and proofs produced end to end by snarkjs
#   arkworks/product        a key and proof produced by arkworks, exported in
#                           snarkjs format and checked with `snarkjs groth16 verify`
#
# Requirements: python3, Node.js (snarkjs is fetched with npx) and cargo.
# Proofs are randomised, so every run produces different (equally valid) files.
set -euo pipefail

here="$(cd "$(dirname "$0")" && pwd)"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
snarkjs="npx --yes snarkjs@0.7.6"

python3 "$here/circuits.py" "$work"

# Phase 1: a small powers-of-tau ceremony (2^6 constraints is plenty).
$snarkjs powersoftau new bn128 6 "$work/pot_0.ptau"
$snarkjs powersoftau contribute "$work/pot_0.ptau" "$work/pot_1.ptau" \
    --name="grail fixtures" -e="grail fixture entropy $(date +%s%N)"
$snarkjs powersoftau prepare phase2 "$work/pot_1.ptau" "$work/pot_final.ptau"

for circuit in cubic affine; do
    dir="$work/$circuit"
    out="$here/snarkjs/$circuit"
    mkdir -p "$out"

    $snarkjs wtns check "$dir/circuit.r1cs" "$dir/witness.wtns"

    # Phase 2: circuit-specific setup plus one contribution.
    $snarkjs groth16 setup "$dir/circuit.r1cs" "$work/pot_final.ptau" "$dir/circuit_0.zkey"
    $snarkjs zkey contribute "$dir/circuit_0.zkey" "$dir/circuit.zkey" \
        --name="grail fixtures" -e="grail $circuit entropy $(date +%s%N)"
    $snarkjs zkey export verificationkey "$dir/circuit.zkey" "$out/verification_key.json"

    $snarkjs groth16 prove "$dir/circuit.zkey" "$dir/witness.wtns" "$out/proof.json" "$out/public.json"
    $snarkjs groth16 verify "$out/verification_key.json" "$out/public.json" "$out/proof.json"
    $snarkjs zkey export soliditycalldata "$out/public.json" "$out/proof.json" > "$out/calldata.txt"
done

# The other direction: a proof made by arkworks must satisfy snarkjs too.
cargo test --quiet --all-features --manifest-path "$here/../../Cargo.toml" \
    --test arkworks -- --ignored export_snarkjs_fixture
out="$here/arkworks/product"
$snarkjs groth16 verify "$out/verification_key.json" "$out/public.json" "$out/proof.json"
