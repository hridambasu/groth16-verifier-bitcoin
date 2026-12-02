#!/usr/bin/env python3
"""Writes the R1CS constraint systems and witnesses behind the snarkjs fixtures.

The circuits are tiny, so instead of depending on the circom compiler their
constraints are written out by hand in circom's binary formats (`.r1cs`, and
`.wtns` for the witness). Everything downstream -- powers of tau, the circuit
specific setup, proving and exporting -- is done by snarkjs itself; see
generate.sh.

Usage: circuits.py OUTPUT_DIR
"""

import struct
import sys
from pathlib import Path

# BN254 scalar field.
R = 21888242871839275222246405745257275088548364400416034343698204186575808495617


def field(value: int) -> bytes:
    return (value % R).to_bytes(32, "little")


PRIME = R.to_bytes(32, "little")


def binfile(magic: bytes, version: int, sections: list[tuple[int, bytes]]) -> bytes:
    out = magic + struct.pack("<II", version, len(sections))
    for kind, body in sections:
        out += struct.pack("<IQ", kind, len(body)) + body
    return out


def r1cs(n_outputs, n_pub_inputs, n_prv_inputs, n_wires, constraints) -> bytes:
    """constraints: list of (A, B, C), each a dict {wire index: coefficient}."""
    header = struct.pack("<I", 32) + PRIME + struct.pack(
        "<IIIIQI",
        n_wires,
        n_outputs,
        n_pub_inputs,
        n_prv_inputs,
        n_wires,
        len(constraints),
    )
    body = b""
    for constraint in constraints:
        for lc in constraint:
            body += struct.pack("<I", len(lc))
            for wire, coeff in sorted(lc.items()):
                body += struct.pack("<I", wire) + field(coeff)
    labels = b"".join(struct.pack("<Q", i) for i in range(n_wires))
    return binfile(b"r1cs", 1, [(1, header), (2, body), (3, labels)])


def wtns(values) -> bytes:
    header = struct.pack("<I", 32) + PRIME + struct.pack("<I", len(values))
    return binfile(b"wtns", 2, [(1, header), (2, b"".join(field(v) for v in values))])


def cubic():
    """
    template Cubic() {            // "I know x such that x^3 + x + 5 = out"
        signal input x;           // private
        signal output out;
        signal x2 <== x * x;
        signal x3 <== x2 * x;
        out <== x3 + x + 5;
    }
    Wires: 0 = one, 1 = out, 2 = x, 3 = x2, 4 = x3.
    """
    constraints = [
        ({2: 1}, {2: 1}, {3: 1}),
        ({3: 1}, {2: 1}, {4: 1}),
        ({4: 1, 2: 1, 0: 5}, {0: 1}, {1: 1}),
    ]
    x = 3
    witness = [1, x**3 + x + 5, x, x**2, x**3]
    return r1cs(1, 0, 1, 5, constraints), wtns(witness)


def affine():
    """
    template Affine() {           // "I know x such that a*x + b = out"
        signal input a;           // public
        signal input b;           // public
        signal input x;           // private
        signal output out;
        signal t <== a * x;
        out <== t + b;
    }
    Wires: 0 = one, 1 = out, 2 = a, 3 = b, 4 = x, 5 = t.
    Public signals, in snarkjs order (outputs first): [out, a, b].
    """
    constraints = [
        ({2: 1}, {4: 1}, {5: 1}),
        ({5: 1, 3: 1}, {0: 1}, {1: 1}),
    ]
    a, b, x = 7, 11, 13
    witness = [1, a * x + b, a, b, x, a * x]
    return r1cs(1, 2, 1, 6, constraints), wtns(witness)


def main():
    out = Path(sys.argv[1])
    for name, build in [("cubic", cubic), ("affine", affine)]:
        circuit, witness = build()
        (out / name).mkdir(parents=True, exist_ok=True)
        (out / name / "circuit.r1cs").write_bytes(circuit)
        (out / name / "witness.wtns").write_bytes(witness)


if __name__ == "__main__":
    main()
