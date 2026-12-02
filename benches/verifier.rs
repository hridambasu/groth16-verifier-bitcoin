//! `cargo bench`: the cost of each layer, with arkworks as a reference point.

use std::hint::black_box;

use ark_bn254::Bn254;
use ark_ec::{pairing::Pairing, AffineRepr};
use criterion::{criterion_group, criterion_main, Criterion};
use grail::field::{Field, Fp, Fr};
use grail::pairing::{multi_miller_loop, pairing, G2Prepared};
use grail::{G1Affine, G2Affine, Proof, VerifyingKey};

/// Maps a small seed to a full-width field element, so that benchmarks never
/// run on suspiciously sparse values.
fn spread<F: Field + From<u64>>(seed: u64) -> F {
    F::from(seed).pow_vartime(&[0x9e37_79b9_7f4a_7c15, 0x6a09_e667_f3bc_c908])
}

/// A Groth16-shaped instance with `n` public inputs, built from known
/// trapdoor exponents. Verification cost does not depend on how a proof was
/// produced, only on the number of public inputs.
fn instance(n: u64) -> (VerifyingKey, Proof, Vec<Fr>) {
    let (g1, g2) = (G1Affine::GENERATOR, G2Affine::GENERATOR);
    let s = spread::<Fr>;
    let (alpha, beta, gamma, delta) = (s(2), s(3), s(5), s(7));
    let ic: Vec<Fr> = (0..=n).map(|i| s(100 + i)).collect();
    let inputs: Vec<Fr> = (0..n).map(|i| s(200 + i)).collect();
    let l = inputs
        .iter()
        .zip(&ic[1..])
        .fold(ic[0], |acc, (x, k)| acc + *x * *k);
    let (a, b) = (s(11), s(13));
    let c = (a * b - alpha * beta - l * gamma) * delta.invert().unwrap();

    let vk = VerifyingKey::new(
        (g1 * alpha).to_affine(),
        (g2 * beta).to_affine(),
        (g2 * gamma).to_affine(),
        (g2 * delta).to_affine(),
        ic.iter().map(|k| (g1 * *k).to_affine()).collect(),
    )
    .unwrap();
    let proof = Proof {
        a: (g1 * a).to_affine(),
        b: (g2 * b).to_affine(),
        c: (g1 * c).to_affine(),
    };
    (vk, proof, inputs)
}

fn fields(c: &mut Criterion) {
    let (a, b) = (spread::<Fp>(1), spread::<Fp>(2));
    c.bench_function("Fp mul", |bench| bench.iter(|| black_box(a) * black_box(b)));
    c.bench_function("Fp invert", |bench| bench.iter(|| black_box(a).invert()));

    let x = *pairing(&G1Affine::GENERATOR, &G2Affine::GENERATOR).as_fp12();
    let y = x * x;
    c.bench_function("Fp12 mul", |bench| {
        bench.iter(|| black_box(x) * black_box(y))
    });
    c.bench_function("Fp12 square", |bench| bench.iter(|| black_box(x).square()));
    c.bench_function("Fp12 cyclotomic square", |bench| {
        bench.iter(|| black_box(x).cyclotomic_square())
    });
}

fn pairings(c: &mut Criterion) {
    let p = (G1Affine::GENERATOR * spread::<Fr>(7)).to_affine();
    let q = (G2Affine::GENERATOR * spread::<Fr>(9)).to_affine();
    let prepared = G2Prepared::from(q);
    let f = multi_miller_loop(&[(&p, &prepared)]);

    c.bench_function("G2 prepare (line coefficients)", |bench| {
        bench.iter(|| G2Prepared::from(black_box(q)))
    });
    c.bench_function("Miller loop (prepared G2)", |bench| {
        bench.iter(|| multi_miller_loop(&[(black_box(&p), &prepared)]))
    });
    c.bench_function("final exponentiation", |bench| {
        bench.iter(|| black_box(f).final_exponentiation())
    });
    c.bench_function("pairing", |bench| {
        bench.iter(|| pairing(black_box(&p), black_box(&q)))
    });
    c.bench_function("G2 subgroup check", |bench| {
        bench.iter(|| black_box(q).is_in_subgroup())
    });
}

fn groth16(c: &mut Criterion) {
    let mut group = c.benchmark_group("Groth16");
    for n in [1, 16] {
        let (vk, proof, inputs) = instance(n);
        let pvk = vk.prepare();
        assert!(pvk.verify(&proof, &inputs).is_ok());
        let bytes = proof.to_bytes();

        group.bench_function(format!("verify, {n} public input(s)"), |bench| {
            bench.iter(|| pvk.verify(black_box(&proof), black_box(&inputs)))
        });
        group.bench_function(format!("decode + verify, {n} public input(s)"), |bench| {
            bench.iter(|| {
                let proof = Proof::from_bytes(black_box(&bytes)).unwrap();
                pvk.verify(&proof, black_box(&inputs))
            })
        });
    }
    let (vk, _, _) = instance(1);
    group.bench_function("prepare verifying key", |bench| {
        bench.iter(|| black_box(&vk).prepare())
    });

    // Reference: arkworks computing the same three-pair pairing product.
    let a = ark_bn254::G1Affine::generator();
    let b = ark_bn254::G2Affine::generator();
    group.bench_function("arkworks 3-pair multi-pairing (reference)", |bench| {
        bench.iter(|| {
            let f = Bn254::multi_miller_loop(black_box([a, a, a]), black_box([b, b, b]));
            Bn254::final_exponentiation(f)
        })
    });
    group.finish();
}

criterion_group!(benches, fields, pairings, groth16);
criterion_main!(benches);
