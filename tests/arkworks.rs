//! Differential tests against arkworks (`ark-bn254`, `ark-groth16`).
//!
//! Every layer of grail is compared with an independent implementation on
//! random inputs: field arithmetic, Frobenius maps, curve arithmetic, the
//! pairing itself (bit-for-bit, in `Fp12`) and complete Groth16 proofs.

use ark_bn254::{Bn254, Fq, Fq12, Fq2, Fq6, Fr as ArkFr};
use ark_ec::{pairing::Pairing, AffineRepr, CurveGroup, PrimeGroup};
use ark_ff::{Field as _, PrimeField, UniformRand};
use ark_groth16::{prepare_verifying_key, Groth16};
use ark_relations::gr1cs::{ConstraintSynthesizer, ConstraintSystemRef, SynthesisError};
use ark_relations::lc;
use ark_std::rand::{rngs::StdRng, SeedableRng};
use grail::field::{Fp, Fp12, Fp2, Fp6};
use grail::pairing::{multi_miller_loop, pairing, G2Prepared};
use grail::{Error, Fr, G1Affine, G2Affine, Proof, VerifyingKey};

type ArkG1 = <Bn254 as Pairing>::G1;
type ArkG2 = <Bn254 as Pairing>::G2;
type ArkG1Affine = <Bn254 as Pairing>::G1Affine;
type ArkG2Affine = <Bn254 as Pairing>::G2Affine;

fn rng() -> StdRng {
    StdRng::seed_from_u64(0x67_7261_696c)
}

// --- conversions -------------------------------------------------------------

fn fp(x: &Fq) -> Fp {
    Fp::from_canonical_limbs(x.into_bigint().0).unwrap()
}

fn fr(x: &ArkFr) -> Fr {
    Fr::from_canonical_limbs(x.into_bigint().0).unwrap()
}

fn fp2(x: &Fq2) -> Fp2 {
    Fp2::new(fp(&x.c0), fp(&x.c1))
}

fn fp6(x: &Fq6) -> Fp6 {
    Fp6::new(fp2(&x.c0), fp2(&x.c1), fp2(&x.c2))
}

fn fp12(x: &Fq12) -> Fp12 {
    Fp12::new(fp6(&x.c0), fp6(&x.c1))
}

fn g1(p: &ArkG1Affine) -> G1Affine {
    match p.xy() {
        None => G1Affine::IDENTITY,
        Some((x, y)) => G1Affine::from_xy(fp(&x), fp(&y)).unwrap(),
    }
}

fn g2(p: &ArkG2Affine) -> G2Affine {
    match p.xy() {
        None => G2Affine::IDENTITY,
        Some((x, y)) => G2Affine::from_xy(fp2(&x), fp2(&y)).unwrap(),
    }
}

fn vk(vk: &ark_groth16::VerifyingKey<Bn254>) -> VerifyingKey {
    VerifyingKey::new(
        g1(&vk.alpha_g1),
        g2(&vk.beta_g2),
        g2(&vk.gamma_g2),
        g2(&vk.delta_g2),
        vk.gamma_abc_g1.iter().map(g1).collect(),
    )
    .unwrap()
}

fn proof(p: &ark_groth16::Proof<Bn254>) -> Proof {
    Proof {
        a: g1(&p.a),
        b: g2(&p.b),
        c: g1(&p.c),
    }
}

// --- field and curve arithmetic ----------------------------------------------

#[test]
fn base_and_scalar_fields_match() {
    let mut rng = rng();
    for _ in 0..256 {
        let (a, b) = (Fq::rand(&mut rng), Fq::rand(&mut rng));
        assert_eq!(fp(&(a * b)), fp(&a) * fp(&b));
        assert_eq!(fp(&(a + b)), fp(&a) + fp(&b));
        assert_eq!(fp(&(a - b)), fp(&a) - fp(&b));
        assert_eq!(fp(&a.square()), fp(&a).square());
        assert_eq!(fp(&a.inverse().unwrap()), fp(&a).invert().unwrap());

        let (s, t) = (ArkFr::rand(&mut rng), ArkFr::rand(&mut rng));
        assert_eq!(fr(&(s * t)), fr(&s) * fr(&t));
        assert_eq!(fr(&(s - t)), fr(&s) - fr(&t));
        assert_eq!(fr(&s.inverse().unwrap()), fr(&s).invert().unwrap());
    }
}

#[test]
fn extension_fields_match() {
    let mut rng = rng();
    for _ in 0..32 {
        let (a, b) = (Fq2::rand(&mut rng), Fq2::rand(&mut rng));
        assert_eq!(fp2(&(a * b)), fp2(&a) * fp2(&b));
        assert_eq!(fp2(&a.square()), fp2(&a).square());
        assert_eq!(fp2(&a.inverse().unwrap()), fp2(&a).invert().unwrap());

        let (a, b) = (Fq6::rand(&mut rng), Fq6::rand(&mut rng));
        assert_eq!(fp6(&(a * b)), fp6(&a) * fp6(&b));
        assert_eq!(fp6(&a.square()), fp6(&a).square());
        assert_eq!(fp6(&a.inverse().unwrap()), fp6(&a).invert().unwrap());

        let (a, b) = (Fq12::rand(&mut rng), Fq12::rand(&mut rng));
        assert_eq!(fp12(&(a * b)), fp12(&a) * fp12(&b));
        assert_eq!(fp12(&a.square()), fp12(&a).square());
        assert_eq!(fp12(&a.inverse().unwrap()), fp12(&a).invert().unwrap());
        for power in 0..12 {
            assert_eq!(fp12(&a.frobenius_map(power)), fp12(&a).frobenius_map(power));
        }
    }
}

#[test]
fn curve_arithmetic_matches() {
    let mut rng = rng();
    assert_eq!(g1(&ArkG1Affine::generator()), G1Affine::GENERATOR);
    assert_eq!(g2(&ArkG2Affine::generator()), G2Affine::GENERATOR);

    for _ in 0..16 {
        let (s, t) = (ArkFr::rand(&mut rng), ArkFr::rand(&mut rng));

        let (p, q) = (ArkG1::generator() * s, ArkG1::generator() * t);
        let expected = g1(&(p + q).into_affine());
        let ours = G1Affine::GENERATOR * fr(&s) + G1Affine::GENERATOR * fr(&t);
        assert_eq!(ours.to_affine(), expected);
        assert_eq!(
            (g1(&p.into_affine()) * fr(&t)).to_affine(),
            g1(&(p * t).into_affine())
        );

        let (p, q) = (ArkG2::generator() * s, ArkG2::generator() * t);
        let expected = g2(&(p + q).into_affine());
        let ours = G2Affine::GENERATOR * fr(&s) + G2Affine::GENERATOR * fr(&t);
        assert_eq!(ours.to_affine(), expected);
        assert_eq!(
            g2(&p.into_affine()).to_projective().double().to_affine(),
            g2(&(p + p).into_affine())
        );
    }
}

// --- pairing ------------------------------------------------------------------

#[test]
fn pairing_matches_bit_for_bit() {
    let mut rng = rng();
    for _ in 0..8 {
        let p = (ArkG1::generator() * ArkFr::rand(&mut rng)).into_affine();
        let q = (ArkG2::generator() * ArkFr::rand(&mut rng)).into_affine();
        let expected = Bn254::pairing(p, q).0;
        assert_eq!(*pairing(&g1(&p), &g2(&q)).as_fp12(), fp12(&expected));
    }
}

#[test]
fn multi_pairing_matches() {
    let mut rng = rng();
    let ps: Vec<ArkG1Affine> = (0..4)
        .map(|_| (ArkG1::generator() * ArkFr::rand(&mut rng)).into_affine())
        .collect();
    let qs: Vec<ArkG2Affine> = (0..4)
        .map(|_| (ArkG2::generator() * ArkFr::rand(&mut rng)).into_affine())
        .collect();
    let expected = Bn254::multi_pairing(ps.clone(), qs.clone()).0;

    let ours_p: Vec<G1Affine> = ps.iter().map(g1).collect();
    let ours_q: Vec<G2Prepared> = qs.iter().map(|q| G2Prepared::from(g2(q))).collect();
    let terms: Vec<(&G1Affine, &G2Prepared)> = ours_p.iter().zip(&ours_q).collect();
    let ours = multi_miller_loop(&terms).final_exponentiation();
    assert_eq!(*ours.as_fp12(), fp12(&expected));
}

// --- Groth16 -------------------------------------------------------------------

/// Proves knowledge of a factorisation `aᵢ · bᵢ = cᵢ` for every public `cᵢ`,
/// plus one purely private constraint so that `n = 0` is a valid circuit.
#[derive(Clone)]
struct ProductCircuit {
    factors: Vec<(ArkFr, ArkFr)>,
    secret: ArkFr,
}

impl ConstraintSynthesizer<ArkFr> for ProductCircuit {
    fn generate_constraints(self, cs: ConstraintSystemRef<ArkFr>) -> Result<(), SynthesisError> {
        for (a, b) in self.factors {
            let c = cs.new_input_variable(|| Ok(a * b))?;
            let a = cs.new_witness_variable(|| Ok(a))?;
            let b = cs.new_witness_variable(|| Ok(b))?;
            cs.enforce_r1cs_constraint(|| lc!() + a, || lc!() + b, || lc!() + c)?;
        }
        let x = cs.new_witness_variable(|| Ok(self.secret))?;
        let x2 = cs.new_witness_variable(|| Ok(self.secret.square()))?;
        cs.enforce_r1cs_constraint(|| lc!() + x, || lc!() + x, || lc!() + x2)?;
        Ok(())
    }
}

fn random_circuit(rng: &mut StdRng, n: usize) -> ProductCircuit {
    ProductCircuit {
        factors: (0..n)
            .map(|_| (ArkFr::rand(rng), ArkFr::rand(rng)))
            .collect(),
        secret: ArkFr::rand(rng),
    }
}

fn public_inputs(circuit: &ProductCircuit) -> Vec<ArkFr> {
    circuit.factors.iter().map(|(a, b)| *a * b).collect()
}

#[test]
fn groth16_proofs_from_arkworks_verify() {
    let mut rng = rng();
    for n in [0, 1, 2, 5] {
        let circuit = random_circuit(&mut rng, n);
        let pk =
            Groth16::<Bn254>::generate_random_parameters_with_reduction(circuit.clone(), &mut rng)
                .unwrap();
        let ark_proof =
            Groth16::<Bn254>::create_random_proof_with_reduction(circuit.clone(), &pk, &mut rng)
                .unwrap();
        let inputs = public_inputs(&circuit);
        assert!(Groth16::<Bn254>::verify_proof(
            &prepare_verifying_key(&pk.vk),
            &ark_proof,
            &inputs
        )
        .unwrap());

        let pvk = vk(&pk.vk).prepare();
        let ours: Vec<Fr> = inputs.iter().map(fr).collect();
        assert_eq!(pvk.num_public_inputs(), n);
        assert_eq!(pvk.verify(&proof(&ark_proof), &ours), Ok(()));

        // e(α, β) is computed identically by both implementations.
        assert_eq!(
            *pvk.alpha_g1_beta_g2().as_fp12(),
            fp12(&Bn254::pairing(pk.vk.alpha_g1, pk.vk.beta_g2).0)
        );

        // Re-randomised proofs are still valid.
        let rerandomized = Groth16::<Bn254>::rerandomize_proof(&pk.vk, &ark_proof, &mut rng);
        assert_ne!(proof(&rerandomized), proof(&ark_proof));
        assert_eq!(pvk.verify(&proof(&rerandomized), &ours), Ok(()));

        // Survives the EVM byte encoding.
        let bytes = proof(&ark_proof).to_bytes();
        assert_eq!(
            pvk.verify(&Proof::from_bytes(&bytes).unwrap(), &ours),
            Ok(())
        );
    }
}

#[test]
fn groth16_rejects_invalid_proofs() {
    let mut rng = rng();
    let circuit = random_circuit(&mut rng, 3);
    let pk = Groth16::<Bn254>::generate_random_parameters_with_reduction(circuit.clone(), &mut rng)
        .unwrap();
    let valid = proof(
        &Groth16::<Bn254>::create_random_proof_with_reduction(circuit.clone(), &pk, &mut rng)
            .unwrap(),
    );
    let pvk = vk(&pk.vk).prepare();
    let inputs: Vec<Fr> = public_inputs(&circuit).iter().map(fr).collect();
    assert_eq!(pvk.verify(&valid, &inputs), Ok(()));

    // Wrong public input.
    let mut wrong = inputs.clone();
    wrong[1] += Fr::ONE;
    assert_eq!(pvk.verify(&valid, &wrong), Err(Error::InvalidProof));

    // Inputs in the wrong order.
    let mut reordered = inputs.clone();
    reordered.swap(0, 2);
    assert_eq!(pvk.verify(&valid, &reordered), Err(Error::InvalidProof));

    // Tampered proof elements.
    let negated_a = Proof {
        a: -valid.a,
        ..valid
    };
    assert_eq!(pvk.verify(&negated_a, &inputs), Err(Error::InvalidProof));
    let swapped = Proof {
        a: valid.c,
        c: valid.a,
        ..valid
    };
    assert_eq!(pvk.verify(&swapped, &inputs), Err(Error::InvalidProof));
    let shifted_b = Proof {
        b: (valid.b.to_projective() + G2Affine::GENERATOR).to_affine(),
        ..valid
    };
    assert_eq!(pvk.verify(&shifted_b, &inputs), Err(Error::InvalidProof));

    // A valid proof for the same circuit under a different setup.
    let other_pk =
        Groth16::<Bn254>::generate_random_parameters_with_reduction(circuit.clone(), &mut rng)
            .unwrap();
    let foreign = proof(
        &Groth16::<Bn254>::create_random_proof_with_reduction(circuit, &other_pk, &mut rng)
            .unwrap(),
    );
    assert_eq!(pvk.verify(&foreign, &inputs), Err(Error::InvalidProof));

    // Too few / too many inputs.
    assert_eq!(
        pvk.verify(&valid, &inputs[..2]),
        Err(Error::PublicInputCount {
            expected: 3,
            actual: 2
        })
    );
}

// --- fixture export --------------------------------------------------------------

fn g1_json(p: &ArkG1Affine) -> serde_json::Value {
    let (x, y) = p.xy().expect("finite point");
    serde_json::json!([
        x.into_bigint().to_string(),
        y.into_bigint().to_string(),
        "1"
    ])
}

fn g2_json(p: &ArkG2Affine) -> serde_json::Value {
    let (x, y) = p.xy().expect("finite point");
    let s = |f: &Fq| f.into_bigint().to_string();
    serde_json::json!([[s(&x.c0), s(&x.c1)], [s(&y.c0), s(&y.c1)], ["1", "0"]])
}

/// Writes an arkworks key, proof and inputs in snarkjs format to
/// `tests/fixtures/arkworks/product/`. Run by `tests/fixtures/generate.sh`,
/// which then checks the files with `snarkjs groth16 verify`.
#[test]
#[ignore = "regenerates fixtures; run through tests/fixtures/generate.sh"]
fn export_snarkjs_fixture() {
    let mut rng = StdRng::seed_from_u64(0x7072_6f64);
    let circuit = random_circuit(&mut rng, 4);
    let pk = Groth16::<Bn254>::generate_random_parameters_with_reduction(circuit.clone(), &mut rng)
        .unwrap();
    let proof =
        Groth16::<Bn254>::create_random_proof_with_reduction(circuit.clone(), &pk, &mut rng)
            .unwrap();
    let inputs = public_inputs(&circuit);

    let vk = serde_json::json!({
        "protocol": "groth16",
        "curve": "bn128",
        "nPublic": inputs.len(),
        "vk_alpha_1": g1_json(&pk.vk.alpha_g1),
        "vk_beta_2": g2_json(&pk.vk.beta_g2),
        "vk_gamma_2": g2_json(&pk.vk.gamma_g2),
        "vk_delta_2": g2_json(&pk.vk.delta_g2),
        "IC": pk.vk.gamma_abc_g1.iter().map(g1_json).collect::<Vec<_>>(),
    });
    let proof = serde_json::json!({
        "pi_a": g1_json(&proof.a),
        "pi_b": g2_json(&proof.b),
        "pi_c": g1_json(&proof.c),
        "protocol": "groth16",
        "curve": "bn128",
    });
    let public: Vec<String> = inputs.iter().map(|x| x.into_bigint().to_string()).collect();

    let dir =
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/arkworks/product");
    std::fs::create_dir_all(&dir).unwrap();
    for (name, value) in [
        ("verification_key.json", vk),
        ("proof.json", proof),
        ("public.json", serde_json::json!(public)),
    ] {
        let text = serde_json::to_string_pretty(&value).unwrap() + "\n";
        std::fs::write(dir.join(name), text).unwrap();
    }
}
