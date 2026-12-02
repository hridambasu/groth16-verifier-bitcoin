//! The Miller loop of the optimal ate pairing.
//!
//! For BN curves the optimal ate pairing is
//!
//! ```text
//! a(Q, P) = ( f_{6x+2,Q}(P) · ℓ_{[6x+2]Q, π(Q)}(P) · ℓ_{[6x+2]Q + π(Q), −π²(Q)}(P) )^((p¹²−1)/r)
//! ```
//!
//! Lines are computed on the twist in homogeneous projective coordinates
//! (Costello, Lange and Naehrig, "Faster Pairing Computations on Curves with
//! High-Degree Twists", PKC 2010; Aranha et al., "Faster Explicit Formulas
//! for Computing Pairings over Ordinary Curves", EUROCRYPT 2011) and depend
//! only on `Q`. [`G2Prepared`] caches them, so a fixed G2 point (such as `γ`
//! and `δ` of a Groth16 verifying key) costs nothing to re-use.
//!
//! The loop walks the signed digits of `6x + 2` from the top; with several
//! pairs, one `Fp12` accumulator is shared so its squarings are paid once.

use super::final_exp::final_exponentiation;
use super::Gt;
use crate::curve::{CurveParams, G1Affine, G2Affine, G2Params};
use crate::field::{Fp, Fp12, Fp2};
use alloc::vec::Vec;

/// The ate loop count `6x + 2 = 29793968203157093288` in non-adjacent form,
/// least significant digit first.
const ATE_LOOP_COUNT_NAF: [i8; 66] = [
    0, 0, 0, 1, 0, 1, 0, -1, 0, 0, -1, 0, 0, 0, 1, 0, 0, -1, 0, -1, 0, 0, 0, 1, 0, -1, 0, 0, 0, 0,
    -1, 0, 0, 1, 0, -1, 0, 0, 1, 0, 0, 0, 0, 0, -1, 0, 0, -1, 0, 1, 0, -1, 0, 0, 0, -1, 0, -1, 0,
    0, 0, 1, 0, -1, 0, 1,
];

/// `1/2 ∈ Fp`.
const TWO_INV: Fp = Fp::from_decimal(
    "10944121435919637611123202872628637544348155578648911831344518947322613104292",
);

/// Coefficients `(c0, c1, c2)` of a line evaluated at `P = (px, py)` as the
/// sparse `Fp12` element `c0·py + (c1·px)·w + c2·v·w`.
type LineCoeffs = (Fp2, Fp2, Fp2);

/// A G2 point together with the line coefficients of its Miller loop.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct G2Prepared {
    coeffs: Vec<LineCoeffs>,
}

/// A point `(X/Z, Y/Z)` on the twist in homogeneous projective coordinates.
struct HomogeneousPoint {
    x: Fp2,
    y: Fp2,
    z: Fp2,
}

impl HomogeneousPoint {
    /// Doubles `self` and returns the tangent line at the old point.
    fn double_step(&mut self) -> LineCoeffs {
        let a = (self.x * self.y).mul_by_fp(&TWO_INV);
        let b = self.y.square();
        let c = self.z.square();
        let e = G2Params::B * (c.double() + c);
        let f = e.double() + e;
        let g = (b + f).mul_by_fp(&TWO_INV);
        let h = (self.y + self.z).square() - (b + c);
        let i = e - b;
        let j = self.x.square();
        let e_square = e.square();

        self.x = a * (b - f);
        self.y = g.square() - (e_square.double() + e_square);
        self.z = b * h;

        (-h, j.double() + j, i)
    }

    /// Adds the affine point `(qx, qy)` to `self` and returns the line
    /// through the two points.
    fn add_step(&mut self, qx: &Fp2, qy: &Fp2) -> LineCoeffs {
        let theta = self.y - *qy * self.z;
        let lambda = self.x - *qx * self.z;
        let c = theta.square();
        let d = lambda.square();
        let e = lambda * d;
        let f = self.z * c;
        let g = self.x * d;
        let h = e + f - g.double();

        self.x = lambda * h;
        self.y = theta * (g - h) - e * self.y;
        self.z *= e;

        let j = theta * *qx - lambda * *qy;
        (lambda, -theta, j)
    }
}

impl G2Prepared {
    /// Returns `true` if this was prepared from the point at infinity.
    pub fn is_identity(&self) -> bool {
        self.coeffs.is_empty()
    }
}

impl From<G2Affine> for G2Prepared {
    fn from(q: G2Affine) -> Self {
        let Some((qx, qy)) = q.xy() else {
            return G2Prepared { coeffs: Vec::new() };
        };

        // One doubling per digit below the top one, one addition per non-zero
        // digit below the top one, and two Frobenius additions.
        let digits = &ATE_LOOP_COUNT_NAF[..ATE_LOOP_COUNT_NAF.len() - 1];
        let additions = digits.iter().filter(|&&d| d != 0).count();
        let mut coeffs = Vec::with_capacity(digits.len() + additions + 2);

        let mut t = HomogeneousPoint {
            x: qx,
            y: qy,
            z: Fp2::ONE,
        };
        let neg_qy = -qy;
        for &digit in digits.iter().rev() {
            coeffs.push(t.double_step());
            match digit {
                1 => coeffs.push(t.add_step(&qx, &qy)),
                -1 => coeffs.push(t.add_step(&qx, &neg_qy)),
                _ => {}
            }
        }

        // x > 0 for BN254, so no conjugation of T is needed before the
        // two Frobenius steps: add π(Q), then −π²(Q).
        let q1 = q.psi();
        let q2 = -q1.psi();
        let (q1x, q1y) = q1.xy().expect("ψ maps finite points to finite points");
        let (q2x, q2y) = q2.xy().expect("ψ maps finite points to finite points");
        coeffs.push(t.add_step(&q1x, &q1y));
        coeffs.push(t.add_step(&q2x, &q2y));

        G2Prepared { coeffs }
    }
}

/// The output of the Miller loop, before final exponentiation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct MillerLoopResult(pub(crate) Fp12);

impl MillerLoopResult {
    /// Raises the Miller loop output to `(p¹² − 1)/r` (times a fixed integer
    /// coprime to `r`, see the `final_exp` module source) to obtain an
    /// element of GT.
    pub fn final_exponentiation(&self) -> Gt {
        Gt(final_exponentiation(&self.0))
    }
}

/// Multiplies `f` by the line `coeffs` evaluated at `p`.
#[inline]
fn ell(f: &mut Fp12, coeffs: &LineCoeffs, (px, py): &(Fp, Fp)) {
    let c0 = coeffs.0.mul_by_fp(py);
    let c1 = coeffs.1.mul_by_fp(px);
    *f = f.mul_by_034(&c0, &c1, &coeffs.2);
}

/// Computes `Π f_i` over all pairs with a shared accumulator, so the `Fp12`
/// squarings are paid once regardless of the number of pairs.
///
/// Pairs where either point is the identity contribute `1` and are skipped.
pub fn multi_miller_loop(terms: &[(&G1Affine, &G2Prepared)]) -> MillerLoopResult {
    let pairs: Vec<((Fp, Fp), &[LineCoeffs])> = terms
        .iter()
        .filter_map(|(p, q)| Some((p.xy()?, q.coeffs.as_slice())).filter(|(_, c)| !c.is_empty()))
        .collect();

    let mut f = Fp12::ONE;
    let mut step = 0;
    let mut apply_step = |f: &mut Fp12| {
        for (p, coeffs) in &pairs {
            ell(f, &coeffs[step], p);
        }
        step += 1;
    };

    let top = ATE_LOOP_COUNT_NAF.len() - 1;
    for i in (0..top).rev() {
        // f starts at one, so the first squaring can be skipped.
        if i != top - 1 {
            f = f.square();
        }
        apply_step(&mut f);
        if ATE_LOOP_COUNT_NAF[i] != 0 {
            apply_step(&mut f);
        }
    }
    apply_step(&mut f);
    apply_step(&mut f);

    MillerLoopResult(f)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn naf_encodes_ate_loop_count() {
        let mut value: i128 = 0;
        for (i, &d) in ATE_LOOP_COUNT_NAF.iter().enumerate() {
            value += (d as i128) << i;
        }
        let x: i128 = 4_965_661_367_192_848_881;
        assert_eq!(value, 6 * x + 2);
        // Non-adjacent form: no two consecutive non-zero digits.
        assert!(ATE_LOOP_COUNT_NAF
            .windows(2)
            .all(|w| w[0] == 0 || w[1] == 0));
        assert_eq!(*ATE_LOOP_COUNT_NAF.last().unwrap(), 1);
    }

    #[test]
    fn two_inv() {
        assert_eq!(TWO_INV.double(), Fp::ONE);
    }

    #[test]
    fn prepared_coefficient_count() {
        let prepared = G2Prepared::from(G2Affine::GENERATOR);
        let additions = ATE_LOOP_COUNT_NAF[..65].iter().filter(|&&d| d != 0).count();
        assert_eq!(prepared.coeffs.len(), 65 + additions + 2);
        assert_eq!(prepared.coeffs.capacity(), prepared.coeffs.len());
        assert!(G2Prepared::from(G2Affine::IDENTITY).is_identity());
    }
}
