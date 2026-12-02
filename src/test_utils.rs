//! Deterministic randomness for unit tests (no external dependencies).

use crate::field::{Fp, Fp12, Fp2, Fp6, Fr};

/// SplitMix64: tiny, fast and plenty for generating test inputs.
pub(crate) struct TestRng(u64);

impl TestRng {
    pub(crate) fn new(seed: u64) -> Self {
        Self(seed)
    }

    pub(crate) fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn wide(&mut self) -> [u64; 8] {
        core::array::from_fn(|_| self.next_u64())
    }

    pub(crate) fn fp(&mut self) -> Fp {
        Fp::from_u512(self.wide())
    }

    pub(crate) fn fr(&mut self) -> Fr {
        Fr::from_u512(self.wide())
    }

    pub(crate) fn fp2(&mut self) -> Fp2 {
        Fp2::new(self.fp(), self.fp())
    }

    pub(crate) fn fp6(&mut self) -> Fp6 {
        Fp6::new(self.fp2(), self.fp2(), self.fp2())
    }

    pub(crate) fn fp12(&mut self) -> Fp12 {
        Fp12::new(self.fp6(), self.fp6())
    }
}
