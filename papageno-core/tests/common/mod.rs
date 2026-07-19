//! Reproduces R's default random number generator — Mersenne-Twister, with
//! R's own seeding scheme and `unif_rand()`/`fixup()` transform — bit for
//! bit. Test-only: several of this crate's ported fuzz tests (`align_*`,
//! `cluster_parallel`) use it to generate reproducible pseudo-random
//! inputs; production `truncLen` search never touches it, so it lives here
//! rather than in `src/`.
//!
//! R does **not** seed the standard textbook Mersenne-Twister the "normal"
//! way (`init_genrand`/`sgenrand`, splitting the seed across the state
//! array via a different recurrence): `set.seed(n)` instead runs a simple
//! Knuth/DES-style linear congruential generator (`x = 69069*x + 1`) for 50
//! discarded "scrambling" steps, then continues that *same* LCG for exactly
//! 624 more steps to fill the MT state array directly, word for word — the
//! standard MT seed-expansion function only ever runs as a fallback when no
//! seed has been set at all. `unif_rand()` then applies the standard
//! MT19937 temper/twist to produce a raw 32-bit word, scales it to `[0,1)`,
//! and nudges it away from the exact `0`/`1` boundary (`fixup`).
//!
//! Confirmed against real R's own source (`src/main/RNG.c`:
//! `RNG_Init`/`FixupSeeds`/`MT_genrand`/`fixup`) and empirically verified —
//! `set.seed(42); runif(5)` in live R 4.6.1 matches this implementation to
//! full `f64` precision, including across the 624-word twist-regeneration
//! boundary (`set.seed(2026); runif(700)`, checked at the boundary and
//! beyond).
#![allow(dead_code)]

const N: usize = 624;
const M: usize = 397;
const MATRIX_A: u32 = 0x9908_b0df;
const UPPER_MASK: u32 = 0x8000_0000;
const LOWER_MASK: u32 = 0x7fff_ffff;

/// An R-compatible Mersenne-Twister RNG stream.
pub struct RRng {
    mt: [u32; N],
    mti: usize,
}

impl RRng {
    /// Equivalent to R's `set.seed(seed)` for the default RNG kind
    /// (`"Mersenne-Twister"`) — see this module's doc for the exact
    /// (non-textbook) seeding procedure.
    pub fn new(seed: i32) -> Self {
        let mut s = seed as u32;
        for _ in 0..50 {
            s = s.wrapping_mul(69069).wrapping_add(1);
        }
        // R's internal seed buffer is [mti_slot, mt[0], mt[1], ..., mt[623]]
        // (625 words) -- one extra LCG step fills the mti slot before the
        // real 624-word MT state, even though FixupSeeds immediately
        // overwrites that slot's *value* with the mti=624 sentinel below
        // (so only the extra step's effect on the LCG stream matters, not
        // the discarded word itself).
        s = s.wrapping_mul(69069).wrapping_add(1);
        let mut mt = [0u32; N];
        for slot in mt.iter_mut() {
            s = s.wrapping_mul(69069).wrapping_add(1);
            *slot = s;
        }
        // FixupSeeds (MERSENNE_TWISTER case): force a re-twist on the very
        // first draw rather than reusing the raw scrambled words directly.
        RRng { mt, mti: N }
    }

    /// One raw tempered MT19937 32-bit word (`MT_genrand`), re-twisting the
    /// full 624-word state whenever it's been fully consumed.
    fn genrand_u32(&mut self) -> u32 {
        const MAG01: [u32; 2] = [0, MATRIX_A];
        if self.mti >= N {
            for kk in 0..N - M {
                let y = (self.mt[kk] & UPPER_MASK) | (self.mt[kk + 1] & LOWER_MASK);
                self.mt[kk] = self.mt[kk + M] ^ (y >> 1) ^ MAG01[(y & 1) as usize];
            }
            for kk in N - M..N - 1 {
                let y = (self.mt[kk] & UPPER_MASK) | (self.mt[kk + 1] & LOWER_MASK);
                self.mt[kk] = self.mt[kk - (N - M)] ^ (y >> 1) ^ MAG01[(y & 1) as usize];
            }
            let y = (self.mt[N - 1] & UPPER_MASK) | (self.mt[0] & LOWER_MASK);
            self.mt[N - 1] = self.mt[M - 1] ^ (y >> 1) ^ MAG01[(y & 1) as usize];
            self.mti = 0;
        }
        let mut y = self.mt[self.mti];
        self.mti += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c_5680;
        y ^= (y << 15) & 0xefc6_0000;
        y ^= y >> 18;
        y
    }

    /// R's `unif_rand()`: one raw MT word scaled to `[0,1)`, then `fixup()`
    /// (nudges a value that landed exactly on `0` or `1` to just inside the
    /// open interval — `runif`'s output is always in `(0,1)`, never the
    /// closed endpoints).
    pub fn unif_rand(&mut self) -> f64 {
        let y = self.genrand_u32();
        let x = (y as f64) * 2.328_306_436_538_696_3e-10;
        const I2_32M1: f64 = 2.328_306_437_080_797e-10;
        if x <= 0.0 {
            0.5 * I2_32M1
        } else if 1.0 - x <= 0.0 {
            1.0 - 0.5 * I2_32M1
        } else {
            x
        }
    }

    /// `n` successive `unif_rand()` draws — R's `runif(n)` (equivalently
    /// `Rcpp::runif(n)`, which dada2 itself calls).
    pub fn runif(&mut self, n: usize) -> Vec<f64> {
        (0..n).map(|_| self.unif_rand()).collect()
    }
}
