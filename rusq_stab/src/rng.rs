//! A small, fast, portable random number generator (xoshiro256**).
//!
//! Results depend only on the seed, never on the machine or library versions,
//! so a seed reproduces the same samples everywhere.

/// A new seed from the operating system's randomness, for when the user gives none. (The
/// clock is not enough: on macOS, two calls in the same microsecond would agree.)
pub fn random_seed() -> u64 {
    use std::hash::{BuildHasher, RandomState};
    RandomState::new().hash_one(0)
}

#[derive(Clone, Debug)]
pub struct Rng {
    s: [u64; 4],
}

fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

impl Rng {
    pub fn new(seed: u64) -> Rng {
        let mut st = seed;
        Rng {
            s: [
                splitmix64(&mut st),
                splitmix64(&mut st),
                splitmix64(&mut st),
                splitmix64(&mut st),
            ],
        }
    }

    /// An independent stream for `(seed, stream)`, e.g. one per batch of shots.
    pub fn stream(seed: u64, stream: u64) -> Rng {
        let mut st = seed ^ stream.wrapping_mul(0xD1B5_4A32_D192_ED03);
        Rng::new(splitmix64(&mut st))
    }

    pub fn next_u64(&mut self) -> u64 {
        let result = self.s[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        result
    }

    /// Uniform in `[0, 1)`.
    pub fn next_f64(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 * (1.0 / (1u64 << 53) as f64)
    }

    /// Calls `f(k)` for each `k` in `0..n` independently with probability `p`.
    ///
    /// Jumps between hits with geometrically distributed gaps, so the cost is
    /// proportional to the number of hits, not to `n`.
    pub fn for_each_hit(&mut self, p: f64, n: usize, mut f: impl FnMut(usize)) {
        if p <= 0.0 || n == 0 {
            return;
        }
        if p >= 1.0 {
            (0..n).for_each(f);
            return;
        }
        let log_q = (-p).ln_1p(); // ln(1 - p), accurate for small p
        let mut k = 0usize;
        loop {
            let u = 1.0 - self.next_f64(); // (0, 1]
            let gap = (u.ln() / log_q).floor();
            if gap >= (n - k) as f64 {
                return;
            }
            k += gap as usize;
            f(k);
            k += 1;
            if k >= n {
                return;
            }
        }
    }
}
