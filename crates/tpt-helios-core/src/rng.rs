//! Seeded pseudo-random number generator with a fixed, documented algorithm.
//!
//! The generator is xoshiro256** (Blackman and Vigna, public domain). Its
//! 256-bit state is initialised from a 64-bit seed with SplitMix64, as the
//! xoshiro authors recommend. The algorithm is written out here rather than
//! taken from an external crate. Bitwise reproducibility depends on it, and
//! a dependency upgrade must not be able to change its output.

/// Deterministic RNG. The same seed always gives the same sequence.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SeededRng {
    state: [u64; 4],
}

impl SeededRng {
    /// Creates a generator from a 64-bit seed.
    #[must_use]
    pub fn new(seed: u64) -> Self {
        let mut sm = SplitMix64 { state: seed };
        let state = [sm.next(), sm.next(), sm.next(), sm.next()];
        // The all-zero state is a fixed point of xoshiro. SplitMix64 cannot
        // produce four zeros in a row from any seed, but guard anyway.
        debug_assert!(state.iter().any(|&w| w != 0));
        Self { state }
    }

    /// Next 64 uniformly distributed bits.
    pub fn next_u64(&mut self) -> u64 {
        let s = &mut self.state;
        let result = s[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = s[1] << 17;
        s[2] ^= s[0];
        s[3] ^= s[1];
        s[1] ^= s[2];
        s[0] ^= s[3];
        s[2] ^= t;
        s[3] = s[3].rotate_left(45);
        result
    }

    /// Uniform sample in `[0, 1)`, built from the top 53 bits.
    pub fn next_f64(&mut self) -> f64 {
        // 2^-53 scales a 53-bit integer exactly onto [0, 1).
        #[allow(clippy::cast_precision_loss)]
        let v = (self.next_u64() >> 11) as f64;
        v * (1.0 / (1u64 << 53) as f64)
    }
}

/// SplitMix64, used only to expand a seed into xoshiro state.
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn next(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn same_seed_same_sequence() {
        let mut a = SeededRng::new(42);
        let mut b = SeededRng::new(42);
        for _ in 0..10_000 {
            assert_eq!(a.next_u64(), b.next_u64());
        }
    }

    #[test]
    fn different_seeds_diverge() {
        let mut a = SeededRng::new(1);
        let mut b = SeededRng::new(2);
        assert_ne!(a.next_u64(), b.next_u64());
    }

    /// Known-answer test. Pins the algorithm: if this changes, every stored
    /// deterministic result changes with it.
    #[test]
    fn known_answer_for_seed_zero() {
        let mut rng = SeededRng::new(0);
        let first: Vec<u64> = (0..3).map(|_| rng.next_u64()).collect();
        assert_eq!(first, KAT_SEED_0);
    }

    /// Filled in from the first run of this implementation, then frozen.
    const KAT_SEED_0: [u64; 3] = [
        0x99EC_5F36_CB75_F2B4,
        0xBF6E_1F78_4956_452A,
        0x1A5F_849D_4933_E6E0,
    ];

    #[test]
    fn f64_samples_are_in_unit_interval() {
        let mut rng = SeededRng::new(7);
        for _ in 0..100_000 {
            let x = rng.next_f64();
            assert!((0.0..1.0).contains(&x));
        }
    }
}
