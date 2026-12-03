//! Determinism harness (spec section 2.2).
//!
//! The same seed and initial conditions must give bitwise-identical output
//! across runs. These tests compare `f64::to_bits`, not approximate equality,
//! so any change in evaluation order or in the RNG shows up as a failure.

use tpt_helios_core::{Grid3, SeededRng, SimClock, StateVector};

/// A toy explicit diffusion sweep over a grid, with seeded random sources.
/// It stands in for a solver step: it reads the state, writes it, and uses
/// only the clock and the RNG as inputs.
fn run(seed: u64, steps: u32) -> Vec<u64> {
    let mut rng = SeededRng::new(seed);
    let mut clock = SimClock::new(1.0e-4).expect("valid dt");
    let mut grid = Grid3::new([8, 8, 8], [1.0e-2; 3], 0.0).expect("valid grid");

    for _ in 0..steps {
        // Seeded source term at a seeded cell.
        let i = (rng.next_u64() % 8) as usize;
        let j = (rng.next_u64() % 8) as usize;
        let k = (rng.next_u64() % 8) as usize;
        let amp = rng.next_f64();
        let t = clock.time();
        let idx = grid.index(i, j, k);
        grid.as_mut_slice()[idx] += amp * t.sin().abs();

        // Explicit diffusion over the flat buffer, in a fixed order.
        let src = grid.as_slice().to_vec();
        let dst = grid.as_mut_slice();
        for (n, cell) in dst.iter_mut().enumerate() {
            let left = if n > 0 { src[n - 1] } else { src[n] };
            let right = if n + 1 < src.len() {
                src[n + 1]
            } else {
                src[n]
            };
            *cell = src[n] + 0.1 * (left - 2.0 * src[n] + right);
        }
        clock.tick();
    }
    grid.as_slice().iter().map(|v| v.to_bits()).collect()
}

#[test]
fn same_seed_gives_bitwise_identical_output() {
    let a = run(12345, 200);
    let b = run(12345, 200);
    assert_eq!(a, b);
}

#[test]
fn different_seed_gives_different_output() {
    assert_ne!(run(1, 50), run(2, 50));
}

#[test]
fn repeated_runs_in_one_process_match() {
    // Runs back to back in one process must not share hidden state.
    let first = run(99, 100);
    let _interleaved = run(7, 100);
    let second = run(99, 100);
    assert_eq!(first, second);
}
