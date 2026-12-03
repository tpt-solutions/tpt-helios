//! Kolmogorov phase screens for Earth mode (Milestone 2.1).
//!
//! The screen is generated in the Fourier domain. The phase power spectral
//! density is `Phi(f) = 0.023 r0^(-5/3) f^(-11/3)` with `f` in cycles per metre
//! (Schmidt). Complex Gaussian coefficients with that variance are inverse
//! transformed. Output is deterministic for a given seed, because the
//! generator is `SeededRng` and the coefficients are visited in a fixed order.
//!
//! A plain FFT screen omits frequencies below `1/L`. The spectrum is singular
//! there, and those omitted modes carry a large part of the structure function,
//! so the plain FFT screen is short even at small separations. The screen is
//! corrected with three subharmonic levels (Lane, Glindemann and Roddier, 1992):
//! each level adds the 8 nearest low-frequency lattice points, at spacing `1/(3^p L)`.

use tpt_helios_core::{HeliosError, Result, SeededRng};

use crate::{fft2, Complex};

/// Generates an `n x n` Kolmogorov phase screen in radians, spacing `dx` metres,
/// with Fried parameter `r0` metres at the operating wavelength.
pub fn kolmogorov_phase_screen(n: usize, dx: f64, r0: f64, seed: u64) -> Result<Vec<f64>> {
    if n < 2 || !n.is_power_of_two() {
        return Err(HeliosError::InvalidGeometry {
            reason: format!("screen size must be a power of two >= 2, got {n}"),
        });
    }
    if !(dx.is_finite() && dx > 0.0 && r0.is_finite() && r0 > 0.0) {
        return Err(HeliosError::InvalidGeometry {
            reason: format!("dx and r0 must be finite and > 0, got dx = {dx}, r0 = {r0}"),
        });
    }
    let side = n as f64 * dx;
    let df = 1.0 / side;
    let prefactor = 0.023 * r0.powf(-5.0 / 3.0);
    let mut rng = SeededRng::new(seed);
    let mut spec = vec![Complex::new(0.0, 0.0); n * n];

    for iy in 0..n {
        let fy = signed(iy, n) * df;
        for ix in 0..n {
            if ix == 0 && iy == 0 {
                continue; // piston term is undefined in the spectrum; leave it zero
            }
            let fx = signed(ix, n) * df;
            let f = (fx * fx + fy * fy).sqrt();
            // Phi(f) = prefactor * f^(-11/3); amplitude has the square root.
            let amp = (prefactor * f.powf(-11.0 / 3.0)).sqrt() * df;
            let (a, b) = gaussian_pair(&mut rng);
            spec[iy * n + ix] = Complex::new(a, b) * amp;
        }
    }

    // The inverse is normalised by 1/n^2, so multiply back to get the plain sum.
    fft2(&mut spec, n, true);
    let scale = (n * n) as f64;
    let mut screen: Vec<f64> = spec.iter().map(|c| c.re * scale).collect();
    add_subharmonics(&mut screen, n, dx, r0, &mut rng);
    Ok(screen)
}

/// Adds three subharmonic levels, each with the 8 nearest low-frequency points.
fn add_subharmonics(screen: &mut [f64], n: usize, dx: f64, r0: f64, rng: &mut SeededRng) {
    let df = 1.0 / (n as f64 * dx);
    let prefactor = 0.023 * r0.powf(-5.0 / 3.0);
    for level in 1..=3u32 {
        let dfp = df / 3f64.powi(level as i32);
        for my in -1i64..=1 {
            for mx in -1i64..=1 {
                if mx == 0 && my == 0 {
                    continue;
                }
                let fx = mx as f64 * dfp;
                let fy = my as f64 * dfp;
                let f = (fx * fx + fy * fy).sqrt();
                let amp = (prefactor * f.powf(-11.0 / 3.0)).sqrt() * dfp;
                let (a, b) = gaussian_pair(rng);
                for iy in 0..n {
                    let y = iy as f64 * dx;
                    for ix in 0..n {
                        let x = ix as f64 * dx;
                        let theta = 2.0 * std::f64::consts::PI * (fx * x + fy * y);
                        screen[iy * n + ix] += amp * (a * theta.cos() - b * theta.sin());
                    }
                }
            }
        }
    }
}

/// Two independent standard normal deviates from the uniform generator, by Box-Muller.
fn gaussian_pair(rng: &mut SeededRng) -> (f64, f64) {
    let u1 = rng.next_f64().max(f64::MIN_POSITIVE);
    let u2 = rng.next_f64();
    let r = (-2.0 * u1.ln()).sqrt();
    let theta = 2.0 * std::f64::consts::PI * u2;
    (r * theta.cos(), r * theta.sin())
}

fn signed(i: usize, n: usize) -> f64 {
    let m = if i < n / 2 { i as i64 } else { i as i64 - n as i64 };
    #[allow(clippy::cast_precision_loss)]
    let f = m as f64;
    f
}

/// Phase structure function `D(r) = 6.88 (r / r0)^(5/3)` (Kolmogorov, inertial range).
#[must_use]
pub fn kolmogorov_structure_function(r: f64, r0: f64) -> f64 {
    6.88 * (r / r0).powf(5.0 / 3.0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn same_seed_gives_identical_screen() {
        let a = kolmogorov_phase_screen(64, 0.01, 0.1, 5).unwrap();
        let b = kolmogorov_phase_screen(64, 0.01, 0.1, 5).unwrap();
        assert_eq!(a, b);
    }

    #[test]
    fn different_seeds_differ() {
        let a = kolmogorov_phase_screen(64, 0.01, 0.1, 1).unwrap();
        let b = kolmogorov_phase_screen(64, 0.01, 0.1, 2).unwrap();
        assert_ne!(a, b);
    }

    #[test]
    fn non_power_of_two_is_rejected() {
        assert!(kolmogorov_phase_screen(100, 0.01, 0.1, 1).is_err());
    }

    /// Ensemble structure function against the Kolmogorov law.
    ///
    /// n = 512, dx = 5 mm, so L = 2.56 m, and r0 = 0.1 m. Lags run from 4 cm
    /// to L/8. At coarser spacing, Nyquist (1/2dx) truncates the spectrum that
    /// carries the small-lag variance: with dx = 1 cm the measured D(4 cm) was
    /// 29 % low. Averaged over 8 seeds and all horizontal and vertical shifts,
    /// D(r) must match the law within 15 %. The tolerance is fixed before the run.
    #[test]
    fn structure_function_follows_kolmogorov_law() {
        let n = 512;
        let dx = 0.005;
        let r0 = 0.1;
        let side = n as f64 * dx;
        let lags_m: Vec<usize> = vec![8, 16, 32, 64]; // 4 cm .. 32 cm = L/8
        let mut sums = vec![0.0f64; lags_m.len()];
        let mut counts = vec![0usize; lags_m.len()];
        for seed in 0..8u64 {
            let screen = kolmogorov_phase_screen(n, dx, r0, seed).unwrap();
            for (li, &lag) in lags_m.iter().enumerate() {
                // Subharmonics make the screen non-periodic, so differences must not wrap.
                for iy in (0..n - lag).step_by(16) {
                    for ix in 0..n - lag {
                        let a = screen[iy * n + ix];
                        let bx = screen[iy * n + ix + lag];
                        let by = screen[(iy + lag) * n + ix];
                        sums[li] += (a - bx).powi(2) + (a - by).powi(2);
                        counts[li] += 2;
                    }
                }
            }
        }
        for (li, &lag) in lags_m.iter().enumerate() {
            let measured = sums[li] / counts[li] as f64;
            let r = lag as f64 * dx;
            let expected = kolmogorov_structure_function(r, r0);
            let rel = (measured - expected).abs() / expected;
            assert!(rel < 0.15, "lag {r:.3} m: measured {measured:.3}, expected {expected:.3} (rel {rel:.3}, L = {side} m)");
        }
    }
}
