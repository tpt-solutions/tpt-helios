//! Vacuum diffraction by the angular-spectrum method (feature `space`).
//!
//! The field is transformed to its spatial spectrum, each plane wave is
//! multiplied by the free-space transfer function, and the result is
//! transformed back:
//!
//! ```text
//! E(z) = IFFT2( FFT2(E0) * exp(i * kz * z) ),   kz = sqrt(k^2 - (2 pi fx)^2 - (2 pi fy)^2)
//! ```
//!
//! Evanescent components (where the argument of the square root is negative)
//! are set to zero. This operator is unitary on the propagating components,
//! so power is conserved. It is also exact for any distance, paraxial or not.
//! Sampling imposes limits: the window must contain the diffracted light,
//! and `z` must stay below `n * dx^2 / lambda` to avoid aliasing in the
//! transfer function. The validation tests respect both.

use tpt_helios_core::{HeliosError, Result};

use crate::{fft2, Complex, Field2D};

/// Propagates `field` in place by distance `z_m` through vacuum at `wavelength_m`.
///
/// Negative `z_m` propagates backwards. Returns an error for a non-positive or
/// non-finite wavelength, or a non-finite distance.
pub fn angular_spectrum(field: &mut Field2D, wavelength_m: f64, z_m: f64) -> Result<()> {
    if !(wavelength_m.is_finite() && wavelength_m > 0.0) {
        return Err(HeliosError::InvalidGeometry {
            reason: format!("wavelength must be finite and > 0, got {wavelength_m}"),
        });
    }
    if !z_m.is_finite() {
        return Err(HeliosError::InvalidGeometry {
            reason: format!("propagation distance must be finite, got {z_m}"),
        });
    }

    let n = field.n();
    let side = field.side_length();
    let k = 2.0 * std::f64::consts::PI / wavelength_m;
    let two_pi_sq = (2.0 * std::f64::consts::PI).powi(2);

    let mut spectrum = field.data().to_vec();
    fft2(&mut spectrum, n, false);

    for iy in 0..n {
        let fy = signed_frequency(iy, n) / side;
        for ix in 0..n {
            let fx = signed_frequency(ix, n) / side;
            let arg = k * k - two_pi_sq * (fx * fx + fy * fy);
            let transfer = if arg > 0.0 {
                let phase = z_m * arg.sqrt();
                Complex::new(phase.cos(), phase.sin())
            } else {
                Complex::new(0.0, 0.0)
            };
            spectrum[iy * n + ix] *= transfer;
        }
    }

    fft2(&mut spectrum, n, true);
    field.data_mut().copy_from_slice(&spectrum);
    Ok(())
}

/// Signed frequency index for FFT bin `i` of `n`: bins above `n/2` wrap to negative.
fn signed_frequency(i: usize, n: usize) -> f64 {
    let m = if i < n / 2 {
        i as i64
    } else {
        i as i64 - n as i64
    };
    #[allow(clippy::cast_precision_loss)]
    let f = m as f64;
    f
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    /// Shared geometry for the Gaussian tests. Sampling satisfies
    /// `z < n dx^2 / lambda`: 2048 * (10 um)^2 / (1 um) = 0.205 m, and z = 0.126 m.
    const LAMBDA: f64 = 1.0e-6;
    const N: usize = 2048;

    /// Second-moment beam radius `w = sqrt(2 <r^2>)` of an intensity profile.
    /// For `I ~ exp(-2 r^2 / w^2)` this recovers the 1/e^2 radius `w`.
    fn second_moment_radius(field: &Field2D) -> f64 {
        let n = field.n();
        let mut total = 0.0;
        let mut moment = 0.0;
        for (idx, inten) in field.intensity().into_iter().enumerate() {
            let (iy, ix) = (idx / n, idx % n);
            let (x, y) = (field.coord(ix), field.coord(iy));
            total += inten;
            moment += inten * (x * x + y * y);
        }
        (2.0 * moment / total).sqrt()
    }

    #[test]
    fn gaussian_beam_width_follows_rayleigh_law() {
        // w(z) = w0 * sqrt(1 + (z / zR)^2),  zR = pi w0^2 / lambda.
        let w0 = 2.0e-4;
        let z_rayleigh = PI * w0 * w0 / LAMBDA; // 0.1257 m
        let z = z_rayleigh;
        let expected = w0 * (1.0 + (z / z_rayleigh).powi(2)).sqrt();

        let mut field = Field2D::gaussian(N, 1.0e-5, w0).unwrap();
        angular_spectrum(&mut field, LAMBDA, z).unwrap();
        let measured = second_moment_radius(&field);

        let rel = (measured - expected).abs() / expected;
        assert!(
            rel < 1.0e-3,
            "beam radius {measured:.6e} m, expected {expected:.6e} m, relative error {rel:.2e}"
        );
    }

    #[test]
    fn propagation_conserves_power() {
        let mut field = Field2D::gaussian(N, 1.0e-5, 2.0e-4).unwrap();
        let before = field.power();
        angular_spectrum(&mut field, LAMBDA, 0.1).unwrap();
        let after = field.power();
        let rel = (after - before).abs() / before;
        assert!(rel < 1.0e-9, "power changed by relative {rel:.2e}");
    }

    #[test]
    fn zero_distance_is_identity() {
        let mut field = Field2D::gaussian(64, 1.0e-5, 1.0e-4).unwrap();
        let original = field.clone();
        angular_spectrum(&mut field, LAMBDA, 0.0).unwrap();
        for (a, b) in field.data().iter().zip(original.data()) {
            assert!((a - b).norm() < 1e-12);
        }
    }

    #[test]
    fn propagating_forward_then_back_recovers_the_field() {
        let mut field = Field2D::gaussian(256, 1.0e-5, 4.0e-4).unwrap();
        let original = field.clone();
        angular_spectrum(&mut field, LAMBDA, 0.02).unwrap();
        angular_spectrum(&mut field, LAMBDA, -0.02).unwrap();
        for (a, b) in field.data().iter().zip(original.data()) {
            assert!((a - b).norm() < 1e-9);
        }
    }

    #[test]
    fn invalid_arguments_are_rejected() {
        let mut field = Field2D::gaussian(16, 1.0e-5, 1.0e-4).unwrap();
        assert!(angular_spectrum(&mut field, 0.0, 1.0).is_err());
        assert!(angular_spectrum(&mut field, LAMBDA, f64::NAN).is_err());
    }

    /// Bessel function J1 by the periodic trapezoid rule on
    /// `J1(x) = (1/2pi) * integral_0^{2pi} cos(t - x sin t) dt`. For a smooth
    /// periodic integrand this converges spectrally, so 4096 points is enough.
    fn bessel_j1(x: f64) -> f64 {
        let m = 4096;
        let mut sum = 0.0;
        for k in 0..m {
            let t = 2.0 * PI * k as f64 / m as f64;
            sum += (t - x * t.sin()).cos();
        }
        sum / m as f64
    }

    /// Airy intensity `[2 J1(v) / v]^2` normalised to 1 at the centre.
    fn airy(v: f64) -> f64 {
        if v.abs() < 1e-12 {
            1.0
        } else {
            (2.0 * bessel_j1(v) / v).powi(2)
        }
    }

    /// Vacuum diffraction of a uniform circular aperture against the Airy pattern.
    ///
    /// Geometry: D = 1 mm, lambda = 1 um, z = 4 m. Then z = 4 D^2 / lambda, so
    /// the Fresnel number a^2 / (lambda z) = 1/16. That is the Fraunhofer
    /// regime, where the Airy pattern holds. Sampling uses dx = D/16, so
    /// n dx^2 / lambda = 8 m, which keeps z below the aliasing limit.
    ///
    /// Tolerances, fixed before the run:
    /// - first-null position within 2 % of `1.2197 lambda z / D`;
    /// - maximum absolute error of the normalised on-axis profile within
    ///   `|x| <= 3 x1` at most 0.05 of peak intensity.
    #[test]
    fn circular_aperture_matches_airy_pattern() {
        let d = 1.0e-3;
        let a = d / 2.0;
        let z = 4.0;
        let dx = d / 16.0;
        let k = 2.0 * PI / LAMBDA;

        let mut field = Field2D::circular_aperture(N, dx, a).unwrap();
        angular_spectrum(&mut field, LAMBDA, z).unwrap();

        // On-axis row through the centre, normalised to the peak.
        let centre_row = N / 2;
        let row: Vec<f64> = (0..N)
            .map(|ix| field.data()[centre_row * N + ix].norm_sqr())
            .collect();
        let peak = row[N / 2];
        let profile: Vec<(f64, f64)> = (0..N).map(|ix| (field.coord(ix), row[ix] / peak)).collect();

        // Analytic first null: v1 = 3.8317 (first zero of J1), x1 = v1 z / (k a).
        let v1 = 3.831_705_97;
        let x1 = v1 * z / (k * a);

        // Measured first null: the first local minimum moving outwards from
        // the centre. The global minimum in the window would be the second
        // null, which is deeper on the sampled grid, so it is the wrong target.
        let (x_null, _) = profile[N / 2..]
            .windows(3)
            .find_map(|w| (w[1].1 <= w[0].1 && w[1].1 < w[2].1).then_some(w[1]))
            .expect("profile must contain a first minimum");
        let null_err = (x_null - x1).abs() / x1;
        assert!(
            null_err < 0.02,
            "first null at {x_null:.6e} m, expected {x1:.6e} m (relative error {null_err:.3})"
        );

        // Profile error over |x| <= 3 x1.
        let mut max_err: f64 = 0.0;
        for (x, measured) in &profile {
            if x.abs() <= 3.0 * x1 {
                let v = k * a * x.abs() / z;
                max_err = max_err.max((measured - airy(v)).abs());
            }
        }
        assert!(
            max_err < 0.05,
            "max profile error {max_err:.4} exceeds 0.05 of peak"
        );
    }
}
