//! Tunable lens: a quadratic phase profile applied at the aperture (Milestone 1.4).
//!
//! A thin lens of focal length `f` adds the phase `-k r^2 / (2 f)` to the field
//! at the aperture, where `k = 2 pi / lambda`. Changing `f` changes where the
//! beam focuses. Applying a new phase profile is the only change needed to
//! move the focal point.
//!
//! [`axial_amplitude`] evaluates the on-axis Fresnel integral directly, as a
//! sum over the aperture samples. It needs no FFT, so it can reach focal
//! distances of kilometres, where the angular-spectrum grid would alias.

use tpt_helios_core::{HeliosError, Result};

use crate::{Complex, Field2D};

/// Applies a thin-lens phase `-k r^2 / (2 f)` to `field`, in place.
///
/// `focal_m` must be finite and non-zero. A negative value gives a diverging lens.
pub fn apply_lens(field: &mut Field2D, focal_m: f64, wavelength_m: f64) -> Result<()> {
    check_positive("wavelength_m", wavelength_m)?;
    if !(focal_m.is_finite() && focal_m != 0.0) {
        return Err(HeliosError::InvalidGeometry {
            reason: format!("focal length must be finite and non-zero, got {focal_m}"),
        });
    }
    let k = 2.0 * std::f64::consts::PI / wavelength_m;
    let n = field.n();
    let phase: Vec<f64> = (0..n * n)
        .map(|idx| {
            let r2 = radius_sq(field, idx / n, idx % n);
            -k * r2 / (2.0 * focal_m)
        })
        .collect();
    field.apply_phase(&phase);
    Ok(())
}

/// On-axis Fresnel amplitude at distance `z_m` from the aperture field:
/// `E(0, z) = sum_x A(x) * exp(i k |x|^2 / (2 z))`, summed over samples and
/// scaled by the area element `dx^2`. Only the intensity is physically
/// meaningful, so the overall prefactor is dropped.
///
/// Requires `z_m` finite and non-zero. The per-sample phase must stay below
/// about pi, which holds for the geometries used in the tests.
pub fn axial_amplitude(field: &Field2D, wavelength_m: f64, z_m: f64) -> Result<Complex<f64>> {
    check_positive("wavelength_m", wavelength_m)?;
    if !(z_m.is_finite() && z_m != 0.0) {
        return Err(HeliosError::InvalidGeometry {
            reason: format!("observation distance must be finite and non-zero, got {z_m}"),
        });
    }
    let k = 2.0 * std::f64::consts::PI / wavelength_m;
    let n = field.n();
    let mut sum = Complex::new(0.0, 0.0);
    for iy in 0..n {
        for ix in 0..n {
            let a = field.data()[iy * n + ix];
            if a.norm_sqr() == 0.0 {
                continue;
            }
            let r2 = radius_sq(field, iy, ix);
            let phase = k * r2 / (2.0 * z_m);
            sum += a * Complex::new(phase.cos(), phase.sin());
        }
    }
    Ok(sum * field.dx() * field.dx())
}

/// On-axis intensity `|E(0, z)|^2` at distance `z_m`. See [`axial_amplitude`].
pub fn axial_intensity(field: &Field2D, wavelength_m: f64, z_m: f64) -> Result<f64> {
    Ok(axial_amplitude(field, wavelength_m, z_m)?.norm_sqr())
}

fn radius_sq(field: &Field2D, iy: usize, ix: usize) -> f64 {
    let x = field.coord(ix);
    let y = field.coord(iy);
    x * x + y * y
}

fn check_positive(name: &str, value: f64) -> Result<()> {
    if value.is_finite() && value > 0.0 {
        Ok(())
    } else {
        Err(HeliosError::InvalidGeometry {
            reason: format!("{name} must be finite and > 0, got {value}"),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const LAMBDA: f64 = 1.064e-6;

    #[test]
    fn lens_phase_is_quadratic_and_negative_for_positive_focal_length() {
        let mut f = Field2D::circular_aperture(9, 1.0e-3, 1.0).unwrap();
        apply_lens(&mut f, 100.0, LAMBDA).unwrap();
        let k = 2.0 * std::f64::consts::PI / LAMBDA;
        // Centre sample is at index (4, 4), where r = 0.
        let centre = f.data()[4 * 9 + 4];
        assert!((centre.arg()).abs() < 1e-12);
        // Sample at x = 2 dx has r^2 = 4e-6 m^2; expected phase -k r^2 / (2 f).
        let sample = f.data()[4 * 9 + 6];
        let expected = -k * 4.0e-6 / 200.0;
        let wrapped = (sample.arg() - expected).rem_euclid(2.0 * std::f64::consts::PI);
        assert!(wrapped.min(2.0 * std::f64::consts::PI - wrapped) < 1e-9);
    }

    #[test]
    fn zero_focal_length_is_rejected() {
        let mut f = Field2D::circular_aperture(8, 1.0e-3, 1.0e-3).unwrap();
        assert!(apply_lens(&mut f, 0.0, LAMBDA).is_err());
    }
}
