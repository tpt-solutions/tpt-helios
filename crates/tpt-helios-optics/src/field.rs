//! Square complex optical field.

use tpt_helios_core::{HeliosError, Result};

use crate::Complex;

/// A square `n x n` complex field sampled on a grid of spacing `dx` metres.
///
/// The buffer is row-major: `data[iy * n + ix]`. Index `i` maps to the
/// coordinate `(i - n/2) * dx`, so the optical axis sits at index `n/2`.
#[derive(Debug, Clone, PartialEq)]
pub struct Field2D {
    n: usize,
    dx: f64,
    data: Vec<Complex<f64>>,
}

impl Field2D {
    /// Zero field of `n x n` samples at spacing `dx` metres.
    pub fn new(n: usize, dx: f64) -> Result<Self> {
        if n == 0 {
            return Err(HeliosError::InvalidGeometry {
                reason: "field size must be >= 1".to_string(),
            });
        }
        if !(dx.is_finite() && dx > 0.0) {
            return Err(HeliosError::InvalidGeometry {
                reason: format!("sample spacing must be finite and > 0, got {dx}"),
            });
        }
        Ok(Self {
            n,
            dx,
            data: vec![Complex::new(0.0, 0.0); n * n],
        })
    }

    /// Gaussian beam with amplitude `exp(-r^2 / w0^2)`, centred on the axis.
    ///
    /// `waist_m` is `w0`, the 1/e^2 radius of the intensity `exp(-2 r^2 / w0^2)`.
    pub fn gaussian(n: usize, dx: f64, waist_m: f64) -> Result<Self> {
        if !(waist_m.is_finite() && waist_m > 0.0) {
            return Err(HeliosError::InvalidGeometry {
                reason: format!("beam waist must be finite and > 0, got {waist_m}"),
            });
        }
        let mut field = Self::new(n, dx)?;
        let w2 = waist_m * waist_m;
        field.fill_with(|x, y| {
            let r2 = x * x + y * y;
            Complex::new((-r2 / w2).exp(), 0.0)
        });
        Ok(field)
    }

    /// Uniform circular aperture of `radius_m`: amplitude 1 inside, 0 outside.
    pub fn circular_aperture(n: usize, dx: f64, radius_m: f64) -> Result<Self> {
        if !(radius_m.is_finite() && radius_m > 0.0) {
            return Err(HeliosError::InvalidGeometry {
                reason: format!("aperture radius must be finite and > 0, got {radius_m}"),
            });
        }
        let mut field = Self::new(n, dx)?;
        let r2 = radius_m * radius_m;
        field.fill_with(|x, y| {
            let inside = x * x + y * y <= r2;
            Complex::new(if inside { 1.0 } else { 0.0 }, 0.0)
        });
        Ok(field)
    }

    /// Samples per side.
    #[must_use]
    pub const fn n(&self) -> usize {
        self.n
    }

    /// Sample spacing in metres.
    #[must_use]
    pub const fn dx(&self) -> f64 {
        self.dx
    }

    /// Physical side length of the window, `n * dx`, in metres.
    #[must_use]
    pub fn side_length(&self) -> f64 {
        #[allow(clippy::cast_precision_loss)]
        let n = self.n as f64;
        n * self.dx
    }

    /// Row-major sample buffer.
    #[must_use]
    pub fn data(&self) -> &[Complex<f64>] {
        &self.data
    }

    /// Mutable row-major sample buffer.
    pub fn data_mut(&mut self) -> &mut [Complex<f64>] {
        &mut self.data
    }

    /// Coordinate in metres of sample index `i`.
    #[must_use]
    pub fn coord(&self, i: usize) -> f64 {
        #[allow(clippy::cast_precision_loss)]
        let offset = i as f64 - (self.n / 2) as f64;
        offset * self.dx
    }

    /// Intensity `|E|^2` per sample, row-major.
    #[must_use]
    pub fn intensity(&self) -> Vec<f64> {
        self.data.iter().map(|e| e.norm_sqr()).collect()
    }

    /// Total power `sum |E|^2 * dx^2`, in the field's units.
    #[must_use]
    pub fn power(&self) -> f64 {
        self.data.iter().map(|e| e.norm_sqr()).sum::<f64>() * self.dx * self.dx
    }

    /// Multiplies each sample by `exp(i * phase)`. `phase` is row-major,
    /// one value per sample. Panics if the length differs from `n * n`.
    pub fn apply_phase(&mut self, phase: &[f64]) {
        assert_eq!(
            phase.len(),
            self.data.len(),
            "phase screen must match the field size"
        );
        for (e, p) in self.data.iter_mut().zip(phase) {
            *e *= Complex::new(p.cos(), p.sin());
        }
    }

    /// Phase at each sample, `arg(E)`, row-major.
    #[must_use]
    pub fn phase(&self) -> Vec<f64> {
        self.data.iter().map(|e| e.arg()).collect()
    }

    fn fill_with(&mut self, mut f: impl FnMut(f64, f64) -> Complex<f64>) {
        for iy in 0..self.n {
            let y = self.coord(iy);
            for ix in 0..self.n {
                let x = self.coord(ix);
                self.data[iy * self.n + ix] = f(x, y);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gaussian_peaks_on_axis() {
        let f = Field2D::gaussian(33, 1.0e-3, 5.0e-3).unwrap();
        let centre = f.intensity()[16 * 33 + 16];
        assert!((centre - 1.0).abs() < 1e-12);
    }

    #[test]
    fn aperture_counts_samples_inside_radius() {
        let f = Field2D::circular_aperture(64, 1.0, 10.0).unwrap();
        let inside = f.intensity().iter().filter(|v| **v > 0.5).count();
        // Area of a radius-10 disc is ~314 samples; allow lattice error.
        assert!((inside as f64 - 314.0).abs() < 10.0, "got {inside}");
    }

    #[test]
    fn invalid_geometry_is_rejected() {
        assert!(Field2D::new(0, 1.0).is_err());
        assert!(Field2D::new(8, 0.0).is_err());
        assert!(Field2D::gaussian(8, 1.0, -1.0).is_err());
        assert!(Field2D::circular_aperture(8, 1.0, 0.0).is_err());
    }
}
