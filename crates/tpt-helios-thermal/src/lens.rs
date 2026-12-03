//! Thermal lens (Milestone 1.3).
//!
//! A temperature rise `dT(x, y)` in a solid gain medium changes the refractive
//! index by `dn = (dn/dT) * dT`. A beam crossing a rod of length `L` picks up
//! the optical phase `phi = k * L * dn`, where `k = 2 pi / lambda`. That phase
//! is the lens. For a parabolic temperature profile it is a parabolic lens.
//!
//! Sign: for a solid rod `dn/dT > 0`, so the hot centre has the higher index
//! and the rod focuses. Air has `dn/dT < 0`, so thermal blooming defocuses
//! there. That is the Earth-mode case, Phase 2.3.
//!
//! The temperature grid is usually coarser than the optical grid. The phase is
//! bilinearly interpolated from the temperature cells.

use tpt_helios_core::{Grid3, HeliosError, Result, StateVector};

/// Parameters that turn a temperature field into an optical phase screen.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ThermalLens {
    /// Refractive index temperature coefficient, per kelvin. Nd:YAG is about 7e-6 to 9e-6.
    pub dn_dt_per_k: f64,
    /// Optical path length through the gain medium, in metres.
    pub rod_length_m: f64,
    /// Vacuum wavelength, in metres.
    pub wavelength_m: f64,
}

impl ThermalLens {
    /// Checks that every parameter is finite and non-zero.
    pub fn validate(&self) -> Result<()> {
        if !self.dn_dt_per_k.is_finite() {
            return Err(invalid("dn/dT must be finite"));
        }
        if !(self.rod_length_m.is_finite() && self.rod_length_m > 0.0) {
            return Err(invalid("rod length must be finite and > 0"));
        }
        if !(self.wavelength_m.is_finite() && self.wavelength_m > 0.0) {
            return Err(invalid("wavelength must be finite and > 0"));
        }
        Ok(())
    }

    /// Refractive index change `dn = (dn/dT) * dT` at each temperature cell, row-major.
    #[must_use]
    pub fn index_change(&self, temp_rise_k: &Grid3) -> Vec<f64> {
        temp_rise_k
            .as_slice()
            .iter()
            .map(|dt| self.dn_dt_per_k * dt)
            .collect()
    }

    /// Optical phase `k * L * dn` on an optical grid of `n_out` samples per side,
    /// spacing `dx_out` metres, centred on index `n_out / 2`, the same
    /// convention as `Field2D`.
    ///
    /// Sampling is bilinear over the temperature cells. The temperature grid
    /// must be square with `nz = 1`, and its physical extent should cover the
    /// optical window. Outside the temperature grid, the phase is clamped to
    /// the nearest edge cell.
    pub fn phase_on_field(
        &self,
        temp_rise_k: &Grid3,
        n_out: usize,
        dx_out: f64,
    ) -> Result<Vec<f64>> {
        self.validate()?;
        let [nt, mt, zt] = temp_rise_k.dims();
        if zt != 1 || nt != mt || nt < 2 {
            return Err(invalid(
                "temperature grid must be square, >= 2 cells per side, with nz = 1",
            ));
        }
        if !(dx_out.is_finite() && dx_out > 0.0) {
            return Err(invalid("output spacing must be finite and > 0"));
        }
        let dx_t = temp_rise_k.spacing()[0];
        let k = 2.0 * std::f64::consts::PI / self.wavelength_m;
        let scale = k * self.rod_length_m * self.dn_dt_per_k;
        let t = temp_rise_k.as_slice();

        let mut phase = vec![0.0; n_out * n_out];
        for iy in 0..n_out {
            let y = coord(iy, n_out, dx_out);
            for ix in 0..n_out {
                let x = coord(ix, n_out, dx_out);
                // Fractional temperature-grid index. The axis of an even-sized
                // grid lies midway between cells (nt - 1) / 2, the symmetry
                // centre of the solver's domain. Using nt / 2 would shift the
                // axis by half a cell and add a spurious linear phase term.
                let fx = (x / dx_t + (nt as f64 - 1.0) / 2.0).clamp(0.0, (nt - 1) as f64);
                let fy = (y / dx_t + (nt as f64 - 1.0) / 2.0).clamp(0.0, (nt - 1) as f64);
                phase[iy * n_out + ix] = scale * bilinear(t, nt, fx, fy);
            }
        }
        Ok(phase)
    }
}

fn coord(i: usize, n: usize, dx: f64) -> f64 {
    #[allow(clippy::cast_precision_loss)]
    let offset = i as f64 - (n / 2) as f64;
    offset * dx
}

/// Bilinear interpolation of a row-major `n x n` field at fractional index `(fx, fy)`.
/// Row index is `y`, column index is `x`, matching the `Grid3` layout with `nz = 1`.
fn bilinear(data: &[f64], n: usize, fx: f64, fy: f64) -> f64 {
    let x0 = (fx.floor() as usize).min(n - 2);
    let y0 = (fy.floor() as usize).min(n - 2);
    let tx = fx - x0 as f64;
    let ty = fy - y0 as f64;
    let at = |x: usize, y: usize| data[x * n + y];
    let top = at(x0, y0) * (1.0 - tx) + at(x0 + 1, y0) * tx;
    let bottom = at(x0, y0 + 1) * (1.0 - tx) + at(x0 + 1, y0 + 1) * tx;
    top * (1.0 - ty) + bottom * ty
}

fn invalid(reason: &str) -> HeliosError {
    HeliosError::InvalidGeometry {
        reason: reason.to_string(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lens() -> ThermalLens {
        ThermalLens {
            dn_dt_per_k: 1.0e-5,
            rod_length_m: 0.1,
            wavelength_m: 1.064e-6,
        }
    }

    #[test]
    fn index_change_scales_temperature() {
        let mut g = Grid3::new([2, 2, 1], [1.0; 3], 0.0).unwrap();
        g.set(1, 1, 0, 100.0);
        let dn = lens().index_change(&g);
        assert!((dn[3] - 1.0e-3).abs() < 1e-15);
        assert_eq!(dn[0], 0.0);
    }

    #[test]
    fn phase_at_centre_matches_cell_value() {
        // A 5x5 grid with 10 K at the centre cell, sampled on the same 5x5 grid.
        let mut g = Grid3::new([5, 5, 1], [1.0e-3; 3], 0.0).unwrap();
        g.set(2, 2, 0, 10.0);
        let phase = lens().phase_on_field(&g, 5, 1.0e-3).unwrap();
        let k = 2.0 * std::f64::consts::PI / 1.064e-6;
        let expected = k * 0.1 * 1.0e-5 * 10.0;
        assert!((phase[2 * 5 + 2] - expected).abs() < 1e-9);
    }

    #[test]
    fn hot_centre_gives_positive_phase_for_a_solid_rod() {
        // Parabolic profile, hot at the centre. Index rises with T, so the
        // centre phase exceeds the edge phase: a converging lens.
        let n = 33;
        let mut g = Grid3::new([n, n, 1], [1.0e-3; 3], 0.0).unwrap();
        let c = (n / 2) as f64;
        for i in 0..n {
            for j in 0..n {
                let r2 = ((i as f64 - c).powi(2) + (j as f64 - c).powi(2)) * 1.0e-6;
                g.set(i, j, 0, (10.0 * (1.0 - r2 / 0.5)).max(0.0));
            }
        }
        let phase = lens().phase_on_field(&g, n, 1.0e-3).unwrap();
        assert!(phase[(n / 2) * n + n / 2] > phase[0]);
    }

    #[test]
    fn invalid_parameters_are_rejected() {
        let bad = ThermalLens {
            rod_length_m: 0.0,
            ..lens()
        };
        let g = Grid3::new([4, 4, 1], [1.0; 3], 0.0).unwrap();
        assert!(bad.phase_on_field(&g, 4, 1.0).is_err());
    }
}
