//! Thermal blooming in air (Milestone 2.3, Earth mode only).
//!
//! Simplified transit model. Air is heated as it crosses the beam. Each parcel
//! in the beam absorbs `alpha I` per unit volume for the dwell time `tau`, so
//! `dT = alpha I tau / (rho c_p)`. Air has `dn/dT < 0`, so the heated path is a
//! diverging lens with phase `phi = k L (dn/dT) dT`.
//!
//! This is a quasi-static, one-pass model. It has no advection of the heated
//! air across the beam within a step and no feedback from the defocused beam
//! to the heating. Those need the full two-way coupling, which is still to do.
//! The model does capture the dependence on power (through `I`) and on dwell
//! (through `tau`).

use tpt_helios_core::{Environment, HeliosError, Result};

/// Air-heating parameters for transit blooming.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct TransitBlooming {
    /// Absorption coefficient of the air, 1/m.
    pub absorption_per_m: f64,
    /// Air density, kg/m^3.
    pub density_kg_m3: f64,
    /// Air specific heat at constant pressure, J/(kg K).
    pub specific_heat_j_kgk: f64,
    /// Dwell time of an air parcel in the beam, s.
    pub dwell_s: f64,
    /// Refractive index temperature coefficient of air, per kelvin (negative).
    pub dn_dt_per_k: f64,
    /// Optical path through the heated air, m.
    pub path_m: f64,
    /// Vacuum wavelength, m.
    pub wavelength_m: f64,
}

impl TransitBlooming {
    /// Standard-air values near 288 K and 1 atm, with the given absorption,
    /// dwell, and path. The heat capacity is `rho c_p` = 1.2 * 1005.
    #[must_use]
    pub fn standard_air(absorption_per_m: f64, dwell_s: f64, path_m: f64, wavelength_m: f64) -> Self {
        Self {
            absorption_per_m,
            density_kg_m3: 1.2,
            specific_heat_j_kgk: 1005.0,
            dwell_s,
            dn_dt_per_k: -9.0e-7,
            path_m,
            wavelength_m,
        }
    }

    /// Temperature rise of the air for local intensity `I` (W/m^2).
    #[must_use]
    pub fn temperature_rise(&self, intensity_w_m2: f64) -> f64 {
        self.absorption_per_m * intensity_w_m2 * self.dwell_s / (self.density_kg_m3 * self.specific_heat_j_kgk)
    }

    /// Phase screen (rad) for a row-major intensity map, one value per sample.
    pub fn phase(&self, intensity_w_m2: &[f64]) -> Result<Vec<f64>> {
        if !(self.wavelength_m.is_finite() && self.wavelength_m > 0.0) {
            return Err(HeliosError::InvalidGeometry {
                reason: "wavelength must be finite and > 0".to_string(),
            });
        }
        let k = 2.0 * std::f64::consts::PI / self.wavelength_m;
        let scale = k * self.path_m * self.dn_dt_per_k;
        Ok(intensity_w_m2
            .iter()
            .map(|&i| scale * self.temperature_rise(i))
            .collect())
    }
}

/// Blooming phase in a given environment. Space mode has no medium to heat, so it returns zeros.
pub fn blooming_phase_in(env: &Environment, model: &TransitBlooming, intensity_w_m2: &[f64]) -> Result<Vec<f64>> {
    if env.is_space() {
        return Ok(vec![0.0; intensity_w_m2.len()]);
    }
    model.phase(intensity_w_m2)
}
