//! One-dimensional transient conduction with melting (enthalpy method).
//!
//! The slab is heated on the front face (node 0) by a constant flux `q` and is
//! insulated at the back. Each node carries specific enthalpy `h` (J/kg). The
//! temperature is recovered from `h` by inverting the enthalpy-temperature
//! curve: solid below the melt temperature, a plateau at the melt temperature
//! while the latent heat is absorbed, and liquid above it.
//!
//! The explicit update is written in flux form, so energy is conserved exactly
//! by construction: the stored energy grows by `q dt` each step, up to round-off.

use tpt_helios_core::{HeliosError, Result};

/// Thermophysical properties used by the slab.
///
/// The defaults are handbook-order values for Ti-6Al-4V. They are not fitted to
/// a published heating curve, so the published-data validation in Milestone 3.1
/// is still open.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Material {
    /// Thermal conductivity, W/(m K).
    pub k: f64,
    /// Density, kg/m^3.
    pub rho: f64,
    /// Specific heat, J/(kg K). Taken as the same in solid and liquid.
    pub cp: f64,
    /// Melt temperature, K.
    pub t_melt: f64,
    /// Latent heat of fusion, J/kg. Zero disables the plateau.
    pub latent: f64,
}

impl Material {
    /// Approximate Ti-6Al-4V values: k = 6.7, rho = 4430, cp = 560, Tm = 1923 K, Lf = 2.9e5.
    #[must_use]
    pub const fn titanium_alloy() -> Self {
        Self {
            k: 6.7,
            rho: 4430.0,
            cp: 560.0,
            t_melt: 1923.0,
            latent: 2.9e5,
        }
    }

    /// Thermal diffusivity `k / (rho cp)`, m^2/s.
    #[must_use]
    pub fn diffusivity(&self) -> f64 {
        self.k / (self.rho * self.cp)
    }

    fn validate(&self) -> Result<()> {
        let positive = [self.k, self.rho, self.cp, self.t_melt]
            .iter()
            .all(|v| v.is_finite() && *v > 0.0);
        if positive && self.latent.is_finite() && self.latent >= 0.0 {
            Ok(())
        } else {
            Err(HeliosError::InvalidGeometry {
                reason: "material properties must be finite and positive (latent >= 0)".to_string(),
            })
        }
    }
}

/// A 1D slab of `n` nodes over depth `depth`, heated at the front face.
#[derive(Debug, Clone)]
pub struct Slab {
    material: Material,
    dx: f64,
    h: Vec<f64>,
    time: f64,
}

impl Slab {
    /// Creates a slab at uniform temperature `t0` (K).
    pub fn new(material: Material, n: usize, depth: f64, t0: f64) -> Result<Self> {
        material.validate()?;
        if n < 3 || !(depth.is_finite() && depth > 0.0) {
            return Err(HeliosError::InvalidGeometry {
                reason: format!("slab needs >= 3 nodes and a positive depth, got n = {n}, depth = {depth}"),
            });
        }
        let h0 = enthalpy_from_temperature(&material, t0);
        Ok(Self {
            material,
            dx: depth / n as f64,
            h: vec![h0; n],
            time: 0.0,
        })
    }

    /// Node spacing, m.
    #[must_use]
    pub const fn dx(&self) -> f64 {
        self.dx
    }

    /// Elapsed time, s.
    #[must_use]
    pub const fn time(&self) -> f64 {
        self.time
    }

    /// Temperature of node `i`, K.
    #[must_use]
    pub fn temperature(&self, i: usize) -> f64 {
        temperature_from_enthalpy(&self.material, self.h[i])
    }

    /// Melted fraction of node `i`: 0 solid, 1 liquid.
    #[must_use]
    pub fn melt_fraction(&self, i: usize) -> f64 {
        let m = &self.material;
        if m.latent == 0.0 {
            return if self.temperature(i) >= m.t_melt { 1.0 } else { 0.0 };
        }
        ((self.h[i] - m.cp * m.t_melt) / m.latent).clamp(0.0, 1.0)
    }

    /// Enthalpies of all nodes, J/kg.
    #[must_use]
    pub fn enthalpy(&self) -> &[f64] {
        &self.h
    }

    /// Stored energy per unit area above `reference` (node enthalpies, J/kg), J/m^2.
    #[must_use]
    pub fn energy_per_area(&self, reference: &[f64]) -> f64 {
        self.h
            .iter()
            .zip(reference)
            .map(|(h, h0)| self.material.rho * (h - h0) * self.dx)
            .sum()
    }

    /// Advances by `dt` seconds with front-face flux `flux_w_m2`.
    ///
    /// The explicit scheme is stable when `k dt / (rho cp dx^2) <= 1/2`, checked
    /// against the solid specific heat, the smallest effective heat capacity.
    pub fn step(&mut self, flux_w_m2: f64, dt: f64) -> Result<()> {
        if !(dt.is_finite() && dt > 0.0 && flux_w_m2.is_finite()) {
            return Err(HeliosError::InvalidGeometry {
                reason: "time step must be finite and > 0, flux finite".to_string(),
            });
        }
        let m = self.material;
        let fourier = m.k * dt / (m.rho * m.cp * self.dx * self.dx);
        if fourier > 0.5 {
            return Err(HeliosError::InvalidGeometry {
                reason: format!("unstable time step: Fourier number {fourier:.3} > 0.5"),
            });
        }
        let n = self.h.len();
        let t: Vec<f64> = self.h.iter().map(|&h| temperature_from_enthalpy(&m, h)).collect();
        // Face i+1/2 lies between nodes i and i+1. Face 0 is the flux in, face n is the insulated back.
        let mut face = vec![0.0; n + 1];
        face[0] = flux_w_m2;
        for i in 0..n - 1 {
            face[i + 1] = -m.k * (t[i + 1] - t[i]) / self.dx;
        }
        for i in 0..n {
            // Node i changes by (flux in - flux out) / dx per unit volume.
            self.h[i] += (face[i] - face[i + 1]) * dt / (self.dx * m.rho);
        }
        self.time += dt;
        Ok(())
    }
}

/// Specific enthalpy (J/kg) at temperature `t`, referenced to 0 K.
#[must_use]
pub fn enthalpy_from_temperature(m: &Material, t: f64) -> f64 {
    if t < m.t_melt {
        m.cp * t
    } else if t == m.t_melt {
        m.cp * m.t_melt
    } else {
        m.cp * m.t_melt + m.latent + m.cp * (t - m.t_melt)
    }
}

/// Temperature (K) from specific enthalpy `h`. Inverts [`enthalpy_from_temperature`].
#[must_use]
pub fn temperature_from_enthalpy(m: &Material, h: f64) -> f64 {
    let h_s = m.cp * m.t_melt;
    if h < h_s {
        h / m.cp
    } else if h <= h_s + m.latent {
        m.t_melt
    } else {
        m.t_melt + (h - h_s - m.latent) / m.cp
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Complementary error function, Abramowitz and Stegun 7.1.26 (error below 1.5e-7).
    fn erfc(x: f64) -> f64 {
        let t = 1.0 / (1.0 + 0.327_591_1 * x.abs());
        let poly = t
            * (0.254_829_592
                + t * (-0.284_496_736 + t * (1.421_413_741 + t * (-1.453_152_027 + t * 1.061_405_429))));
        let y = poly * (-x * x).exp();
        if x >= 0.0 {
            y
        } else {
            2.0 - y
        }
    }

    /// Integral of erfc: ierfc(z) = exp(-z^2)/sqrt(pi) - z erfc(z).
    fn ierfc(z: f64) -> f64 {
        (-z * z).exp() / std::f64::consts::PI.sqrt() - z * erfc(z)
    }

    /// Melt temperature far above the test range: a pure conduction problem.
    fn solid() -> Material {
        Material {
            t_melt: 1.0e9,
            latent: 0.0,
            ..Material::titanium_alloy()
        }
    }

    #[test]
    fn enthalpy_round_trips() {
        let m = Material::titanium_alloy();
        for t in [300.0, 1800.0, 1923.0, 2100.0] {
            let back = temperature_from_enthalpy(&m, enthalpy_from_temperature(&m, t));
            assert!((back - t).abs() < 1e-9, "{t} -> {back}");
        }
    }

    /// Constant flux into a semi-infinite solid: T_s - T0 = 2 q sqrt(kappa t / pi) / k.
    /// 400 nodes over 2 mm (dx = 5 um), run to 1 ms. The diffusion length there
    /// is about 50 um, so the back face is far away. Tolerance 2 %, fixed before the run.
    #[test]
    fn surface_temperature_matches_semi_infinite_solution() {
        let m = solid();
        let t0 = 300.0;
        let q = 1.0e6;
        let mut slab = Slab::new(m, 400, 2.0e-3, t0).unwrap();
        let dt = 0.4 * (5.0e-6f64).powi(2) / m.diffusivity();
        let steps = (1.0e-3 / dt).round() as usize;
        for _ in 0..steps {
            slab.step(q, dt).unwrap();
        }
        // Node 0 is a cell average over [0, dx], so compare at its centre, x = dx/2.
        // Solution: T = T0 + (2 q sqrt(kappa t) / k) ierfc(x / (2 sqrt(kappa t))).
        let t = slab.time();
        let root = (m.diffusivity() * t).sqrt();
        let z = 0.5 * slab.dx() / (2.0 * root);
        let analytic = t0 + 2.0 * q * root / m.k * ierfc(z);
        let rel = (slab.temperature(0) - analytic).abs() / (analytic - t0);
        assert!(rel < 0.02, "node 0 {:.3} K, analytic {analytic:.3} K (rel {rel:.4})", slab.temperature(0));
    }

    #[test]
    fn energy_is_conserved_exactly() {
        let m = Material::titanium_alloy();
        let mut slab = Slab::new(m, 200, 1.0e-3, 300.0).unwrap();
        let reference = slab.enthalpy().to_vec();
        let dt = 0.4 * (1.0e-3f64 / 200.0).powi(2) / m.diffusivity();
        let q = 5.0e7;
        for _ in 0..4000 {
            slab.step(q, dt).unwrap();
        }
        let input = q * slab.time();
        let stored = slab.energy_per_area(&reference);
        assert!(((stored - input) / input).abs() < 1e-9, "stored {stored:.6e} vs input {input:.6e}");
    }

    /// Under strong heating the front face reaches the melt temperature and
    /// stays there while the latent heat is absorbed. Then it rises above it.
    #[test]
    fn surface_holds_at_melt_temperature_during_melting() {
        let m = Material::titanium_alloy();
        let mut slab = Slab::new(m, 200, 1.0e-3, 300.0).unwrap();
        let dt = 0.4 * (1.0e-3f64 / 200.0).powi(2) / m.diffusivity();
        let q = 5.0e7;
        let mut plateau_seen = false;
        let mut superheated = false;
        for _ in 0..20_000 {
            slab.step(q, dt).unwrap();
            let f = slab.melt_fraction(0);
            if f > 0.0 && f < 1.0 {
                assert!((slab.temperature(0) - m.t_melt).abs() < 1e-6);
                plateau_seen = true;
            }
            if slab.temperature(0) > m.t_melt + 1.0 {
                superheated = true;
                break;
            }
        }
        assert!(plateau_seen, "no melt plateau observed");
        assert!(superheated, "surface never superheated after melting");
    }

    #[test]
    fn unstable_step_is_rejected() {
        let mut slab = Slab::new(solid(), 10, 1.0e-3, 300.0).unwrap();
        assert!(slab.step(1.0, 1.0).is_err());
    }
}
