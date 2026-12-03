//! Heat rejection for the gain medium (Milestone 2.2).
//!
//! - Space mode rejects heat only by radiation: `Q = eps sigma A (T^4 - T_sink^4)`.
//! - Earth mode rejects heat by convection: `Q = h A (T - T_fluid)`.
//!
//! The coolant-loop Navier-Stokes coupling with `tpt-fluids` and the gravity
//! term are not implemented yet. This module gives the equilibrium relations
//! and an energy-balance check that a coupled model must also satisfy.

use tpt_helios_core::{HeliosError, Result};

/// Stefan-Boltzmann constant, W m^-2 K^-4.
pub const STEFAN_BOLTZMANN: f64 = 5.670_374_419e-8;

/// Surface temperature (kelvin) at which a radiator of `area_m2` and emissivity
/// `emissivity` rejects `heat_w` watts to a sink at `t_sink_k`.
///
/// Solved by bisection. The balance is monotonic in `T`, so the root is unique.
pub fn radiative_temperature(heat_w: f64, area_m2: f64, emissivity: f64, t_sink_k: f64) -> Result<f64> {
    check_radiator(heat_w, area_m2, emissivity, t_sink_k)?;
    let coeff = emissivity * STEFAN_BOLTZMANN * area_m2;
    let rejected = |t: f64| coeff * (t.powi(4) - t_sink_k.powi(4));
    let (mut lo, mut hi) = (t_sink_k, 10_000.0);
    if rejected(hi) < heat_w {
        return Err(invalid("radiator too small: equilibrium exceeds 10000 K"));
    }
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if rejected(mid) < heat_w {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    Ok(0.5 * (lo + hi))
}

/// Radiator area (m^2) needed to reject `heat_w` at surface temperature `t_surface_k`.
pub fn radiator_area_for(heat_w: f64, emissivity: f64, t_surface_k: f64, t_sink_k: f64) -> Result<f64> {
    if !(heat_w.is_finite() && heat_w >= 0.0) {
        return Err(invalid("heat load must be finite and >= 0"));
    }
    if !(emissivity > 0.0 && emissivity <= 1.0) {
        return Err(invalid("emissivity must be in (0, 1]"));
    }
    if !(t_surface_k > t_sink_k && t_sink_k >= 0.0) {
        return Err(invalid("surface temperature must exceed a non-negative sink temperature"));
    }
    Ok(heat_w / (emissivity * STEFAN_BOLTZMANN * (t_surface_k.powi(4) - t_sink_k.powi(4))))
}

/// Surface temperature (kelvin) for convective rejection `Q = h A (T - T_fluid)`.
pub fn convective_temperature(heat_w: f64, area_m2: f64, h_w_m2k: f64, t_fluid_k: f64) -> Result<f64> {
    if !(heat_w.is_finite() && heat_w >= 0.0) {
        return Err(invalid("heat load must be finite and >= 0"));
    }
    if !(area_m2.is_finite() && area_m2 > 0.0 && h_w_m2k.is_finite() && h_w_m2k > 0.0) {
        return Err(invalid("area and convection coefficient must be finite and > 0"));
    }
    Ok(t_fluid_k + heat_w / (h_w_m2k * area_m2))
}

/// Energy-balance residual `|Q_in - Q_out|` relative to `Q_in`.
///
/// Zero means the loop closes exactly. A coupled solver must keep this small.
#[must_use]
pub fn energy_balance_residual(q_in_w: f64, q_out_w: f64) -> f64 {
    if q_in_w == 0.0 {
        q_out_w.abs()
    } else {
        ((q_in_w - q_out_w) / q_in_w).abs()
    }
}

fn check_radiator(heat_w: f64, area_m2: f64, emissivity: f64, t_sink_k: f64) -> Result<()> {
    if !(heat_w.is_finite() && heat_w >= 0.0) {
        return Err(invalid("heat load must be finite and >= 0"));
    }
    if !(area_m2.is_finite() && area_m2 > 0.0) {
        return Err(invalid("radiator area must be finite and > 0"));
    }
    if !(emissivity > 0.0 && emissivity <= 1.0) {
        return Err(invalid("emissivity must be in (0, 1]"));
    }
    if !(t_sink_k.is_finite() && t_sink_k >= 0.0) {
        return Err(invalid("sink temperature must be finite and >= 0"));
    }
    Ok(())
}

fn invalid(reason: &str) -> HeliosError {
    HeliosError::InvalidGeometry {
        reason: reason.to_string(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn radiative_balance_closes() {
        let (q, a, e, ts) = (50_000.0, 40.0, 0.9, 2.725);
        let t = radiative_temperature(q, a, e, ts).unwrap();
        let rejected = e * STEFAN_BOLTZMANN * a * (t.powi(4) - ts.powi(4));
        assert!(energy_balance_residual(q, rejected) < 1e-9);
    }

    #[test]
    fn radiator_area_round_trips_temperature() {
        let (q, e, ts) = (1.0e5, 0.85, 3.0);
        let t = 400.0;
        let a = radiator_area_for(q, e, t, ts).unwrap();
        let back = radiative_temperature(q, a, e, ts).unwrap();
        assert!((back - t).abs() < 1e-6, "round trip {back} vs {t}");
    }

    #[test]
    fn bigger_radiator_runs_cooler() {
        let hot = radiative_temperature(1.0e5, 10.0, 0.9, 3.0).unwrap();
        let cool = radiative_temperature(1.0e5, 40.0, 0.9, 3.0).unwrap();
        assert!(cool < hot);
    }

    #[test]
    fn convective_balance_closes() {
        let t = convective_temperature(2.0e4, 5.0, 300.0, 300.0).unwrap();
        let rejected = 300.0 * 5.0 * (t - 300.0);
        assert!(energy_balance_residual(2.0e4, rejected) < 1e-12);
    }

    #[test]
    fn invalid_inputs_are_rejected() {
        assert!(radiative_temperature(1.0, 0.0, 0.9, 3.0).is_err());
        assert!(radiator_area_for(1.0, 1.5, 400.0, 3.0).is_err());
        assert!(convective_temperature(1.0, 1.0, 0.0, 300.0).is_err());
    }
}
