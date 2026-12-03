//! Closed-form structural checks.

use std::f64::consts::PI;

/// First root of `cos(x) cosh(x) = -1` for a clamped-free beam: `beta_1 L = 1.8751`.
pub const CANTILEVER_BETA1L: f64 = 1.875_104_07;

/// Fully constrained thermal stress, `sigma = -E alpha dT` (compressive for heating).
#[must_use]
pub fn constrained_thermal_stress(youngs_pa: f64, alpha_per_k: f64, dt_k: f64) -> f64 {
    -youngs_pa * alpha_per_k * dt_k
}

/// First natural frequency (Hz) of a clamped-free Euler-Bernoulli beam:
/// `f1 = (beta_1 L)^2 / (2 pi L^2) * sqrt(E I / (rho A))`.
#[must_use]
pub fn cantilever_first_frequency(youngs_pa: f64, second_moment_m4: f64, density: f64, area_m2: f64, length_m: f64) -> f64 {
    CANTILEVER_BETA1L * CANTILEVER_BETA1L / (2.0 * PI * length_m * length_m)
        * (youngs_pa * second_moment_m4 / (density * area_m2)).sqrt()
}

/// Relative margin between a natural frequency and an excitation frequency.
/// Returns `|f_n - f_e| / f_n`. Values well above zero (a common target is 0.2) are safe.
#[must_use]
pub fn resonance_margin(natural_hz: f64, excitation_hz: f64) -> f64 {
    (natural_hz - excitation_hz).abs() / natural_hz
}

/// Peak-stress damage check: `true` when the magnitude exceeds the yield stress.
#[must_use]
pub fn exceeds_yield(stress_pa: f64, yield_pa: f64) -> bool {
    stress_pa.abs() > yield_pa
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn constrained_stress_matches_formula() {
        let s = constrained_thermal_stress(200e9, 12e-6, 100.0);
        assert!((s + 240e6).abs() < 1.0);
    }

    /// Steel cantilever: E = 200 GPa, rho = 7850, 10 mm square section, L = 0.2 m.
    /// For a square section the closed form reduces to f1 = 0.1616 (h / L^2) sqrt(E / rho),
    /// since I/A = h^2/12. That is an independent route to the same number.
    #[test]
    fn cantilever_frequency_matches_square_section_form() {
        let h: f64 = 0.01;
        let i = h.powi(4) / 12.0;
        let f = cantilever_first_frequency(200e9, i, 7850.0, h * h, 0.2);
        let square_form = 0.1616 * (h / 0.2f64.powi(2)) * (200e9f64 / 7850.0).sqrt();
        assert!((f - square_form).abs() / square_form < 1e-3, "f1 = {f:.2} Hz vs {square_form:.2} Hz");
    }

    #[test]
    fn margin_and_yield() {
        assert!((resonance_margin(100.0, 80.0) - 0.2).abs() < 1e-12);
        assert!(exceeds_yield(-500e6, 400e6));
        assert!(!exceeds_yield(300e6, 400e6));
    }
}
