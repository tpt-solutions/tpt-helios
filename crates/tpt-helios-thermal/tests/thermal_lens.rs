//! Milestone 1.3: static thermal lensing.
//!
//! Chain: steady heat solve -> index change -> phase screen -> beam propagation.
//! The validation is that the parabolic-temperature lens focuses the beam
//! tighter than no lens does, and that its focus matches the Gaussian-beam
//! focusing formulas for the thermal focal length.
//!
//! Geometry: optical grid 2048 x 2048 at 60 um (window 0.123 m). Temperature
//! grid 256 x 256 at 480 um, covering the same window. Rod length L = 0.1 m,
//! dn/dT = 1e-5 /K. The centre rise is 1000 K, which sets the focal length to
//! about 2.2 m. That is large on purpose, so the focus fits the grid. Real
//! gain-medium rises are smaller and give weaker lenses.
//!
//! Focal-spot metric: the peak-equivalent radius `w = sqrt(2 P / (pi I_max))`.
//! For a Gaussian it equals the 1/e^2 radius exactly. Unlike the second
//! moment, it is not inflated by faint wings, which a non-ideal lens scatters.
//!
//! Reference: a Gaussian waist `w0` at the lens with Rayleigh range
//! `zR = pi w0^2 / lambda` focuses to waist `w_f = (lambda f / (pi w0)) / sqrt(1 + (f/zR)^2)`
//! at distance `z_f = f / (1 + (f/zR)^2)`.
//!
//! Tolerances, fixed before the run:
//! - phase within 2 w0 follows its parabola to within 0.5 rad;
//! - focused spot at `z_f` within 10 % of `w_f`;
//! - unlensed beam at `z_f` at least 3x larger than the focused spot;
//! - focused spot at `z_f` smaller than at `0.8 z_f` and at `1.2 z_f`.

use tpt_helios_core::Grid3;
use tpt_helios_optics::{propagate::angular_spectrum, Field2D};
use tpt_helios_thermal::{solve_steady_2d, ThermalLens};

const LAMBDA: f64 = 1.064e-6;
const N_OPT: usize = 2048;
const DX_OPT: f64 = 6.0e-5;
const N_T: usize = 256;
const DX_T: f64 = 4.8e-4;
const K_COND: f64 = 6.7;
const ROD_LENGTH: f64 = 0.1;
const DN_DT: f64 = 1.0e-5;
const WAIST: f64 = 2.0e-3;
const DT_TARGET: f64 = 1000.0;

/// Peak-equivalent beam radius `sqrt(2 P / (pi I_max))`. Exact for a Gaussian.
fn peak_radius(field: &Field2D) -> f64 {
    let intensity = field.intensity();
    let i_max = intensity.iter().cloned().fold(0.0, f64::max);
    (2.0 * field.power() / (std::f64::consts::PI * i_max)).sqrt()
}

/// Steady temperature rise for a uniform source over the square window, scaled
/// so the centre rise is `DT_TARGET`.
///
/// The problem is linear in `q`, so one solve sets the scale. The first trial
/// `q` comes from the circular-domain parabola. A square domain with fixed
/// edges runs about 18 % hotter at the centre, so the trial is rescaled
/// rather than trusted.
fn steady_temperature() -> Grid3 {
    let half_width = N_T as f64 * DX_T / 2.0;
    let q_trial = 4.0 * K_COND * DT_TARGET / (half_width * half_width);
    let solve = |q: f64| {
        let mut temp = Grid3::new([N_T, N_T, 1], [DX_T; 3], 0.0).unwrap();
        let source = Grid3::new([N_T, N_T, 1], [DX_T; 3], q).unwrap();
        solve_steady_2d(&mut temp, &source, K_COND, 1.0e-7, 200_000)
            .expect("thermal solve converges");
        temp
    };
    let trial = solve(q_trial);
    let centre_trial = trial.get(N_T / 2, N_T / 2, 0);
    solve(q_trial * DT_TARGET / centre_trial)
}

/// Mean of the four cells around the symmetry centre `(N_T - 1) / 2`.
fn axis_value(temp: &Grid3) -> f64 {
    let (lo, hi) = (N_T / 2 - 1, N_T / 2);
    0.25 * (temp.get(lo, lo, 0) + temp.get(hi, lo, 0) + temp.get(lo, hi, 0) + temp.get(hi, hi, 0))
}

/// Temperature at radius `(m + 1/2) DX_T` along x, from the symmetric pair of cells.
fn row_value(temp: &Grid3, m: usize) -> f64 {
    let lo = N_T / 2 - 1;
    let hi = N_T / 2;
    0.5 * (temp.get(hi + m, lo, 0) + temp.get(lo - m, lo, 0))
}

/// Near-axis curvature `a` in `dT(r) = dT0 - a r^2`, measured at `r = (m + 1/2) DX_T`.
/// The thermal focal length is then `f = 1 / (2 L (dn/dT) a)`.
fn axial_curvature(temp: &Grid3, m: usize) -> f64 {
    let dt0 = axis_value(temp);
    let r = (m as f64 + 0.5) * DX_T;
    (dt0 - row_value(temp, m)) / (r * r)
}

fn propagated(field: &Field2D, z: f64) -> Field2D {
    let mut f = field.clone();
    angular_spectrum(&mut f, LAMBDA, z).unwrap();
    f
}

#[test]
fn thermal_lens_focuses_tighter_and_matches_gaussian_focus() {
    let temp = steady_temperature();
    let dt_centre = axis_value(&temp);
    assert!(
        (dt_centre - DT_TARGET).abs() / DT_TARGET < 0.01,
        "centre rise {dt_centre:.1} K, target {DT_TARGET} K"
    );

    let lens = ThermalLens {
        dn_dt_per_k: DN_DT,
        rod_length_m: ROD_LENGTH,
        wavelength_m: LAMBDA,
    };
    let phase = lens.phase_on_field(&temp, N_OPT, DX_OPT).unwrap();

    let base = Field2D::gaussian(N_OPT, DX_OPT, WAIST).unwrap();
    let mut lensed = base.clone();
    lensed.apply_phase(&phase);

    // Thermal focal length from the solver's own near-axis curvature.
    let a = axial_curvature(&temp, 6);
    let f = 1.0 / (2.0 * ROD_LENGTH * DN_DT * a);

    // Mapping check: within the beam (r < 2 w0) the optical phase must follow
    // the parabola phi0 - k r^2 / (2 f) set by the temperature curvature.
    let k = 2.0 * std::f64::consts::PI / LAMBDA;
    let c = N_OPT / 2;
    let phase0 = phase[c * N_OPT + c];
    let mut worst_dev: f64 = 0.0;
    for iy in 0..N_OPT {
        for ix in 0..N_OPT {
            let x = (ix as f64 - c as f64) * DX_OPT;
            let y = (iy as f64 - c as f64) * DX_OPT;
            let r2 = x * x + y * y;
            if r2 < (2.0 * WAIST).powi(2) {
                let dev = (phase[iy * N_OPT + ix] - (phase0 - k * r2 / (2.0 * f))).abs();
                worst_dev = worst_dev.max(dev);
            }
        }
    }
    assert!(
        worst_dev < 0.5,
        "phase departs from its parabola by {worst_dev:.3} rad within 2 w0 (tolerance 0.5 rad)"
    );

    // Gaussian focusing reference.
    let z_rayleigh = std::f64::consts::PI * WAIST * WAIST / LAMBDA;
    let focus_factor = 1.0 + (f / z_rayleigh).powi(2);
    let z_focus = f / focus_factor;
    let w_focus = (LAMBDA * f / (std::f64::consts::PI * WAIST)) / focus_factor.sqrt();

    let w_lensed = peak_radius(&propagated(&lensed, z_focus));
    let w_unlensed = peak_radius(&propagated(&base, z_focus));

    let rel = (w_lensed - w_focus).abs() / w_focus;
    assert!(
        rel < 0.10,
        "focused radius {w_lensed:.4e} m at z = {z_focus:.4} m, analytic {w_focus:.4e} m (rel {rel:.3}, f = {f:.4} m)"
    );

    let ratio = w_unlensed / w_lensed;
    assert!(ratio > 3.0, "focusing ratio {ratio:.2} (expected > 3)");

    let w_before = peak_radius(&propagated(&lensed, 0.8 * z_focus));
    let w_after = peak_radius(&propagated(&lensed, 1.2 * z_focus));
    assert!(
        w_lensed < w_before && w_lensed < w_after,
        "spot not minimal at focus: {w_before:.4e}, {w_lensed:.4e}, {w_after:.4e}"
    );
}
