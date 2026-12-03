//! Milestone 2.3: thermal blooming (Earth) and its absence in Space.
//!
//! Setup: a Gaussian beam (w0 = 2 mm, lambda = 1.064 um) through an ideal lens
//! with f = 2.2 m, propagated to the Gaussian best-focus plane. The blooming
//! phase is added at the aperture.
//!
//! Validation, tolerances fixed before the run:
//! - the blooming phase is exactly linear in intensity (checked to 1e-12 rad);
//! - heating defocuses the focused beam: the peak-equivalent spot grows;
//! - the defocus grows with power: doubling I0 enlarges the spot further;
//! - Space mode adds no phase, so its focus is identical to the ideal one.

use tpt_helios_core::Environment;
use tpt_helios_optics::{apply_lens, propagate::angular_spectrum, Field2D};
use tpt_helios_thermal::{blooming_phase_in, TransitBlooming};

const LAMBDA: f64 = 1.064e-6;
const N: usize = 2048;
const DX: f64 = 6.0e-5;
const WAIST: f64 = 2.0e-3;
const FOCAL: f64 = 2.2;
const I0: f64 = 4.5e6;

fn peak_radius(field: &Field2D) -> f64 {
    let i_max = field.intensity().iter().cloned().fold(0.0, f64::max);
    (2.0 * field.power() / (std::f64::consts::PI * i_max)).sqrt()
}

/// Gaussian best-focus plane of an ideal lens with focal length `FOCAL`.
fn best_focus() -> f64 {
    let z_r = std::f64::consts::PI * WAIST * WAIST / LAMBDA;
    FOCAL / (1.0 + (FOCAL / z_r).powi(2))
}

/// Intensity map of the input beam with peak `peak` (W/m^2).
fn intensity_map(peak: f64) -> Vec<f64> {
    Field2D::gaussian(N, DX, WAIST)
        .unwrap()
        .intensity()
        .into_iter()
        .map(|i| peak * i)
        .collect()
}

fn focused_radius(blooming: Option<&[f64]>) -> f64 {
    let mut field = Field2D::gaussian(N, DX, WAIST).unwrap();
    apply_lens(&mut field, FOCAL, LAMBDA).unwrap();
    if let Some(phase) = blooming {
        field.apply_phase(phase);
    }
    angular_spectrum(&mut field, LAMBDA, best_focus()).unwrap();
    peak_radius(&field)
}

fn model() -> TransitBlooming {
    // alpha = 1e-3 /m, dwell 0.1 s, 1 m of heated air. The centre phase is about -2 rad at I0.
    TransitBlooming {
        path_m: 1.0,
        ..TransitBlooming::standard_air(1.0e-3, 0.1, 1.0, LAMBDA)
    }
}

#[test]
fn blooming_phase_is_linear_in_intensity() {
    let m = model();
    let p1 = m.phase(&intensity_map(I0)).unwrap();
    let p2 = m.phase(&intensity_map(2.0 * I0)).unwrap();
    for (a, b) in p1.iter().zip(&p2) {
        assert!((2.0 * a - b).abs() < 1e-12);
    }
    let centre = p1[(N / 2) * N + N / 2];
    assert!(centre < -1.5 && centre > -2.5, "centre phase {centre:.3} rad, expected about -2");
}

#[test]
fn heating_defocuses_and_defocus_grows_with_power() {
    let m = model();
    let r_clean = focused_radius(None);
    let r_1x = focused_radius(Some(&m.phase(&intensity_map(I0)).unwrap()));
    let r_2x = focused_radius(Some(&m.phase(&intensity_map(2.0 * I0)).unwrap()));
    assert!(r_1x > 1.2 * r_clean, "blooming at I0 barely changed the spot: {r_clean:.3e} -> {r_1x:.3e}");
    assert!(r_2x > r_1x, "doubling power did not defocus further: {r_1x:.3e} -> {r_2x:.3e}");
}

#[cfg(feature = "space")]
#[test]
fn space_mode_has_no_blooming() {
    let m = model();
    let env = Environment::Space(tpt_helios_core::VacuumModel::default());
    let phase = blooming_phase_in(&env, &m, &intensity_map(I0)).unwrap();
    assert!(phase.iter().all(|p| *p == 0.0));
    let r_space = focused_radius(Some(&phase));
    let r_clean = focused_radius(None);
    assert!((r_space - r_clean).abs() / r_clean < 1e-12);
}
