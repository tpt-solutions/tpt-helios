//! Milestone 1.4: the focal point moves from 1 km to 5 km when only the input
//! phase profile changes.
//!
//! Geometry: a 0.5 m aperture sampled at 5 mm, lambda = 1.064 um. The focal
//! depth scales as f^2, so the scan window is set per focal length. The
//! on-axis intensity is found from the Fresnel sum, which is exact for this
//! sampling (the per-sample phase stays below 1 rad).
//!
//! Tolerance, fixed before the run: the peak must lie within 2 scan steps of
//! the programmed focal length.

use tpt_helios_optics::{apply_lens, axial_intensity, Field2D};

const LAMBDA: f64 = 1.064e-6;
const APERTURE_RADIUS: f64 = 0.25;
const DX: f64 = 5.0e-3;
const N: usize = 128;

/// Position of the on-axis intensity maximum over `[centre - half_window, centre + half_window]`.
fn focal_point(field: &Field2D, centre: f64, half_window: f64, step: f64) -> f64 {
    let steps = (2.0 * half_window / step).round() as i64;
    let mut best_z = centre;
    let mut best_i = f64::NEG_INFINITY;
    for s in 0..=steps {
        let z = centre - half_window + s as f64 * step;
        let i = axial_intensity(field, LAMBDA, z).unwrap();
        if i > best_i {
            best_i = i;
            best_z = z;
        }
    }
    best_z
}

fn focused_at(focal_m: f64, half_window: f64, step: f64) -> f64 {
    let mut field = Field2D::circular_aperture(N, DX, APERTURE_RADIUS).unwrap();
    apply_lens(&mut field, focal_m, LAMBDA).unwrap();
    focal_point(&field, focal_m, half_window, step)
}

#[test]
fn focal_point_is_at_1_km() {
    // Focal depth at 1 km is about 34 m (8 lambda N^2, N = f/D = 2000).
    let f = 1_000.0;
    let z = focused_at(f, 100.0, 0.5);
    assert!(
        (z - f).abs() <= 2.0 * 0.5,
        "focus at {z:.2} m, expected {f} m"
    );
}

#[test]
fn focal_point_is_at_5_km() {
    // Focal depth at 5 km is about 850 m.
    let f = 5_000.0;
    let z = focused_at(f, 2_000.0, 5.0);
    assert!(
        (z - f).abs() <= 2.0 * 5.0,
        "focus at {z:.2} m, expected {f} m"
    );
}

#[test]
fn changing_only_the_phase_profile_moves_the_focus() {
    // Same aperture, two lens phases. The search window is centred on the
    // expected focus of each, so this does not depend on where the scan starts.
    let z_1km = focused_at(1_000.0, 100.0, 0.5);
    let z_5km = focused_at(5_000.0, 2_000.0, 5.0);
    assert!(
        z_5km - z_1km > 3_900.0,
        "focus moved from {z_1km:.1} m to {z_5km:.1} m"
    );
}
