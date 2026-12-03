//! Steady-state heat conduction on a 2D cross-section.
//!
//! Solves `k * laplacian(T) + q = 0` with `q` a volumetric heat source in W/m^3.
//! Cells on the outer ring are Dirichlet boundaries, held at their initial
//! value. The solver is successive over-relaxation with the optimal relaxation
//! factor for a square grid, `omega = 2 / (1 + sin(pi / (n - 1)))`.
//! Gauss-Seidel sweeps run in a fixed order, so the output is deterministic.

use tpt_helios_core::{Grid3, HeliosError, Result, StateVector};

/// Outcome of a converged solve.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SteadySolve {
    /// SOR sweeps performed.
    pub iterations: usize,
    /// Largest cell update in the final sweep, in kelvin.
    pub max_update_k: f64,
}

/// Solves `k * laplacian(T) = -q` in place on the interior of `temp`.
///
/// `temp` and `source` must share dimensions `[n, n, 1]` with `n >= 3` and equal
/// square spacing. `conductivity_w_mk` is the thermal conductivity in W/(m K).
/// The sweep stops when the largest update falls below `tol_k`. Returns
/// [`HeliosError::NotConverged`] if `max_iter` sweeps are not enough.
pub fn solve_steady_2d(
    temp: &mut Grid3,
    source_w_m3: &Grid3,
    conductivity_w_mk: f64,
    tol_k: f64,
    max_iter: usize,
) -> Result<SteadySolve> {
    let [nx, ny, nz] = temp.dims();
    check_geometry(temp, source_w_m3, nx, ny, nz, conductivity_w_mk, tol_k)?;
    debug_assert_eq!(nx, ny, "solver assumes a square cross-section");

    let dx = temp.spacing()[0];
    let n = nx;
    let omega = 2.0 / (1.0 + (std::f64::consts::PI / (n as f64 - 1.0)).sin());
    let src = source_w_m3.as_slice();
    let scale = dx * dx / conductivity_w_mk;
    let data = temp.as_mut_slice();

    let mut max_update = f64::INFINITY;
    for iteration in 1..=max_iter {
        max_update = 0.0;
        for i in 1..nx - 1 {
            for j in 1..ny - 1 {
                // nz == 1, so cell (i, j, 0) sits at flat index i * ny + j.
                let idx = i * ny + j;
                let neighbours = data[idx - ny] + data[idx + ny] + data[idx - 1] + data[idx + 1];
                let gauss_seidel = 0.25 * (neighbours + scale * src[idx]);
                let new = (1.0 - omega) * data[idx] + omega * gauss_seidel;
                max_update = max_update.max((new - data[idx]).abs());
                data[idx] = new;
            }
        }
        if max_update < tol_k {
            return Ok(SteadySolve {
                iterations: iteration,
                max_update_k: max_update,
            });
        }
    }
    Err(HeliosError::NotConverged {
        iterations: max_iter,
        max_update,
    })
}

/// Largest absolute residual `|k * laplacian(T) + q|` over interior cells, in W/m^3.
///
/// A converged solution gives a residual near zero. Tests use this to check
/// the solver independently of the iteration stopping rule.
#[must_use]
pub fn residual_2d(temp: &Grid3, source_w_m3: &Grid3, conductivity_w_mk: f64) -> f64 {
    let [nx, ny, _] = temp.dims();
    let dx = temp.spacing()[0];
    let t = temp.as_slice();
    let src = source_w_m3.as_slice();
    let mut worst: f64 = 0.0;
    for i in 1..nx - 1 {
        for j in 1..ny - 1 {
            let idx = i * ny + j;
            let lap =
                (t[idx - ny] + t[idx + ny] + t[idx - 1] + t[idx + 1] - 4.0 * t[idx]) / (dx * dx);
            worst = worst.max((conductivity_w_mk * lap + src[idx]).abs());
        }
    }
    worst
}

fn check_geometry(
    temp: &Grid3,
    source: &Grid3,
    nx: usize,
    ny: usize,
    nz: usize,
    conductivity_w_mk: f64,
    tol_k: f64,
) -> Result<()> {
    if nz != 1 {
        return Err(invalid(format!("solver is 2D: expected nz = 1, got {nz}")));
    }
    if nx != ny || nx < 3 {
        return Err(invalid(format!(
            "grid must be square with at least 3 cells per side, got {nx} x {ny}"
        )));
    }
    if source.dims() != temp.dims() {
        return Err(invalid(format!(
            "source dims {:?} differ from temperature dims {:?}",
            source.dims(),
            temp.dims()
        )));
    }
    let [sx, sy, _] = temp.spacing();
    if sx != sy {
        return Err(invalid("cell spacing must be square".to_string()));
    }
    if !(conductivity_w_mk.is_finite() && conductivity_w_mk > 0.0) {
        return Err(invalid(format!(
            "conductivity must be finite and > 0, got {conductivity_w_mk}"
        )));
    }
    if !(tol_k.is_finite() && tol_k > 0.0) {
        return Err(invalid(format!(
            "tolerance must be finite and > 0, got {tol_k}"
        )));
    }
    Ok(())
}

fn invalid(reason: String) -> HeliosError {
    HeliosError::InvalidGeometry { reason }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn square(n: usize, dx: f64, fill: f64) -> Grid3 {
        Grid3::new([n, n, 1], [dx; 3], fill).unwrap()
    }

    #[test]
    fn converged_solution_satisfies_the_discrete_equation() {
        let n = 65;
        let dx = 1.0e-3;
        let k = 6.7;
        let temp_init = square(n, dx, 0.0);
        let mut temp = temp_init.clone();
        let source = square(n, dx, 2.0e6);
        let solve = solve_steady_2d(&mut temp, &source, k, 1.0e-9, 20_000).unwrap();
        assert!(solve.max_update_k < 1.0e-9);
        // Residual is in W/m^3. Its scale is q itself, so 1e-6 relative is strict.
        let rel = residual_2d(&temp, &source, k) / 2.0e6;
        assert!(rel < 1.0e-6, "relative residual {rel:.2e}");
    }

    #[test]
    fn boundary_cells_are_fixed() {
        let n = 33;
        let mut temp = square(n, 1.0e-3, 5.0);
        let source = square(n, 1.0e-3, 1.0e5);
        solve_steady_2d(&mut temp, &source, 2.0, 1.0e-8, 10_000).unwrap();
        for i in 0..n {
            assert_eq!(temp.get(i, 0, 0), 5.0);
            assert_eq!(temp.get(i, n - 1, 0), 5.0);
            assert_eq!(temp.get(0, i, 0), 5.0);
            assert_eq!(temp.get(n - 1, i, 0), 5.0);
        }
        assert!(temp.get(n / 2, n / 2, 0) > 5.0, "interior must heat up");
    }

    #[test]
    fn zero_source_keeps_uniform_temperature() {
        let n = 17;
        let mut temp = square(n, 1.0e-3, 300.0);
        let source = square(n, 1.0e-3, 0.0);
        solve_steady_2d(&mut temp, &source, 1.0, 1.0e-12, 1000).unwrap();
        assert!(temp.as_slice().iter().all(|t| (t - 300.0).abs() < 1e-9));
    }

    #[test]
    fn iteration_limit_is_reported() {
        let n = 65;
        let mut temp = square(n, 1.0e-3, 0.0);
        let source = square(n, 1.0e-3, 1.0e6);
        let err = solve_steady_2d(&mut temp, &source, 1.0, 1.0e-12, 3).unwrap_err();
        assert!(matches!(
            err,
            HeliosError::NotConverged { iterations: 3, .. }
        ));
    }

    #[test]
    fn non_square_grid_is_rejected() {
        let mut temp = Grid3::new([8, 9, 1], [1.0; 3], 0.0).unwrap();
        let source = Grid3::new([8, 9, 1], [1.0; 3], 0.0).unwrap();
        assert!(solve_steady_2d(&mut temp, &source, 1.0, 1e-6, 10).is_err());
    }
}
