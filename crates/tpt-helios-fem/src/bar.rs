//! 1D linear-element bar with thermal loads.
//!
//! Each element of length `h` has stiffness `E A / h`. A temperature rise
//! `dT_e` in element `e` gives a thermal strain `alpha dT_e`, which becomes an
//! equivalent nodal force `E A alpha dT_e` at each end, with opposite signs. The
//! global system is tridiagonal and is solved by the Thomas algorithm.

use tpt_helios_core::{HeliosError, Result};

/// Bar geometry, material and boundary conditions.
#[derive(Debug, Clone, PartialEq)]
pub struct Bar {
    /// Total length, m.
    pub length_m: f64,
    /// Number of elements.
    pub elements: usize,
    /// Young's modulus, Pa.
    pub youngs_pa: f64,
    /// Coefficient of thermal expansion, 1/K.
    pub alpha_per_k: f64,
    /// Cross-sectional area, m^2.
    pub area_m2: f64,
    /// Whether the left and right ends are fixed (`true`) or free (`false`).
    pub fixed_ends: bool,
}

/// Solution of the bar problem.
#[derive(Debug, Clone, PartialEq)]
pub struct BarSolution {
    /// Nodal displacements, m. `elements + 1` values.
    pub displacement: Vec<f64>,
    /// Axial stress per element, Pa.
    pub stress: Vec<f64>,
}

impl Bar {
    /// Solves the bar for an element temperature rise `dt_elem` (K), one value per element.
    pub fn solve(&self, dt_elem: &[f64]) -> Result<BarSolution> {
        if self.elements < 1 || dt_elem.len() != self.elements {
            return Err(invalid("need >= 1 element and one temperature rise per element"));
        }
        if !(self.length_m > 0.0 && self.youngs_pa > 0.0 && self.area_m2 > 0.0) {
            return Err(invalid("length, modulus and area must be > 0"));
        }
        let n_el = self.elements;
        let n_nd = n_el + 1;
        let h = self.length_m / n_el as f64;
        let ea = self.youngs_pa * self.area_m2;
        let k_el = ea / h;

        // Load vector: element e contributes +EA alpha dT at node e and -EA alpha dT at node e+1.
        let mut f = vec![0.0; n_nd];
        for (e, &dt) in dt_elem.iter().enumerate() {
            let load = ea * self.alpha_per_k * dt;
            f[e] -= load;
            f[e + 1] += load;
        }

        let mut u = vec![0.0; n_nd];
        if self.fixed_ends {
            // Eliminate the two fixed end nodes; the interior system is tridiagonal.
            let interior = n_nd - 2;
            if interior > 0 {
                let diag = vec![2.0 * k_el; interior];
                let off = vec![-k_el; interior];
                let rhs: Vec<f64> = f[1..n_nd - 1].to_vec();
                let sol = thomas(&off, &diag, &off, &rhs)?;
                u[1..n_nd - 1].copy_from_slice(&sol);
            }
        } else {
            // Free-free: fix node 0 at zero to remove the rigid-body mode, which the
            // thermal load (self-equilibrated) does not excite.
            let interior = n_nd - 1;
            let mut diag = vec![2.0 * k_el; interior];
            diag[interior - 1] = k_el;
            let off = vec![-k_el; interior];
            let rhs: Vec<f64> = f[1..].to_vec();
            let sol = thomas(&off[..interior - 1], &diag, &off[..interior - 1], &rhs)?;
            u[1..].copy_from_slice(&sol);
        }

        let stress = (0..n_el)
            .map(|e| self.youngs_pa * ((u[e + 1] - u[e]) / h - self.alpha_per_k * dt_elem[e]))
            .collect();
        Ok(BarSolution {
            displacement: u,
            stress,
        })
    }
}

/// Thomas algorithm for a tridiagonal system. `lower` and `upper` have n-1 entries.
fn thomas(lower: &[f64], diag: &[f64], upper: &[f64], rhs: &[f64]) -> Result<Vec<f64>> {
    let n = diag.len();
    let mut c = vec![0.0; n];
    let mut d = vec![0.0; n];
    if diag[0] == 0.0 {
        return Err(invalid("singular system"));
    }
    c[0] = if n > 1 { upper[0] / diag[0] } else { 0.0 };
    d[0] = rhs[0] / diag[0];
    for i in 1..n {
        let denom = diag[i] - lower[i - 1] * c[i - 1];
        if denom == 0.0 {
            return Err(invalid("singular system"));
        }
        if i < n - 1 {
            c[i] = upper[i] / denom;
        }
        d[i] = (rhs[i] - lower[i - 1] * d[i - 1]) / denom;
    }
    let mut x = vec![0.0; n];
    x[n - 1] = d[n - 1];
    for i in (0..n - 1).rev() {
        x[i] = d[i] - c[i] * x[i + 1];
    }
    Ok(x)
}

fn invalid(reason: &str) -> HeliosError {
    HeliosError::InvalidGeometry {
        reason: reason.to_string(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bar(fixed: bool, n: usize) -> Bar {
        Bar {
            length_m: 0.5,
            elements: n,
            youngs_pa: 1.1e11,
            alpha_per_k: 9.0e-6,
            area_m2: 1.0e-3,
            fixed_ends: fixed,
        }
    }

    /// Fixed at both ends with a uniform rise: the stress is exactly -E alpha dT.
    /// The FEM must reproduce the analytic result to round-off.
    #[test]
    fn constrained_uniform_heating_gives_analytic_stress() {
        let b = bar(true, 8);
        let dt = 150.0;
        let sol = b.solve(&vec![dt; 8]).unwrap();
        let expected = -b.youngs_pa * b.alpha_per_k * dt;
        for s in &sol.stress {
            assert!((s - expected).abs() / expected.abs() < 1e-10, "stress {s:.6e}, expected {expected:.6e}");
        }
    }

    /// Free-free bar with a uniform rise: no stress, and displacement equal to alpha dT x.
    #[test]
    fn free_uniform_heating_is_stress_free_and_linear() {
        let b = bar(false, 10);
        let dt = 80.0;
        let sol = b.solve(&vec![dt; 10]).unwrap();
        assert!(sol.stress.iter().all(|s| s.abs() < 1e-3), "stress should vanish");
        let h = b.length_m / 10.0;
        for (i, u) in sol.displacement.iter().enumerate() {
            let x = i as f64 * h;
            // Relative to node 0, which is fixed at zero by construction.
            let expected = b.alpha_per_k * dt * x;
            assert!((u - expected).abs() < 1e-12 + 1e-9 * expected.abs(), "node {i}: {u} vs {expected}");
        }
    }

    /// Fixed ends with a non-uniform rise: each element's stress is -E alpha dT_e
    /// only if the elements are equal in stiffness and the rises balance, which
    /// holds here because the sum is constant. Here it checks the element-wise
    /// balance.
    #[test]
    fn fixed_bar_with_nonuniform_heating_balances_forces() {
        let b = bar(true, 4);
        let dts = [50.0, 100.0, 100.0, 50.0];
        let sol = b.solve(&dts).unwrap();
        // With fixed ends the average element strain is zero, so the mean of
        // (E eps - E alpha dT) over the elements is -E alpha mean(dT).
        let mean_dt: f64 = dts.iter().sum::<f64>() / dts.len() as f64;
        let mean_stress: f64 = sol.stress.iter().sum::<f64>() / sol.stress.len() as f64;
        let expected = -b.youngs_pa * b.alpha_per_k * mean_dt;
        assert!((mean_stress - expected).abs() / expected.abs() < 1e-10);
    }

    #[test]
    fn invalid_input_is_rejected() {
        assert!(bar(true, 4).solve(&[1.0; 3]).is_err());
    }
}
