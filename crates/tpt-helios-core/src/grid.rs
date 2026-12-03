//! Contiguous 3D spatial grid.

use crate::error::{HeliosError, Result};
use crate::state::StateVector;

/// A 3D grid of `f64` values stored in one contiguous buffer.
///
/// Layout is row-major with `k` (z) varying fastest:
/// `index(i, j, k) = (i * ny + j) * nz + k`. Solvers borrow the buffer with
/// [`StateVector::as_slice`] and never clone it across module boundaries.
#[derive(Debug, Clone, PartialEq)]
pub struct Grid3 {
    dims: [usize; 3],
    spacing: [f64; 3],
    data: Vec<f64>,
}

impl Grid3 {
    /// Creates a grid of `dims = [nx, ny, nz]` cells filled with `init`.
    ///
    /// Every dimension must be at least 1. Every spacing must be finite and positive.
    pub fn new(dims: [usize; 3], spacing: [f64; 3], init: f64) -> Result<Self> {
        if dims.contains(&0) {
            return Err(HeliosError::InvalidGeometry {
                reason: format!("grid dimensions must be >= 1, got {dims:?}"),
            });
        }
        if !spacing.iter().all(|s| s.is_finite() && *s > 0.0) {
            return Err(HeliosError::InvalidGeometry {
                reason: format!("grid spacing must be finite and > 0, got {spacing:?}"),
            });
        }
        let len = dims[0]
            .checked_mul(dims[1])
            .and_then(|v| v.checked_mul(dims[2]))
            .ok_or_else(|| HeliosError::InvalidGeometry {
                reason: format!("grid size overflows usize for dims {dims:?}"),
            })?;
        Ok(Self {
            dims,
            spacing,
            data: vec![init; len],
        })
    }

    /// Grid dimensions `[nx, ny, nz]`.
    #[must_use]
    pub const fn dims(&self) -> [usize; 3] {
        self.dims
    }

    /// Cell spacing `[dx, dy, dz]` in metres.
    #[must_use]
    pub const fn spacing(&self) -> [f64; 3] {
        self.spacing
    }

    /// Flat index of cell `(i, j, k)`. Panics if the cell is out of range.
    #[must_use]
    pub fn index(&self, i: usize, j: usize, k: usize) -> usize {
        assert!(
            i < self.dims[0] && j < self.dims[1] && k < self.dims[2],
            "cell ({i}, {j}, {k}) outside grid {:?}",
            self.dims
        );
        (i * self.dims[1] + j) * self.dims[2] + k
    }

    /// Value at cell `(i, j, k)`.
    #[must_use]
    pub fn get(&self, i: usize, j: usize, k: usize) -> f64 {
        self.data[self.index(i, j, k)]
    }

    /// Sets the value at cell `(i, j, k)`.
    pub fn set(&mut self, i: usize, j: usize, k: usize, value: f64) {
        let idx = self.index(i, j, k);
        self.data[idx] = value;
    }
}

impl StateVector for Grid3 {
    fn as_slice(&self) -> &[f64] {
        &self.data
    }

    fn as_mut_slice(&mut self) -> &mut [f64] {
        &mut self.data
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn index_is_row_major_with_k_fastest() {
        let g = Grid3::new([2, 3, 4], [1.0; 3], 0.0).unwrap();
        assert_eq!(g.index(0, 0, 0), 0);
        assert_eq!(g.index(0, 0, 1), 1);
        assert_eq!(g.index(0, 1, 0), 4);
        assert_eq!(g.index(1, 0, 0), 12);
        assert_eq!(g.index(1, 2, 3), 23);
        assert_eq!(g.as_slice().len(), 24);
    }

    #[test]
    fn set_then_get_round_trips() {
        let mut g = Grid3::new([2, 2, 2], [0.1; 3], 0.0).unwrap();
        g.set(1, 0, 1, 3.5);
        assert_eq!(g.get(1, 0, 1), 3.5);
        assert_eq!(g.as_slice()[g.index(1, 0, 1)], 3.5);
    }

    #[test]
    fn zero_dimension_is_rejected() {
        assert!(Grid3::new([0, 1, 1], [1.0; 3], 0.0).is_err());
    }

    #[test]
    fn non_positive_spacing_is_rejected() {
        assert!(Grid3::new([1, 1, 1], [1.0, 0.0, 1.0], 0.0).is_err());
        assert!(Grid3::new([1, 1, 1], [f64::NAN, 1.0, 1.0], 0.0).is_err());
    }

    #[test]
    #[should_panic(expected = "outside grid")]
    fn out_of_range_index_panics() {
        let g = Grid3::new([2, 2, 2], [1.0; 3], 0.0).unwrap();
        let _ = g.index(2, 0, 0);
    }
}
