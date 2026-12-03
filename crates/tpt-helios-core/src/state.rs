//! Zero-copy access to solver state.

/// A flat, contiguous buffer of `f64` state.
///
/// Solvers read and write state through slices returned by these methods.
/// They never allocate a copy of the state at a module boundary.
pub trait StateVector {
    /// Read-only view of the state.
    fn as_slice(&self) -> &[f64];

    /// Mutable view of the state.
    fn as_mut_slice(&mut self) -> &mut [f64];

    /// Number of state values.
    fn len(&self) -> usize {
        self.as_slice().len()
    }

    /// Returns `true` when the state holds no values.
    fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

impl StateVector for Vec<f64> {
    fn as_slice(&self) -> &[f64] {
        self
    }

    fn as_mut_slice(&mut self) -> &mut [f64] {
        self
    }
}

/// Copies `src` into `dst`. Panics if the lengths differ.
///
/// This is the only copy the state API offers, and it is used for explicit
/// snapshots, never as a hand-off between solvers.
pub fn snapshot_into<S: StateVector + ?Sized>(src: &S, dst: &mut [f64]) {
    assert_eq!(src.len(), dst.len(), "snapshot buffer has the wrong length");
    dst.copy_from_slice(src.as_slice());
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn vec_is_a_state_vector() {
        let mut v: Vec<f64> = vec![1.0, 2.0, 3.0];
        assert_eq!(StateVector::len(&v), 3);
        v.as_mut_slice()[1] = 9.0;
        assert_eq!(v.as_slice(), &[1.0, 9.0, 3.0]);
    }

    #[test]
    fn snapshot_copies_values() {
        let v: Vec<f64> = vec![4.0, 5.0];
        let mut buf = [0.0; 2];
        snapshot_into(&v, &mut buf);
        assert_eq!(buf, [4.0, 5.0]);
    }
}
