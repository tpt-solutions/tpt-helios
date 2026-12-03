//! Structural integrity for tpt-helios (Milestone 4.1).
//!
//! - [`bar`]: a 1D linear-element bar with thermal loads, assembled and solved
//!   by the finite-element method. Thermal loads come from a temperature
//!   profile, so a heated mount can be checked against an exact result.
//! - [`analytic`]: closed-form checks: constrained thermal stress, cantilever
//!   natural frequency, resonance margin, and optical-damage flags.
//!
//! Not yet implemented: 2D and 3D meshes, Euler-Bernoulli beam elements, and
//! coupling to a `tpt-fem` substrate. This crate is a small self-contained FEM.

pub mod analytic;
pub mod bar;

pub use bar::{Bar, BarSolution};
