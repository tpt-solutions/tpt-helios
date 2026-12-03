//! Core types for tpt-helios.
//!
//! This crate defines the shared vocabulary of the simulation engine:
//!
//! - [`Environment`]: the Earth or Space physics mode, selected by feature flag
//!   and at runtime when both are compiled in (`full`).
//! - [`LaserSystemConfig`]: the hard, validated laser system parameters.
//! - [`Grid3`]: a contiguous 3D spatial grid.
//! - [`SimClock`]: a master clock with a fixed time step.
//! - [`StateVector`]: zero-copy access to solver state as slices.
//! - [`SeededRng`]: a seeded, documented pseudo-random generator for
//!   deterministic runs.
//!
//! # Feature gates
//!
//! At least one of `earth` or `space` must be enabled. `full` enables both.

#[cfg(not(any(feature = "earth", feature = "space")))]
compile_error!("tpt-helios-core requires the `earth` or `space` feature (or `full`).");

mod clock;
mod config;
mod environment;
mod error;
mod grid;
mod material;
mod rng;
mod state;

pub use clock::SimClock;
pub use config::LaserSystemConfig;
#[cfg(feature = "space")]
pub use environment::VacuumModel;
pub use environment::{AtmosphericModel, Environment};
pub use error::{HeliosError, Result};
pub use grid::Grid3;
pub use material::MaterialId;
pub use rng::SeededRng;
pub use state::{snapshot_into, StateVector};

/// Re-export of the substrate vector type used for engagement geometry.
pub use tpt_math::linalg_fixed::Vector3;
