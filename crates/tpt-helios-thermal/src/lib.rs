//! Heat transfer engine for tpt-helios.
//!
//! - [`diffusion`]: steady-state heat conduction on a 2D cross-section,
//!   solved by successive over-relaxation (SOR).
//! - [`lens`]: the thermal lens. Temperature rise becomes an index change,
//!   and the index change becomes a phase screen on the optical grid.
//!
//! Temperature fields use [`tpt_helios_core::Grid3`] with `nz = 1`. The
//! cross-section is the x-y plane, and the layout is the same as `Grid3`'s.

pub mod blooming;
pub mod cooling;
pub mod diffusion;
pub mod lens;

pub use diffusion::{residual_2d, solve_steady_2d, SteadySolve};
pub use blooming::{blooming_phase_in, TransitBlooming};
pub use lens::ThermalLens;
