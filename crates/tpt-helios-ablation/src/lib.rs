//! Laser-matter interaction for tpt-helios.
//!
//! Implemented so far (Phase 3.1): 1D surface heating with melting. The
//! [`conduction`] module solves transient conduction with an enthalpy method,
//! so the melt plateau and the latent heat are handled exactly.
//!
//! Not yet implemented: plasma shielding (3.2) and ablation momentum (3.3).
//! They need plasma and ablation data to validate against.

pub mod conduction;

pub use conduction::{Material, Slab};
