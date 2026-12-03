//! tpt-helios: a multiphysics digital twin for high-energy laser systems.
//!
//! This facade re-exports the core types. Physics crates are added as their
//! milestones land. Enable `earth`, `space`, `mcp`, `api`, or `full` (spec
//! section 9).

pub use tpt_helios_core::*;

#[cfg(feature = "mcp")]
pub use tpt_helios_mcp as mcp;

#[cfg(feature = "api")]
pub use tpt_helios_api as api;
