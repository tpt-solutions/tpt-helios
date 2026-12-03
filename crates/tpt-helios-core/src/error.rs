//! Error type shared by all tpt-helios crates.

use core::fmt;

/// Crate-wide result alias.
pub type Result<T> = core::result::Result<T, HeliosError>;

/// Errors raised by tpt-helios.
#[derive(Debug, Clone, PartialEq)]
pub enum HeliosError {
    /// A configuration parameter failed validation.
    InvalidConfig {
        /// Name of the offending field, as written in `LaserSystemConfig`.
        field: &'static str,
        /// Human-readable reason, including the rejected value.
        reason: String,
    },
    /// A grid or clock was requested with invalid dimensions or spacing.
    InvalidGeometry {
        /// Human-readable reason.
        reason: String,
    },
    /// An iterative solver reached its iteration limit before converging.
    NotConverged {
        /// Iterations performed.
        iterations: usize,
        /// Largest update in the last iteration.
        max_update: f64,
    },
}

impl fmt::Display for HeliosError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidConfig { field, reason } => {
                write!(f, "invalid configuration: `{field}` {reason}")
            }
            Self::InvalidGeometry { reason } => write!(f, "invalid geometry: {reason}"),
            Self::NotConverged {
                iterations,
                max_update,
            } => write!(
                f,
                "solver did not converge after {iterations} iterations (last max update {max_update:.3e})"
            ),
        }
    }
}

impl std::error::Error for HeliosError {}
