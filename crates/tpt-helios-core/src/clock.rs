//! Master simulation clock with a fixed time step.

use crate::error::{HeliosError, Result};

/// Master clock with a fixed step `dt` in seconds.
///
/// Time is derived as `step * dt` rather than by accumulating `dt`. Repeated
/// addition of a non-representable step would drift, and drift would break
/// bitwise reproducibility across runs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SimClock {
    dt: f64,
    step: u64,
}

impl SimClock {
    /// Creates a clock at step 0 with step size `dt` seconds.
    ///
    /// `dt` must be finite and positive.
    pub fn new(dt: f64) -> Result<Self> {
        if !(dt.is_finite() && dt > 0.0) {
            return Err(HeliosError::InvalidGeometry {
                reason: format!("time step must be finite and > 0, got {dt}"),
            });
        }
        Ok(Self { dt, step: 0 })
    }

    /// Fixed step size in seconds.
    #[must_use]
    pub const fn dt(&self) -> f64 {
        self.dt
    }

    /// Number of completed steps.
    #[must_use]
    pub const fn step(&self) -> u64 {
        self.step
    }

    /// Simulation time in seconds, `step * dt`.
    #[must_use]
    pub fn time(&self) -> f64 {
        #[allow(clippy::cast_precision_loss)]
        let steps = self.step as f64;
        steps * self.dt
    }

    /// Advances the clock by one step.
    pub fn tick(&mut self) {
        self.step += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn time_is_step_times_dt() {
        let mut clock = SimClock::new(1.0e-3).unwrap();
        for _ in 0..1000 {
            clock.tick();
        }
        assert_eq!(clock.step(), 1000);
        assert_eq!(clock.time(), 1000.0 * 1.0e-3);
    }

    #[test]
    fn invalid_dt_is_rejected() {
        assert!(SimClock::new(0.0).is_err());
        assert!(SimClock::new(-1.0).is_err());
        assert!(SimClock::new(f64::NAN).is_err());
    }
}
