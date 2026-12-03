//! Physics mode: Earth (atmospheric) or Space (vacuum).

use crate::error::{HeliosError, Result};

/// Atmospheric conditions for Earth mode.
///
/// Absorption, turbulence and thermal blooming are computed from these values
/// by `tpt-helios-optics` and `tpt-helios-thermal`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AtmosphericModel {
    /// Ambient pressure in pascals. Must be positive.
    pub pressure_pa: f64,
    /// Ambient air temperature in kelvin. Must be positive.
    pub temperature_k: f64,
    /// Relative humidity as a fraction in `[0, 1]`.
    pub relative_humidity: f64,
}

impl Default for AtmosphericModel {
    /// International Standard Atmosphere at sea level, 50 % relative humidity.
    fn default() -> Self {
        Self {
            pressure_pa: 101_325.0,
            temperature_k: 288.15,
            relative_humidity: 0.5,
        }
    }
}

impl AtmosphericModel {
    /// Checks that every field is physically meaningful.
    pub fn validate(&self) -> Result<()> {
        check_positive_finite("atmosphere.pressure_pa", self.pressure_pa)?;
        check_positive_finite("atmosphere.temperature_k", self.temperature_k)?;
        if !(0.0..=1.0).contains(&self.relative_humidity) {
            return Err(HeliosError::InvalidConfig {
                field: "atmosphere.relative_humidity",
                reason: format!("must be in [0, 1], got {}", self.relative_humidity),
            });
        }
        Ok(())
    }
}

/// Vacuum conditions for Space mode.
///
/// Vacuum has no medium to heat or to convect heat away, so the only
/// environmental input is the temperature of the radiative sink.
#[cfg(feature = "space")]
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct VacuumModel {
    /// Background radiative sink temperature in kelvin. Must be non-negative.
    /// The default is the cosmic microwave background, 2.725 K.
    pub background_temperature_k: f64,
}

#[cfg(feature = "space")]
impl Default for VacuumModel {
    fn default() -> Self {
        Self {
            background_temperature_k: 2.725,
        }
    }
}

#[cfg(feature = "space")]
impl VacuumModel {
    /// Checks that the background temperature is physically meaningful.
    pub fn validate(&self) -> Result<()> {
        check_non_negative_finite(
            "vacuum.background_temperature_k",
            self.background_temperature_k,
        )
    }
}

/// The physics mode in use.
///
/// Only the variants whose feature is enabled exist. A build with `earth`
/// alone has no `Space` variant, and the reverse. The `full` feature enables
/// both, so the mode can be chosen at runtime.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Environment {
    /// Atmospheric propagation with thermal blooming, turbulence, and convective cooling.
    #[cfg(feature = "earth")]
    Earth(AtmosphericModel),
    /// Vacuum propagation with pure diffraction and radiative cooling.
    #[cfg(feature = "space")]
    Space(VacuumModel),
}

impl Environment {
    /// Returns `true` for [`Environment::Earth`].
    #[must_use]
    pub const fn is_earth(&self) -> bool {
        #[cfg(feature = "earth")]
        {
            matches!(self, Self::Earth(_))
        }
        #[cfg(not(feature = "earth"))]
        {
            false
        }
    }

    /// Returns `true` for [`Environment::Space`].
    #[must_use]
    pub const fn is_space(&self) -> bool {
        #[cfg(feature = "space")]
        {
            matches!(self, Self::Space(_))
        }
        #[cfg(not(feature = "space"))]
        {
            false
        }
    }

    /// Validates the parameters of the active mode.
    pub fn validate(&self) -> Result<()> {
        match self {
            #[cfg(feature = "earth")]
            Self::Earth(model) => model.validate(),
            #[cfg(feature = "space")]
            Self::Space(model) => model.validate(),
        }
    }
}

/// Errors unless `value` is finite and strictly positive.
pub(crate) fn check_positive_finite(field: &'static str, value: f64) -> Result<()> {
    if value.is_finite() && value > 0.0 {
        Ok(())
    } else {
        Err(HeliosError::InvalidConfig {
            field,
            reason: format!("must be finite and > 0, got {value}"),
        })
    }
}

/// Errors unless `value` is finite and not negative.
pub(crate) fn check_non_negative_finite(field: &'static str, value: f64) -> Result<()> {
    if value.is_finite() && value >= 0.0 {
        Ok(())
    } else {
        Err(HeliosError::InvalidConfig {
            field,
            reason: format!("must be finite and >= 0, got {value}"),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_atmosphere_is_valid() {
        assert!(AtmosphericModel::default().validate().is_ok());
    }

    #[test]
    fn humidity_outside_unit_interval_is_rejected() {
        let model = AtmosphericModel {
            relative_humidity: 1.5,
            ..AtmosphericModel::default()
        };
        assert!(matches!(
            model.validate(),
            Err(HeliosError::InvalidConfig {
                field: "atmosphere.relative_humidity",
                ..
            })
        ));
    }

    #[test]
    fn earth_environment_reports_mode() {
        let env = Environment::Earth(AtmosphericModel::default());
        assert!(env.is_earth());
        assert!(!env.is_space());
        assert!(env.validate().is_ok());
    }

    #[cfg(feature = "space")]
    #[test]
    fn space_environment_reports_mode() {
        let env = Environment::Space(VacuumModel::default());
        assert!(env.is_space());
        assert!(!env.is_earth());
        assert!(env.validate().is_ok());
    }

    #[cfg(feature = "space")]
    #[test]
    fn negative_background_temperature_is_rejected() {
        let model = VacuumModel {
            background_temperature_k: -1.0,
        };
        assert!(model.validate().is_err());
    }
}
