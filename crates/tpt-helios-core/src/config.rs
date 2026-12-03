//! Hard, validated laser system parameters (spec section 4).

use crate::environment::{check_non_negative_finite, check_positive_finite, Environment};
use crate::error::{HeliosError, Result};
use crate::material::MaterialId;
use crate::Vector3;

/// Laser system, thermal, engagement and platform parameters.
///
/// Every field is a physical constraint. [`LaserSystemConfig::validate`] rejects
/// invalid values, and the simulation constructors must call it before any
/// state is allocated.
#[derive(Debug, Clone, PartialEq)]
pub struct LaserSystemConfig {
    // Laser parameters
    /// Optical output power in watts. Must be positive.
    pub output_power_watts: f64,
    /// Emission wavelength in nanometres. Must be positive (1064 nm for Nd:YAG).
    pub wavelength_nm: f64,
    /// Beam quality factor M². Must be at least 1 (diffraction limit).
    pub beam_quality_m2: f64,
    /// Output aperture diameter in metres. Must be positive.
    pub aperture_diameter_m: f64,

    // Thermal constraints
    /// Gain medium temperature limit in degrees Celsius. Must be above absolute zero.
    pub max_gain_medium_temp_c: f64,
    /// Heat removal capacity of the coolant loop in watts. Must be positive.
    pub cooling_capacity_watts: f64,
    /// Radiator area in square metres. Non-negative. Space mode requires it to be positive.
    pub radiator_area_m2: f64,

    // Engagement parameters
    /// Distance to the target in metres. Must be positive.
    pub target_distance_m: f64,
    /// Target velocity in metres per second. Components must be finite.
    pub target_velocity_mps: Vector3<f64>,
    /// Target material.
    pub target_material: MaterialId,

    // Platform constraints
    /// Total available electrical power in watts. Must be positive.
    pub power_budget_watts: f64,
    /// System mass in kilograms. Must be positive.
    pub mass_kg: f64,
}

impl LaserSystemConfig {
    /// The spec's example configuration: a 300 kW Nd:YAG laser on a
    /// Mach 1 target at 5 km. It is valid in both Earth and Space mode.
    #[must_use]
    pub fn baseline() -> Self {
        Self {
            output_power_watts: 300_000.0,
            wavelength_nm: 1064.0,
            beam_quality_m2: 1.2,
            aperture_diameter_m: 0.5,
            max_gain_medium_temp_c: 150.0,
            cooling_capacity_watts: 500_000.0,
            radiator_area_m2: 250.0,
            target_distance_m: 5_000.0,
            target_velocity_mps: Vector3::new([300.0, 0.0, 0.0]),
            target_material: MaterialId::TitaniumAlloy,
            power_budget_watts: 1_500_000.0,
            mass_kg: 20_000.0,
        }
    }

    /// Validates every field against its physical constraint.
    ///
    /// The first failing field is reported. The check is mode-independent, so
    /// use [`LaserSystemConfig::validate_for`] to also apply Space-mode rules.
    pub fn validate(&self) -> Result<()> {
        check_positive_finite("output_power_watts", self.output_power_watts)?;
        check_positive_finite("wavelength_nm", self.wavelength_nm)?;
        if !(self.beam_quality_m2.is_finite() && self.beam_quality_m2 >= 1.0) {
            return Err(HeliosError::InvalidConfig {
                field: "beam_quality_m2",
                reason: format!(
                    "must be finite and >= 1 (diffraction limit), got {}",
                    self.beam_quality_m2
                ),
            });
        }
        check_positive_finite("aperture_diameter_m", self.aperture_diameter_m)?;

        if !(self.max_gain_medium_temp_c.is_finite() && self.max_gain_medium_temp_c > -273.15) {
            return Err(HeliosError::InvalidConfig {
                field: "max_gain_medium_temp_c",
                reason: format!(
                    "must be finite and above absolute zero (-273.15 °C), got {}",
                    self.max_gain_medium_temp_c
                ),
            });
        }
        check_positive_finite("cooling_capacity_watts", self.cooling_capacity_watts)?;
        check_non_negative_finite("radiator_area_m2", self.radiator_area_m2)?;

        check_positive_finite("target_distance_m", self.target_distance_m)?;
        let v = &self.target_velocity_mps;
        if !(v.x().is_finite() && v.y().is_finite() && v.z().is_finite()) {
            return Err(HeliosError::InvalidConfig {
                field: "target_velocity_mps",
                reason: format!("components must be finite, got {:?}", [v.x(), v.y(), v.z()]),
            });
        }

        check_positive_finite("power_budget_watts", self.power_budget_watts)?;
        check_positive_finite("mass_kg", self.mass_kg)?;
        Ok(())
    }

    /// Validates the configuration for a given physics mode.
    ///
    /// This runs [`validate`](Self::validate), then the mode's own parameters,
    /// then mode-specific rules. Space mode rejects a zero radiator area,
    /// because it has no convective path.
    pub fn validate_for(&self, env: &Environment) -> Result<()> {
        self.validate()?;
        env.validate()?;
        if env.is_space() && self.radiator_area_m2 <= 0.0 {
            return Err(HeliosError::InvalidConfig {
                field: "radiator_area_m2",
                reason: "must be > 0 in Space mode (radiative cooling is the only heat path)"
                    .to_string(),
            });
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::environment::AtmosphericModel;

    fn earth() -> Environment {
        Environment::Earth(AtmosphericModel::default())
    }

    #[test]
    fn baseline_is_valid() {
        assert_eq!(LaserSystemConfig::baseline().validate(), Ok(()));
    }

    #[test]
    fn baseline_is_valid_in_earth_mode() {
        assert_eq!(LaserSystemConfig::baseline().validate_for(&earth()), Ok(()));
    }

    #[cfg(feature = "space")]
    #[test]
    fn baseline_is_valid_in_space_mode() {
        use crate::environment::VacuumModel;
        let env = Environment::Space(VacuumModel::default());
        assert_eq!(LaserSystemConfig::baseline().validate_for(&env), Ok(()));
    }

    #[cfg(feature = "space")]
    #[test]
    fn space_mode_rejects_zero_radiator() {
        use crate::environment::VacuumModel;
        let env = Environment::Space(VacuumModel::default());
        let cfg = LaserSystemConfig {
            radiator_area_m2: 0.0,
            ..LaserSystemConfig::baseline()
        };
        assert!(matches!(
            cfg.validate_for(&env),
            Err(HeliosError::InvalidConfig {
                field: "radiator_area_m2",
                ..
            })
        ));
        // Earth mode has a convective path, so zero radiator area is fine there.
        assert_eq!(cfg.validate_for(&earth()), Ok(()));
    }

    /// Each invalid value must be rejected, naming the right field.
    #[test]
    fn each_invalid_field_is_rejected() {
        type Mutate = fn(&mut LaserSystemConfig);
        let cases: &[(&str, Mutate)] = &[
            ("output_power_watts", |c| c.output_power_watts = 0.0),
            ("output_power_watts", |c| c.output_power_watts = f64::NAN),
            ("wavelength_nm", |c| c.wavelength_nm = -1064.0),
            ("beam_quality_m2", |c| c.beam_quality_m2 = 0.9),
            ("beam_quality_m2", |c| c.beam_quality_m2 = f64::INFINITY),
            ("aperture_diameter_m", |c| c.aperture_diameter_m = 0.0),
            ("max_gain_medium_temp_c", |c| {
                c.max_gain_medium_temp_c = -300.0
            }),
            ("max_gain_medium_temp_c", |c| {
                c.max_gain_medium_temp_c = f64::NAN
            }),
            ("cooling_capacity_watts", |c| c.cooling_capacity_watts = 0.0),
            ("radiator_area_m2", |c| c.radiator_area_m2 = -1.0),
            ("target_distance_m", |c| c.target_distance_m = 0.0),
            ("target_velocity_mps", |c| {
                c.target_velocity_mps = Vector3::new([f64::NAN, 0.0, 0.0])
            }),
            ("power_budget_watts", |c| c.power_budget_watts = -5.0),
            ("mass_kg", |c| c.mass_kg = 0.0),
        ];
        for (field, mutate) in cases {
            let mut cfg = LaserSystemConfig::baseline();
            mutate(&mut cfg);
            match cfg.validate() {
                Err(HeliosError::InvalidConfig { field: got, .. }) => {
                    assert_eq!(got, *field, "wrong field reported");
                }
                other => panic!("expected rejection of `{field}`, got {other:?}"),
            }
        }
    }

    #[test]
    fn beam_quality_exactly_one_is_accepted() {
        let cfg = LaserSystemConfig {
            beam_quality_m2: 1.0,
            ..LaserSystemConfig::baseline()
        };
        assert_eq!(cfg.validate(), Ok(()));
    }
}
