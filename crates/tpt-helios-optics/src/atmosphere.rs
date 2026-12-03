//! Atmospheric extinction for Earth mode (Milestone 2.0, Beer-Lambert).
//!
//! Each contribution is given as a specific attenuation in dB/km, which the
//! caller takes from a source they trust. The total is converted to a
//! transmission over a path using `T = 10^(-A L / 10)`, where `A` is the total
//! in dB/km and `L` the path in km. The same law is written in natural units as
//! `T = exp(-alpha z)`, with `alpha = A ln(10) / 10` per km.

/// Specific attenuation contributions, in dB/km.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AtmosphericAbsorption {
    /// Molecular absorption from humidity and gases, dB/km.
    pub molecular_db_per_km: f64,
    /// Aerosol and dust extinction, dB/km.
    pub dust_db_per_km: f64,
    /// Rain extinction, dB/km.
    pub rain_db_per_km: f64,
    /// Fog extinction, dB/km.
    pub fog_db_per_km: f64,
}

impl AtmosphericAbsorption {
    /// Clear air with no aerosol, rain, or fog: molecular absorption only.
    #[must_use]
    pub const fn clear(molecular_db_per_km: f64) -> Self {
        Self {
            molecular_db_per_km,
            dust_db_per_km: 0.0,
            rain_db_per_km: 0.0,
            fog_db_per_km: 0.0,
        }
    }

    /// Sum of all contributions, dB/km.
    #[must_use]
    pub fn total_db_per_km(&self) -> f64 {
        self.molecular_db_per_km + self.dust_db_per_km + self.rain_db_per_km + self.fog_db_per_km
    }

    /// Extinction coefficient in nepers per metre, `alpha`.
    #[must_use]
    pub fn alpha_per_m(&self) -> f64 {
        self.total_db_per_km() * std::f64::consts::LN_10 / 10.0 / 1000.0
    }

    /// Power transmission over `path_m` metres, `exp(-alpha z)`.
    #[must_use]
    pub fn transmission(&self, path_m: f64) -> f64 {
        (-self.alpha_per_m() * path_m).exp()
    }
}

/// Power-law rain attenuation `gamma = k R^alpha` (dB/km), with `R` in mm/h.
///
/// `k` and `alpha` are wavelength and polarisation dependent. The caller
/// supplies them from the appropriate source.
#[must_use]
pub fn rain_attenuation_db_per_km(rain_rate_mm_h: f64, k: f64, alpha: f64) -> f64 {
    k * rain_rate_mm_h.max(0.0).powf(alpha)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn beer_lambert_matches_decibel_form() {
        let a = AtmosphericAbsorption::clear(0.5);
        // 0.5 dB/km over 2 km is 1 dB, a transmission of 10^(-0.1).
        let t = a.transmission(2_000.0);
        assert!((t - 10f64.powf(-0.1)).abs() < 1e-12);
    }

    #[test]
    fn contributions_are_additive() {
        let a = AtmosphericAbsorption {
            molecular_db_per_km: 0.2,
            dust_db_per_km: 0.3,
            rain_db_per_km: 1.0,
            fog_db_per_km: 4.0,
        };
        assert!((a.total_db_per_km() - 5.5).abs() < 1e-12);
    }

    #[test]
    fn fog_attenuates_more_than_clear_air() {
        let clear = AtmosphericAbsorption::clear(0.2);
        let foggy = AtmosphericAbsorption {
            fog_db_per_km: 4.0,
            ..clear
        };
        assert!(foggy.transmission(1000.0) < clear.transmission(1000.0));
    }

    #[test]
    fn rain_power_law() {
        assert!((rain_attenuation_db_per_km(10.0, 0.5, 1.0) - 5.0).abs() < 1e-12);
        assert_eq!(rain_attenuation_db_per_km(-3.0, 0.5, 1.0), 0.0);
    }
}
