//! Target and structural material identifiers.

/// Materials known to the simulation.
///
/// The list starts with the spec's baseline target. Material property data
/// (specific heat, latent heat, Young's modulus, and so on) is looked up from
/// the substrate crates `tpt-materials` and `tpt-chemistry`, not stored here.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum MaterialId {
    /// Titanium alloy target (the spec's baseline).
    TitaniumAlloy,
}

impl MaterialId {
    /// Stable lowercase name, used by resource URIs such as `helios://materials/{name}`.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::TitaniumAlloy => "titanium_alloy",
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_are_stable() {
        assert_eq!(MaterialId::TitaniumAlloy.name(), "titanium_alloy");
    }
}
