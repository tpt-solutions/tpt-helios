# Changelog

All notable changes to this project are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Added

- Cargo workspace with the nine crates from spec section 5, plus the
  `tpt-helios` facade that carries the feature table from spec section 9.
- Dual `MIT OR Apache-2.0` licence files at the workspace root.
- `rust-toolchain.toml` pinning the toolchain.
- `deny.toml` licence policy: MIT, BSD-2-Clause and BSD-3-Clause only. Apache-2.0-only is banned.
- `tpt-helios-core`:
  - `Environment` enum (Earth or Space, gated by feature).
  - `LaserSystemConfig` with `baseline()`, `validate()` and `validate_for()`.
  - `HeliosError` and `Result`.
  - `Grid3`, a contiguous row-major 3D grid.
  - `SimClock`, a fixed-step clock that derives time as `step * dt`.
  - `StateVector` trait for zero-copy state access.
  - `SeededRng`, a documented xoshiro256** generator seeded by SplitMix64.
  - Determinism harness in `tests/determinism.rs`.
- `tpt-helios-optics`:
  - `Field2D`, a square complex field, with Gaussian and circular-aperture initialisers and phase application.
  - 2D FFT wrapper over the `tpt-math` substrate FFT.
  - `propagate::angular_spectrum` (feature `space`): vacuum diffraction. Validated against the Airy pattern and the Rayleigh beam-width law.
  - `lens`: tunable thin lens (`apply_lens`) and an on-axis Fresnel sum (`axial_intensity`). Validated at 1 km and 5 km focal lengths.
- `tpt-helios-thermal`:
  - `diffusion::solve_steady_2d`: steady heat conduction by SOR, with a residual check.
  - `ThermalLens`: temperature rise to index change to phase screen. Validated: the lensed beam focuses to within 0.4 % of the Gaussian focal waist, with a 5.5x focusing ratio.
- Empty placeholder crates for ablation, FEM, MCP, API and sys.
- CI workflow (`.github/workflows/ci.yml`): fmt, clippy, tests on Windows and Linux, a feature matrix, and cargo-deny. Not yet run on GitHub.

### Fixed

- Thermal lens: the temperature grid's symmetry axis is `(n - 1) / 2`. The earlier `n / 2` added a half-cell shift and a spurious linear phase term.
