# tpt-helios TODO

Source: `spec.txt` (v0.4.0, Draft). Week ranges are from the spec's roadmap, counted from project start, and are reference only.

Status key: `[x]` done and verified locally (tests, clippy, cargo-deny). `[~]` done with a noted deviation or limit. `[ ]` not started.

## Decisions and assumptions

- Substrate crates are on GitHub under `tpt-solutions`. Missing ones (`tpt-optics`, `tpt-thermodynamics`, `tpt-fluids`, `tpt-materials`, `tpt-chemistry`, `tpt-fem`) exist there and are used as dependencies, not rebuilt.
- Substrate dependencies are pinned to commit `28708b7c04c19ba990ad76e9a0dad9a4975cb562` (`tpt-math`), so deterministic results do not move with upstream changes.
- Licence: `MIT OR Apache-2.0` for every crate, with `LICENSE-MIT` and `LICENSE-APACHE` at the workspace root. Only MIT, BSD, or dual MIT/Apache-2.0 dependencies are allowed. Apache-2.0-only dependencies are banned.
- Phase 1 development builds use `space`. Default feature stays `earth` for release.
- The `full` feature enables both `earth` and `space`, so the runtime `Environment` enum works in it. The facade's `full` also includes `mcp` and `api`, as in spec section 9.
- HDF5 export goes through the `tpt-helios-sys` FFI bridge (MIT). Everything else is pure Rust.
- The deterministic execution path is single-threaded. Parallelism is opt-in and off by default.
- `tpt-helios-atmospheric` and `tpt-helios-vacuum` are modules inside `tpt-helios-optics` and `tpt-helios-thermal`, not separate crates.
- Platforms: Windows 11 first. Linux is added in CI.
- Added beyond the stub list: a `tpt-helios` facade crate that carries the spec section 9 feature table, since a virtual workspace cannot own features.
- All workspace crates are `publish = false`. They depend on a git-only substrate, which crates.io does not accept. Revisit when `tpt-math` is published.
- The MCP (`tpt-helios-mcp`) and API (`tpt-helios-api`) crates are placeholders. Licence policy rules out Apache-2.0-only MCP libraries, so the choice of implementation is open.
- The angular-spectrum method is used for vacuum diffraction. It is the exact linear step of split-step Fourier, and vacuum has no nonlinear step. Sampling limits apply: the window must hold the diffracted light, and `z < n dx^2 / lambda`.
- For focal distances beyond the angular-spectrum alias limit (kilometres), the tunable lens uses a direct on-axis Fresnel sum, not the FFT.
- The thermal-lens validation uses a temperature rise of about 1000 K. This is an artificial value, chosen so the focal length (about 2.2 m) fits the grid. Real gain-medium rises give weaker lenses.

## Phase 0: Repository and Tooling

- [x] `git init` in `c:\Programming\2 WIP\tpt-helios` (already present, with one commit)
- [x] Create the GitHub repo `tpt-solutions/tpt-helios` and add it as `origin` (already present; `origin` matches the remote's `master`)
- [x] Create the Cargo workspace root (`Cargo.toml`, `[workspace]` with members)
- [x] Add `LICENSE-MIT` and `LICENSE-APACHE`
- [x] Add `README.md`, `.gitignore`, and `CHANGELOG.md`
- [x] Add `rust-toolchain.toml` (pin the toolchain, 1.100.0)
- [x] Create empty crate stubs: `tpt-helios-core`, `-optics`, `-thermal`, `-ablation`, `-fem`, `-mcp`, `-api`, `-sys` (plus the `tpt-helios` facade; see decisions)
- [x] Set `license = "MIT OR Apache-2.0"` in every crate (inherited from `[workspace.package]`)
- [x] Add `deny.toml` for `cargo-deny`: allow-list MIT, BSD-2/3, MIT/Apache-2.0, ban GPL/AGPL/LGPL, ban Apache-2.0-only
- [x] Audit licences of all `tpt-*` substrate dependencies and record results. `cargo deny list`: every crate in the graph is MIT or dual MIT/Apache-2.0 (`libm` is MIT only). None is Apache-2.0 only. Recorded here, so the audit is repeatable with `cargo deny check`.
- [~] Add CI workflow (GitHub Actions): `cargo fmt --check`, `cargo clippy -D warnings`, `cargo test`, `cargo deny check`. Written in `.github/workflows/ci.yml`. Not yet run on GitHub, because nothing has been pushed.
- [~] Add CI matrix for Windows and Linux. Written in the workflow (`windows-latest`, `ubuntu-latest`). Only Windows has been run locally.
- [~] Add feature-matrix CI job: `earth`, `space`, `full`, `mcp`, `api`. Written in the workflow. Each feature set builds locally on Windows.
- [x] Confirm `default = ["earth"]` and the `[features]` table from spec section 9

## Phase 1: Foundations, Configuration & Vacuum Optics (Weeks 1-8)

### Milestone 1.0: Environment & Configuration (Week 1)

- [x] Implement `Environment` enum (`Earth(AtmosphericModel)`, `Space(VacuumModel)`) in `tpt-helios-core`. Each variant exists only when its feature is enabled.
- [x] Implement `LaserSystemConfig` with all fields from spec section 4
- [x] Wire `target_velocity_mps` to `tpt-math` `Vector3<f64>` (`tpt_math::linalg_fixed::Vector3`)
- [x] Define `MaterialId` enum (starting with `TitaniumAlloy`)
- [x] Add compile-time `earth` and `space` feature gates
- [x] Add runtime mode selection (requires both modes in `full`)
- [x] Implement config validation: reject invalid configs at init (power, range, thermal limits, positive values, `beam_quality_m2 >= 1`)
- [x] Unit tests for validation: each invalid field, and a valid baseline config
- [x] Error type in `tpt-helios-core` with a shared `Result` alias

### Milestone 1.1: Grid & Core Types (Weeks 2-3)

- [x] 3D spatial grid structure (contiguous layout, no clone across module boundaries)
- [x] Master simulation clock with fixed `Δt` (time is `step * dt`, to avoid drift)
- [x] Zero-copy state-vector traits (pass slices)
- [x] Determinism test harness: same seed and config gives bitwise-identical output across runs
- [x] Seeded RNG wrapper with a documented, fixed algorithm (xoshiro256** seeded by SplitMix64). The known-answer values were checked against an independent Python implementation.

### Milestone 1.2: Vacuum Beam Propagation (Weeks 4-5)

- [~] Gaussian beam initialisation using `tpt-math`. Implemented, but uses `std` `exp`, not `tpt-math`. No `tpt-math` function was needed for the initialiser.
- [~] Split-Step Fourier propagator in `tpt-helios-optics`, using `tpt-optics` and `tpt-math`. Vacuum has no nonlinear step, so the propagator is the angular-spectrum method. `tpt-optics` is not used yet.
- [x] FFT wrapper using `tpt-math` (`tpt_math::signal::fft::Fft`), with a 2D row-column transform
- [x] Pure diffraction propagation (`space` mode), gated by the `space` feature
- [x] Validation: vacuum diffraction pattern matches analytical Airy disk. Geometry: D = 1 mm, lambda = 1 um, z = 4 m, sampling D/16 on a 2048 grid. Measured: first null at 4.875 mm against analytic 4.879 mm (0.08 %). Maximum profile error 0.0075 of peak, against a tolerance of 0.05.
- [x] Validation test with stated tolerance and reference data. Reference: `[2 J1(v)/v]^2`, with J1 by the periodic trapezoid rule. Also checks Gaussian width against the Rayleigh law (relative error below 1e-3) and power conservation (below 1e-9).

### Milestone 1.3: Static Thermal Lensing (Weeks 6-7)

- [~] Heat diffusion solver in `tpt-helios-thermal` (using `tpt-thermodynamics`). Steady-state SOR solver on a 2D cross-section, with a discrete-residual check. `tpt-thermodynamics` is not used yet.
- [x] Map temperature grid to refractive index grid (`dn = (dn/dT) dT`, then phase `k L dn`, bilinear sampling onto the optical grid)
- [x] Validation: parabolic temperature profile maps to index profile, and the beam focuses tighter. Measured: phase matches its parabola to 0.15 rad within 2 w0 (tolerance 0.5 rad). Focus at z = 2.144 m with peak-equivalent radius 0.3678 mm, against analytic 0.3694 mm (0.4 %). Unlensed beam is 2.03 mm there (focusing ratio 5.5).
- [x] Fixed during validation: the temperature grid's symmetry axis is at `(n - 1) / 2`, not `n / 2`. The half-cell offset added a spurious linear phase term.

### Milestone 1.4: Dynamic Beam Waist (Week 8)

- [x] Simulated tunable lens: phase profile applied at the aperture (`tpt_helios_optics::apply_lens`)
- [x] Validation: focal point moves from 1 km to 5 km by changing the input phase profile. Uses an on-axis Fresnel sum, because the angular-spectrum grid cannot reach 1 km or 5 km at this sampling. Measured: the peak is within 2 scan steps of the programmed focal length for both 1 km and 5 km.

## Phase 2: Earth vs Space Physics Divergence (Weeks 9-16)

Not started.

### Milestone 2.0: Environment-Specific Physics (Week 9)

- [ ] `tpt-helios-atmospheric` module: thermal blooming, turbulence, absorption (Beer-Lambert: humidity, dust, rain, fog)
- [ ] `tpt-helios-vacuum` module: pure diffraction and radiative cooling
- [ ] Validation: identical configs in both modes. Earth shows defocus, Space keeps focus

### Milestone 2.1: Atmospheric Turbulence (Weeks 10-11)

- [ ] Kolmogorov phase screens in `tpt-helios-optics` (Earth only)
- [ ] Phase screen statistics test against theoretical structure function
- [ ] Deterministic phase screens from seed

### Milestone 2.2: Convective vs Radiative Cooling (Weeks 12-14)

- [ ] Earth coolant loops: couple `tpt-helios-thermal` with `tpt-fluids` (Navier-Stokes)
- [ ] Earth: convective cooling of the gain medium (air or liquid)
- [ ] Earth: gravity effects on coolant flow
- [ ] Space radiative cooling model (radiator area, `radiator_area_m2`)
- [ ] Space: no convective path, no gravity term, pump-driven loops only
- [ ] Validation: energy balance closes in both modes

### Milestone 2.3: Thermal Blooming (Weeks 15-16)

- [ ] Two-way coupling (Earth): beam heats air, air lowers refractive index, beam defocuses
- [ ] Validation: defocus grows with power and dwell time
- [ ] Validation: Space mode shows no thermal blooming

## Phase 3: Laser-Matter Interaction & Ablation (Weeks 17-24)

Not started. Validation needs published heating curves and plasma data, which have not been sourced.

### Milestone 3.1: Surface Heating & Phase Changes (Weeks 17-19)

- [ ] `tpt-helios-ablation` crate: couple with `tpt-materials` for temperature rise
- [ ] Phase transitions: solid → liquid → gas → plasma
- [ ] Use specific heat and latent heat from `tpt-materials` / `tpt-chemistry`
- [ ] Target interaction step: absorbed energy density at the target plane
- [ ] Validation against published heating curves for `TitaniumAlloy`

### Milestone 3.2: Plasma Shielding & Opacity (Weeks 20-22)

- [ ] Plasma plume model
- [ ] Plasma opacity from `tpt-chemistry` / `tpt-materials`
- [ ] Plasma shielding feedback on incident energy
- [ ] Validation: shielding reduces absorbed energy above the threshold

### Milestone 3.3: Ablation Momentum Transfer (Weeks 23-24)

- [ ] Ablation pressure at the target surface
- [ ] Momentum transfer ("kick") on the target
- [ ] Validation: momentum conservation check

## Phase 4: Structural Integrity & Full Integration (Weeks 25-32)

Not started.

### Milestone 4.1: Optical Mount Stress & Deformation (Weeks 25-27)

- [ ] `tpt-helios-fem` crate using `tpt-fem` and `tpt-materials`
- [ ] Thermal expansion and stress tensors (Young's modulus, expansion coefficients)
- [ ] Couple thermal loads from `tpt-helios-thermal` to the FEM mesh
- [ ] Resonance check for mounts and deformable mirrors
- [ ] Flag catastrophic optical damage when limits are exceeded (pipeline step 5)
- [ ] Validation: known analytical thermal-stress case

### Milestone 4.2: Closed-Loop Multiphysics Engine (Weeks 28-30)

- [ ] Master execution loop in `tpt-helios-core`, running the full pipeline in spec section 6:
  - [ ] State initialisation / update
  - [ ] Thermal solve
  - [ ] Optical property update
  - [ ] Beam propagation
  - [ ] Target interaction
  - [ ] Structural check
  - [ ] Telemetry and output
- [ ] Decoupled solvers coupled only at boundary interfaces
- [ ] Full-loop determinism test

### Milestone 4.3: Telemetry, Export & Validation (Weeks 31-32)

- [ ] VTK export (pure Rust writer)
- [ ] HDF5 export via `tpt-helios-sys` (MIT FFI bridge to the C library)
- [ ] Telemetry record format for post-processing and streaming
- [ ] Full-system simulation runs
- [ ] Validate against published empirical baselines (document the sources)

## Phase 5: AI Integration & External Interfaces (Weeks 33-40)

Not started. The MCP and API crates are placeholders.

### Milestone 5.1: MCP Server Foundation (Weeks 33-35)

- [ ] Scaffold `tpt-helios-mcp` with an MIT-licensed MCP server implementation (`mcp` feature)
- [ ] Tool: `helios_run_simulation`
- [ ] Tool: `helios_get_thermal_profile`
- [ ] Tool: `helios_get_beam_waist`
- [ ] Resource: `helios://materials/{name}`
- [ ] Resource: `helios://runs/{id}/telemetry`
- [ ] Validation: drive a simulation end-to-end from a Claude MCP client

### Milestone 5.2: Advanced AI Tools & Prompts (Weeks 36-38)

- [ ] Tool: `helios_check_structural_integrity`
- [ ] Tool: `helios_optimize_parameters` (parameter sweeps via `tpt-math`)
- [ ] Prompt: `helios_diagnose_failure`
- [ ] Prompt: `helios_suggest_coolant_design`
- [ ] Validation: an autonomous agent finds a coolant geometry that cuts peak gain-medium temperature by more than 5%

### Milestone 5.3: REST/WebSocket API (Weeks 39-40)

- [ ] Scaffold `tpt-helios-api` with `axum` (MIT) behind the `api` feature
- [ ] REST endpoints to start, query, and stop runs
- [ ] WebSocket telemetry stream
- [ ] Validation: drive a full simulation end-to-end from a Python script

## Cross-cutting (ongoing)

- [x] `cargo-deny` passes on every PR (checked locally; CI not yet run)
- [~] Keep the determinism test green on Windows and Linux (Windows only so far)
- [x] Doc comments on all public items; `cargo doc` builds without warnings (`missing_docs` is a workspace lint, enforced by clippy `-D warnings`)
- [x] Update `CHANGELOG.md` at each milestone (Phase 0 and Milestones 1.0 to 1.4)
- [ ] Keep `spec.txt` and this file in sync when the spec changes
