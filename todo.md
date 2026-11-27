# tpt-helios TODO

Source: `spec.txt` (v0.4.0, Draft). Week ranges are from the spec's roadmap, counted from project start, and are reference only.

## Decisions and assumptions

- Substrate crates are on GitHub under `tpt-solutions`. Missing ones (`tpt-optics`, `tpt-thermodynamics`, `tpt-fluids`, `tpt-materials`, `tpt-chemistry`, `tpt-fem`) exist there and are used as dependencies, not rebuilt.
- Licence: `MIT OR Apache-2.0` for every crate, with `LICENSE-MIT` and `LICENSE-APACHE` at the workspace root. Only MIT, BSD, or dual MIT/Apache-2.0 dependencies are allowed. Apache-2.0-only dependencies are banned.
- Phase 1 development builds use `space`. Default feature stays `earth` for release.
- The `full` feature enables both `earth` and `space`, so the runtime `Environment` enum works in it.
- HDF5 export goes through the `tpt-helios-sys` FFI bridge (MIT). Everything else is pure Rust.
- The deterministic execution path is single-threaded. Parallelism is opt-in and off by default.
- `tpt-helios-atmospheric` and `tpt-helios-vacuum` are modules inside `tpt-helios-optics` and `tpt-helios-thermal`, not separate crates.
- Platforms: Windows 11 first. Linux is added in CI.

## Phase 0: Repository and Tooling

- [ ] `git init` in `c:\Programming\2 WIP\tpt-helios`
- [ ] Create the GitHub repo `tpt-solutions/tpt-helios` and add it as `origin`
- [ ] Create the Cargo workspace root (`Cargo.toml`, `[workspace]` with members)
- [ ] Add `LICENSE-MIT` and `LICENSE-APACHE`
- [ ] Add `README.md`, `.gitignore`, and `CHANGELOG.md`
- [ ] Add `rust-toolchain.toml` (pin the toolchain)
- [ ] Create empty crate stubs: `tpt-helios-core`, `-optics`, `-thermal`, `-ablation`, `-fem`, `-mcp`, `-api`, `-sys`
- [ ] Set `license = "MIT OR Apache-2.0"` in every crate
- [ ] Add `deny.toml` for `cargo-deny`: allow-list MIT, BSD-2/3, MIT/Apache-2.0, ban GPL/AGPL/LGPL, ban Apache-2.0-only
- [ ] Audit licences of all `tpt-*` substrate dependencies and record results
- [ ] Add CI workflow (GitHub Actions): `cargo fmt --check`, `cargo clippy -D warnings`, `cargo test`, `cargo deny check`
- [ ] Add CI matrix for Windows and Linux
- [ ] Add feature-matrix CI job: `earth`, `space`, `full`, `mcp`, `api`
- [ ] Confirm `default = ["earth"]` and the `[features]` table from spec section 9

## Phase 1: Foundations, Configuration & Vacuum Optics (Weeks 1-8)

### Milestone 1.0: Environment & Configuration (Week 1)

- [ ] Implement `Environment` enum (`Earth(AtmosphericModel)`, `Space(VacuumModel)`) in `tpt-helios-core`
- [ ] Implement `LaserSystemConfig` with all fields from spec section 4
- [ ] Wire `target_velocity_mps` to `tpt-math` `Vector3<f64>`
- [ ] Define `MaterialId` enum (starting with `TitaniumAlloy`)
- [ ] Add compile-time `earth` and `space` feature gates
- [ ] Add runtime mode selection (requires both modes in `full`)
- [ ] Implement config validation: reject invalid configs at init (power, range, thermal limits, positive values, `beam_quality_m2 >= 1`)
- [ ] Unit tests for validation: each invalid field, and a valid baseline config
- [ ] Error type in `tpt-helios-core` with a shared `Result` alias

### Milestone 1.1: Grid & Core Types (Weeks 2-3)

- [ ] 3D spatial grid structure (contiguous layout, no clone across module boundaries)
- [ ] Master simulation clock with fixed `Δt`
- [ ] Zero-copy state-vector traits (pass slices)
- [ ] Determinism test harness: same seed and config gives bitwise-identical output across runs
- [ ] Seeded RNG wrapper with a documented, fixed algorithm

### Milestone 1.2: Vacuum Beam Propagation (Weeks 4-5)

- [ ] Gaussian beam initialisation using `tpt-math`
- [ ] Split-Step Fourier propagator in `tpt-helios-optics`, using `tpt-optics` and `tpt-math`
- [ ] FFT wrapper using `tpt-math` / `tpt-simd`
- [ ] Pure diffraction propagation (`space` mode)
- [ ] Validation: vacuum diffraction pattern matches analytical Airy disk
- [ ] Validation test with stated tolerance and reference data

### Milestone 1.3: Static Thermal Lensing (Weeks 6-7)

- [ ] Heat diffusion solver in `tpt-helios-thermal` (using `tpt-thermodynamics`)
- [ ] Map temperature grid to refractive index grid
- [ ] Validation: parabolic temperature profile maps to index profile, and the beam focuses tighter

### Milestone 1.4: Dynamic Beam Waist (Week 8)

- [ ] Simulated tunable lens: phase profile applied at the aperture
- [ ] Validation: focal point moves from 1 km to 5 km by changing the input phase profile

## Phase 2: Earth vs Space Physics Divergence (Weeks 9-16)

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

- [ ] `cargo-deny` passes on every PR
- [ ] Keep the determinism test green on Windows and Linux
- [ ] Doc comments on all public items; `cargo doc` builds without warnings
- [ ] Update `CHANGELOG.md` at each milestone
- [ ] Keep `spec.txt` and this file in sync when the spec changes
