# tpt-helios

A high-fidelity multiphysics digital twin for high-energy laser (HEL) systems.
It models the whole lifecycle of a directed-energy weapon, from electrical
pumping and gain-medium cooling, through atmospheric or vacuum beam
propagation, to laser-matter interaction at the target.

Pure Rust. It builds on the `tpt-*` scientific substrate and does not wrap
legacy C++ or Fortran code. The one exception is the MIT-licensed FFI bridge
`tpt-helios-sys`, used for HDF5 export.

## Status

Early development. Phase 0 (tooling) and Milestone 1.0 to 1.1 (configuration,
environment, core types, determinism harness) are implemented. See
[todo.md](todo.md) for the full roadmap and [spec.txt](spec.txt) for the design.

## Physics modes

- **Earth** (`earth`, default): thermal blooming, turbulence, absorption, convective cooling.
- **Space** (`space`): pure diffraction, radiative cooling only.
- **Full** (`full`): both modes compiled in, selectable at runtime.

## Features

| Feature | Enables |
|---|---|
| `earth` (default) | Earth-mode physics |
| `space` | Space-mode physics |
| `mcp` | Model Context Protocol server (`tpt-helios-mcp`) |
| `api` | REST/WebSocket server (`tpt-helios-api`) |
| `full` | `earth`, `space`, `mcp`, `api` |

## Crates

| Crate | Role |
|---|---|
| `tpt-helios` | Facade and feature table |
| `tpt-helios-core` | Environment, configuration, grid, clock, RNG |
| `tpt-helios-optics` | Beam propagation |
| `tpt-helios-thermal` | Heat transfer and fluid dynamics |
| `tpt-helios-ablation` | Laser-matter interaction |
| `tpt-helios-fem` | Structural integrity |
| `tpt-helios-mcp` | MCP server (optional) |
| `tpt-helios-api` | REST/WebSocket API (optional) |
| `tpt-helios-sys` | HDF5 FFI bridge |

## Building and testing

Requires the toolchain pinned in `rust-toolchain.toml`. Git must be able to
reach `github.com` to fetch the `tpt-math` substrate.

```sh
cargo test -p tpt-helios-core --features full
cargo fmt --all -- --check
cargo clippy --workspace --all-targets -- -D warnings
cargo deny check
```

## Licence

Dual-licensed under [MIT](LICENSE-MIT) or [Apache-2.0](LICENSE-APACHE), at your option.

Dependencies must be MIT, BSD, or dual MIT/Apache-2.0. Apache-2.0-only,
GPL, AGPL and LGPL dependencies are banned (see `deny.toml`).
