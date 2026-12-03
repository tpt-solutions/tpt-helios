//! Beam propagation engine for tpt-helios.
//!
//! - [`Field2D`]: a square complex field, with Gaussian and circular-aperture
//!   initialisers.
//! - [`fft2`]: a 2D FFT built on the `tpt-math` substrate FFT.
//! - [`propagate`] (feature `space`): vacuum diffraction by the angular-spectrum
//!   method, which is the linear step of the split-step Fourier scheme. The
//!   nonlinear and turbulence steps are Earth-mode work (Phase 2).
//!
//! Sample coordinates are centred: index `i` maps to `(i - n/2) * dx` metres.

mod fft2;
mod field;
pub mod atmosphere;
pub mod lens;
#[cfg(feature = "earth")]
pub mod turbulence;
#[cfg(feature = "space")]
pub mod propagate;

pub use fft2::fft2;
pub use field::Field2D;
pub use lens::{apply_lens, axial_amplitude, axial_intensity};
pub use tpt_math::signal::fft::Complex;
