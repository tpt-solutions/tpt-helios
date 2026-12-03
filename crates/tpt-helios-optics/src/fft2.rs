//! Square 2D FFT built on the `tpt-math` substrate FFT.

use tpt_math::signal::fft::{Complex, Fft};

/// In-place 2D FFT of a row-major `n x n` buffer.
///
/// `inverse = false` gives the unnormalised forward transform. `inverse = true`
/// gives the inverse with `1/n^2` scaling, so a forward transform followed by
/// an inverse returns the input.
///
/// # Panics
///
/// Panics if `data.len() != n * n`.
pub fn fft2(data: &mut [Complex<f64>], n: usize, inverse: bool) {
    assert_eq!(data.len(), n * n, "fft2 buffer must be n*n");
    let mut fft = Fft::new();

    // Rows.
    for row in data.chunks_exact_mut(n) {
        let out = transform(&mut fft, row, inverse);
        row.copy_from_slice(&out);
    }

    // Columns, gathered into a scratch buffer.
    let mut column = vec![Complex::new(0.0, 0.0); n];
    for ix in 0..n {
        for iy in 0..n {
            column[iy] = data[iy * n + ix];
        }
        let out = transform(&mut fft, &column, inverse);
        for iy in 0..n {
            data[iy * n + ix] = out[iy];
        }
    }
}

fn transform(fft: &mut Fft, input: &[Complex<f64>], inverse: bool) -> Vec<Complex<f64>> {
    if inverse {
        fft.inverse_normalized(input)
    } else {
        fft.forward_cplx(input)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn forward_then_inverse_round_trips() {
        let n = 16;
        let original: Vec<Complex<f64>> = (0..n * n)
            .map(|k| Complex::new((k as f64 * 0.37).sin(), (k as f64 * 0.11).cos()))
            .collect();
        let mut data = original.clone();
        fft2(&mut data, n, false);
        fft2(&mut data, n, true);
        for (a, b) in data.iter().zip(&original) {
            assert!(
                (a - b).norm() < 1e-12,
                "round trip error {}",
                (a - b).norm()
            );
        }
    }

    #[test]
    fn constant_field_transforms_to_a_single_dc_term() {
        let n = 8;
        let mut data = vec![Complex::new(1.0, 0.0); n * n];
        fft2(&mut data, n, false);
        assert!((data[0] - Complex::new((n * n) as f64, 0.0)).norm() < 1e-9);
        for v in &data[1..] {
            assert!(v.norm() < 1e-9);
        }
    }
}
