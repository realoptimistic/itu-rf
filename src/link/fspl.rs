//! Free-space path loss (Friis transmission equation).
//!
//! This module is **not** an ITU-R Recommendation. Free-space path loss is
//! generic RF physics — the Friis transmission equation — and no ITU-R text,
//! table or procedure is involved. It lives here because every link budget
//! needs it alongside the ITU-R propagation terms.
//!
//! ## Formula
//!
//! ```text
//! FSPL_dB = 20·log₁₀(4π·d·f / c)
//!         = 20·log₁₀(d) + 20·log₁₀(f) − 147.5522
//! ```
//!
//! where `d` is the range in metres and `f` is the carrier frequency in Hz.
//! The constant `−147.5522 dB = 20·log₁₀(4π / c)` with the SI-defined
//! `c = 299_792_458 m/s` (CODATA / 17th CGPM 1983, exact by definition).
//!
//! ## Physical meaning
//!
//! FSPL captures the reduction in power density as the wave front expands
//! over a sphere of radius `d`.  It is independent of antenna gains (those
//! appear separately in the link budget) and of any medium effects (those are
//! in the atmospheric-loss term).

use crate::units::{Decibel, Frequency, Length, hertz, meter};

/// `20·log₁₀(4π / c)` with the SI-defined `c = 299_792_458 m/s`.
///
/// Hard-coded as an `f64` literal so the FSPL hot path stays `const`-foldable
/// — `f64::log10` is not `const fn` in stable Rust, so a runtime derivation
/// would have to be either a `LazyLock` (extra indirection on every call) or
/// recomputed on every call. The literal is pinned to the f64 derivation by
/// the `fspl_constant_matches_derivation` test below, so the constant cannot
/// silently drift away from `20·log₁₀(4π / c)`.
///
/// CODATA / 17th CGPM 1983 defines `c` exactly as 299 792 458 m/s, so this
/// value is fixed for the life of the SI metre.
const FSPL_CONSTANT_DB: f64 = -147.55222;

/// Compute the free-space path loss between two points separated by `range`
/// for a signal at `frequency`.
///
/// Returns the path loss in [`Decibel`], counted positive as a loss:
/// subtract it from the transmit power when assembling a link budget. Below
/// a range of λ/(4π), about 24 mm at 1 GHz, where the far-field formula no
/// longer applies, the value is negative; it is returned unclamped.
///
/// Returns `None` if `range` is zero or non-positive (physically undefined)
/// or if `frequency` is non-positive.
pub fn free_space_path_loss(range: Length, frequency: Frequency) -> Option<Decibel> {
    let d = range.get::<meter>();
    let f = frequency.get::<hertz>();

    if d <= 0.0 || f <= 0.0 {
        return None;
    }

    let fspl = 20.0 * d.log10() + 20.0 * f.log10() + FSPL_CONSTANT_DB;
    Some(Decibel(fspl))
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::units::{SPEED_OF_LIGHT_M_PER_S, gigahertz, meter};
    use approx::{assert_abs_diff_eq, assert_relative_eq};

    /// 1 GHz at 1 km → FSPL ≈ 92.45 dB (textbook value).
    ///
    /// **Why:** pins the absolute level: the km/GHz constant 92.45 dB used
    /// with metres and hertz, a missing 4π, or 10·log₁₀ in place of 20·log₁₀
    /// each move the result by tens of dB.
    #[test]
    fn fspl_1ghz_1km() {
        let range = Length::new::<meter>(1_000.0);
        let freq = Frequency::new::<gigahertz>(1.0);
        let loss = free_space_path_loss(range, freq).unwrap();
        // Textbook: 20·log10(1000) + 20·log10(1e9) − 147.5522
        //         = 60 + 180 − 147.5522 ≈ 92.4478 dB.
        assert_relative_eq!(loss.value(), 92.4478, epsilon = 0.05);
    }

    /// Doubling the range adds 6 dB (inverse-square law).
    ///
    /// **Why:** pins the range term 20·log₁₀(d): 10·log₁₀(d) would add
    /// 3.01 dB per doubling, and a fourth-power law 12.04 dB.
    #[test]
    fn doubling_range_adds_6db() {
        let freq = Frequency::new::<gigahertz>(1.0);
        let l1 = free_space_path_loss(Length::new::<meter>(1_000.0), freq).unwrap();
        let l2 = free_space_path_loss(Length::new::<meter>(2_000.0), freq).unwrap();
        assert_relative_eq!(l2.value() - l1.value(), 6.02, epsilon = 0.05);
    }

    /// Doubling the frequency adds 6 dB.
    ///
    /// **Why:** pins the frequency term 20·log₁₀(f), which a loss written
    /// only in terms of range would lack (0 dB) and 10·log₁₀(f) would halve.
    #[test]
    fn doubling_frequency_adds_6db() {
        let range = Length::new::<meter>(1_000.0);
        let l1 = free_space_path_loss(range, Frequency::new::<gigahertz>(1.0)).unwrap();
        let l2 = free_space_path_loss(range, Frequency::new::<gigahertz>(2.0)).unwrap();
        assert_relative_eq!(l2.value() - l1.value(), 6.02, epsilon = 0.05);
    }

    /// Zero range is physically undefined → None.
    ///
    /// **Why:** log₁₀(0) = −∞, so an unguarded function returns `Some(−∞)`,
    /// which `received_power()` would turn into +∞ dBm.
    #[test]
    fn zero_range_returns_none() {
        assert!(
            free_space_path_loss(Length::new::<meter>(0.0), Frequency::new::<gigahertz>(1.0),)
                .is_none()
        );
    }

    /// A negative range, a zero frequency and a negative frequency each give
    /// `None`, as the function doc promises.
    ///
    /// **Why:** `zero_range_returns_none` checks only the zero range. A guard
    /// written `d == 0.0` would pass a negative range to `log10` and return
    /// `Some(NaN)`, and a guard without the frequency check would return
    /// `Some(−∞)` at 0 Hz and `Some(NaN)` below it.
    #[test]
    fn negative_range_and_non_positive_frequency_return_none() {
        let one_ghz = Frequency::new::<gigahertz>(1.0);
        let one_km = Length::new::<meter>(1_000.0);
        assert_eq!(
            free_space_path_loss(Length::new::<meter>(-1_000.0), one_ghz),
            None
        );
        assert_eq!(
            free_space_path_loss(one_km, Frequency::new::<hertz>(0.0)),
            None
        );
        assert_eq!(
            free_space_path_loss(one_km, Frequency::new::<hertz>(-1e9)),
            None
        );
    }

    /// At 1 mm and 1 GHz, well inside λ/(4π) ≈ 23.9 mm, the loss is the
    /// negative 20·log₁₀(4π·d·f / c) ≈ −27.55 dB.
    ///
    /// **Why:** the function doc says a range below λ/(4π) gives a negative
    /// value, returned unclamped. An implementation that clamped the loss at
    /// 0 dB, returned its absolute value, or returned `None` in the near field
    /// fails here. The 1e-4 dB bound covers the five decimals to which
    /// `FSPL_CONSTANT_DB` is written.
    #[test]
    fn range_below_lambda_over_4pi_gives_negative_loss() {
        let (d_m, f_hz) = (1e-3, 1e9);
        let loss =
            free_space_path_loss(Length::new::<meter>(d_m), Frequency::new::<hertz>(f_hz)).unwrap();
        let expected =
            20.0 * (4.0 * std::f64::consts::PI * d_m * f_hz / SPEED_OF_LIGHT_M_PER_S).log10();
        assert!(loss.value() < 0.0);
        assert_abs_diff_eq!(loss.value(), expected, epsilon = 1e-4);
    }

    /// The hard-coded [`FSPL_CONSTANT_DB`] literal must match the f64
    /// runtime derivation `20·log₁₀(4π / c)` with the SI-defined
    /// `c = 299_792_458 m/s`.
    ///
    /// **Why:** `f64::log10` is not `const fn` in stable Rust, so the
    /// constant cannot be computed at compile time and must live as a
    /// literal. This test pins the literal to the physical derivation
    /// — if anyone ever edits `FSPL_CONSTANT_DB` (or, far less likely,
    /// the SI definition of `c` is revised) without re-running this
    /// test, the drift is caught immediately. The `1e-5 dB` tolerance
    /// accommodates the last-bit f64 rounding in the `log10` itself
    /// (well below the precision of any tabulated link-budget reference).
    #[test]
    fn fspl_constant_matches_derivation() {
        let derived = 20.0_f64 * (4.0 * std::f64::consts::PI / SPEED_OF_LIGHT_M_PER_S).log10();
        assert!(
            (FSPL_CONSTANT_DB - derived).abs() < 1e-5,
            "FSPL_CONSTANT_DB drift: stored {FSPL_CONSTANT_DB}, derived {derived}",
        );
    }
}
