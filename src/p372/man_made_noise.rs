//! Man-made noise figure and temperature (ITU-R P.372-16, §6.1).
//!
//! [`ManMadeNoise::for_environment`] computes the median outdoor man-made
//! noise figure and equivalent noise temperature for a given environment
//! category and frequency, following P.372-16 §6.1, eq. 15.
//!
//! [`ManMadeNoiseDeviations::for_environment`] returns the Table 2 decile
//! deviations for use in probabilistic link budgets and margin analysis.
//!
//! ## Scope
//!
//! Covers **outdoor** environments only (§6.1).  Indoor noise (§6.2) is
//! excluded — only two sparse data points exist in Table 3.
//!
//! ## Frequency range
//!
//! The range depends on the curve. P.372-16 §6.1.1 states that eq. 15 "is
//! valid in the range 0.3 to 250 MHz for all the environmental categories
//! except those of curves D and E as indicated on the Figure":
//!
//! | Category | Curve | Range |
//! |---|---|---|
//! | City, Residential, Rural | A, B, C | 0.3–250 MHz |
//! | Quiet rural | D | 0.3–30 MHz, as drawn in Fig. 39 |
//!
//! Curve D is man-made noise reflected by the ionosphere, observed below the
//! extraordinary-wave critical frequency fxF2 (§6.1.1). Outside a curve's
//! range the formula is still evaluated, with no clamping; the value is then
//! an extrapolation by this crate, and it is up to the caller whether to use
//! it. Non-positive or NaN frequencies are rejected at the constructor
//! (`None` return) because `log₁₀(f_MHz)` is undefined there.
//!
//! # Attribution
//!
//! The `(c, d)` coefficients and the decile deviations in this module are
//! published by the International Telecommunication Union in Recommendation
//! ITU-R P.372-16 (08/2022) § 6.1, Tables 1 and 2, and are reproduced here
//! with attribution for the sole purpose of implementing that Recommendation.
//! See the `NOTICE` file at the repository root.

use crate::units::{Frequency, megahertz};

/// Outdoor environment category for man-made noise (P.372-16 §6.1, Table 1).
///
/// Each variant encodes the `(c, d)` coefficients from Table 1 used in
/// `F_am = c − d · log(f_MHz)`.
///
/// The variants are the categories of Table 1, under the names and curve
/// letters that Table 1 and Fig. 39 give them.  P.372-16 does not define the
/// categories any further: §6.1.1 calls them typical outdoor environments,
/// and §1.1 (Note 5) says the data represent each one "with typical levels of
/// electrical and electronic activity operating normally, at typical
/// distances for that environment".  Which category fits a site is the
/// caller's judgement.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoiseEnvironment {
    /// City (curve A, c = 76.8, d = 27.7).  Table 2 lists it as "City" too;
    /// P.372-16 §6.1.1 leads into that table with "For the business,
    /// residential and rural categories, …".
    City,
    /// Residential (curve B, c = 72.5, d = 27.7).
    Residential,
    /// Rural (curve C, c = 67.2, d = 27.7).
    Rural,
    /// Quiet rural (curve D, c = 53.6, d = 28.6).  P.372-16 §6.1.1
    /// describes curve D as man-made noise reflected by the ionosphere,
    /// observed below the extraordinary-wave critical frequency fxF2, and
    /// Fig. 39 draws it from 0.3 to 30 MHz only. Above 30 MHz
    /// [`ManMadeNoise::for_environment`] still returns eq. 15, extrapolated.
    /// No Table 2 deviations exist for this category —
    /// [`ManMadeNoiseDeviations::for_environment`] returns `None`.
    QuietRural,
}

impl NoiseEnvironment {
    /// `(c, d)` coefficients from P.372-16 Table 1.
    fn coefficients(self) -> (f64, f64) {
        match self {
            Self::City => (76.8, 27.7),
            Self::Residential => (72.5, 27.7),
            Self::Rural => (67.2, 27.7),
            Self::QuietRural => (53.6, 28.6),
        }
    }
}

/// Median man-made noise figure and equivalent noise temperature
/// (ITU-R P.372-16 §6.1, eq. 15).
///
/// Construct with [`ManMadeNoise::for_environment`]. Pass
/// [`temperature_k`][ManMadeNoise::temperature_k] as `noise_temperature_k`
/// to [`SnrService::compute`][crate::link::SnrService::compute], or add it
/// to [`SkyNoiseTemperature::total_k`][crate::p372::SkyNoiseTemperature::total_k]
/// first and pass the sum.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ManMadeNoise {
    /// Median noise figure `F_am = c − d · log(f_MHz)` (dB).
    pub noise_figure_db: f64,
    /// Equivalent noise temperature `290 · 10^(F_am / 10)` (K).
    pub temperature_k: f64,
}

impl ManMadeNoise {
    /// Median man-made noise figure and temperature for the given
    /// outdoor environment (P.372-16 §6.1, eq. 15).
    ///
    /// ## Formula
    ///
    /// ```text
    /// F_am = c − d · log₁₀(f_MHz)            [dB]    (eq. 15)
    /// T_man = 290 · 10^(F_am / 10)           [K]
    /// ```
    ///
    /// where `c` and `d` are taken from Table 1 for the given
    /// `environment`.
    ///
    /// ## Domain
    ///
    /// P.372-16 §6.1.1 states eq. 15 for **0.3–250 MHz** for City,
    /// Residential and Rural. It excepts curve D "as indicated on the
    /// Figure", and Fig. 39 draws Quiet rural over **0.3–30 MHz** only.
    /// Frequencies outside these ranges are not clamped or refused: the
    /// result there extends eq. 15 beyond what P.372-16 states, and whether
    /// it is meaningful for a given link is the caller's judgement.
    ///
    /// Returns `None` when `frequency` is non-positive or `NaN` —
    /// the `log₁₀(f_MHz)` term in eq. 15 is undefined there. The
    /// `!(f_mhz > 0.0)` guard form (rather than `f_mhz <= 0.0`) is
    /// the cheapest way to catch both `≤ 0` and `NaN`.
    ///
    /// ## Example
    ///
    /// ```rust
    /// use itu_rf::prelude::{ManMadeNoise, NoiseEnvironment};
    /// use itu_rf::units::{Frequency, megahertz};
    ///
    /// // City environment at 10 MHz.
    /// let noise = ManMadeNoise::for_environment(
    ///     Frequency::new::<megahertz>(10.0),
    ///     NoiseEnvironment::City,
    /// ).unwrap();
    /// // F_am = 76.8 − 27.7 × log10(10) = 49.1 dB
    /// assert!((noise.noise_figure_db - 49.1).abs() < 0.05);
    /// ```
    pub fn for_environment(frequency: Frequency, environment: NoiseEnvironment) -> Option<Self> {
        let f_mhz = frequency.get::<megahertz>();
        // `!(f_mhz > 0.0)` deliberately rejects both `<= 0.0` *and*
        // `NaN` (every comparison with `NaN` is false, so the
        // negation succeeds). A naive `<= 0.0` guard would leak `NaN`
        // straight into the `log₁₀(f_MHz)` term below. Silence the
        // partial-ord lint: this *is* the textbook idiom.
        #[allow(clippy::neg_cmp_op_on_partial_ord)]
        if !(f_mhz > 0.0) {
            return None;
        }
        let (c, d) = environment.coefficients();
        let noise_figure_db = c - d * f_mhz.log10();
        let temperature_k = 290.0 * 10_f64.powf(noise_figure_db / 10.0);
        Some(Self {
            noise_figure_db,
            temperature_k,
        })
    }
}

/// Decile deviations for man-made noise (P.372-16 §6.1, Table 2).
///
/// Deviations are log-normal on each side of the median.  The upper and lower
/// decile deviations with **time** and **location** are the σ-like parameters
/// of the two half-normal distributions described in §7.1.
///
/// Use these when a stochastic or margin-based analysis is required.
/// For deterministic link budgets, use only [`ManMadeNoise`].
///
/// No Table 2 entry exists for [`NoiseEnvironment::QuietRural`];
/// [`ManMadeNoiseDeviations::for_environment`] returns `None` for that variant.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ManMadeNoiseDeviations {
    /// Upper decile deviation with time (dB).
    pub upper_time_db: f64,
    /// Lower decile deviation with time (dB).
    pub lower_time_db: f64,
    /// Upper decile deviation with location (dB).
    pub upper_location_db: f64,
    /// Lower decile deviation with location (dB).
    pub lower_location_db: f64,
}

impl ManMadeNoiseDeviations {
    /// Decile deviations for probabilistic / margin analysis
    /// (P.372-16 §6.1, Table 2).
    ///
    /// Returns `None` for [`NoiseEnvironment::QuietRural`] — no Table 2
    /// entry exists for that category.
    ///
    /// ## Example
    ///
    /// ```rust
    /// use itu_rf::prelude::{ManMadeNoiseDeviations, NoiseEnvironment};
    ///
    /// let dev = ManMadeNoiseDeviations::for_environment(NoiseEnvironment::City).unwrap();
    /// assert_eq!(dev.upper_time_db, 11.0);
    ///
    /// assert!(ManMadeNoiseDeviations::for_environment(NoiseEnvironment::QuietRural).is_none());
    /// ```
    pub fn for_environment(environment: NoiseEnvironment) -> Option<Self> {
        match environment {
            NoiseEnvironment::City => Some(Self {
                upper_time_db: 11.0,
                lower_time_db: 6.7,
                upper_location_db: 8.4,
                lower_location_db: 8.4,
            }),
            NoiseEnvironment::Residential => Some(Self {
                upper_time_db: 10.6,
                lower_time_db: 5.3,
                upper_location_db: 5.8,
                lower_location_db: 5.8,
            }),
            NoiseEnvironment::Rural => Some(Self {
                upper_time_db: 9.2,
                lower_time_db: 4.6,
                upper_location_db: 6.8,
                lower_location_db: 6.8,
            }),
            NoiseEnvironment::QuietRural => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::units::{Frequency, megahertz};
    use approx::{assert_abs_diff_eq, assert_relative_eq};

    fn mmn(f_mhz: f64, env: NoiseEnvironment) -> ManMadeNoise {
        ManMadeNoise::for_environment(Frequency::new::<megahertz>(f_mhz), env)
            .expect("valid positive frequency")
    }

    /// City at 10 MHz: F_am = 76.8 − 27.7 × 1 = 49.1 dB.
    ///
    /// **Why:** at 10 MHz log₁₀ f = 1, so F_am = c − d.  A City c or d
    /// mistyped from Table 1, or eq. 15 evaluated with the natural logarithm
    /// (13.0 dB), fails the 0.05 dB bound.
    #[test]
    fn city_10mhz_noise_figure() {
        let noise = mmn(10.0, NoiseEnvironment::City);
        assert_relative_eq!(noise.noise_figure_db, 49.1, epsilon = 0.05);
    }

    /// QuietRural at 10 MHz: F_am = 53.6 − 28.6 × 1 = 25.0 dB.
    ///
    /// **Why:** checks the only environment with d ≠ 27.7; a coefficient
    /// copy-paste error between City and QuietRural would be caught here.
    #[test]
    fn quiet_rural_10mhz_noise_figure() {
        let noise = mmn(10.0, NoiseEnvironment::QuietRural);
        assert_relative_eq!(noise.noise_figure_db, 25.0, epsilon = 0.05);
    }

    /// Quiet rural above 30 MHz, the end of curve D in Fig. 39, still
    /// returns eq. 15 extrapolated: at 100 MHz, F_am = 53.6 − 28.6 × 2 =
    /// −3.6 dB.
    ///
    /// **Why:** the crate extrapolates every curve instead of refusing it,
    /// and leaves the decision to the caller. A per-curve range guard
    /// (`None` above 30 MHz) or a clamp of f to 30 MHz (which gives
    /// 11.35 dB) would both fail here.
    #[test]
    fn quiet_rural_above_30mhz_is_extrapolated() {
        let noise = ManMadeNoise::for_environment(
            Frequency::new::<megahertz>(100.0),
            NoiseEnvironment::QuietRural,
        )
        .expect("Quiet rural above 30 MHz still returns Some");
        assert_abs_diff_eq!(noise.noise_figure_db, -3.6, epsilon = 1e-9);
    }

    /// City, Residential and Rural above 250 MHz, the end of their stated
    /// range, still return eq. 15 extrapolated. At 300 MHz,
    /// 27.7 · log₁₀(300) = 68.616 258 756 dB, so F_am = 8.183 741 244,
    /// 3.883 741 244 and −1.416 258 756 dB.
    ///
    /// **Why:** the same no-refusal rule as for Quiet rural, for the three
    /// curves that end at 250 MHz. A guard returning `None` above 250 MHz
    /// fails the `expect`, and clamping f to 250 MHz shifts every value by
    /// 2.19 dB (City would read 10.38 dB).
    #[test]
    fn city_residential_rural_above_250mhz_are_extrapolated() {
        for (env, expected_db) in [
            (NoiseEnvironment::City, 8.183_741_244),
            (NoiseEnvironment::Residential, 3.883_741_244),
            (NoiseEnvironment::Rural, -1.416_258_756),
        ] {
            let noise = ManMadeNoise::for_environment(Frequency::new::<megahertz>(300.0), env)
                .unwrap_or_else(|| panic!("{env:?} above 250 MHz still returns Some"));
            assert_abs_diff_eq!(noise.noise_figure_db, expected_db, epsilon = 1e-9);
        }
    }

    /// temperature_k == 290 · 10^(noise_figure_db / 10) for all environments.
    ///
    /// **Why:** guards the struct construction — a field assignment typo or
    /// independent rounding would break downstream callers silently.
    #[test]
    fn temperature_matches_noise_figure() {
        let freqs = [1.0_f64, 10.0, 100.0];
        let envs = [
            NoiseEnvironment::City,
            NoiseEnvironment::Residential,
            NoiseEnvironment::Rural,
            NoiseEnvironment::QuietRural,
        ];
        for f in freqs {
            for env in envs {
                let noise = mmn(f, env);
                let expected_t = 290.0 * 10_f64.powf(noise.noise_figure_db / 10.0);
                assert_relative_eq!(noise.temperature_k, expected_t, epsilon = 1e-3);
            }
        }
    }

    /// Higher frequency → lower noise figure, in all four environments,
    /// between 1 and 30 MHz (inside every curve's stated range).
    ///
    /// **Why:** guards the sign of the frequency term; an inverted log would
    /// produce increasing noise with frequency, contradicting the spec.
    #[test]
    fn higher_frequency_reduces_noise() {
        for env in [
            NoiseEnvironment::City,
            NoiseEnvironment::Residential,
            NoiseEnvironment::Rural,
            NoiseEnvironment::QuietRural,
        ] {
            let low = mmn(1.0, env);
            let high = mmn(30.0, env);
            assert!(
                high.noise_figure_db < low.noise_figure_db,
                "{env:?}: F_am should decrease with frequency",
            );
        }
    }

    /// Every environment's eq. 15 coefficients are those of P.372-16 Table 1:
    /// F_am(1 MHz) = c and F_am(10 MHz) = c − d, to 1e-9 dB, at two
    /// frequencies inside every curve's stated range.
    ///
    /// **Why:** the other value tests cover City and Quiet rural only, and
    /// the ordering test would pass a Residential or Rural c or d off by a
    /// tenth of a dB, or a d copied from Quiet rural's 28.6.  Here each
    /// coefficient of each row is checked against a literal typed from the
    /// table.
    #[test]
    fn coefficients_match_table1() {
        // (c, d) from ITU-R P.372-16 (08/2022) § 6.1 Table 1, published by the
        // International Telecommunication Union and reproduced with
        // attribution as test reference values. See the `NOTICE` file at the
        // repository root.
        for (env, c, d) in [
            (NoiseEnvironment::City, 76.8, 27.7),
            (NoiseEnvironment::Residential, 72.5, 27.7),
            (NoiseEnvironment::Rural, 67.2, 27.7),
            (NoiseEnvironment::QuietRural, 53.6, 28.6),
        ] {
            assert_abs_diff_eq!(mmn(1.0, env).noise_figure_db, c, epsilon = 1e-9);
            assert_abs_diff_eq!(mmn(10.0, env).noise_figure_db, c - d, epsilon = 1e-9);
        }
    }

    /// At any frequency: City > Residential > Rural > QuietRural (noise figure).
    ///
    /// **Why:** confirms the environment ordering from Table 1 is preserved;
    /// a swapped coefficient pair would silently invert two adjacent curves.
    #[test]
    fn environments_ordered_city_to_quiet_rural() {
        let city = mmn(10.0, NoiseEnvironment::City);
        let resid = mmn(10.0, NoiseEnvironment::Residential);
        let rural = mmn(10.0, NoiseEnvironment::Rural);
        let q_rural = mmn(10.0, NoiseEnvironment::QuietRural);

        assert!(
            city.noise_figure_db > resid.noise_figure_db,
            "City > Residential"
        );
        assert!(
            resid.noise_figure_db > rural.noise_figure_db,
            "Residential > Rural"
        );
        assert!(
            rural.noise_figure_db > q_rural.noise_figure_db,
            "Rural > QuietRural"
        );
    }

    /// QuietRural has no Table 2 entry — deviations returns None.
    ///
    /// **Why:** prevents callers from accidentally using a zero-filled
    /// deviations struct; None is the explicit signal that no data exists.
    #[test]
    fn deviations_none_for_quiet_rural() {
        assert!(ManMadeNoiseDeviations::for_environment(NoiseEnvironment::QuietRural).is_none());
    }

    /// The City, Residential and Rural deviations match their Table 2 rows
    /// exactly, all four fields of each.
    ///
    /// **Why:** the twelve deviations are independent constants; a
    /// transposition (e.g. upper_time ↔ upper_location), a value typed one
    /// digit off, or a row copied into its neighbour's arm would not affect
    /// compilation but would silently produce wrong link margins.
    /// `deviations_some_for_all_non_quiet_rural` checks only that they are
    /// positive.
    #[test]
    fn deviations_match_table2() {
        // (upper and lower with time, upper and lower with location, dB) from
        // ITU-R P.372-16 (08/2022) § 6.1 Table 2, published by the
        // International Telecommunication Union and reproduced with
        // attribution as test reference values. See the `NOTICE` file at the
        // repository root.
        for (env, upper_time_db, lower_time_db, location_db) in [
            (NoiseEnvironment::City, 11.0, 6.7, 8.4),
            (NoiseEnvironment::Residential, 10.6, 5.3, 5.8),
            (NoiseEnvironment::Rural, 9.2, 4.6, 6.8),
        ] {
            assert_eq!(
                ManMadeNoiseDeviations::for_environment(env),
                Some(ManMadeNoiseDeviations {
                    upper_time_db,
                    lower_time_db,
                    upper_location_db: location_db,
                    lower_location_db: location_db,
                }),
                "{env:?}",
            );
        }
    }

    /// All non-QuietRural environments return Some with positive deviations.
    ///
    /// **Why:** if a new environment variant is added without a Table 2 arm,
    /// the match would need updating — this test ensures existing variants are
    /// all covered and sane.
    #[test]
    fn deviations_some_for_all_non_quiet_rural() {
        for env in [
            NoiseEnvironment::City,
            NoiseEnvironment::Residential,
            NoiseEnvironment::Rural,
        ] {
            let dev = ManMadeNoiseDeviations::for_environment(env)
                .unwrap_or_else(|| panic!("{env:?} should have deviations"));
            assert!(dev.upper_time_db > 0.0);
            assert!(dev.lower_time_db > 0.0);
            assert!(dev.upper_location_db > 0.0);
            assert!(dev.lower_location_db > 0.0);
        }
    }

    /// `f_mhz == 0.0` is rejected — `log₁₀(0)` is `−∞`, which would
    /// flood `noise_figure_db` with garbage.
    ///
    /// **Why:** guard against callers building a `Frequency` from a
    /// default-initialised zero or a divisor underflow.  A guard written
    /// `f_mhz < 0.0` would let 0 MHz through and return `Some` with an
    /// infinite noise figure.
    #[test]
    fn for_environment_rejects_zero_frequency() {
        assert!(ManMadeNoise::for_environment(
            Frequency::new::<megahertz>(0.0),
            NoiseEnvironment::City,
        ).is_none());
    }

    /// Negative frequencies (rare but representable on `f64`) are
    /// rejected — `log₁₀` of a negative is `NaN`.
    ///
    /// **Why:** a guard written `f_mhz == 0.0` would pass −5 MHz on and
    /// return `Some` with a NaN noise figure and temperature.
    #[test]
    fn for_environment_rejects_negative_frequency() {
        assert!(
            ManMadeNoise::for_environment(
                Frequency::new::<megahertz>(-5.0),
                NoiseEnvironment::City,
            )
            .is_none()
        );
    }

    /// `NaN` frequencies are rejected — the `!(f_mhz > 0.0)` guard
    /// form catches `NaN` because every comparison with `NaN` is
    /// false, so the negation succeeds.
    ///
    /// **Why:** a naive `f_mhz <= 0.0` guard is false for NaN and would leak
    /// it through into eq. 15 as `Some` with a NaN noise figure.
    #[test]
    fn for_environment_rejects_nan_frequency() {
        assert!(
            ManMadeNoise::for_environment(
                Frequency::new::<megahertz>(f64::NAN),
                NoiseEnvironment::City,
            )
            .is_none()
        );
    }
}
