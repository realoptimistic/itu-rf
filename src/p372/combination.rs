//! Statistical noise combination (ITU-R P.372-16 §7.1, eqs. 16–24).
//!
//! [`combine_noise_figures`] combines two or more concurrent noise sources —
//! each described by a median noise figure and decile spread — into a single
//! combined median and decile spread using lognormal moment-matching.
//!
//! The algorithm runs separately for the upper and lower lognormal halves,
//! producing an asymmetric combined spread.  When any source's decile exceeds
//! 12 dB, the cap formula (eq. 23) bounds the combined σ_T from above.
//!
//! ## Typical use
//!
//! ```rust
//! use itu_rf::prelude::*;
//! use itu_rf::units::{Decibel, Frequency, megahertz};
//!
//! let freq = Frequency::new::<megahertz>(100.0);
//! let sky  = sky_noise_temperature(freq, Decibel(0.0), &AtmosphericConditions::default())
//!     .unwrap();
//! let mmn  = ManMadeNoise::for_environment(freq, NoiseEnvironment::City).unwrap();
//! let dev  = ManMadeNoiseDeviations::for_environment(NoiseEnvironment::City).unwrap();
//!
//! // Combine galactic sky and City man-made noise (time variability).
//! // `from_sky_noise` returns the lognormal galactic input AND a
//! // deterministic atmospheric-emission offset; apply the offset to the
//! // combined result so the atmospheric term isn't silently dropped.
//! let (sky_input, atm_offset) = NoiseCombinationInput::from_sky_noise(&sky);
//! let combined = atm_offset.apply_to(
//!     combine_noise_figures(&[
//!         sky_input,
//!         NoiseCombinationInput::from_man_made_time(mmn, dev),
//!     ]).unwrap(),
//! );
//! println!("F_amT = {:.1} dB  D_uT = {:.1} dB  D_lT = {:.1} dB",
//!          combined.median_db, combined.upper_decile_db, combined.lower_decile_db);
//! ```

use super::man_made_noise::{ManMadeNoise, ManMadeNoiseDeviations};
use super::sky_noise::SkyNoiseTemperature;

/// `c = 10 / ln(10)` — converts between dB and the lognormal natural-log
/// domain (P.372-16 §7.1, eq. 18).
const C: f64 = 10.0 / std::f64::consts::LN_10;

/// Ratio of a decile deviation to its half-normal σ, as printed in
/// P.372-16 §7.1: the half-distributions are introduced with `σ = D/1.282`
/// just before eq. 16, and eqs. 21 and 22 convert back with
/// `D_T = 1.282 · σ_T`. The value is the 90 % point of the standard normal
/// to the four digits the Recommendation prints.
const DECILE_FACTOR: f64 = 1.282;

/// Decile deviation (dB) above which P.372-16 §7.1 restricts σ_T to the
/// eq. 23 maximum. The Recommendation states the test twice, once for the
/// upper deciles (just before eq. 23) and once for the lower deciles (just
/// after eq. 24), so each half checks only its own deciles.
const CAP_DB: f64 = 12.0;

/// Per-source σ for galactic noise (P.372-16 §7.1, fixed): `σ = 1.56 dB`
/// (= 2/1.282 dB), symmetric upper and lower.
const GALACTIC_SIGMA_DB: f64 = 1.56;

/// Input descriptor for one noise source in the §7.1 combination.
///
/// Use the convenience constructors rather than filling the fields manually —
/// they encode the spec's fixed σ values and field mapping.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NoiseCombinationInput {
    /// Median noise figure `F_ami` (dB).
    pub median_db: f64,
    /// Upper decile deviation `D_u` (dB).
    pub upper_decile_db: f64,
    /// Lower decile deviation `D_l` (dB).
    pub lower_decile_db: f64,
}

impl NoiseCombinationInput {
    /// Build the §7.1 input from a full [`SkyNoiseTemperature`].
    ///
    /// The first element of the returned tuple is the lognormal galactic
    /// input (median derived from `sky.galactic_k`, which is the §7.1-
    /// prescribed eq. 13 median by construction; fixed symmetric
    /// `D ≈ 2.0 dB`). The second is a deterministic
    /// [`AtmosphericOffsetK`] carrying `sky.atmospheric_k` — the term §7.1
    /// has no decile for and that must be added back to the combined
    /// median via [`AtmosphericOffsetK::apply_to`].
    ///
    /// The tuple shape makes it impossible to use the lognormal input
    /// without acknowledging the atmospheric offset, so the atmospheric
    /// term cannot be silently dropped.
    pub fn from_sky_noise(sky: &SkyNoiseTemperature) -> (Self, AtmosphericOffsetK) {
        let median_db = 10.0 * (sky.galactic_k / 290.0).log10();
        let d = GALACTIC_SIGMA_DB * DECILE_FACTOR;
        (
            Self {
                median_db,
                upper_decile_db: d,
                lower_decile_db: d,
            },
            AtmosphericOffsetK(sky.atmospheric_k),
        )
    }

    /// Man-made noise with **time** variability (Table 2 time deciles).
    ///
    /// Call [`combine_noise_figures`] with these inputs to obtain combined
    /// `D_uT` / `D_lT` for time variability.  Use
    /// [`NoiseCombinationInput::from_man_made_location`] for a separate
    /// location-variability pass.
    pub fn from_man_made_time(noise: ManMadeNoise, dev: ManMadeNoiseDeviations) -> Self {
        Self {
            median_db: noise.noise_figure_db,
            upper_decile_db: dev.upper_time_db,
            lower_decile_db: dev.lower_time_db,
        }
    }

    /// Man-made noise with **location** variability (Table 2 location deciles).
    ///
    /// Use [`NoiseCombinationInput::from_man_made_time`] for a separate
    /// time-variability pass.
    pub fn from_man_made_location(noise: ManMadeNoise, dev: ManMadeNoiseDeviations) -> Self {
        Self {
            median_db: noise.noise_figure_db,
            upper_decile_db: dev.upper_location_db,
            lower_decile_db: dev.lower_location_db,
        }
    }
}

/// Combined noise figure and decile spread (P.372-16 §7.1, eqs. 16–24).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CombinedNoise {
    /// Combined median noise figure `F_amT` (dB) (eq. 16), evaluated with
    /// the σ_i of the upper-decile pass. §7.1 does not tie eq. 16 to either
    /// half; using the upper one is this crate's choice.
    pub median_db: f64,
    /// Combined upper decile `D_uT` (dB) (eq. 21).
    pub upper_decile_db: f64,
    /// Combined lower decile `D_lT` (dB) (eq. 22).
    pub lower_decile_db: f64,
}

/// Deterministic atmospheric-emission offset (Kelvin) that survives
/// alongside a lognormal galactic input through
/// [`combine_noise_figures`].
///
/// §7.1 of P.372-16 has no decile for the atmospheric emission term,
/// so it cannot be folded into the lognormal moment-matching directly.
/// Returned by [`NoiseCombinationInput::from_sky_noise`] so the caller
/// can add it back to the combined median after combination via
/// [`Self::apply_to`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AtmosphericOffsetK(pub f64);

impl AtmosphericOffsetK {
    /// Apply the deterministic offset to a [`CombinedNoise`] result.
    ///
    /// Converts `combined.median_db` to a noise temperature, adds the
    /// atmospheric offset (Kelvin), then converts back to dB. The
    /// decile spreads are unchanged because the atmospheric term has
    /// no decile and so contributes nothing to the lognormal
    /// variance.
    ///
    /// `AtmosphericOffsetK(0.0).apply_to(c) == c` (identity).
    pub fn apply_to(self, combined: CombinedNoise) -> CombinedNoise {
        let t_med = 290.0_f64 * 10_f64.powf(combined.median_db / 10.0);
        let t_tot = (t_med + self.0).max(0.0);
        CombinedNoise {
            median_db: 10.0_f64 * (t_tot / 290.0).log10(),
            upper_decile_db: combined.upper_decile_db,
            lower_decile_db: combined.lower_decile_db,
        }
    }
}

/// Statistically combine concurrent noise sources (P.372-16 §7.1, eqs. 16–24).
///
/// Each source is described by a [`NoiseCombinationInput`] containing its
/// median noise figure and upper/lower decile deviations.  The algorithm runs
/// separately for the upper and lower lognormal halves (eqs. 21–22), producing
/// a combined median (`F_amT`) and an asymmetric decile spread.
///
/// When any source's decile exceeds 12 dB the cap formula (eq. 23) bounds the
/// combined σ_T from above ("restricted to a maximum value" in the spec) —
/// it binds when a weak source with a large spread inflates the lognormal
/// moments far beyond what the median power sum justifies.
///
/// Returns `None` when `sources` is empty — the §7.1 algorithm is
/// undefined for zero sources: an empty sum leaves both α_T (eq. 19) and
/// β_T (eq. 20) at zero, so eq. 16 would need ln(0) and eq. 17 would divide
/// zero by zero, and both outputs would be NaN. Callers
/// typically construct a fixed list of sources, so propagating `None`
/// at the boundary rather than panicking lets a caller that can do without
/// P.372-16 noise modelling fall back gracefully.
///
/// ## Example
///
/// ```rust
/// use itu_rf::prelude::*;
/// use itu_rf::units::{Decibel, Frequency, megahertz};
///
/// let freq = Frequency::new::<megahertz>(100.0);
/// let sky  = sky_noise_temperature(freq, Decibel(0.0), &AtmosphericConditions::default())
///     .unwrap();
/// let mmn  = ManMadeNoise::for_environment(freq, NoiseEnvironment::City).unwrap();
/// let dev  = ManMadeNoiseDeviations::for_environment(NoiseEnvironment::City).unwrap();
///
/// let (sky_input, _atm) = NoiseCombinationInput::from_sky_noise(&sky);
/// let combined = combine_noise_figures(&[
///     sky_input,
///     NoiseCombinationInput::from_man_made_time(mmn, dev),
/// ]).unwrap();
/// // City man-made (21.4 dB) dominates galactic (6.0 dB, eq. 13) at 100 MHz.
/// assert!(combined.median_db > mmn.noise_figure_db);
/// ```
pub fn combine_noise_figures(sources: &[NoiseCombinationInput]) -> Option<CombinedNoise> {
    if sources.is_empty() {
        return None;
    }

    // The spec gives a single median formula (eq. 16) but defines σ_i per
    // half-distribution (eqs. 21/22); we evaluate F_amT with the upper-half
    // σ values.  The lower-half pass contributes only its decile.
    let (median_db, upper_decile_db) = half_combine(sources, true);
    let (_, lower_decile_db) = half_combine(sources, false);

    Some(CombinedNoise {
        median_db,
        upper_decile_db,
        lower_decile_db,
    })
}

/// Core §7.1 combination for one lognormal half.
///
/// `use_upper = true`  → uses each source's `upper_decile_db` (eq. 21).
/// `use_upper = false` → uses each source's `lower_decile_db` (eq. 22).
///
/// Returns `(F_amT_dB, D_T_dB)`.
fn half_combine(sources: &[NoiseCombinationInput], use_upper: bool) -> (f64, f64) {
    let any_capped = sources.iter().any(|s| {
        (if use_upper {
            s.upper_decile_db
        } else {
            s.lower_decile_db
        }) > CAP_DB
    });

    let mut alpha_t = 0.0_f64; // Σ α_i  (lognormal mean, W)
    let mut beta_t = 0.0_f64; // Σ β_i  (lognormal variance, W²)
    let mut gamma_t = 0.0_f64; // Σ γ_i  (power sum of medians, W; used by cap)

    for s in sources {
        let d = if use_upper {
            s.upper_decile_db
        } else {
            s.lower_decile_db
        };
        let sigma = d / DECILE_FACTOR; // σ_i  [dB]
        let sc = sigma / C; // σ_i / c  [dimensionless]

        // eq. 19 (per-source term): α_i = exp(F_ami/c + σ_i²/(2c²))
        let alpha = (s.median_db / C + 0.5 * sc * sc).exp();
        // eq. 20 (per-source term): β_i = α_i² · (exp(σ_i²/c²) − 1);
        // exp_m1 for small-σ accuracy
        let beta = alpha * alpha * (sc * sc).exp_m1();
        // eq. 24 (per-source term): γ_i = exp(F_ami / c)
        let gamma = (s.median_db / C).exp();

        alpha_t += alpha;
        beta_t += beta;
        gamma_t += gamma;
    }

    // eq. 17: combined standard deviation via lognormal moment-matching.
    let sigma_normal = C * (1.0_f64 + beta_t / (alpha_t * alpha_t)).ln().sqrt();

    // eq. 23: when any component decile exceeds 12 dB, the spec restricts
    // the eq. 17 value to a *maximum* of c·√(2·ln(α_T/γ_T)) — the cap is
    // an upper bound, not a replacement.  It binds when a weak source
    // with a large spread inflates β_T far beyond what the median power
    // sum (γ_T) justifies; for comparable sources the eq. 17 value is
    // already below the cap and is kept.
    let sigma_t = if any_capped {
        sigma_normal.min(C * (2.0 * (alpha_t / gamma_t).ln()).sqrt())
    } else {
        sigma_normal
    };

    // eq. 16: F_amT = c · (ln(α_T) − σ_T² / (2c²))
    let f_amt = C * (alpha_t.ln() - sigma_t * sigma_t / (2.0 * C * C));
    // eq. 21 / 22: D_T = 1.282 · σ_T
    let d_t = DECILE_FACTOR * sigma_t;

    (f_amt, d_t)
}

#[cfg(test)]
mod tests {
    use super::*;

    use approx::{assert_abs_diff_eq, assert_relative_eq};

    use crate::atmosphere::AtmosphericConditions;
    use crate::p372::man_made_noise::{ManMadeNoise, ManMadeNoiseDeviations, NoiseEnvironment};
    use crate::p372::sky_noise::sky_noise_temperature;
    use crate::units::{Decibel, Frequency, megahertz};

    /// Single source must return its own median and deciles unchanged.
    ///
    /// **Why:** the lognormal moment-matching collapses algebraically to the
    /// identity for N = 1, so a deviation is a formula error: a missing ½ in
    /// eq. 19 shifts the median by σ²/2c (5.7 dB here), and a σ_T not
    /// converted back with the factor 1.282 of eqs. 21 and 22 shrinks both
    /// deciles.
    #[test]
    fn single_source_is_identity() {
        let src = NoiseCombinationInput {
            median_db: 25.0,
            upper_decile_db: 9.0,
            lower_decile_db: 5.0,
        };
        let out = combine_noise_figures(&[src]).unwrap();
        assert_relative_eq!(out.median_db, 25.0, epsilon = 1e-3);
        assert_relative_eq!(out.upper_decile_db, 9.0, epsilon = 1e-3);
        assert_relative_eq!(out.lower_decile_db, 5.0, epsilon = 1e-3);
    }

    /// Two equal sources: combined median exceeds individual; spread shrinks.
    ///
    /// **Why:** doubling power raises the median; pooling two equally variable
    /// sources reduces the relative spread (σ_T < σ_i).  A combination that
    /// averaged the sources' powers leaves the median at 20 dB, and one that
    /// kept the largest σ_i leaves D_u at 5 dB; both fail.
    #[test]
    fn two_equal_sources_raise_median_and_reduce_spread() {
        let src = NoiseCombinationInput {
            median_db: 20.0,
            upper_decile_db: 5.0,
            lower_decile_db: 5.0,
        };
        let out = combine_noise_figures(&[src, src]).unwrap();
        assert!(
            out.median_db > src.median_db,
            "combined median {:.2} should exceed individual {:.2}",
            out.median_db,
            src.median_db,
        );
        assert!(
            out.upper_decile_db < src.upper_decile_db,
            "combined D_u {:.2} should be less than individual {:.2}",
            out.upper_decile_db,
            src.upper_decile_db,
        );
    }

    /// A dominant source (+20 dB above the other) controls the combined median.
    ///
    /// **Why:** a source 20 dB above (100× in power) contributes ≈ 99% of
    /// the total; the combined median should sit within 0.5 dB of it.  Adding
    /// the medians in dB (40 dB) or averaging them (20 dB) fails.
    #[test]
    fn dominant_source_controls_median() {
        let dominant = NoiseCombinationInput {
            median_db: 30.0,
            upper_decile_db: 5.0,
            lower_decile_db: 5.0,
        };
        let weak = NoiseCombinationInput {
            median_db: 10.0,
            upper_decile_db: 5.0,
            lower_decile_db: 5.0,
        };
        let out = combine_noise_figures(&[dominant, weak]).unwrap();
        assert_relative_eq!(out.median_db, 30.0, epsilon = 0.5);
    }

    /// The eq. 23 cap is an upper bound on σ_T, not a replacement: for two
    /// equal sources with D_u = 15 dB the eq. 17 moment-matched value
    /// (≈ 14.3 dB) lies *below* the cap (15.0 dB) and must be kept.
    ///
    /// **Why:** P.372-16 says the σ_T from eqs. (17)–(20) "should be
    /// restricted to a maximum value of" eq. (23).  Substituting the cap
    /// unconditionally would inflate the combined spread — and shift the
    /// median via eq. (16) — whenever the sources are comparable.  City
    /// upper-time is 11.0 dB (just under the 12 dB threshold), so this test
    /// explicitly crosses it.
    #[test]
    fn cap_is_upper_bound_not_replacement() {
        let src = NoiseCombinationInput {
            median_db: 20.0,
            upper_decile_db: 15.0,
            lower_decile_db: 5.0,
        };
        let out = combine_noise_figures(&[src, src]).unwrap();
        // Moment-matched: σ_T ≈ 11.13 dB → D_uT ≈ 14.27 dB.
        // Cap: σ_T = σ_i → D_uT = 15.0 dB (larger → must not be taken).
        assert_relative_eq!(out.upper_decile_db, 14.27, epsilon = 0.1);
    }

    /// The eq. 23 cap binds when a weak source with a wild spread inflates
    /// the lognormal moments: dominant (30 dB, D = 5 dB) + weak (10 dB,
    /// D = 15 dB) gives eq. 17 ≈ 11.2 dB but the cap ≈ 6.2 dB.
    ///
    /// **Why:** this is the case eq. 23 exists for: the weak source's large
    /// spread inflates β_T although it carries about 1 % of the median power.
    /// A cap that is never applied leaves D_uT at the eq. 17 value, 11.25 dB,
    /// and pulls the median down to 23.87 dB; both assertions fail.
    #[test]
    fn cap_binds_for_weak_wild_source() {
        let dominant = NoiseCombinationInput {
            median_db: 30.0,
            upper_decile_db: 5.0,
            lower_decile_db: 5.0,
        };
        let weak = NoiseCombinationInput {
            median_db: 10.0,
            upper_decile_db: 15.0,
            lower_decile_db: 5.0,
        };
        let out = combine_noise_figures(&[dominant, weak]).unwrap();
        // Cap: c·√(2·ln(α_T/γ_T)) ≈ 4.83 dB → D_uT ≈ 6.19 dB.
        assert_relative_eq!(out.upper_decile_db, 6.19, epsilon = 0.1);
        // The combined median must stay anchored near the dominant source
        // rather than being inflated by the weak source's variance.
        assert_relative_eq!(out.median_db, 30.0, epsilon = 1.5);
    }

    /// A dominant source (30 dB, D_u = D_l = 1 dB) plus a weaker one (20 dB,
    /// D_l = 1 dB) with D_u = `x_db`; the tests use 12.0 and 12.5 dB, on
    /// either side of the eq. 23 gate.
    fn dominant_plus_weak(x_db: f64) -> [NoiseCombinationInput; 2] {
        [
            NoiseCombinationInput {
                median_db: 30.0,
                upper_decile_db: 1.0,
                lower_decile_db: 1.0,
            },
            NoiseCombinationInput {
                median_db: 20.0,
                upper_decile_db: x_db,
                lower_decile_db: 1.0,
            },
        ]
    }

    /// The eq. 23 cap applies only when a decile is strictly above 12 dB:
    /// with a weak source's D_u at exactly 12.0 dB, D_uT is the eq. 17 value,
    /// 10.101 dB; at 12.5 dB it is capped at 6.680 dB.  Both values come from
    /// a second, unpublished implementation of eqs. 17–23, used to check this
    /// one: this crate's own numbers, not ITU figures.
    ///
    /// **Why:** P.372-16 § 7.1 applies the cap "when an upper decile
    /// deviation … exceeds 12 dB".  A gate written `>=` caps the 12.0 dB case
    /// (6.180 dB), a cap applied always does the same, and a cap never
    /// applied leaves the 12.5 dB case at 10.940 dB.  No built-in input
    /// crosses the gate, and the other cap tests sit at 15 dB, far from it.
    #[test]
    fn cap_gate_opens_only_above_12_db() {
        let at_12 = combine_noise_figures(&dominant_plus_weak(12.0)).unwrap();
        assert_abs_diff_eq!(at_12.upper_decile_db, 10.101, epsilon = 1e-3);
        let above_12 = combine_noise_figures(&dominant_plus_weak(12.5)).unwrap();
        assert_abs_diff_eq!(above_12.upper_decile_db, 6.680, epsilon = 1e-3);
    }

    /// Each half gates its own cap: with D_u = 12.5 dB and D_l = 10 dB on the
    /// weak source, D_uT is capped (6.680 dB) and D_lT keeps its eq. 17
    /// value, 6.339 dB, not the 4.469 dB the cap would give.  Values from the
    /// same second implementation as `cap_gate_opens_only_above_12_db`.
    ///
    /// **Why:** § 7.1 states the test twice, once on the upper deciles for
    /// the upper pass and once on the lower deciles for the lower pass.  A
    /// gate shared by the two halves, on either decile, caps D_lT here or
    /// leaves D_uT uncapped.
    #[test]
    fn each_half_gates_its_own_cap() {
        let [dominant, mut weak] = dominant_plus_weak(12.5);
        weak.lower_decile_db = 10.0;
        let out = combine_noise_figures(&[dominant, weak]).unwrap();
        assert_abs_diff_eq!(out.upper_decile_db, 6.680, epsilon = 1e-3);
        assert_abs_diff_eq!(out.lower_decile_db, 6.339, epsilon = 1e-3);
    }

    /// The combined median is eq. 16 evaluated with the σ_T of the upper
    /// pass: 25.941 dB with the weak source's D_u at 12.0 dB, where σ_T is the
    /// eq. 17 value, and 30.414 dB at 12.5 dB, where the cap brings eq. 16 to
    /// the power sum of the medians (c·ln γ_T, eq. 24).  The lower pass would
    /// give 30.425 dB in both cases.  Values from the same second
    /// implementation as `cap_gate_opens_only_above_12_db`.
    ///
    /// **Why:** § 7.1 gives one median formula but a σ_T per half, and this
    /// crate takes the upper one.  A median from the lower pass, or one that
    /// ignored the cap, fails one of the two cases.  The 25.941 dB result,
    /// below the stronger source's 30 dB, is what eq. 16 gives with an
    /// uncapped σ_T this large; it is the printed method, not a bug.
    #[test]
    fn median_comes_from_the_upper_half_pass() {
        let at_12 = combine_noise_figures(&dominant_plus_weak(12.0)).unwrap();
        assert_abs_diff_eq!(at_12.median_db, 25.941, epsilon = 1e-3);
        let above_12 = combine_noise_figures(&dominant_plus_weak(12.5)).unwrap();
        assert_abs_diff_eq!(above_12.median_db, 30.414, epsilon = 1e-3);
    }

    /// Empty input returns `None` rather than panicking.
    ///
    /// **Why:** an `assert!` on empty input would surface as a panic at
    /// the call site. Returning `Option` lets the caller fall back
    /// gracefully (e.g. skip P.372-16 modelling for a link with no
    /// configured noise sources) without `catch_unwind` gymnastics.
    #[test]
    fn empty_input_returns_none() {
        assert_eq!(combine_noise_figures(&[]), None);
    }

    /// `from_sky_noise` exposes the lognormal galactic input AND the
    /// deterministic atmospheric-emission offset as a tuple.
    ///
    /// **Why:** the spec hard-codes galactic σ = 1.56 dB (D ≈ 2.0 dB
    /// symmetric); a wrong constant would silently corrupt any sky +
    /// man-made combination. The tuple shape also guarantees the
    /// caller cannot drop `sky.atmospheric_k` on the floor.
    #[test]
    fn from_sky_noise_returns_input_and_offset() {
        let freq = Frequency::new::<megahertz>(100.0);
        let sky =
            sky_noise_temperature(freq, Decibel(0.0), &AtmosphericConditions::default()).unwrap();
        let (input, atm) = NoiseCombinationInput::from_sky_noise(&sky);
        assert_relative_eq!(input.upper_decile_db, 2.0, epsilon = 0.01);
        assert_relative_eq!(input.lower_decile_db, 2.0, epsilon = 0.01);
        assert_eq!(atm.0, sky.atmospheric_k);
    }

    /// `from_sky_noise` takes its median from `galactic_k` alone, as
    /// `10·log₁₀(galactic_k / 290)`: at 100 MHz that is the eq. 13 value
    /// 52 − 23·log₁₀(100) = 6 dB, under a transparent sky and under 10 dB of
    /// atmospheric loss (`atmospheric_k` ≈ 244 K) alike.
    ///
    /// **Why:** § 7.1 prescribes the eq. 13 median for galactic noise, and the
    /// atmospheric term has no decile, so it travels separately as the offset.
    /// A median taken from `total_k` would rise with the loss, to 6.83 dB
    /// here, and one without the division by 290 K would read 30.62 dB.
    #[test]
    fn from_sky_noise_median_is_the_eq13_galactic_median() {
        let freq = Frequency::new::<megahertz>(100.0);
        for loss_db in [0.0, 10.0] {
            let sky =
                sky_noise_temperature(freq, Decibel(loss_db), &AtmosphericConditions::default())
                    .unwrap();
            let (input, _atm) = NoiseCombinationInput::from_sky_noise(&sky);
            assert_abs_diff_eq!(input.median_db, 6.0, epsilon = 1e-9);
        }
    }

    /// `AtmosphericOffsetK(0.0).apply_to(c)` is the identity on `c`.
    ///
    /// **Why:** zero offset means no atmospheric emission contributes
    /// to the budget; the combined result must round-trip exactly
    /// through the K → dB → K conversion.  Two directions that disagree
    /// (10·log₁₀ one way and 20 the other, or two reference temperatures)
    /// break the round trip.
    #[test]
    fn zero_atmospheric_offset_is_identity() {
        let c = CombinedNoise {
            median_db: 17.5,
            upper_decile_db: 3.0,
            lower_decile_db: 4.0,
        };
        let out = AtmosphericOffsetK(0.0).apply_to(c);
        assert_relative_eq!(out.median_db, c.median_db, epsilon = 1e-5);
        assert_relative_eq!(out.upper_decile_db, c.upper_decile_db, epsilon = 1e-5);
        assert_relative_eq!(out.lower_decile_db, c.lower_decile_db, epsilon = 1e-5);
    }

    /// 290 K median + 290 K atmospheric offset doubles total power → +3 dB
    /// on the combined median; decile spreads are preserved.
    ///
    /// **Why:** physical sanity-check on the K → dB conversion. Adding
    /// an equal-temperature deterministic source must shift the median
    /// by exactly 10·log₁₀(2) ≈ 3.01 dB and leave the lognormal
    /// spread untouched (deterministic terms have no variance).  An offset
    /// added to the median in dB, or a conversion back with 20·log₁₀
    /// (6.02 dB), fails, and so does one that widened the deciles.
    #[test]
    fn equal_atmospheric_offset_adds_3db_median() {
        // Median 0 dB ↔ T_med = 290 K.
        let c = CombinedNoise {
            median_db: 0.0,
            upper_decile_db: 3.0,
            lower_decile_db: 4.0,
        };
        let out = AtmosphericOffsetK(290.0).apply_to(c);
        assert_relative_eq!(out.median_db, 3.0103, epsilon = 1e-3);
        assert_relative_eq!(out.upper_decile_db, 3.0, epsilon = 1e-5);
        assert_relative_eq!(out.lower_decile_db, 4.0, epsilon = 1e-5);
    }

    /// `from_man_made_time` maps the time-deviation fields correctly.
    ///
    /// **Why:** `ManMadeNoiseDeviations` has four similar field names; a
    /// transposition between time and location would silently corrupt margins.
    #[test]
    fn man_made_time_constructor_maps_correct_fields() {
        let mmn = ManMadeNoise::for_environment(
            Frequency::new::<megahertz>(10.0),
            NoiseEnvironment::City,
        )
        .unwrap();
        let dev = ManMadeNoiseDeviations::for_environment(NoiseEnvironment::City).unwrap();
        let input = NoiseCombinationInput::from_man_made_time(mmn, dev);
        assert_eq!(input.median_db, mmn.noise_figure_db);
        assert_eq!(input.upper_decile_db, dev.upper_time_db);
        assert_eq!(input.lower_decile_db, dev.lower_time_db);
    }

    /// `from_man_made_location` maps the location-deviation fields correctly.
    ///
    /// **Why:** same transposition risk as `from_man_made_time`.
    #[test]
    fn man_made_location_constructor_maps_correct_fields() {
        let mmn = ManMadeNoise::for_environment(
            Frequency::new::<megahertz>(10.0),
            NoiseEnvironment::City,
        )
        .unwrap();
        let dev = ManMadeNoiseDeviations::for_environment(NoiseEnvironment::City).unwrap();
        let input = NoiseCombinationInput::from_man_made_location(mmn, dev);
        assert_eq!(input.median_db, mmn.noise_figure_db);
        assert_eq!(input.upper_decile_db, dev.upper_location_db);
        assert_eq!(input.lower_decile_db, dev.lower_location_db);
    }

    /// Galactic + City at 100 MHz, time variability: the combined median is
    /// 21.4375 dB, the eqs. 16–20 value for these two inputs (galactic 6.0 dB
    /// with D = 2.0 dB, City 21.4 dB with D_u = 11.0 dB), evaluated by the
    /// same second implementation as `cap_gate_opens_only_above_12_db`.  It
    /// lies between City alone (21.4 dB) and the power sum of the two medians
    /// (21.5235 dB).
    ///
    /// **Why:** end-to-end check of combining galactic and man-made noise at
    /// VHF, from the input constructors to the combined median.  City
    /// dominates, so the galactic source moves the median by only 0.04 dB,
    /// which sets the tolerance.  At 1e-3 dB this catches a dropped source
    /// (21.4 dB), the median of the lower pass (21.5133 dB), the power sum in
    /// place of § 7.1 (21.5235 dB), and a galactic median 1 dB off (21.4298
    /// or 21.4472 dB).
    #[test]
    fn sky_plus_city_combined_median_matches_section_7_1() {
        let freq = Frequency::new::<megahertz>(100.0);
        let sky =
            sky_noise_temperature(freq, Decibel(0.0), &AtmosphericConditions::default()).unwrap();
        let mmn = ManMadeNoise::for_environment(freq, NoiseEnvironment::City).unwrap();
        let dev = ManMadeNoiseDeviations::for_environment(NoiseEnvironment::City).unwrap();

        let (sky_input, _atm) = NoiseCombinationInput::from_sky_noise(&sky);
        let combined = combine_noise_figures(&[
            sky_input,
            NoiseCombinationInput::from_man_made_time(mmn, dev),
        ])
        .unwrap();

        assert_abs_diff_eq!(combined.median_db, 21.4375, epsilon = 1e-3);
        assert!(mmn.noise_figure_db < combined.median_db && combined.median_db < 21.5235);
    }
}
