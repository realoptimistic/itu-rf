//! ITU-R P.838-3 — Specific attenuation model for rain.
//!
//! ## Algorithm summary
//!
//! 1. **Frequency guard** — return zero rain loss below 1 GHz or above
//!    1 000 GHz; also short-circuit when `rain_rate_mm_hr = 0`.
//! 2. **H/V polarisation coefficients** — compute `k_H`, `k_V`, `α_H`, `α_V`
//!    from their respective Gaussian sums in log₁₀(f) space (Tables 1–4).
//!    Note: k uses **4 Gaussian terms**; α uses **5 terms**.  They depend on
//!    the frequency alone, so each thread keeps them for its last 8
//!    frequencies (see `coefficients`); results are exactly the same.
//! 3. **Combined k and α** — apply the elevation/polarisation correction
//!    (eqs. 4 and 5) using the path elevation angle θ derived from
//!    `(h_high − h_low) / slant_range` and the polarisation tilt angle τ:
//!    ```text
//!    k = [k_H + k_V + (k_H − k_V)·cos²θ·cos(2τ)] / 2
//!    α = [k_H·α_H + k_V·α_V + (k_H·α_H − k_V·α_V)·cos²θ·cos(2τ)] / (2k)
//!    ```
//!    For **circular polarisation** (τ = 45°) the cross term vanishes for
//!    all elevation angles: `k = (k_H + k_V)/2`, independent of θ.
//! 4. **Specific attenuation** — `γ_R = k · R^α` (dB/km).
//! 5. **Path through rain layer** — rain is taken as uniform from 0 m up
//!    to `rain_height_km`, which the caller supplies for the site.  This
//!    layer and the path through it are this crate's approximation:
//!    P.838-3 gives the specific attenuation only.  The path length through
//!    the rain layer is:
//!    ```text
//!    rain_path = (min(h_high, rain_height) − h_low) / sin θ    [km]
//!    ```
//!    For near-level paths (`h_high − h_low < 1 m`) θ is taken as 0 and the
//!    rain path is the same share of the slant range: all of it for a path
//!    inside the layer, `(rain_height − h_low) / (h_high − h_low)` of it for
//!    one that crosses the rain top.  The rain path is therefore continuous
//!    across the 1 m threshold, and so is the loss for circular
//!    polarisation; for linear polarisation the loss steps only through the
//!    polarisation weighting (about 0.1 % over a 10 m range, far less on
//!    longer paths).
//!    Paths with `h_low ≥ rain_height` contribute zero rain loss.
//! 6. **Total loss** — `A_rain = γ_R · rain_path` added on top of the inner
//!    provider's loss.

mod data;

use std::cell::Cell;

use crate::atmosphere::{AtmosphericConditions, RfAtmosphereProvider};
use crate::polarisation::Polarisation;
use crate::units::{Decibel, Frequency, gigahertz, radian};

use self::data::{
    ALPHA_H_C, ALPHA_H_GAUSS, ALPHA_H_M, ALPHA_V_C, ALPHA_V_GAUSS, ALPHA_V_M, K_H_C, K_H_GAUSS,
    K_H_M, K_V_C, K_V_GAUSS, K_V_M,
};

// ---------------------------------------------------------------------------
// Public types
// ---------------------------------------------------------------------------

/// Rain-attenuation wrapper that adds ITU-R P.838-3 specific rain loss on
/// top of an inner [`RfAtmosphereProvider`].
///
/// ## Usage
///
/// ```rust
/// use itu_rf::prelude::{ClearAirAtmosphere, Polarisation, RainAtmosphere};
///
/// // Full model: rain on top of clear-air gas absorption, at a site whose
/// // rain layer reaches 3.5 km above sea level.
/// let full = RainAtmosphere {
///     inner:          ClearAirAtmosphere::new(),
///     rain_height_km: 3.5,
///     polarisation:   Polarisation::Horizontal,
/// };
///
/// // Rain only, over a zero-loss inner model (useful for unit tests):
/// use itu_rf::prelude::TransparentAtmosphere;
/// let rain_only = RainAtmosphere {
///     inner:          TransparentAtmosphere,
///     rain_height_km: 3.5,
///     polarisation:   Polarisation::RightCircular,
/// };
/// ```
///
/// There is no `Default`: the rain height belongs to the site, so the caller
/// always supplies it, as it does the oxygen equivalent height of the inner
/// clear-air model.
///
/// The rain term itself needs no external data. The inner clear-air model does
/// for **slant** paths: [`ClearAirAtmosphere::new`] handles horizontal paths
/// only, so configure it with
/// [`with_oxygen_equivalent_height`](crate::p676::ClearAirAtmosphere::with_oxygen_equivalent_height)
/// (or the `p676-annex2` feature) when the path has an elevation angle.
/// [`LayeredAtmosphere`] needs no such setting: it takes the atmosphere from
/// a vertical profile and follows the refracted ray between the endpoints.
/// Over it, the rain term still takes the straight chord of step 5 in the
/// [module docs](crate::p838), sin θ = Δh / range, not the layered model's
/// ray.
///
/// [`ClearAirAtmosphere`]: crate::p676::ClearAirAtmosphere
/// [`ClearAirAtmosphere::new`]: crate::p676::ClearAirAtmosphere::new
/// [`LayeredAtmosphere`]: crate::p676::LayeredAtmosphere
///
/// When `conditions.rain_rate_mm_hr == 0` the call delegates immediately to
/// `inner` with no extra computation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RainAtmosphere<A> {
    /// Wrapped provider whose loss is returned unmodified when rain = 0.
    pub inner: A,
    /// Top of the rain layer above mean sea level (km), for the path's
    /// location.  Rain is taken as uniform from 0 m up to this height.
    ///
    /// There is no default value.  Recommendation ITU-R P.839-4 obtains the
    /// mean annual rain height as h_R = h_0 + 0.36 km from a digital map of
    /// the 0 °C isotherm height h_0; this crate neither ships nor implements
    /// that map.
    ///
    /// The value is not validated.  A height at or below 0 km leaves every
    /// path above the rain layer, so the inner provider's result comes back
    /// unchanged.  A NaN height puts the whole path in rain, as a layer with
    /// no top would: the path is clipped at the rain top with `f64::min`,
    /// which ignores a NaN operand.
    pub rain_height_km: f64,
    /// Polarisation of the transmitted wave.
    pub polarisation: Polarisation,
}

impl<A: RfAtmosphereProvider> RfAtmosphereProvider for RainAtmosphere<A> {
    fn one_way_loss(
        &self,
        frequency: Frequency,
        observer_alt_m: f64,
        target_alt_m: f64,
        slant_range_m: f64,
        conditions: &AtmosphericConditions,
    ) -> Option<Decibel> {
        let inner_loss = self.inner.one_way_loss(
            frequency,
            observer_alt_m,
            target_alt_m,
            slant_range_m,
            conditions,
        );

        // Short-circuit: no rain or degenerate path → defer entirely to
        // the inner provider (including its `None` if the model is out
        // of range).
        if conditions.rain_rate_mm_hr <= 0.0 || slant_range_m <= 0.0 {
            return inner_loss;
        }

        // P.838-3 is only valid 1–1 000 GHz; outside that band we
        // contribute no rain term but still propagate whatever the
        // inner provider returned (which may itself be `None`).
        let f_ghz = frequency.get::<gigahertz>();
        if !(1.0..=1_000.0).contains(&f_ghz) {
            return inner_loss;
        }

        // Determine the path length through the rain layer (0..rain_height_km).
        let h_low_m = observer_alt_m.min(target_alt_m).max(0.0);
        let h_high_m = observer_alt_m.max(target_alt_m).max(0.0);
        let rain_top_m = self.rain_height_km * 1_000.0;

        if h_low_m >= rain_top_m {
            return inner_loss; // path entirely above rain layer
        }

        // From here on we *do* want to add a rain contribution, so we
        // need a numeric inner loss to sum with. If the inner provider
        // signalled "model not applicable" (`None`), the total budget
        // is undefined and we propagate `None`.
        let inner_db = inner_loss?;

        let dh_m = h_high_m - h_low_m;
        // Height of the part of the path inside the rain layer.  The guard
        // above makes it positive, or zero for a level path.
        let h_in_rain_m = h_high_m.min(rain_top_m) - h_low_m;

        // rain_path_m: path length inside the 0..rain_top altitude band.
        // sin_el: sin of elevation angle (used for polarisation correction).
        let (rain_path_m, sin_el) = if dh_m < 1.0 {
            // Near-level path: the endpoints are less than 1 m apart in
            // height.  The threshold sits well above the round-off in
            // caller-computed altitudes of a path meant to be level.
            //
            // The rain path is the part of the range that lies in the
            // layer, `h_in_rain / Δh` of it: all of it for a path wholly
            // inside the layer (including a level one, where `Δh = 0`
            // and the fraction would be 0/0), less for a path that
            // straddles the rain top.  That is what the slant branch
            // gives, `h_in_rain / (Δh / slant_range)`, so the rain path is
            // continuous across Δh = 1 m.
            //
            // The branch sets `sin_el = 0.0`, so the polarisation
            // correction in `specific_rain_attenuation` uses the full
            // `cos²θ = 1` weighting of a horizontal path.  That weighting
            // is the only place where the 1 m threshold shows.
            let in_rain_fraction = if h_in_rain_m < dh_m {
                h_in_rain_m / dh_m
            } else {
                1.0
            };
            (slant_range_m * in_rain_fraction, 0.0_f64)
        } else {
            let sin_el = (dh_m / slant_range_m).min(1.0);
            (h_in_rain_m / sin_el, sin_el)
        };

        let gamma_r =
            specific_rain_attenuation(f_ghz, conditions.rain_rate_mm_hr, self.polarisation, sin_el);

        let rain_loss_db = (gamma_r * rain_path_m / 1_000.0).max(0.0);
        Some(Decibel(inner_db.0 + rain_loss_db))
    }
}

// ---------------------------------------------------------------------------
// Core formula
// ---------------------------------------------------------------------------

/// Specific rain attenuation γ_R (dB/km) per ITU-R P.838-3 eq. (1).
///
/// - `f_ghz` — carrier frequency (GHz); valid range 1–1 000 GHz.
/// - `rain_rate_mm_hr` — rain rate R (mm/h); returns 0 when ≤ 0.
/// - `polarisation` — polarisation of the transmitted wave.
/// - `sin_el` — sine of the path elevation angle (0 = horizontal, 1 = zenith).
fn specific_rain_attenuation(
    f_ghz: f64,
    rain_rate_mm_hr: f64,
    polarisation: Polarisation,
    sin_el: f64,
) -> f64 {
    if rain_rate_mm_hr <= 0.0 {
        return 0.0;
    }
    rain_gamma(coefficients(f_ghz), rain_rate_mm_hr, polarisation, sin_el)
}

/// γ_R (dB/km) from the frequency-only coefficients: the polarisation and
/// elevation correction (eqs. 4 and 5), then `k · R^α` (eq. 1).
fn rain_gamma(
    coefficients: HvCoefficients,
    rain_rate_mm_hr: f64,
    polarisation: Polarisation,
    sin_el: f64,
) -> f64 {
    let HvCoefficients {
        k_h: kh,
        k_v: kv,
        alpha_h: ah,
        alpha_v: av,
    } = coefficients;

    // cos(2τ) for the polarisation tilt angle τ.
    //
    // Raindrops are oblate spheroids aligned roughly horizontal; the
    // wave's E-field lies along the drop's long axis for τ = 0 and
    // along its short axis for τ = π/2.  P.838-3 eqs. (4) and (5)
    // express the elevation/polarisation correction as
    // `cos²θ · cos(2τ)` — at zenith (cos²θ = 0) the asymmetry
    // disappears, at the horizon (cos²θ = 1) it is at its peak.
    // Which of H and V gives the larger loss on a flat path depends on
    // the frequency and the rain rate: Table 5 has k_V > k_H at 1, 12
    // and 20 GHz, for example, and α differs too.
    //
    // | Variant | τ | cos(2τ) | Elevation dependence |
    // |---|---|---|---|
    // | `LeftCircular` / `RightCircular` | π/4 | 0 | None — cross term always zero |
    // | `Horizontal` | 0    | +1 | Yes — `k = k_H`, `α = α_H` on flat paths |
    // | `Vertical`   | π/2  | −1 | Yes — `k = k_V`, `α = α_V` on flat paths |
    // | `Linear(τ)`  | τ    | cos(2τ) | Yes — interpolates H/V             |
    let cos_2tau: f64 = match polarisation {
        Polarisation::LeftCircular | Polarisation::RightCircular => 0.0,
        Polarisation::Horizontal => 1.0,
        Polarisation::Vertical => -1.0,
        Polarisation::Linear(tau) => (2.0 * tau.get::<radian>()).cos(),
    };

    // cos²θ from sin θ (elevation angle θ).
    let cos2_theta = 1.0 - sin_el.clamp(0.0, 1.0).powi(2);
    let cross = cos2_theta * cos_2tau;

    // Combined k and α (P.838-3 eqs. 4 and 5).
    let k = (kh + kv + (kh - kv) * cross) / 2.0;
    let alpha = (kh * ah + kv * av + (kh * ah - kv * av) * cross) / (2.0 * k);

    k * rain_rate_mm_hr.powf(alpha)
}

// ---------------------------------------------------------------------------
// Frequency-only coefficients and their per-thread memo
// ---------------------------------------------------------------------------

/// The four P.838-3 regression coefficients at one frequency (Tables 1–4).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct HvCoefficients {
    pub(crate) k_h: f64,
    pub(crate) k_v: f64,
    pub(crate) alpha_h: f64,
    pub(crate) alpha_v: f64,
}

/// k_H, k_V, α_H and α_V at `f_ghz`, computed from the Gaussian sums.
fn compute_coefficients(f_ghz: f64) -> HvCoefficients {
    let log10_f = f_ghz.log10();
    HvCoefficients {
        k_h: k_coeff(log10_f, &K_H_GAUSS, K_H_M, K_H_C),
        k_v: k_coeff(log10_f, &K_V_GAUSS, K_V_M, K_V_C),
        alpha_h: alpha_coeff(log10_f, &ALPHA_H_GAUSS, ALPHA_H_M, ALPHA_H_C),
        alpha_v: alpha_coeff(log10_f, &ALPHA_V_GAUSS, ALPHA_V_M, ALPHA_V_C),
    }
}

/// How many frequencies each thread's memo keeps.
const MEMO_SLOTS: usize = 8;

/// Key of an unused slot: the bits of +0.0 GHz.  [`coefficients`] computes
/// that frequency directly instead of looking it up, so an unused slot's
/// placeholder values are never returned.  A zero key also keeps the memo in
/// zero-initialised thread-local storage, which a new thread gets for free.
const EMPTY_KEY: u64 = 0;

const PLACEHOLDER: HvCoefficients = HvCoefficients {
    k_h: 0.0,
    k_v: 0.0,
    alpha_h: 0.0,
    alpha_v: 0.0,
};

/// The coefficients of the last [`MEMO_SLOTS`] frequencies computed on this
/// thread; a new frequency replaces the oldest entry.
struct CoefficientMemo {
    keys: [Cell<u64>; MEMO_SLOTS],
    values: [Cell<HvCoefficients>; MEMO_SLOTS],
    next: Cell<usize>,
}

impl CoefficientMemo {
    const fn new() -> Self {
        Self {
            keys: [const { Cell::new(EMPTY_KEY) }; MEMO_SLOTS],
            values: [const { Cell::new(PLACEHOLDER) }; MEMO_SLOTS],
            next: Cell::new(0),
        }
    }
}

// A thread-local with a destructor can make `LocalKey::with` panic while its
// thread shuts down.  The memo has nothing to drop; keep it that way.
const _: () = assert!(!std::mem::needs_drop::<CoefficientMemo>());

thread_local! {
    static MEMO: CoefficientMemo = const { CoefficientMemo::new() };
}

/// k_H, k_V, α_H and α_V at `f_ghz`, taken from this thread's memo when it
/// holds that exact frequency.
///
/// Returns exactly what [`compute_coefficients`] returns: the memo stores that
/// function's output under the exact bit pattern of `f_ghz`, never a rounded
/// one.  This is correct only because the coefficients depend on the
/// frequency alone.  Any other input to them must join the key, or the memo
/// must go.
pub(crate) fn coefficients(f_ghz: f64) -> HvCoefficients {
    let key = f_ghz.to_bits();
    if key == EMPTY_KEY {
        return compute_coefficients(f_ghz);
    }
    MEMO.with(|memo| {
        for slot in 0..MEMO_SLOTS {
            if memo.keys[slot].get() == key {
                return memo.values[slot].get();
            }
        }
        count_miss();
        let computed = compute_coefficients(f_ghz);
        let slot = memo.next.get();
        memo.keys[slot].set(key);
        memo.values[slot].set(computed);
        memo.next.set((slot + 1) % MEMO_SLOTS);
        computed
    })
}

#[cfg(test)]
thread_local! {
    /// Memo misses on this thread, so tests can tell hits from misses.
    static MISSES: Cell<u64> = const { Cell::new(0) };
}

#[cfg(test)]
fn count_miss() {
    MISSES.with(|misses| misses.set(misses.get() + 1));
}

#[cfg(not(test))]
fn count_miss() {}

// ---------------------------------------------------------------------------
// Coefficient helpers
// ---------------------------------------------------------------------------

/// Evaluate the Gaussian sum and return `10^result` (for k coefficients).
fn k_coeff(log10_f: f64, gauss: &[[f64; 3]], m_lin: f64, c_lin: f64) -> f64 {
    10_f64.powf(gaussian_sum(log10_f, gauss, m_lin, c_lin))
}

/// Evaluate the Gaussian sum directly (for α coefficients).
fn alpha_coeff(log10_f: f64, gauss: &[[f64; 3]], m_lin: f64, c_lin: f64) -> f64 {
    gaussian_sum(log10_f, gauss, m_lin, c_lin)
}

/// `Σ a_j · exp(−((log₁₀f − b_j)/c_j)²) + m · log₁₀f + c`
fn gaussian_sum(log10_f: f64, gauss: &[[f64; 3]], m_lin: f64, c_lin: f64) -> f64 {
    let sum: f64 = gauss
        .iter()
        .map(|row| row[0] * (-((log10_f - row[1]) / row[2]).powi(2)).exp())
        .sum();
    sum + m_lin * log10_f + c_lin
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use approx::{assert_abs_diff_eq, assert_relative_eq};

    use std::cell::Cell;

    use super::{
        ALPHA_H_C, ALPHA_H_GAUSS, ALPHA_H_M, ALPHA_V_C, ALPHA_V_GAUSS, ALPHA_V_M, HvCoefficients,
        K_H_C, K_H_GAUSS, K_H_M, K_V_C, K_V_GAUSS, K_V_M, MISSES, RainAtmosphere, alpha_coeff,
        coefficients, compute_coefficients, k_coeff, rain_gamma, specific_rain_attenuation,
    };
    use crate::atmosphere::{AtmosphericConditions, RfAtmosphereProvider, TransparentAtmosphere};
    use crate::p676::{CachingClearAirAtmosphere, ClearAirAtmosphere};
    use crate::polarisation::Polarisation;
    use crate::units::{Decibel, Frequency, gigahertz};

    fn freq(ghz: f64) -> Frequency {
        Frequency::new::<gigahertz>(ghz)
    }

    fn rainy(mm_hr: f64) -> AtmosphericConditions {
        AtmosphericConditions {
            rain_rate_mm_hr: mm_hr,
            ..AtmosphericConditions::default()
        }
    }

    /// Rain height for tests only (km).  `RainAtmosphere` has no default;
    /// this is a round value for the test geometries, not a recommended one.
    const TEST_RAIN_HEIGHT_KM: f64 = 5.0;

    /// Oxygen equivalent height for the tests that put rain over a clear-air
    /// model and need slant paths (km).  Tests only: the clear-air models have
    /// no default h_o, and none of these tests depends on its exact value.
    const TEST_H_O_KM: f64 = 5.0;

    /// Right-hand circular rain over `inner`, with the rain layer's top at
    /// `TEST_RAIN_HEIGHT_KM`.
    fn rain_over<A: RfAtmosphereProvider>(inner: A) -> RainAtmosphere<A> {
        RainAtmosphere {
            inner,
            rain_height_km: TEST_RAIN_HEIGHT_KM,
            polarisation: Polarisation::RightCircular,
        }
    }

    // --- specific_rain_attenuation unit tests ---

    /// R = 0 → γ_R = 0 regardless of frequency or polarisation.
    ///
    /// A negative rate gives exactly 0 as well.
    ///
    /// **Why:** at R = 0, k·R^α is 0 already, so that case pins only that
    /// nothing is added to it.  The negative rate pins the `rain_rate ≤ 0`
    /// guard: without it, R^α with a non-integer α is NaN.
    #[test]
    fn rain_rate_zero_gives_zero_gamma() {
        for r in [0.0, -5.0] {
            assert_eq!(
                specific_rain_attenuation(10.0, r, Polarisation::LeftCircular, 0.0),
                0.0
            );
            assert_eq!(
                specific_rain_attenuation(30.0, r, Polarisation::Horizontal, 0.0),
                0.0
            );
        }
    }

    /// At 10 GHz and R = 25 mm/h, circular polarisation → γ_R ≈ 0.63 dB/km.
    ///
    /// Reference: ITU-R P.838-3 Table 5 gives k_H = 0.01217, α_H = 1.2571,
    /// k_V = 0.01129, α_V = 1.2156 (reproduced with attribution; see
    /// `NOTICE`).  Circular average → k_c ≈ 0.01173, α_c ≈ 1.237;
    /// γ_R = 0.01173 × 25^1.237 ≈ 0.63 dB/km.
    ///
    /// **Why:** checks the complete coefficient pipeline (Gaussian sum →
    /// k_H, k_V, α_H, α_V → circular average → k·R^α) end to end.  The
    /// ±0.15 dB/km band catches gross errors only: k taken as the Gaussian sum
    /// without the `10^`, α taken as `10^Σ`, or R^α replaced by R
    /// (0.29 dB/km).  `coefficients_match_table5_anchors` holds the
    /// coefficients themselves far more tightly.
    #[test]
    fn specific_attenuation_10ghz_25mmhr_circular() {
        let g = specific_rain_attenuation(10.0, 25.0, Polarisation::LeftCircular, 0.0);
        assert_abs_diff_eq!(g, 0.63, epsilon = 0.15);
    }

    /// At 30 GHz and R = 50 mm/h, circular polarisation → γ_R ≈ 9.0 dB/km.
    ///
    /// Reference: ITU-R P.838-3 Table 5 gives k_H = 0.2403, α_H = 0.9485,
    /// k_V = 0.2291, α_V = 0.9129 (reproduced with attribution; see
    /// `NOTICE`).  Circular → k_c ≈ 0.2347, α_c ≈ 0.931;
    /// γ_R = 0.2347 × 50^0.931 ≈ 9.0 dB/km.
    ///
    /// **Why:** here α is below 1 and the rain rate is 50 mm/h, so the result
    /// depends on R^α far more than at 10 GHz and 25 mm/h.  Taking α as
    /// `10^Σ` like k (about 8.5 instead of 0.93 here), or α from the k
    /// tables, moves γ_R by orders of magnitude, well outside ±1 dB/km.
    #[test]
    fn specific_attenuation_30ghz_50mmhr_circular() {
        let g = specific_rain_attenuation(30.0, 50.0, Polarisation::LeftCircular, 0.0);
        assert_abs_diff_eq!(g, 9.0, epsilon = 1.0);
    }

    /// On a horizontal path (sin_el = 0), horizontal polarisation gives
    /// strictly higher specific attenuation than vertical at 10 GHz and
    /// 25 mm/h.
    ///
    /// **Why:** at 10 GHz and 25 mm/h a horizontal E-field is attenuated
    /// more than a vertical one (not so at every frequency and rain rate;
    /// see the comment in `rain_gamma`).  If the sign of `cos_2tau` or the
    /// formula is wrong, H and V would be identical or even reversed, and
    /// this test catches that.
    #[test]
    fn h_pol_greater_than_v_pol_on_horizontal_path() {
        let gamma_h = specific_rain_attenuation(10.0, 25.0, Polarisation::Horizontal, 0.0);
        let gamma_v = specific_rain_attenuation(10.0, 25.0, Polarisation::Vertical, 0.0);
        assert!(
            gamma_h > gamma_v,
            "H pol ({gamma_h:.4} dB/km) should exceed V pol ({gamma_v:.4} dB/km) at 10 GHz, horizontal path",
        );
    }

    /// At zenith (sin_el = 1, θ = 90°) H, V, and circular polarisation all
    /// give the same specific attenuation.
    ///
    /// **Why:** at θ = 90° the cos²θ term in eqs. (4) and (5) is zero for
    /// all polarisations.  Physically, the wave hits horizontally-aligned
    /// drops from directly above, eliminating the aspect asymmetry.  A sign
    /// error in the cos²θ calculation would leave a non-zero cross term and
    /// create a spurious polarisation difference at zenith.
    #[test]
    fn all_pols_converge_at_zenith() {
        let gamma_c = specific_rain_attenuation(10.0, 25.0, Polarisation::LeftCircular, 1.0);
        let gamma_h = specific_rain_attenuation(10.0, 25.0, Polarisation::Horizontal, 1.0);
        let gamma_v = specific_rain_attenuation(10.0, 25.0, Polarisation::Vertical, 1.0);
        assert_abs_diff_eq!(gamma_h, gamma_c, epsilon = 1e-5);
        assert_abs_diff_eq!(gamma_v, gamma_c, epsilon = 1e-5);
    }

    /// `Linear(0°)` matches `Horizontal` and `Linear(90°)` matches
    /// `Vertical` to within floating-point precision.
    ///
    /// **Why:** the `Linear(τ)` arm must reduce to the named variants at
    /// τ = 0 and τ = π/2.  cos τ in place of cos 2τ turns `Linear(90°)` into
    /// the circular weighting, sin 2τ does the same to `Linear(0°)`, and a
    /// `linear_deg` that stored its argument as radians gives cos(180 rad)
    /// at 90°; each fails the 1e-5 dB/km bound.
    #[test]
    fn linear_pol_matches_named_variants() {
        for &(ghz, r) in &[(10.0_f64, 25.0_f64), (30.0, 50.0)] {
            let g_h = specific_rain_attenuation(ghz, r, Polarisation::Horizontal, 0.0);
            let g_l0 = specific_rain_attenuation(ghz, r, Polarisation::linear_deg(0.0), 0.0);
            assert_abs_diff_eq!(g_h, g_l0, epsilon = 1e-5);

            let g_v = specific_rain_attenuation(ghz, r, Polarisation::Vertical, 0.0);
            let g_l90 = specific_rain_attenuation(ghz, r, Polarisation::linear_deg(90.0), 0.0);
            assert_abs_diff_eq!(g_v, g_l90, epsilon = 1e-5);
        }
    }

    /// The four Gaussian-fit coefficients reproduce P.838-3 Table 5 at
    /// anchor frequencies spanning the full 1–1 000 GHz validity range.
    ///
    /// **Why:** Table 5 lists the spec's own numerical evaluation of
    /// eqs. (2)–(3), so it pins the embedded Tables 1–4 against
    /// transcription and rounding errors far more tightly than the
    /// composite γ_R tests.
    ///
    /// Table 5 prints α to four decimals, and the Tables 1–4 coefficients as
    /// printed reproduce every row from 1 to 1 000 GHz to within 5.1×10⁻⁵, so
    /// α is held to 1×10⁻⁴. That tolerance catches a single coefficient
    /// rounded by one printed digit: the α_V fit contains two
    /// nearly-cancelling ±48.3 terms whose b-coefficients differ by only
    /// 2.1×10⁻⁴, and rounding their b_j and c_j to five decimals shifts α_V
    /// by up to 9×10⁻⁴ between about 4 and 10 GHz — hence the 4.5 and 8 GHz
    /// anchors. k is printed to four significant figures and reproduced to
    /// within 0.12 %, so it is held to 0.2 %. 1 GHz and 1 000 GHz exercise
    /// the band edges where the linear `m·log₁₀f + c` term dominates.
    #[test]
    fn coefficients_match_table5_anchors() {
        // (f_ghz, k_H, α_H, k_V, α_V) — verbatim rows of ITU-R P.838-3
        // (03/2005) Table 5, published by the International Telecommunication
        // Union and reproduced with attribution as test reference values. See
        // the `NOTICE` file at the repository root.
        let anchors: [(f64, f64, f64, f64, f64); 7] = [
            (1.0, 0.000_025_9, 0.9691, 0.000_030_8, 0.8592),
            (4.5, 0.000_134_0, 1.6948, 0.000_234_7, 1.3987),
            (6.0, 0.000_705_6, 1.5900, 0.000_487_8, 1.5728),
            (8.0, 0.004_115, 1.3905, 0.003_450, 1.3797),
            (25.0, 0.1571, 0.9991, 0.1533, 0.9491),
            (100.0, 1.3671, 0.6815, 1.3680, 0.6765),
            (1_000.0, 1.3795, 0.6396, 1.3822, 0.6365),
        ];
        for (f, kh_ref, ah_ref, kv_ref, av_ref) in anchors {
            let lf = f.log10();
            let kh = k_coeff(lf, &K_H_GAUSS, K_H_M, K_H_C);
            let kv = k_coeff(lf, &K_V_GAUSS, K_V_M, K_V_C);
            let ah = alpha_coeff(lf, &ALPHA_H_GAUSS, ALPHA_H_M, ALPHA_H_C);
            let av = alpha_coeff(lf, &ALPHA_V_GAUSS, ALPHA_V_M, ALPHA_V_C);
            assert_relative_eq!(kh, kh_ref, max_relative = 2e-3);
            assert_relative_eq!(kv, kv_ref, max_relative = 2e-3);
            assert_abs_diff_eq!(ah, ah_ref, epsilon = 1e-4);
            assert_abs_diff_eq!(av, av_ref, epsilon = 1e-4);
        }
    }

    // --- one_way_loss integration tests ---

    /// Zero rain rate → `one_way_loss` returns exactly the inner provider's
    /// loss, no rain component added.  A negative rate does the same.
    ///
    /// **Why:** rain = 0 is the common default, and the inner loss here is
    /// the P.676-13 clear-air loss of a 10 km level path, not 0 dB.  A
    /// wrapper that returned only its own rain term when there is no rain,
    /// or added any fixed amount, fails the exact comparison.  The
    /// `rain_rate_mm_hr ≤ 0` short-circuit itself only saves work: without
    /// it, k·0^α is 0 and the guard in `specific_rain_attenuation` still
    /// returns 0 for a negative rate.
    #[test]
    fn zero_rain_delegates_to_inner() {
        let inner = ClearAirAtmosphere::new();
        let clear = inner.one_way_loss(freq(10.0), 0.0, 0.0, 10_000.0, &rainy(0.0));
        assert!(clear.is_some_and(|l| l.0 > 0.0), "{clear:?}");
        let model = rain_over(inner);
        for r in [0.0, -5.0] {
            let loss = model.one_way_loss(freq(10.0), 0.0, 0.0, 10_000.0, &rainy(r));
            assert_eq!(loss, clear, "R = {r} mm/h");
        }
    }

    /// Frequency below 1 GHz → rain component is zero (frequency guard).
    ///
    /// **Why:** the P.838-3 fits cover 1–1 000 GHz and this crate does not
    /// extrapolate them.  Without the guard, 0.9 GHz at 50 mm/h would get a
    /// small rain loss from the fitted curves outside their range, which the
    /// exact `Some(Decibel(0.0))` here rejects.
    #[test]
    fn frequency_guard_below_1ghz() {
        let model = rain_over(TransparentAtmosphere);
        let loss = model.one_way_loss(freq(0.9), 0.0, 0.0, 10_000.0, &rainy(50.0));
        // TransparentAtmosphere returns Some(0); RainAtmosphere outside
        // the 1 GHz–1 000 GHz band contributes no rain term and just
        // returns whatever the inner provider gave.
        assert_eq!(loss, Some(Decibel(0.0)));
    }

    /// Rain at 500 GHz over clear air gives `None`: the P.838-3 fits still
    /// cover the frequency, but the clear-air model underneath has no loss
    /// for it, so there is no total to return.
    ///
    /// **Why:** this is the contract of the provider trait: out-of-range
    /// behaviour is not silently zeroed.  500 GHz is inside the rain fits but
    /// above the clear-air cap, so a wrapper that read the inner `None` as
    /// 0 dB would return the rain term alone as the total.
    #[test]
    fn frequency_above_inner_range_propagates_none() {
        // ClearAirAtmosphere returns None above 350 GHz. Pick 500 GHz
        // (also still inside P.838-3's 1–1 000 GHz window so we don't
        // short-circuit on the rain guard).
        let model = rain_over(ClearAirAtmosphere::new());
        let loss = model.one_way_loss(freq(500.0), 0.0, 0.0, 10_000.0, &rainy(25.0));
        assert_eq!(loss, None);
    }

    /// A NaN or infinite temperature, pressure, relative humidity, frequency
    /// or range makes the P.676-13 clear-air models return `None`, and
    /// `RainAtmosphere` passes that `None` on, over the uncached and the
    /// cached model, with rain falling and without (the cases are listed on
    /// `non_finite_test_calls`).
    ///
    /// **Why:** the rain term never reads the temperature, pressure or
    /// humidity, so it can still be computed when the clear-air model has no
    /// answer.  A wrapper that read that inner `None` as 0 dB would return the
    /// rain term alone as a plausible total.
    #[test]
    fn non_finite_clear_air_inputs_propagate_none() {
        let uncached = rain_over(ClearAirAtmosphere::with_oxygen_equivalent_height(
            TEST_H_O_KM,
        ));
        let cached = rain_over(CachingClearAirAtmosphere::with_oxygen_equivalent_height(
            TEST_H_O_KM,
        ));
        for (f, a, b, r, c) in crate::p676::non_finite_test_calls() {
            for rain_mm_hr in [0.0, 25.0] {
                let c = AtmosphericConditions {
                    rain_rate_mm_hr: rain_mm_hr,
                    ..c
                };
                let what = format!(
                    "{:?} GHz, ({a}, {b}) m, range {r} m, {c:?}",
                    f.get::<gigahertz>()
                );
                assert_eq!(uncached.one_way_loss(f, a, b, r, &c), None, "{what}");
                assert_eq!(cached.one_way_loss(f, a, b, r, &c), None, "{what}");
            }
        }
    }

    /// When both endpoints are at or above `rain_height_km` the rain
    /// component is zero, because the path never intersects the rain layer.
    ///
    /// **Why:** links with both ends above the rain layer should not
    /// accumulate any rain attenuation.  A rain top placed too high, such as
    /// a slip in converting `rain_height_km` to metres, would put this link
    /// inside the layer and give it rain loss.
    #[test]
    fn path_above_rain_layer_gives_zero_rain() {
        let model = rain_over(TransparentAtmosphere);
        let cond = rainy(50.0);
        // Endpoints at 6 km and 7 km — above the 5 km test rain layer.
        let loss = model.one_way_loss(freq(10.0), 6_000.0, 7_000.0, 5_000.0, &cond);
        assert_eq!(loss, Some(Decibel(0.0)));
    }

    /// A rain height at or below 0 km (0, −0 and −1 km) gives no rain term:
    /// at 25 mm/h and 10 GHz, over clear air with an oxygen equivalent
    /// height, a level 10 km path at 0 m and a 0 → 8 km slant path over
    /// 20 km get exactly the clear-air loss.
    ///
    /// **Why:** the field doc promises it, and nothing else pins it.  At a
    /// rain top of exactly 0 m the level path sits on the top: the
    /// above-the-layer guard written `>` in place of `>=`, or left out, sends
    /// it on to the near-level branch, which counts the whole 10 km as rain.
    /// Below 0 m the in-rain height is negative and the 0 dB clamp on the
    /// rain term already hides the rain, so those cases pin only the
    /// documented result.
    #[test]
    fn rain_height_at_or_below_zero_adds_no_rain() {
        let inner = ClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM);
        let cond = rainy(25.0);
        for rain_height_km in [0.0, -0.0, -1.0] {
            let model = RainAtmosphere {
                rain_height_km,
                ..rain_over(inner.clone())
            };
            for (high_m, range_m) in [(0.0, 10_000.0), (8_000.0, 20_000.0)] {
                let clear = inner.one_way_loss(freq(10.0), 0.0, high_m, range_m, &cond);
                assert!(clear.is_some_and(|l| l.0 > 0.0), "{clear:?}");
                assert_eq!(
                    model.one_way_loss(freq(10.0), 0.0, high_m, range_m, &cond),
                    clear,
                    "rain top {rain_height_km} km, 0 → {high_m} m over {range_m} m",
                );
            }
        }
    }

    /// A NaN rain height puts the whole path in rain, exactly as a rain top
    /// at +∞ does: at 25 mm/h and 10 GHz, circular polarisation, a level
    /// 10 km path at 1 km, a 0 → 10 km slant path over 20 km and a 6 → 7 km
    /// slant path over 5 km each get γ_R times the whole range.
    ///
    /// **Why:** the field doc promises it.  The clip at the rain top is
    /// `f64::min`, which returns the other operand when one is NaN.  A clip
    /// written as a comparison (`if h_high < top { h_high } else { top }`)
    /// gives the slant paths a NaN rain path, which the 0 dB clamp on the
    /// rain term turns into no rain at all, and an above-the-layer guard
    /// written `!(h_low < top)` returns the inner loss for every path.  Both
    /// change what a NaN height gives, and fail here.
    #[test]
    fn nan_rain_height_puts_the_whole_path_in_rain() {
        let cond = rainy(25.0);
        let gamma_db_per_km =
            specific_rain_attenuation(10.0, 25.0, Polarisation::RightCircular, 0.0);
        let with_top = |rain_height_km: f64| RainAtmosphere {
            rain_height_km,
            ..rain_over(TransparentAtmosphere)
        };
        for (low_m, high_m, range_m) in [
            (1_000.0, 1_000.0, 10_000.0),
            (0.0, 10_000.0, 20_000.0),
            (6_000.0, 7_000.0, 5_000.0),
        ] {
            let at = format!("{low_m} → {high_m} m over {range_m} m");
            let nan = with_top(f64::NAN)
                .one_way_loss(freq(10.0), low_m, high_m, range_m, &cond)
                .unwrap_or_else(|| panic!("no loss at {at}"));
            let unbounded = with_top(f64::INFINITY)
                .one_way_loss(freq(10.0), low_m, high_m, range_m, &cond)
                .unwrap_or_else(|| panic!("no loss at {at}"));
            assert_eq!(nan, unbounded, "{at}");
            assert_relative_eq!(
                nan.0,
                gamma_db_per_km * range_m / 1_000.0,
                max_relative = 1e-12
            );
        }
    }

    /// A slant path from sea level to 10 km with a 5 km rain layer traverses
    /// exactly half the total slant range through rain.
    ///
    /// Geometry: h_low = 0, h_high = 10 km, rain_height = 5 km.
    /// sin_el = 10/20 = 0.5 (30° elevation), slant_range = 20 km.
    /// Rain path = (5 − 0) / 0.5 = 10 km = 50 % of 20 km.
    ///
    /// **Why:** pins the clipping at the rain top, `h_in_rain =
    /// min(h_high, rain_top) − h_low`, with sin θ taken from the whole Δh.
    /// A rain path of Δh / sin θ (no clipping), or a sin θ taken from the
    /// in-rain height instead of Δh (5 km / 0.25), puts all 20 km in rain on
    /// both models and gives a ratio of 1.
    #[test]
    fn partial_rain_layer_half_of_slant_range() {
        // Exercises the slant branch of the rain-path formula; the
        // near-level branch (`dh_m < 1.0`) takes the same share of the
        // range, which `rain_path_is_continuous_across_the_1_m_threshold`
        // pins.
        let model_5km = RainAtmosphere::<TransparentAtmosphere> {
            inner: TransparentAtmosphere,
            rain_height_km: 5.0,
            polarisation: Polarisation::RightCircular,
        };
        // Extend rain to 10 km → entire slant path is in rain.
        let model_10km = RainAtmosphere::<TransparentAtmosphere> {
            inner: TransparentAtmosphere,
            rain_height_km: 10.0,
            polarisation: Polarisation::RightCircular,
        };
        let cond = rainy(25.0);
        // 30° elevation slant: h_low = 0, h_high = 10 km, range = 20 km.
        let loss_half = model_5km
            .one_way_loss(freq(10.0), 0.0, 10_000.0, 20_000.0, &cond)
            .expect("inside the model's valid range");
        let loss_full = model_10km
            .one_way_loss(freq(10.0), 0.0, 10_000.0, 20_000.0, &cond)
            .expect("inside the model's valid range");
        // Half rain path → half the rain loss.
        assert_abs_diff_eq!(loss_half.0 / loss_full.0, 0.5, epsilon = 0.01);
    }

    /// The rain loss from `one_way_loss` at 10 GHz and 25 mm/h, over a
    /// zero-loss inner model, is γ_R from the P.838-3 Table 5 row at 10 GHz
    /// (eqs. 1, 4 and 5) times this crate's rain path: 10 km on a level 10 km
    /// path, and 10 km on a 20 km path from 0 to 10 km under the 5 km rain
    /// top (sin θ = 0.5).  Circular polarisation gives 6.291 dB on both;
    /// horizontal polarisation on the slant path, where eqs. 4 and 5 weight
    /// k_H and k_V with cos²θ = 0.75, gives 6.791 dB.
    ///
    /// **Why:** the other path tests compare losses with each other, so an
    /// error common to all of them passes: the km/m conversion of the rain
    /// path dropped (6 291 dB) or applied twice, a level path counted as half
    /// in rain, or eqs. 4 and 5 fed sin²θ in place of cos²θ (6.456 dB for the
    /// horizontal slant path).  The fitted Tables 1–4 reproduce the printed
    /// Table 5 row to within 0.002 dB here, so the 0.01 dB bound catches each.
    #[test]
    fn rain_loss_is_table5_gamma_times_the_rain_path() {
        // The 10 GHz row of ITU-R P.838-3 (03/2005) Table 5, published by the
        // International Telecommunication Union and reproduced with
        // attribution as test reference values. See the `NOTICE` file at the
        // repository root.
        let (k_h, alpha_h, k_v, alpha_v) = (0.01217, 1.2571, 0.01129, 1.2156);
        // eqs. 4 and 5 with `cross` = cos²θ·cos 2τ, then eq. 1 at 25 mm/h.
        let gamma_db_per_km = |cross: f64| {
            let k = (k_h + k_v + (k_h - k_v) * cross) / 2.0;
            let alpha = (k_h * alpha_h + k_v * alpha_v + (k_h * alpha_h - k_v * alpha_v) * cross)
                / (2.0 * k);
            k * 25.0_f64.powf(alpha)
        };
        let circular = rain_over(TransparentAtmosphere);
        let horizontal = RainAtmosphere {
            polarisation: Polarisation::Horizontal,
            ..circular
        };
        let rain_path_km = 10.0;
        for (model, high_m, range_m, cross) in [
            (circular, 0.0, 10_000.0, 0.0),
            (circular, 10_000.0, 20_000.0, 0.0),
            (horizontal, 10_000.0, 20_000.0, 0.75),
        ] {
            let loss = model
                .one_way_loss(freq(10.0), 0.0, high_m, range_m, &rainy(25.0))
                .expect("inside the model's valid range");
            assert_abs_diff_eq!(
                loss.0,
                gamma_db_per_km(cross) * rain_path_km,
                epsilon = 0.01
            );
        }
    }

    /// The rain path of a near-level path (endpoints less than 1 m apart in
    /// height) is the share of the range inside the rain layer: all of it for
    /// a level path below the rain top, and `(top − h_low)/Δh` of it for a
    /// path that crosses the top.  Across Δh = 1 m the loss of such a path is
    /// continuous: 0.999 m and 1.001 m give losses 0.2 % apart, each the
    /// in-rain share of γ·range.  Circular polarisation keeps γ independent
    /// of the elevation, so only the rain path is compared.
    ///
    /// **Why:** a near-level branch that counts the whole range as rain
    /// makes the loss of a path crossing the rain top jump tenfold between
    /// 0.999 m and 1.001 m here, and a wrong share of the range (half of it,
    /// say) changes every level path's loss.  Both fail these assertions.
    #[test]
    fn rain_path_is_continuous_across_the_1_m_threshold() {
        let model = rain_over(TransparentAtmosphere);
        let cond = rainy(25.0);
        let range_m = 10_000.0;
        let gamma_db_per_km =
            specific_rain_attenuation(10.0, 25.0, Polarisation::RightCircular, 0.0);
        let loss = |low_m: f64, high_m: f64| {
            model
                .one_way_loss(freq(10.0), low_m, high_m, range_m, &cond)
                .expect("inside the model's valid range")
                .0
        };

        // Level path below the rain top: the whole range is in rain.
        assert_relative_eq!(
            loss(1_000.0, 1_000.0),
            gamma_db_per_km * range_m / 1_000.0,
            max_relative = 1e-12
        );

        // Crossing the rain top just below and just above the threshold.
        let top_m = TEST_RAIN_HEIGHT_KM * 1_000.0;
        let low_m = top_m - 0.1;
        let mut losses = [0.0; 2];
        for (slot, dh_m) in losses.iter_mut().zip([0.999, 1.001]) {
            let high_m = low_m + dh_m;
            let in_rain_share = (top_m - low_m) / (high_m - low_m);
            *slot = loss(low_m, high_m);
            assert_relative_eq!(
                *slot,
                gamma_db_per_km * range_m * in_rain_share / 1_000.0,
                max_relative = 1e-12
            );
        }
        assert!(
            (losses[0] - losses[1]).abs() < 0.005 * losses[1],
            "loss jumps across Δh = 1 m: {} dB at 0.999 m, {} dB at 1.001 m",
            losses[0],
            losses[1],
        );
    }

    /// Below Δh = 1 m the path counts as horizontal (sin θ = 0), and from
    /// 1 m up it gets its elevation, sin θ = Δh/range.  Horizontal
    /// polarisation over a 10 m range, wholly inside the rain layer: 0.999 m
    /// gives γ at sin θ = 0, and 1 m and 1.001 m give γ at sin θ = 0.1 and
    /// 0.1001, each over the same 10 m rain path.
    ///
    /// **Why:** the rain path is continuous across the threshold (see
    /// `rain_path_is_continuous_across_the_1_m_threshold`), so the threshold
    /// shows only in the elevation term of the polarisation correction, and
    /// only on a steep, short path does that term differ measurably (about
    /// 0.1 % here).  A threshold moved to 100 m, or `≤` in place of `<`,
    /// gives 1 m or 1.001 m the horizontal weighting; one moved below
    /// 0.999 m gives 0.999 m its elevation.  Each fails here.
    #[test]
    fn near_level_threshold_is_one_metre() {
        let model = RainAtmosphere {
            polarisation: Polarisation::Horizontal,
            ..rain_over(TransparentAtmosphere)
        };
        let cond = rainy(25.0);
        let range_m = 10.0;
        for (dh_m, horizontal) in [(0.999, true), (1.0, false), (1.001, false)] {
            let sin_el = if horizontal { 0.0 } else { dh_m / range_m };
            let expected_db =
                specific_rain_attenuation(10.0, 25.0, Polarisation::Horizontal, sin_el) * range_m
                    / 1_000.0;
            let got = model
                .one_way_loss(freq(10.0), 0.0, dh_m, range_m, &cond)
                .expect("inside the model's valid range");
            assert_relative_eq!(got.0, expected_db, max_relative = 1e-12);
        }
    }

    /// Swapping observer and target gives the identical loss — the rain
    /// path geometry is built from `min`/`max` of the two altitudes, so the
    /// provider must be reciprocal.  Every case has two distinct endpoints
    /// and a clear-air model with an oxygen equivalent height underneath, so
    /// each comparison is between two numbers: a near-level path (0.5 m over
    /// 20 km), one of the same kind crossing the 5 km rain top, a slant path
    /// through the rain top, one inside the rain layer and one above it, all
    /// in horizontal polarisation.
    ///
    /// **Why:** one-way RF loss has no preferred direction; an asymmetry
    /// would mean the altitude normalisation (or the inner clear-air
    /// provider) accidentally distinguishes observer from target.  Taking
    /// the rain geometry from the endpoints as given, instead of from their
    /// `min` and `max`, puts the upper endpoint in `h_low` in one direction:
    /// that drops the rain term on the two paths crossing the rain top, and
    /// gives the slant path inside the layer a negative Δh, which sends it
    /// into the near-level branch: horizontal polarisation is then weighted
    /// with cos²θ = 1 in place of 0.9375.  An inner model without h_o
    /// would answer `None` both ways on every slant path, and `None == None`
    /// would pass.
    #[test]
    fn endpoint_swap_is_symmetric() {
        let model = RainAtmosphere {
            polarisation: Polarisation::Horizontal,
            ..rain_over(ClearAirAtmosphere::with_oxygen_equivalent_height(
                TEST_H_O_KM,
            ))
        };
        let cond = rainy(25.0);
        for (f_ghz, a, b, range_m) in [
            (10.0, 0.0, 0.5, 20_000.0),          // near-level, inside the rain layer
            (10.0, 4_999.6, 5_000.4, 10_000.0),  // near-level, crossing the rain top
            (10.0, 0.0, 8_000.0, 20_000.0),      // slant, crossing the rain top
            (22.235, 500.0, 3_000.0, 10_000.0),  // both endpoints inside rain layer
            (30.0, 6_000.0, 12_000.0, 20_000.0), // entirely above rain layer
        ] {
            let there = model.one_way_loss(freq(f_ghz), a, b, range_m, &cond);
            let back = model.one_way_loss(freq(f_ghz), b, a, range_m, &cond);
            assert!(there.is_some(), "{f_ghz} GHz, {a} m → {b} m has a loss");
            assert_eq!(
                there, back,
                "loss must be reciprocal at {f_ghz} GHz, {a} m ↔ {b} m",
            );
        }
    }

    /// Sweep a grid over the validated input domain, out to its edges: every
    /// γ_R is finite and positive, and every total exceeds the clear-air loss
    /// (rain only adds).
    ///
    /// **Why:** the per-anchor tests check a handful of points; this checks
    /// 750 combinations of frequency, rain rate, geometry, polarisation and
    /// conditions.  The rain term is clamped at 0 dB, so a NaN or negative
    /// γ_R would not show in the total: γ_R itself is checked before the
    /// clamp, and the total must be strictly above the clear-air loss, which
    /// a rain term clamped to 0 dB is not.  Rain rates run from 0.25 mm/h to
    /// the 500 mm/h ceiling of `AtmosphericConditions::new`, frequencies from
    /// 1 GHz to the 350 GHz inner clear-air bound, and the conditions include
    /// four corners of the validated temperature, humidity and pressure
    /// ranges, where the clear-air model underneath is at its most extreme.
    #[test]
    fn rain_domain_sweep_is_finite_and_additive() {
        // The sweep includes a 0 -> 8 000 m slant path, and slant paths need an
        // oxygen equivalent height. The P.676-13 Annex 2 Part 1 coefficient
        // table is not distributed with this crate (see `NOTICE`), so both
        // providers are pinned to the same representative value -- the sweep
        // asserts the rain term never subtracts, which does not depend on h_o's
        // exact value.
        let clear = ClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM);
        let polarisations = [
            Polarisation::RightCircular,
            Polarisation::Horizontal,
            Polarisation::Vertical,
        ];
        // (pressure_hpa, temperature_c, relative_humidity)
        let states = [
            (1_013.25, 15.0, 0.6),
            (800.0, -90.0, 0.0),
            (800.0, 60.0, 1.0),
            (1_100.0, -90.0, 1.0),
            (1_100.0, 60.0, 0.0),
        ];
        for polarisation in polarisations {
            let model = RainAtmosphere {
                polarisation,
                ..rain_over(clear.clone())
            };
            for f_ghz in [1.0_f64, 10.0, 30.0, 100.0, 350.0] {
                for rain in [0.25_f64, 5.0, 50.0, 150.0, 500.0] {
                    for (p_hpa, t_c, rh) in states {
                        for (a, b) in [(0.0_f64, 0.0_f64), (0.0, 8_000.0)] {
                            let at = format!(
                                "{f_ghz} GHz, {rain} mm/h, ({a}, {b}) m, {polarisation:?}, \
                                 {p_hpa} hPa, {t_c} °C, RH {rh}"
                            );
                            let cond = AtmosphericConditions::new(p_hpa, t_c, rh, rain)
                                .expect("inside the validated domain");
                            let sin_el = (b - a) / 20_000.0;
                            let gamma =
                                specific_rain_attenuation(f_ghz, rain, polarisation, sin_el);
                            assert!(
                                gamma.is_finite() && gamma > 0.0,
                                "γ_R = {gamma} dB/km at {at}"
                            );
                            let total = model
                                .one_way_loss(freq(f_ghz), a, b, 20_000.0, &cond)
                                .unwrap_or_else(|| panic!("no loss at {at}"));
                            let gas = clear
                                .one_way_loss(freq(f_ghz), a, b, 20_000.0, &cond)
                                .unwrap_or_else(|| panic!("no clear-air loss at {at}"));
                            assert!(
                                total.0 > gas.0,
                                "rain added nothing at {at}: total {} dB, clear-air {} dB",
                                total.0,
                                gas.0,
                            );
                        }
                    }
                }
            }
        }
    }

    /// `RainAtmosphere<ClearAirAtmosphere>` gives strictly more total loss
    /// than `ClearAirAtmosphere` alone when rain is present.
    ///
    /// **Why:** end-to-end test that the rain term is actually additive on
    /// top of the gas absorption.  A wiring mistake that returns `inner_loss`
    /// early even with rain > 0 would cause both values to be identical.
    #[test]
    fn rain_adds_to_clear_air_loss() {
        let rain = rain_over(ClearAirAtmosphere::new());
        let cond = rainy(25.0);
        let with_rain = rain
            .one_way_loss(freq(22.235), 0.0, 0.0, 10_000.0, &cond)
            .expect("22.235 GHz is inside the model's valid range");
        let without_rain = ClearAirAtmosphere::new()
            .one_way_loss(freq(22.235), 0.0, 0.0, 10_000.0, &cond)
            .expect("22.235 GHz is inside the model's valid range");
        assert!(
            with_rain.0 > without_rain.0,
            "Rain + clear-air ({:.2} dB) should exceed clear-air alone ({:.2} dB)",
            with_rain.0,
            without_rain.0,
        );
    }

    // --- per-thread coefficient memo ---

    /// Runs `body` on a new thread, so the memo and the miss counter start
    /// empty whatever ran on the calling thread before.
    fn on_fresh_thread(body: impl FnOnce() + Send) {
        std::thread::scope(|s| {
            s.spawn(body);
        });
    }

    fn misses() -> u64 {
        MISSES.with(Cell::get)
    }

    fn bits(c: HvCoefficients) -> [u64; 4] {
        [c.k_h, c.k_v, c.alpha_h, c.alpha_v].map(f64::to_bits)
    }

    /// The memo is keyed on the exact bit pattern of the frequency: carriers
    /// one representable step apart get entries of their own, and every value
    /// matches direct computation bit for bit.  A query for +0.0 GHz, the key
    /// that marks an unused slot, is computed rather than looked up.
    ///
    /// **Why:** a key rounded to fewer bits (for example `f as f32`) would
    /// hand one carrier another carrier's coefficients.  10.000000001 GHz
    /// rounds to 10 GHz in `f32` but has coefficients of its own, so a wrong
    /// value shows there; 10 GHz and the next `f64` above it may share their
    /// coefficients, so the miss count is what shows they got two entries.
    /// Without the +0.0 bypass an empty memo would return its zeroed
    /// placeholder.
    #[test]
    fn memo_keys_on_exact_frequency_bits() {
        on_fresh_thread(|| {
            assert_eq!(bits(coefficients(0.0)), bits(compute_coefficients(0.0)));
            assert_eq!(misses(), 0, "+0.0 GHz must bypass the memo");

            // `f64::next_up` needs Rust 1.86; this is the same value.
            let next_up = f64::from_bits(10.0_f64.to_bits() + 1);
            for _ in 0..3 {
                for f in [10.0, next_up, 10.000_000_001] {
                    assert_eq!(
                        bits(coefficients(f)),
                        bits(compute_coefficients(f)),
                        "{f} GHz"
                    );
                }
            }
            assert_eq!(misses(), 3, "each carrier gets one entry, then hits");
        });
    }

    /// The memo holds only the frequency-dependent coefficients: alternating
    /// polarisation and elevation at one carrier gives exactly what direct
    /// computation gives.
    ///
    /// **Why:** k and α after the polarisation and elevation correction
    /// (eqs. 4 and 5) look like further candidates for a per-frequency memo,
    /// but they depend on τ and θ.  A memo holding them would give every later
    /// call the first call's polarisation and elevation.
    #[test]
    fn memo_holds_only_frequency_dependent_coefficients() {
        on_fresh_thread(|| {
            let polarisations = [
                Polarisation::Horizontal,
                Polarisation::Vertical,
                Polarisation::RightCircular,
                Polarisation::linear_deg(30.0),
            ];
            for _ in 0..2 {
                for polarisation in polarisations {
                    for sin_el in [0.0, 0.5, 1.0] {
                        let memoised = specific_rain_attenuation(20.0, 25.0, polarisation, sin_el);
                        let direct =
                            rain_gamma(compute_coefficients(20.0), 25.0, polarisation, sin_el);
                        assert_eq!(
                            memoised.to_bits(),
                            direct.to_bits(),
                            "{polarisation:?}, sin θ = {sin_el}",
                        );
                    }
                }
            }
        });
    }

    /// A carrier already in the memo is a hit, and the ninth distinct carrier
    /// replaces the oldest entry while the other seven stay.
    ///
    /// **Why:** a memo that never hits (comparing the wrong slot, or never
    /// storing) still returns correct values, so only the miss count shows
    /// it.  Cycling more than eight carriers from an empty memo would only
    /// ever miss and so could not catch a replacement bug either; this
    /// sequence hits entries after a replacement and checks which one went.
    #[test]
    fn memo_hits_known_carriers_and_replaces_the_oldest() {
        on_fresh_thread(|| {
            let carriers: Vec<f64> = (1..=9).map(|n| 4.0 * f64::from(n)).collect(); // 4–36 GHz
            let check = |f: f64| assert_eq!(bits(coefficients(f)), bits(compute_coefficients(f)));

            check(carriers[0]);
            check(carriers[0]);
            assert_eq!(misses(), 1, "a repeated carrier must hit");

            carriers[1..8].iter().for_each(|&f| check(f));
            assert_eq!(misses(), 8, "eight carriers fill the memo");

            check(carriers[8]); // the ninth replaces the oldest, carriers[0]
            carriers[1..9].iter().for_each(|&f| check(f));
            assert_eq!(
                misses(),
                9,
                "the seven newer carriers and the ninth must hit"
            );

            check(carriers[0]);
            assert_eq!(misses(), 10, "the oldest carrier must have been replaced");
        });
    }
}
