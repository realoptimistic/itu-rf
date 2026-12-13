//! ITU-R P.676-13 — Atmospheric gas attenuation (clear air).
//!
//! ## Public items
//!
//! - [`ClearAirAtmosphere`] — implements [`RfAtmosphereProvider`]; the
//!   canonical single-link entry point.
//! - [`CachingClearAirAtmosphere`] — the same model with a cache in front of
//!   its expensive coefficient step, for many paths that share a carrier and
//!   conditions.
//! - [`specific_attenuation`], returning a [`SpecificAttenuation`] — the
//!   Annex 1 § 1 specific attenuations γ_o and γ_w on their own, for one
//!   frequency from 1 to 1 000 GHz and one atmospheric state that the caller
//!   gives as dry pressure, vapour pressure and temperature.  Its guards
//!   differ from the providers': see its docs.
//! - `Annex2Coefficients` and `Annex2Error`, with the `p676-annex2` feature —
//!   the parser for a user-supplied Annex 2 Part 1 coefficient file.
//! - [`LayeredAtmosphere`], returning a [`LayeredPathBreakdown`] — the
//!   Annex 1 § 2.2 slant path through the layers of a vertical profile, from
//!   1 to 1 000 GHz: attenuation, bending and excess path length from the
//!   apparent elevation angle at the lower endpoint, or from two endpoints
//!   and the straight-line range between them, for which this crate solves
//!   for that angle.  In the second form it also implements
//!   [`RfAtmosphereProvider`], and reads nothing from the
//!   [`AtmosphericConditions`].  It is a model of its own, with its own
//!   guards; its docs describe it.  Of what follows, it shares only the line
//!   sums of Steps 2 and 3 and the 1 GHz floor: the thermodynamics of
//!   Step 1, the equivalent heights and the path of Steps 4–6, the 350 GHz
//!   cap and the other approximations below do not apply to it.
//! - [`CachingLayeredAtmosphere`] — the same layered slant path for many
//!   calls: it reads its profile once, traces the same rays bit for bit, and
//!   takes the specific attenuation from a table per frequency, within a
//!   bound its docs state.
//! - [`TabulatedProfile`], with [`TabulatedProfileError`] — a vertical
//!   profile the caller gives as a table of levels (a sounding, say), read
//!   between them by the rules of Annex 1 § 5 item 6, from its lowest level,
//!   the ground, up, for either layered model.
//!
//! The rest of this page describes `ClearAirAtmosphere` and
//! `CachingClearAirAtmosphere`.  Internally their model is split in two: the
//! crate-private `lbl_coefficients` runs Steps 1–5 below (thermodynamics,
//! line-by-line sums, equivalent heights) and returns their result as an
//! `LblCoefficients` value, and `apply_path` runs Step 6 on it.  Steps 1–5
//! are the expensive part and depend only on `(frequency, h_low,
//! conditions)`, which is what lets [`CachingClearAirAtmosphere`] reuse them
//! across paths.
//!
//! ## Algorithm (guards and six steps)
//!
//! 0. **Guards** — `None` for a slant range that is not a positive finite
//!    number, for a frequency that is not finite or is above 350 GHz, and for
//!    a temperature, pressure or relative humidity that is not finite;
//!    `Some(Decibel(0.0))` below 1 GHz.  1 GHz is the lower limit of P.676-13
//!    and 350 GHz the upper limit of its Annex 2; what the model does outside
//!    them (0 dB below, `None` above on every path) is this crate's choice
//!    (see the approximations below).
//! 1. **Thermodynamics** — derive θ, water-vapour partial pressure *e*, and
//!    absolute humidity ρ_ws from caller-supplied `AtmosphericConditions`, with
//!    a barometric pressure correction at the lower endpoint altitude.  The dry
//!    pressure for eq. 3 is the corrected total minus *e* (P.676-13 eq. 3:
//!    total pressure = p + e).
//! 2. **Oxygen LBL** (Annex 1) — sum 44 spectral lines from Table 1 plus the
//!    Debye dry-air continuum to get γ_o (dB/km).
//! 3. **Water-vapour LBL** (Annex 1) — sum 35 spectral lines from Table 2 to
//!    get γ_w (dB/km).
//! 4. **Oxygen equivalent height h_o** — a caller-configured value or, with
//!    the `p676-annex2` feature, Annex 2 eq. 31 from the user-supplied Part 1
//!    coefficient file.
//! 5. **Water-vapour equivalent height h_w** — the closed-form Annex 2 eq. 37
//!    with Table 4.
//! 6. **Path integration** (`apply_path`) — horizontal paths: `A = γ·range`
//!    (Annex 1 eq. 10); slant paths: the exponential anchored at the lower
//!    endpoint, `A = γ·h·(1 − exp(−Δh/h)) / sin θ_el`.  γ is evaluated *at*
//!    `h_low` (Step 1 applies the barometric correction there), so the profile
//!    must decay relative to `h_low`, not from sea level.  For a
//!    station-to-space path (Δh → ∞) this reduces exactly to the Annex 2 form
//!    `A = γ·h / sin θ` (eqs. 29 and 35); for Δh → 0 it reduces to `γ·range`,
//!    making the slant branch continuous with the horizontal one at any
//!    altitude.  A total that is not a finite number gives `None`.
//!
//! The sums run in f64, like every quantity in this crate.
//!
//! ## Approximations made by this crate
//!
//! None of these comes from P.676-13:
//!
//! - **Magnus formula.** The saturation vapour pressure
//!   `e_s = 6.1078 · exp(17.27·T / (T + 237.3))` hPa (T in °C) turns the
//!   relative humidity into *e*.
//! - **Fixed barometric scale height.** The sea-level total pressure is scaled
//!   to `h_low` as `P(h) = P₀ · exp(−h / 8 500 m)`.
//! - **Surface values at every altitude.** The temperature, *e* and ρ_ws are
//!   used at `h_low` unchanged, with no lapse rate and no vapour profile, so
//!   the water-vapour loss is overstated whenever the lower endpoint is
//!   raised.  Near a line centre γ_w even grows with `h_low`: the pressure
//!   falls, the line narrows, and *e* stays the same.  At 22.235 GHz in the
//!   default atmosphere, γ_w at `h_low` = 0, 2, 5 and 10 km is 0.185, 0.223,
//!   0.299 and 0.497 dB/km.  The same calculation with *e* reduced by
//!   `exp(−h_low / 2 km)` gives 0.185, 0.083, 0.026 and 0.0038 dB/km: the
//!   crate's value is 2.7, 11.6 and 132 times higher at 2, 5 and 10 km, and
//!   at least 2.6 times higher at 2 km anywhere on a 0.5 GHz grid over
//!   1–350 GHz.  The 2 km is the water-vapour scale height of the reference
//!   atmosphere in ITU-R P.835-7 Annex 1 § 1.2 (eq. 6), used for this
//!   comparison only: this model reads nothing from P.835-7.  Its profiles,
//!   which [`crate::p835`] implements, are read at every height it looks at
//!   by [`LayeredAtmosphere`], which does not make this approximation and
//!   takes the same two altitudes and range through
//!   [`RfAtmosphereProvider`]: use it for a path whose lower endpoint is
//!   raised.  A slant path is overstated by the same factor as a horizontal
//!   one, because its water-vapour term is γ_w at `h_low` times a factor
//!   that does not depend on *e*; the height integration does not reduce
//!   the error.  Over a given range a horizontal path collects the most excess
//!   in dB, since it stays at `h_low` all the way.  A path whose lower
//!   endpoint is at 0 m is not affected, and the error grows with the height
//!   of that endpoint.
//! - **Slant path anchored at `h_low`.** Annex 2 eqs. 29 and 35 give the loss
//!   of a path from the surface to space at elevation angles of 5° and above.
//!   This crate extends them to two endpoints inside the atmosphere, at any
//!   elevation from the horizontal threshold (Δh/range ≥ 10⁻⁴) up, with
//!   `sin θ = Δh / range`: a straight chord, with no Earth curvature or
//!   refraction.  [`LayeredAtmosphere`] traces the refracted ray over a
//!   spherical Earth between the same two endpoints instead.
//! - **1 GHz floor.** Below 1 GHz the result is `Some(Decibel(0.0))`.  This
//!   is a step, not a physical zero: at 1 GHz the default atmosphere gives
//!   0.0054 dB/km.
//! - **350 GHz cap.** Above 350 GHz the result is `None`.  350 GHz is the
//!   upper limit of the Annex 2 slant-path method; this crate applies it to
//!   horizontal paths too, although Annex 1 alone covers 1–1 000 GHz and its
//!   line tables run beyond 350 GHz.  [`specific_attenuation`] has neither
//!   the floor nor the cap: it gives the Annex 1 specific attenuation from
//!   1 to 1 000 GHz and `None` outside.

use crate::atmosphere::{AtmosphericConditions, RfAtmosphereProvider};
use crate::units::{Decibel, Frequency, gigahertz};

use self::data::{H2O_LINES, O2_LINES};

mod cache;
mod data;
mod layered;
mod profile;

pub use cache::CachingClearAirAtmosphere;
pub use layered::{CachingLayeredAtmosphere, LayeredAtmosphere, LayeredPathBreakdown};
pub use profile::{TabulatedProfile, TabulatedProfileError};

#[cfg(feature = "p676-annex2")]
mod annex2;
#[cfg(feature = "p676-annex2")]
pub use annex2::{Annex2Coefficients, Annex2Error};

/// Clear-air atmospheric gas attenuation per ITU-R P.676-13.
///
/// Wire this in place of [`TransparentAtmosphere`](crate::atmosphere::TransparentAtmosphere)
/// whenever
/// frequencies above ~1 GHz are used and atmospheric absorption matters.
///
/// All state is per-call via [`AtmosphericConditions`]; this struct carries no
/// mutable state.  Cloning it is cheap: an Annex 2 table is shared, not copied.
///
/// `one_way_loss` returns `None` above 350 GHz, for a slant range ≤ 0, for a
/// slant path with no oxygen equivalent height configured, for an input that
/// is NaN or infinite (the frequency, the range, or the temperature, pressure
/// or relative humidity of the conditions), and for a result that is not a
/// finite number, which finite inputs out of range can also produce.  The
/// [module docs](crate::p676) list the steps and this crate's approximations.
///
/// It uses the surface temperature and humidity at the lower endpoint's
/// altitude unchanged, which overstates the water-vapour loss once that
/// endpoint is raised (see the module docs).  For such a path,
/// [`LayeredAtmosphere`] takes the atmosphere at every height from a vertical
/// profile and implements [`RfAtmosphereProvider`] as well, at a far higher
/// cost per call.
///
/// For many paths that share a carrier and conditions, `From` (or `.into()`)
/// turns a configured model into a [`CachingClearAirAtmosphere`] with the same
/// source of the oxygen equivalent height:
///
/// ```
/// use itu_rf::p676::{CachingClearAirAtmosphere, ClearAirAtmosphere};
///
/// let model = ClearAirAtmosphere::with_oxygen_equivalent_height(5.0);
/// let cached: CachingClearAirAtmosphere = model.into();
/// assert!(cached.is_empty());
/// ```
#[derive(Debug, Clone, Default)]
pub struct ClearAirAtmosphere {
    equivalent_height: OxygenEquivalentHeight,
}

/// Where a [`ClearAirAtmosphere`] gets the oxygen equivalent height h_o from.
///
/// h_o is needed only for **slant** paths. Annex 1 specific attenuation and
/// horizontal path integration never consult it.
#[derive(Debug, Clone, Default)]
pub(crate) enum OxygenEquivalentHeight {
    /// No source configured — slant paths return `None`.
    #[default]
    Unavailable,
    /// A caller-supplied constant, in km.
    Fixed(f64),
    /// Interpolated from the Annex 2 Part 1 coefficient table per eq. 31.
    #[cfg(feature = "p676-annex2")]
    Annex2(std::sync::Arc<Annex2Coefficients>),
}

impl OxygenEquivalentHeight {
    /// Resolve h_o (km) for one atmospheric state, or `None` if no source is
    /// configured.
    #[cfg_attr(not(feature = "p676-annex2"), allow(unused_variables))]
    fn resolve(&self, f_ghz: f64, t_k: f64, p_total_hpa: f64, rho_ws: f64) -> Option<f64> {
        match self {
            Self::Unavailable => None,
            Self::Fixed(km) => Some(*km),
            #[cfg(feature = "p676-annex2")]
            Self::Annex2(table) => {
                Some(table.oxygen_equivalent_height(f_ghz, t_k, p_total_hpa, rho_ws))
            }
        }
    }
}

impl ClearAirAtmosphere {
    /// Annex 1 only: specific attenuation and horizontal paths, no external
    /// data required. Slant paths return `None` — see
    /// [`with_oxygen_equivalent_height`](Self::with_oxygen_equivalent_height).
    ///
    /// The horizontal branch takes a path only while its height difference is
    /// below 10⁻⁴ of its range, 1 m per 10 km.  A path whose endpoint
    /// altitudes differ by that much or more is a slant path, and this
    /// provider returns `None` for it.
    pub fn new() -> Self {
        Self::default()
    }

    /// Use a fixed oxygen equivalent height `h_o` (km) for slant paths.
    ///
    /// P.676-13 Annex 2 derives h_o per-frequency from a coefficient table
    /// that this crate does not redistribute (see the crate `NOTICE`). Supply
    /// your own value here when a representative constant is good enough, or
    /// enable the `p676-annex2` feature to evaluate eq. 31 with coefficients
    /// interpolated from that table.
    ///
    /// P.676-13 prints no typical value.  Its eq. 31 makes h_o a function of
    /// the frequency and of the surface temperature, pressure and water-vapour
    /// density, and h_o varies strongly across the 60 GHz oxygen band and at
    /// the 118.75 GHz line, so one constant can represent a narrow band at
    /// best.
    pub fn with_oxygen_equivalent_height(h_o_km: f64) -> Self {
        Self {
            equivalent_height: OxygenEquivalentHeight::Fixed(h_o_km),
        }
    }

    /// The configured oxygen equivalent-height source.
    pub(crate) fn equivalent_height(&self) -> &OxygenEquivalentHeight {
        &self.equivalent_height
    }

    /// Read the ITU-R P.676-13 Annex 2 Part 1 coefficient table, so that slant
    /// paths take the oxygen equivalent height from eq. 31, with coefficients
    /// interpolated between the table's rows.
    ///
    /// The data file is **not** distributed with this crate. P.676-13 Annex 2
    /// § 1.1 describes it as "an integral part of this Recommendation", and
    /// no part of the Recommendation may be reproduced without written
    /// permission of the ITU. Obtain `R11010000020001TXTM.txt` from
    /// the ITU at <https://www.itu.int/oth/R1101000002/en>, the address that
    /// Annex 2 § 1.1 gives for the data files, and pass it here.
    ///
    /// # Errors
    ///
    /// Returns [`Annex2Error`] if the file cannot be read or does not parse as
    /// rows of five whitespace-separated floats.
    #[cfg(feature = "p676-annex2")]
    pub fn with_annex2_data(reader: impl std::io::BufRead) -> Result<Self, Annex2Error> {
        Ok(Self {
            equivalent_height: OxygenEquivalentHeight::Annex2(std::sync::Arc::new(
                Annex2Coefficients::from_reader(reader)?,
            )),
        })
    }
}

impl RfAtmosphereProvider for ClearAirAtmosphere {
    fn one_way_loss(
        &self,
        frequency: Frequency,
        observer_alt_m: f64,
        target_alt_m: f64,
        slant_range_m: f64,
        conditions: &AtmosphericConditions,
    ) -> Option<Decibel> {
        let f_ghz = frequency.get::<gigahertz>();

        // Step 0 — guards.  `CachingClearAirAtmosphere::one_way_loss` repeats
        // them, in this order, before its cache lookup: keep the two copies
        // identical.
        //
        //   * A range that is not a positive finite number is degenerate
        //     input — no meaningful loss.
        //   * A frequency that is not finite, or above 350 GHz, is outside
        //     the model: 350 GHz is the upper limit of the P.676-13 Annex 2
        //     slant-path method, which this crate applies to every path, so
        //     we report `None` and let the caller pick a different model.
        //   * A temperature, pressure or relative humidity that is not finite
        //     has no loss either; the sums would only carry the NaN or ∞
        //     along.  The rain rate is not checked: clear air ignores it.
        //   * Below 1 GHz this crate returns a `Some` zero — its own floor,
        //     not a physical zero — so callers don't confuse "we have nothing
        //     to add" with "model not applicable".  Every `None` guard comes
        //     first, so no non-finite input ever reaches this zero.
        if !slant_range_m.is_finite() || slant_range_m <= 0.0 {
            return None;
        }
        if !f_ghz.is_finite() || f_ghz > 350.0 {
            return None;
        }
        if !(conditions.temperature_c.is_finite()
            && conditions.pressure_hpa.is_finite()
            && conditions.relative_humidity.is_finite())
        {
            return None;
        }
        if f_ghz < 1.0 {
            return Some(Decibel(0.0));
        }

        let h_low_m = observer_alt_m.min(target_alt_m).max(0.0);
        let h_high_m = observer_alt_m.max(target_alt_m).max(0.0);
        let coeff = lbl_coefficients(f_ghz, h_low_m, conditions, &self.equivalent_height);
        apply_path(coeff, h_low_m, h_high_m, slant_range_m)
    }
}

/// Specific attenuation due to dry air and to water vapour at one frequency
/// and one atmospheric state, as [`specific_attenuation`] returns it.
///
/// Both fields are finite: [`specific_attenuation`] returns `None` rather
/// than a value that is NaN or infinite.  The struct is `#[non_exhaustive]`
/// so that a later field does not break code outside this crate.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct SpecificAttenuation {
    /// γ_o (dB/km), dry air: the 44 oxygen lines of Table 1 and the dry
    /// continuum of eq. 8 (the non-resonant Debye spectrum of oxygen and the
    /// pressure-induced nitrogen attenuation), through eqs. 1, 2a, 3 and 5–9.
    pub oxygen_db_per_km: f64,
    /// γ_w (dB/km), water vapour: the 35 lines of Table 2, the last of them
    /// the 1 780 GHz pseudo-line that accounts for the wet continuum, through
    /// eqs. 1, 2b, 3, 5, 6a and 6b.
    pub water_vapour_db_per_km: f64,
}

impl SpecificAttenuation {
    /// The total specific attenuation γ = γ_o + γ_w (dB/km), eq. 1.
    pub const fn total_db_per_km(&self) -> f64 {
        self.oxygen_db_per_km + self.water_vapour_db_per_km
    }
}

/// The specific attenuations of P.676-13 Annex 1 § 1 (eqs. 1–9) at one
/// frequency and one atmospheric state: the line-by-line sums that the
/// providers of this module run at the lower endpoint of a path, on their
/// own.
///
/// - `frequency`: from 1 to 1 000 GHz, both included, the range for which
///   recommends 1 gives the Annex 1 method.
/// - `dry_pressure_hpa`: the dry-air pressure p (hPa) of eq. 3.  **Not the
///   total pressure**: eq. 3 gives the total barometric pressure as p + e.
/// - `vapour_pressure_hpa`: the water-vapour partial pressure e (hPa).  From
///   a water-vapour density ρ (g/m³), e = ρ · T / 216.7 (eq. 4).
/// - `temperature_k`: the temperature T (K), which eq. 3 turns into
///   θ = 300 / T.
///
/// All three describe the air at the point in question.  A
/// [`ProfilePoint`](crate::atmosphere::ProfilePoint) from a vertical profile
/// holds the total pressure at its height, so the dry pressure is its
/// `pressure_hpa` minus its
/// [`vapour_pressure_hpa()`](crate::atmosphere::ProfilePoint::vapour_pressure_hpa).
///
/// Returns `None` when the frequency is NaN, infinite or outside
/// 1–1 000 GHz, when the dry pressure, the vapour pressure or the
/// temperature is NaN or infinite, and when either attenuation comes out NaN
/// or infinite, as the providers do with their total.  That last check
/// covers:
///
/// - a temperature at or below 0 K, and a state extreme enough to overflow
///   the sums, such as T = 10⁻³⁰⁰ K or a pressure near `f64::MAX`;
/// - a vacuum, p + e = 0: the width d of eq. 9 is then 0, and eq. 8's Debye
///   term divides by d · (1 + (f/d)²) = 0 · ∞, so γ_o is NaN.  p = 0 with
///   e > 0 gives finite values.
///
/// A finite value out of range is not otherwise checked: a negative
/// pressure, for example, gives a `Some` with meaningless values, possibly
/// negative.
///
/// # Not the providers' conventions
///
/// [`ClearAirAtmosphere`] and [`CachingClearAirAtmosphere`] return 0 dB
/// below 1 GHz and `None` above 350 GHz on every path, which are this
/// crate's choices (see the [module docs](crate::p676)).  This function has
/// neither: below 1 GHz it returns `None`, not zero, and it runs the sums up
/// to 1 000 GHz.  The providers also derive the state themselves, from a
/// sea-level pressure, a surface temperature and a relative humidity, with
/// this crate's approximations; this function takes the state as given.
///
/// ```
/// use itu_rf::p676::specific_attenuation;
/// use itu_rf::units::{Frequency, gigahertz};
///
/// // 7.5 g/m³ of water vapour at 288.15 K and 1 013.25 hPa total pressure.
/// let t_k = 288.15;
/// let e_hpa = 7.5 * t_k / 216.7; // eq. 4
/// let dry_hpa = 1_013.25 - e_hpa; // eq. 3: the total is p + e
///
/// let at = |f_ghz| specific_attenuation(Frequency::new::<gigahertz>(f_ghz), dry_hpa, e_hpa, t_k);
/// let line = at(22.235).expect("inside 1–1 000 GHz");
/// assert!(line.water_vapour_db_per_km > line.oxygen_db_per_km);
/// assert!(at(500.0).is_some()); // above the 350 GHz cap of `ClearAirAtmosphere`
/// assert!(at(0.9).is_none()); // no 0 dB floor below 1 GHz
/// ```
pub fn specific_attenuation(
    frequency: Frequency,
    dry_pressure_hpa: f64,
    vapour_pressure_hpa: f64,
    temperature_k: f64,
) -> Option<SpecificAttenuation> {
    let f_ghz = frequency.get::<gigahertz>();
    // `contains` is false for NaN and ±∞ as well.
    if !(1.0..=1_000.0).contains(&f_ghz) {
        return None;
    }
    if !(dry_pressure_hpa.is_finite()
        && vapour_pressure_hpa.is_finite()
        && temperature_k.is_finite())
    {
        return None;
    }
    let theta = 300.0 / temperature_k;
    let oxygen_db_per_km =
        specific_attenuation_o2(f_ghz, dry_pressure_hpa, vapour_pressure_hpa, theta);
    let water_vapour_db_per_km =
        specific_attenuation_h2o(f_ghz, dry_pressure_hpa, vapour_pressure_hpa, theta);
    // Only a finite pair is a specific attenuation: 0 K, a vacuum or an
    // overflowing state gives NaN or ∞, which is `None` here as it is for the
    // providers' total.
    (oxygen_db_per_km.is_finite() && water_vapour_db_per_km.is_finite()).then_some(
        SpecificAttenuation {
            oxygen_db_per_km,
            water_vapour_db_per_km,
        },
    )
}

// ---------------------------------------------------------------------------
// Internal helpers
// ---------------------------------------------------------------------------

/// Generalised slant-path integral for one gas species.
///
/// `gamma` is the specific attenuation **at the lower endpoint** —
/// `lbl_coefficients` applies the barometric correction at `h_low` — so the
/// exponential altitude profile is anchored there:
/// `A = γ·h·(1 − exp(−Δh/h)) / sin θ_el`.
///
/// Using absolute altitudes here (`exp(−h_low/h) − exp(−h_high/h)`) would
/// apply the sea-level decay a second time on top of the barometric
/// correction.  That form is this one times `exp(−h_low/h)`, so the slant
/// branch would no longer meet the horizontal one for elevated paths: at
/// h_low = 10 km and h = 5 km it would start 7.4× below it.
///
/// Uses equivalent scale height `h` (km); falls back to the horizontal
/// formula when `h ≤ 0`.  `exp_m1` keeps precision when `Δh ≪ h`, i.e. just
/// above the horizontal/slant branch threshold.
#[inline]
fn slant_integral(gamma: f64, h: f64, dh_km: f64, sin_el: f64, range_km: f64) -> f64 {
    if h > 0.0 {
        gamma * h * (-(-dh_km / h).exp_m1()) / sin_el
    } else {
        gamma * range_km
    }
}

/// Pre-computed LBL absorption coefficients and equivalent heights for one
/// `(frequency, lower-altitude, atmospheric-state)` triple.
///
/// Splitting the expensive LBL computation (~800 f64 ops) from the cheap
/// path integration (~5 ops) lets [`CachingClearAirAtmosphere`] cache the
/// coefficients and call [`apply_path`] on every request without repeating
/// the thermodynamic calculation.
///
/// [`CachingClearAirAtmosphere`]: crate::p676::CachingClearAirAtmosphere
#[derive(Debug, Clone, Copy)]
pub(crate) struct LblCoefficients {
    /// O₂ specific attenuation γ_o (dB/km).
    pub gamma_o: f64,
    /// H₂O specific attenuation γ_w (dB/km).
    pub gamma_w: f64,
    /// O₂ equivalent scale height h_o (km), or `None` when no source is
    /// configured. Only slant paths consult it.
    pub h_o: Option<f64>,
    /// H₂O equivalent scale height h_w (km).
    pub h_w: f64,
}

/// Thermodynamic setup + LBL specific-attenuation computation (steps 1–5).
///
/// `h_low_m` is the lower of the two endpoint altitudes (clamped ≥ 0 by
/// the caller).  The barometric correction
/// `P(h) = P₀ · exp(−h / 8 500 m)`, this crate's approximation, is applied
/// to the **total** pressure internally; the dry pressure for the LBL sums
/// is `P(h) − e`.
///
/// Called after the guards pass.  It returns plain values: a γ_o or γ_w that
/// comes out NaN or infinite (from a finite input out of range) reaches
/// `apply_path`, whose finiteness check returns `None` for it.  h_o is not
/// checked; one that is NaN or ≤ 0 makes `slant_integral` fall back to
/// γ·range.
pub(crate) fn lbl_coefficients(
    f_ghz: f64,
    h_low_m: f64,
    conditions: &AtmosphericConditions,
    equivalent_height: &OxygenEquivalentHeight,
) -> LblCoefficients {
    // Total barometric pressure at the lower endpoint (hPa), with this crate's
    // fixed 8 500 m scale height (not from P.676-13).  `pressure_hpa` is the
    // sea-level *total* pressure (ISA 1 013.25).
    let p_total_hpa = conditions.pressure_hpa * (-h_low_m / 8_500.0_f64).exp();

    let t_k = conditions.temperature_c + 273.15;
    let theta = 300.0_f64 / t_k;

    // Water vapour partial pressure from the relative humidity via the Magnus
    // formula (this crate's approximation, not from P.676-13), then ρ_ws from
    // P.676-13 eq. 4 (e = ρ·T / 216.7) solved for ρ.
    // `e` and `ρ_ws` are surface values, used at h_low unchanged: no vapour
    // profile is applied, so γ_w is overstated when h_low is raised (see the
    // approximations in the module docs).  h_w depends only on frequency.
    let e_s =
        6.1078_f64 * (17.27 * conditions.temperature_c / (conditions.temperature_c + 237.3)).exp();
    let e = (conditions.relative_humidity * e_s).max(0.0); // [hPa]
    let rho_ws = 216.7 * e / t_k; // [g/m³]

    // P.676-13 eq. 3 takes the *dry* pressure p = P_total − e; the h_o formula
    // (Annex 2 eq. 31) takes the total barometric pressure P_s.
    let p_dry_hpa = (p_total_hpa - e).max(0.0);

    LblCoefficients {
        gamma_o: specific_attenuation_o2(f_ghz, p_dry_hpa, e, theta),
        gamma_w: specific_attenuation_h2o(f_ghz, p_dry_hpa, e, theta),
        h_o: equivalent_height.resolve(f_ghz, t_k, p_total_hpa, rho_ws),
        h_w: water_vapour_equivalent_height(f_ghz),
    }
}

/// Path integration step (step 6) applied to pre-computed [`LblCoefficients`].
///
/// `h_low_m` ≤ `h_high_m`, both clamped ≥ 0.  `slant_range_m` is positive
/// and finite (the caller's guard ensures this before invoking).
///
/// Returns `None` for a slant path with no h_o, and for a total that is not
/// a finite number.
pub(crate) fn apply_path(
    coeff: LblCoefficients,
    h_low_m: f64,
    h_high_m: f64,
    slant_range_m: f64,
) -> Option<Decibel> {
    let h_low_km = h_low_m / 1_000.0;
    let h_high_km = h_high_m / 1_000.0;
    let dh_km = h_high_km - h_low_km;
    let range_km = slant_range_m / 1_000.0;

    const EPSILON: f64 = 1e-4;
    let (a_o, a_w) = if dh_km / range_km < EPSILON {
        // Horizontal / terrestrial path (Annex 1 eq. 10).
        (coeff.gamma_o * range_km, coeff.gamma_w * range_km)
    } else {
        // Generalised slant path with exponential altitude decay anchored
        // at h_low, where γ was evaluated.  Reduces to the Annex 2
        // `A = γ·h/sin θ` for station-to-space paths (Δh → ∞) and to
        // `γ·range` as Δh → 0, so it is continuous with the horizontal
        // branch at any altitude.
        let sin_el = dh_km / range_km;
        // Slant paths need h_o. Without a configured source there is no
        // honest value to substitute, so the query fails rather than guessing.
        let h_o = coeff.h_o?;
        (
            slant_integral(coeff.gamma_o, h_o, dh_km, sin_el, range_km),
            slant_integral(coeff.gamma_w, coeff.h_w, dh_km, sin_el, range_km),
        )
    };
    let total_db = a_o + a_w;
    // Only a finite total is a loss.  `f64::max(0.0)` alone would turn a NaN
    // total into a plausible 0 dB; here a NaN or infinite total gives `None`,
    // and a finite one is clamped at 0 dB against round-off.
    total_db.is_finite().then_some(Decibel(total_db.max(0.0)))
}

/// O₂ specific attenuation γ_o (dB/km) via Annex 1 LBL — Table 1 (44 lines).
///
/// Implements P.676-13 equations (1), (3), (5), (6a), (6b), (7), (8), (9).
fn specific_attenuation_o2(f_ghz: f64, p: f64, e: f64, theta: f64) -> f64 {
    // Short aliases below keep the line-shape expressions close to the form
    // the Recommendation prints them in.
    let (f, p, e, th) = (f_ghz, p, e, theta);
    let mut n_o = 0.0_f64;

    for line in &O2_LINES {
        let (f0, a1, a2, a3, a4, a5, a6) = (
            line[0], line[1], line[2], line[3], line[4], line[5], line[6],
        );

        // Line strength (eq. 3).
        let s_i = a1 * 1e-7 * p * th.powi(3) * (a2 * (1.0 - th)).exp();

        // Line width (eq. 6a).
        let df_raw = a3 * 1e-4 * (p * th.powf(0.8 - a4) + 1.1 * e * th);

        // Zeeman splitting correction (eq. 6b).
        let df = (df_raw * df_raw + 2.25e-6_f64).sqrt();

        // Interference correction (eq. 7).
        let delta = (a5 + a6 * th) * 1e-4 * (p + e) * th.powf(0.8);

        // Van Vleck–Weisskopf line shape factor (eq. 5).
        let d_lo = f0 - f;
        let d_hi = f0 + f;
        let f_i = (f / f0)
            * ((df - delta * d_lo) / (d_lo * d_lo + df * df)
                + (df - delta * d_hi) / (d_hi * d_hi + df * df));

        n_o += s_i * f_i;
    }

    // Dry-air Debye continuum (eqs. 8, 9).
    let d = 5.6e-4_f64 * (p + e) * th.powf(0.8);
    let n_d = f
        * p
        * th.powi(2)
        * (6.14e-5 / (d * (1.0 + (f / d).powi(2)))
            + 1.4e-12 * p * th.powf(1.5) / (1.0 + 1.9e-5 * f.powf(1.5)));

    // eq. 1: γ_o = 0.1820 · f · N"_oxygen.
    0.1820 * f * (n_o + n_d)
}

/// H₂O specific attenuation γ_w (dB/km) via Annex 1 LBL — Table 2 (35 lines).
///
/// Implements P.676-13 equations (1), (3), (5), (6a), (6b) for water vapour.
fn specific_attenuation_h2o(f_ghz: f64, p: f64, e: f64, theta: f64) -> f64 {
    let (f, p, e, th) = (f_ghz, p, e, theta);
    let mut n_w = 0.0_f64;

    for line in &H2O_LINES {
        let (f0, b1, b2, b3, b4, b5, b6) = (
            line[0], line[1], line[2], line[3], line[4], line[5], line[6],
        );

        // Line strength (eq. 3).
        let s_i = b1 * 1e-1 * e * th.powf(3.5) * (b2 * (1.0 - th)).exp();

        // Line width (eq. 6a).
        let df_raw = b3 * 1e-4 * (p * th.powf(b4) + b5 * e * th.powf(b6));

        // Doppler broadening correction (eq. 6b).
        let df = 0.535 * df_raw + (0.217 * df_raw * df_raw + 2.1316e-12 * f0 * f0 / th).sqrt();

        // No interference correction for water vapour (δ = 0, eq. 7).
        let d_lo = f0 - f;
        let d_hi = f0 + f;
        let f_i = (f / f0) * (df / (d_lo * d_lo + df * df) + df / (d_hi * d_hi + df * df));

        n_w += s_i * f_i;
    }

    // eq. 1: γ_w = 0.1820 · f · N"_water.
    0.1820 * f * n_w
}

/// Water-vapour equivalent height h_w (km) via Annex 2 eq. 37 + Table 4.
///
/// The three `(f_i, a_i, b_i)` rows below are ITU-R P.676-13 (08/2022)
/// Annex 2 Table 4, published by the International Telecommunication Union
/// and reproduced with attribution for the sole purpose of implementing that
/// Recommendation. See the `NOTICE` file at the repository root.
#[allow(clippy::excessive_precision)] // line frequencies are verbatim from P.676-13 Table 4
fn water_vapour_equivalent_height(f_ghz: f64) -> f64 {
    5.6585e-5 * f_ghz
        + 1.8348
        + 2.6846 / ((f_ghz - 22.235_080).powi(2) + 2.7649)
        + 5.8905 / ((f_ghz - 183.310_087).powi(2) + 4.9219)
        + 2.9810 / ((f_ghz - 325.152_888).powi(2) + 3.0748)
}

/// Calls with an input that is NaN or infinite, each of which every provider
/// built on this model must answer with `None`, as
/// `(frequency, observer_alt_m, target_alt_m, slant_range_m, conditions)`.
///
/// A temperature, pressure or relative humidity of NaN, +∞ or −∞, and a
/// range of NaN, +∞ or −∞, each at 0.5 GHz (below the 1 GHz floor),
/// 22.235 GHz and 60 GHz; and a frequency of NaN, +∞ or −∞.  Every case runs
/// on a horizontal 10 km path at sea level and on a slant path from sea level
/// to 3 km over 10 km.  Shared by the tests of `ClearAirAtmosphere`,
/// `CachingClearAirAtmosphere` and `RainAtmosphere`.
#[cfg(test)]
pub(crate) fn non_finite_test_calls() -> Vec<(Frequency, f64, f64, f64, AtmosphericConditions)> {
    let default = AtmosphericConditions::default();
    let paths = [(0.0, 0.0, 10_000.0), (0.0, 3_000.0, 10_000.0)];
    let mut calls = Vec::new();
    for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let bad = [
            AtmosphericConditions {
                temperature_c: x,
                ..default
            },
            AtmosphericConditions {
                pressure_hpa: x,
                ..default
            },
            AtmosphericConditions {
                relative_humidity: x,
                ..default
            },
        ];
        for (a, b, r) in paths {
            calls.push((Frequency::new::<gigahertz>(x), a, b, r, default));
            for f_ghz in [0.5, 22.235, 60.0] {
                let f = Frequency::new::<gigahertz>(f_ghz);
                calls.extend(bad.map(|c| (f, a, b, r, c)));
                calls.push((f, a, b, x, default));
            }
        }
    }
    calls
}

/// What a guard test call must return: see `guard_boundary_test_calls`.
#[cfg(test)]
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum GuardOutcome {
    /// `None`: the model does not apply.
    NoModel,
    /// Exactly `Some(Decibel(0.0))`: this crate's floor below 1 GHz.
    Floor,
    /// `Some` with a positive loss: the line sums ran.
    Evaluated,
}

/// Calls on both sides of each P.676-13 guard boundary, with the outcome
/// every provider built on this model must give, as
/// `(frequency_ghz, slant_range_m, outcome)` on a horizontal path at sea
/// level in the default atmosphere.
///
/// The frequencies include 350 GHz and 1 GHz exactly and the neighbouring
/// `f64` on the other side of each; the ranges include 0 and −1 m at
/// 0.5 GHz, below the floor.  Shared by the tests of `ClearAirAtmosphere` and
/// `CachingClearAirAtmosphere`, whose guards are two hand-kept copies.
#[cfg(test)]
pub(crate) fn guard_boundary_test_calls() -> [(f64, f64, GuardOutcome); 8] {
    use GuardOutcome::{Evaluated, Floor, NoModel};
    // `f64::next_up` and `next_down` need Rust 1.86; these are the same values.
    let above_350 = f64::from_bits(350.0_f64.to_bits() + 1);
    let below_1 = f64::from_bits(1.0_f64.to_bits() - 1);
    [
        (0.5, 0.0, NoModel),
        (0.5, -1.0, NoModel),
        (10.0, -1.0, NoModel),
        (0.5, 10_000.0, Floor),
        (below_1, 10_000.0, Floor),
        (1.0, 10_000.0, Evaluated),
        (350.0, 10_000.0, Evaluated),
        (above_350, 10_000.0, NoModel),
    ]
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use crate::units::gigahertz;
    use approx::assert_abs_diff_eq;

    use super::{
        ClearAirAtmosphere, SpecificAttenuation, apply_path, lbl_coefficients,
        specific_attenuation, specific_attenuation_h2o, specific_attenuation_o2,
        water_vapour_equivalent_height,
    };
    use crate::atmosphere::{AtmosphericConditions, RfAtmosphereProvider};
    use crate::units::Decibel;
    use crate::units::Frequency;

    /// What `AtmosphericConditions::default()` returns: this crate's own
    /// 1 013.25 hPa, 15 °C and 60 % RH at sea level.
    fn defaults() -> AtmosphericConditions {
        AtmosphericConditions::default()
    }

    /// Compute θ, vapour pressure, and *dry* pressure (P − e) for a given
    /// `AtmosphericConditions` — mirrors the derivation in `lbl_coefficients`.
    fn thermo(c: &AtmosphericConditions) -> (f64, f64, f64) {
        let t_k = c.temperature_c + 273.15;
        let theta = 300.0 / t_k;
        let e_s = 6.1078 * (17.27 * c.temperature_c / (c.temperature_c + 237.3)).exp();
        let e = (c.relative_humidity * e_s).max(0.0);
        (theta, e, (c.pressure_hpa - e).max(0.0))
    }

    // --- Specific attenuation ---

    /// O₂ specific attenuation at 10 GHz, sea level, default atmosphere falls
    /// in the range 0.005–0.009 dB/km, checked against P.676-13 Fig. 1.
    ///
    /// Why: 10 GHz sits in the "floor" region between resonance bands — it
    /// exercises the sum over all 44 oxygen lines at typical magnitudes without
    /// any single dominant line. A coefficient misread in Table 1, a wrong
    /// exponent in eq. 3 (e.g. θ² instead of θ³), or a missing ×10⁻⁷ factor
    /// on a₁ would all shift this value by an order of magnitude and be caught
    /// here before any path integration is involved.
    #[test]
    fn gamma_o_10ghz() {
        let c = defaults();
        let (theta, e, p) = thermo(&c);
        let g = specific_attenuation_o2(10.0, p, e, theta);
        assert_abs_diff_eq!(g, 0.007, epsilon = 0.002);
    }

    /// H₂O specific attenuation at the 22.235 GHz line in the default
    /// atmosphere (60 % RH, 15 °C, 1 013.25 hPa) is 0.184 92 dB/km, held to
    /// 1e-5 dB/km.
    ///
    /// The value is this model's own output, kept as a regression value; it is
    /// not read from the Recommendation.  For comparison, P.676-13 Fig. 1
    /// shows about 0.2 dB/km at 22 GHz for both gases together in its
    /// 7.5 g/m³ "Standard" atmosphere, and γ_o + γ_w here is 0.198 dB/km at
    /// about 7.7 g/m³.
    ///
    /// **Why:** this line dominates water-vapour absorption below 40 GHz.  A
    /// wrong b₁ scale (×10⁻¹), b₂ exponent, line width (eq. 6a), Doppler term
    /// (eq. 6b) or line-shape denominator (eq. 5), or a misread coefficient in
    /// the 22.235 GHz row of Table 2, moves this value by far more than the
    /// tolerance.  A misread in another row of Table 2 can stay inside it.
    #[test]
    fn gamma_w_22ghz_peak() {
        let c = defaults();
        let (theta, e, p) = thermo(&c);
        let g = specific_attenuation_h2o(22.235, p, e, theta);
        assert_abs_diff_eq!(g, 0.184_92, epsilon = 1e-5);
    }

    /// O₂ specific attenuation at 60 GHz falls in the 12.5–16.5 dB/km range for
    /// the default atmosphere — the peak of the millimetre-wave oxygen complex.
    ///
    /// Why: the 60 GHz band contains 27 overlapping spectral lines with non-trivial
    /// interference corrections (a₅ and a₆ in eq. 7). This is the hardest region
    /// of the LBL sum to get right. Dropping the Zeeman correction (eq. 6b
    /// √ term) or mis-signing the δ interference factor would collapse γ_o to
    /// roughly half its correct value. The wide ±2 dB/km window accommodates
    /// genuine spectroscopic uncertainty at the peak while still catching gross
    /// errors, since the range 12.5–16.5 dB/km requires all 27 lines to
    /// contribute coherently.
    #[test]
    fn gamma_o_60ghz_peak() {
        let c = defaults();
        let (theta, e, p) = thermo(&c);
        let g = specific_attenuation_o2(60.0, p, e, theta);
        assert!(
            (12.5..=16.5).contains(&g),
            "γ_o at 60 GHz = {g:.2} dB/km (expected 14–15)"
        );
    }

    /// With RH = 0 the water-vapour partial pressure e = 0, so every H₂O line
    /// strength S_i = b₁ × 10⁻¹ × e × … = 0 and γ_w must be exactly zero.
    ///
    /// Why: this is an algebraic invariant — a perfectly dry atmosphere must
    /// produce zero water-vapour absorption at any frequency. It guards against
    /// any accidental constant offset in the H₂O LBL (e.g. a copy-paste bug
    /// that smuggles a pressure-dependent term into the water-vapour branch, or
    /// a non-zero wet continuum term that ignores the e = 0 condition). Without
    /// this test a small bias could pass the check at the resonance peak and
    /// silently bias the loss on dry-desert or stratospheric paths.
    #[test]
    fn gamma_w_zero_humidity() {
        let c = AtmosphericConditions {
            relative_humidity: 0.0,
            ..defaults()
        };
        let (theta, e, p) = thermo(&c);
        assert_eq!(e, 0.0);
        let g = specific_attenuation_h2o(22.235, p, e, theta);
        assert_abs_diff_eq!(g, 0.0, epsilon = 1e-10);
    }

    /// At 5 500 m altitude barometric pressure drops to ≈ 52 % of sea-level,
    /// which reduces O₂ line strength proportionally; γ_o at 10 GHz must be
    /// lower than the sea-level value.
    ///
    /// Why: the barometric correction `p(h) = P_s · exp(−h/8 500)` is the
    /// primary altitude dependence for oxygen attenuation. Without it, link
    /// budgets for paths between two elevated stations (e.g. both at 5 km) would
    /// overestimate O₂ loss by nearly 2×. The test is deliberately unit-level
    /// (calling `specific_attenuation_o2` directly with a scaled pressure) so
    /// it isolates the barometric formula from the full path-integration
    /// machinery — a regression here immediately pinpoints the pressure scaling
    /// rather than leaving it buried in an end-to-end failure.
    #[test]
    fn gamma_o_altitude_less_than_sea_level() {
        let c = defaults();
        let (theta, e, p) = thermo(&c);
        let g_sea = specific_attenuation_o2(10.0, p, e, theta);
        let p_alt = p * (-5_500.0_f64 / 8_500.0_f64).exp();
        let g_alt = specific_attenuation_o2(10.0, p_alt, e, theta);
        assert!(
            g_alt < g_sea,
            "γ_o at altitude ({g_alt}) should be < sea level ({g_sea})"
        );
    }

    // --- Public specific attenuation ---

    /// `specific_attenuation` for a frequency in GHz.
    fn public(f_ghz: f64, p_dry: f64, e: f64, t_k: f64) -> Option<SpecificAttenuation> {
        specific_attenuation(freq(f_ghz), p_dry, e, t_k)
    }

    /// `specific_attenuation` returns exactly what the private line sums give
    /// for the same state with θ = 300 / T: γ_o in `oxygen_db_per_km`, γ_w in
    /// `water_vapour_db_per_km`, and their sum from `total_db_per_km`, at
    /// five frequencies from 1 to 1 000 GHz, in five states whose dry
    /// pressure, vapour pressure and temperature all differ.  Two of the
    /// states are impossible, one with a negative vapour pressure and one
    /// with a negative dry pressure, and still come back as the sums give
    /// them.  `total_db_per_km` is a `const fn`.
    ///
    /// **Why:** the function is wiring, and this pins it.  The dry and vapour
    /// pressures passed on in swapped order, the temperature passed as θ,
    /// θ written as T / 300, or the two gases in each other's fields changes
    /// at least one value here.  So does a clamp copied from the providers'
    /// derivation in `lbl_coefficients` (`e.max(0)`, or `(p − e).max(0)` on
    /// the dry pressure), or a guard that returns `None` for a negative
    /// pressure, although the docs say a finite value is not checked.  The
    /// constant stops compiling if `total_db_per_km` loses its `const`.
    #[test]
    fn specific_attenuation_is_the_line_sums_at_theta_300_over_t() {
        const TOTAL: f64 = SpecificAttenuation {
            oxygen_db_per_km: 0.5,
            water_vapour_db_per_km: 0.25,
        }
        .total_db_per_km();
        assert_eq!(TOTAL, 0.75);

        for (p_dry, e, t_k) in [
            (1_003.28, 9.97, 288.15),
            (540.0, 1.2, 255.0),
            (62.0, 0.01, 216.65),
            (500.0, -1.0, 250.0),
            (-10.0, 2.0, 240.0),
        ] {
            let theta = 300.0 / t_k;
            for f_ghz in [1.0, 22.235, 60.0, 183.31, 1_000.0] {
                let f = freq(f_ghz).get::<gigahertz>();
                let o2 = specific_attenuation_o2(f, p_dry, e, theta);
                let h2o = specific_attenuation_h2o(f, p_dry, e, theta);
                let at = format!("{f_ghz} GHz, {p_dry} hPa, {e} hPa, {t_k} K");
                let got = public(f_ghz, p_dry, e, t_k).unwrap_or_else(|| panic!("None at {at}"));
                assert_eq!(got.oxygen_db_per_km, o2, "{at}");
                assert_eq!(got.water_vapour_db_per_km, h2o, "{at}");
                assert_eq!(got.total_db_per_km(), o2 + h2o, "{at}");
            }
        }
    }

    /// On a 1 km horizontal path at sea level in the default conditions,
    /// `ClearAirAtmosphere::new()` returns exactly `total_db_per_km` of
    /// `specific_attenuation` for the state `thermo` derives (the provider's
    /// own derivation: the Magnus *e*, the dry pressure P − e, T in kelvin),
    /// at seven frequencies from 1 to 350 GHz.
    ///
    /// **Why:** the providers call the private sums directly, so the public
    /// function and the providers must stay two routes to the same numbers.
    /// A public function that treated its pressure as the total and
    /// subtracted *e* again, took T in °C, or scaled its result to dB/m
    /// would drift from the providers unnoticed.  Over 1 km the horizontal
    /// branch multiplies γ by exactly 1, so the two agree bit for bit.
    #[test]
    fn specific_attenuation_matches_a_1_km_horizontal_path() {
        let c = defaults();
        let (_, e, p_dry) = thermo(&c);
        let t_k = c.temperature_c + 273.15;
        for f_ghz in [1.0, 10.0, 22.235, 60.0, 118.75, 183.31, 350.0] {
            let path = ClearAirAtmosphere::new()
                .one_way_loss(freq(f_ghz), 0.0, 0.0, 1_000.0, &c)
                .expect("a horizontal path inside 1–350 GHz");
            let gamma = public(f_ghz, p_dry, e, t_k).expect("inside 1–1 000 GHz");
            assert_eq!(path.0, gamma.total_db_per_km(), "{f_ghz} GHz");
        }
    }

    /// `specific_attenuation` returns `Some` at exactly 1 GHz and 1 000 GHz
    /// and at 350 and 500 GHz, and `None` at the neighbouring `f64` outside
    /// each end, at 0.5 GHz, at 1 001 GHz and at −1 GHz.  At 500 GHz
    /// `ClearAirAtmosphere` gives `None` on a horizontal path.
    ///
    /// **Why:** recommends 1 gives the Annex 1 method from 1 to 1 000 GHz,
    /// both ends included.  `>=` or `<=` in place of `>` and `<` fails at the
    /// ends, and a range check on |f| fails at −1 GHz.  The providers'
    /// conventions copied into this function fail too: their 350 GHz cap at
    /// 500 GHz, and their 0 dB floor, a `Some` below 1 GHz, at 0.5 GHz and
    /// just below 1 GHz.
    #[test]
    fn specific_attenuation_accepts_1_to_1000_ghz_inclusive() {
        // `f64::next_up` and `next_down` need Rust 1.86; these are the same values.
        let below_1 = f64::from_bits(1.0_f64.to_bits() - 1);
        let above_1000 = f64::from_bits(1_000.0_f64.to_bits() + 1);
        let (p_dry, e, t_k) = (1_003.28, 9.97, 288.15);
        for (f_ghz, inside) in [
            (-1.0, false),
            (0.5, false),
            (below_1, false),
            (1.0, true),
            (350.0, true),
            (500.0, true),
            (1_000.0, true),
            (above_1000, false),
            (1_001.0, false),
        ] {
            // The boundary values survive the trip through `Frequency`.
            assert_eq!(freq(f_ghz).get::<gigahertz>(), f_ghz);
            let got = public(f_ghz, p_dry, e, t_k);
            assert_eq!(got.is_some(), inside, "{f_ghz:e} GHz: {got:?}");
            if let Some(gamma) = got {
                assert!(
                    gamma.oxygen_db_per_km > 0.0 && gamma.water_vapour_db_per_km > 0.0,
                    "{f_ghz:e} GHz: {gamma:?}"
                );
            }
        }
        let horizontal =
            ClearAirAtmosphere::new().one_way_loss(freq(500.0), 0.0, 0.0, 1_000.0, &defaults());
        assert_eq!(horizontal, None);
    }

    /// A NaN, +∞ or −∞ frequency, dry pressure, vapour pressure or
    /// temperature gives `None` when the other inputs are valid, at 1 GHz,
    /// 22.235 GHz and 1 000 GHz.
    ///
    /// **Why:** past the guards the sums carry a NaN or ∞ into the result,
    /// which would come back inside a `Some`.  A frequency guard written as
    /// `f < 1 || f > 1000` lets a NaN frequency through, and a finiteness
    /// check that leaves out one of the three state inputs fails for that
    /// input.
    #[test]
    fn specific_attenuation_rejects_non_finite_inputs() {
        let (p_dry, e, t_k) = (1_003.28, 9.97, 288.15);
        for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(public(x, p_dry, e, t_k), None, "frequency {x}");
            for f_ghz in [1.0, 22.235, 1_000.0] {
                assert_eq!(
                    public(f_ghz, x, e, t_k),
                    None,
                    "{f_ghz} GHz, dry pressure {x}"
                );
                assert_eq!(
                    public(f_ghz, p_dry, x, t_k),
                    None,
                    "{f_ghz} GHz, vapour pressure {x}"
                );
                assert_eq!(
                    public(f_ghz, p_dry, e, x),
                    None,
                    "{f_ghz} GHz, temperature {x}"
                );
            }
        }
    }

    /// A result that is not finite is `None`: at 0 K both sums are NaN, and
    /// in a vacuum (p = e = 0 at 250 K) γ_o is NaN, because eq. 9's width d
    /// is 0 and eq. 8's Debye term divides by 0 · ∞; both give `None`, at 1,
    /// 60 and 1 000 GHz.  A finite state out of range is not checked: a
    /// negative dry pressure still gives a finite `Some`, and p = 0 with
    /// e > 0 gives a `Some` with γ_w > 0.
    ///
    /// **Why:** the docs promise that a `Some` holds finite values, as the
    /// providers' finiteness check on their total does.  Dropping the check
    /// lets NaN out inside a `Some`; a `.max(0.0)` on each field in its place
    /// turns the NaN into a plausible 0 dB/km; a guard on T ≤ 0 or p + e ≤ 0
    /// instead would miss an overflowing state.  The negative-pressure and
    /// p = 0 cases catch a range guard added on top, which the docs rule out.
    #[test]
    fn specific_attenuation_is_none_for_a_result_that_is_not_finite() {
        for f_ghz in [1.0, 60.0, 1_000.0] {
            assert_eq!(public(f_ghz, 1_003.28, 9.97, 0.0), None, "{f_ghz} GHz, 0 K");
            assert_eq!(public(f_ghz, 0.0, 0.0, 250.0), None, "{f_ghz} GHz, vacuum");
            let negative = public(f_ghz, -100.0, 9.97, 288.15).expect("finite result");
            assert!(
                negative.oxygen_db_per_km.is_finite()
                    && negative.water_vapour_db_per_km.is_finite(),
                "{f_ghz} GHz, negative dry pressure: {negative:?}"
            );
            let vapour_only = public(f_ghz, 0.0, 9.97, 288.15).expect("finite result");
            assert!(
                vapour_only.water_vapour_db_per_km > 0.0,
                "{f_ghz} GHz, p = 0: {vapour_only:?}"
            );
        }
        // An overflowing state: T = 1e-300 K makes θ = 3e302, and θ³ overflows.
        assert_eq!(public(60.0, 1_003.28, 9.97, 1e-300), None, "T = 1e-300 K");
    }

    // --- Equivalent heights ---

    /// At the 22.235 GHz water-vapour resonance frequency the Lorentzian term in
    /// eq. 37 is maximised, so h_w(22.235) must exceed h_w(20.0).
    ///
    /// Why: the h_w formula is a closed-form Lorentzian sum (eq. 37 + Table 4)
    /// rather than a table lookup, so errors here live in the numeric form of
    /// the expression itself. A sign error in the denominator of the first
    /// Lorentzian term `a₁ / ((f − f₁)² + b₁)`, a wrong resonance frequency
    /// constant (f₁ = 22.235 080 GHz), or a swapped `a`/`b` coefficient would
    /// either flatten or shift the resonance peak. Since h_w enters the
    /// water-vapour path integral as a direct multiplier, this qualitative
    /// check ensures the peak structure is preserved even if the exact magnitude
    /// changes slightly between spec revisions.
    #[test]
    fn h_w_22ghz_resonance_bump() {
        let h_20 = water_vapour_equivalent_height(20.0);
        let h_22235 = water_vapour_equivalent_height(22.235);
        assert!(
            h_22235 > h_20,
            "h_w(22.235) = {h_22235:.3} should exceed h_w(20) = {h_20:.3}"
        );
    }

    // --- Path integration (end-to-end via ClearAirAtmosphere) ---

    /// Representative oxygen equivalent height for the path-integration tests.
    ///
    /// These tests assert structural properties of the integral — that the
    /// slant branch is continuous with the horizontal one, that splitting a
    /// path is consistent, that the station-to-space limit recovers the Annex 2
    /// closed form — none of which depend on h_o carrying the value Annex 2
    /// would give. Pinning it keeps them running without the Part 1 data
    /// file, which this crate does not distribute (see `NOTICE`).
    const TEST_H_O_KM: f64 = 5.0;

    fn clear_air() -> ClearAirAtmosphere {
        ClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM)
    }
    fn freq(ghz: f64) -> Frequency {
        Frequency::new::<gigahertz>(ghz)
    }

    /// Below 1 GHz (`one_way_loss` at 0.9 GHz) the method returns
    /// `Some(Decibel(0.0))` without entering the LBL computation.
    ///
    /// Why: the 1 GHz floor is this crate's own, a step rather than a physical
    /// zero (at 1 GHz the default atmosphere gives 0.0054 dB/km).  P.676-13
    /// starts at 1 GHz, so below it the crate adds nothing instead of
    /// evaluating the 79-line loop outside the Recommendation's range.
    /// Without the guard a caller passing 900 MHz would receive a small
    /// non-zero loss from line tails.  We return `Some(0)` (not `None`) so
    /// callers can distinguish "model adds nothing" from "model not
    /// applicable".
    #[test]
    fn frequency_guard_low() {
        let result = clear_air().one_way_loss(freq(0.9), 0.0, 0.0, 10_000.0, &defaults());
        assert_eq!(result, Some(Decibel(0.0)));
    }

    /// Above 350 GHz (`one_way_loss` at 351 GHz) the method returns
    /// `None` — the model is *out of range*, not zero — on a horizontal path
    /// too.
    ///
    /// Why: 350 GHz is the upper limit of the P.676-13 Annex 2 slant-path
    /// method and of its Part 1 h_o table.  This crate applies the same cap to
    /// horizontal paths, although Annex 1 alone covers 1–1 000 GHz; a guard
    /// that let this horizontal path through would return an Annex 1 loss.
    /// `None` documents the method's domain and makes callers in the THz range
    /// pick another model or refuse to compute a budget, rather than receive a
    /// misleading "0 dB".
    #[test]
    fn frequency_guard_high() {
        let result = clear_air().one_way_loss(freq(351.0), 0.0, 0.0, 10_000.0, &defaults());
        assert_eq!(result, None);
    }

    /// A degenerate `slant_range_m <= 0.0` is treated as a model failure
    /// (`None`), not a zero loss.
    ///
    /// **Why:** a zero range has no path to attenuate.  A guard that let it
    /// through, or answered it with `Some(Decibel(0.0))`, would hand the
    /// caller a plausible "no loss" for a geometry that is an input error.
    #[test]
    fn degenerate_range_returns_none() {
        let result = clear_air().one_way_loss(freq(10.0), 0.0, 0.0, 0.0, &defaults());
        assert_eq!(result, None);
    }

    /// Each guard gives its outcome on both sides of its boundary (the calls
    /// are listed on `guard_boundary_test_calls`): 350 GHz itself is inside
    /// the model and the next `f64` above it is not, 1 GHz itself runs the
    /// line sums and the next `f64` below it gets the 0 dB floor, and a range
    /// of 0 or −1 m is `None` at 0.5 GHz, below the floor, as −1 m is at
    /// 10 GHz.
    ///
    /// **Why:** `frequency_guard_low` and `frequency_guard_high` sit 0.1 GHz
    /// and 1 GHz from the boundaries, so `>= 350.0` or `<= 1.0` in place of
    /// `> 350.0` and `< 1.0` would pass them.  A range guard placed after
    /// the sub-1 GHz shortcut, or written `< 0.0`, returns `Some(0 dB)` for
    /// the zero range at 0.5 GHz.  `CachingClearAirAtmosphere`'s copy of the
    /// guards runs the same calls in
    /// `guard_boundaries_match_the_uncached_model_and_store_nothing`.
    #[test]
    fn guard_boundaries_are_exact() {
        for (f_ghz, range_m, outcome) in super::guard_boundary_test_calls() {
            let got = clear_air().one_way_loss(freq(f_ghz), 0.0, 0.0, range_m, &defaults());
            let expected = match outcome {
                super::GuardOutcome::NoModel => got.is_none(),
                super::GuardOutcome::Floor => got == Some(Decibel(0.0)),
                super::GuardOutcome::Evaluated => got.is_some_and(|loss| loss.0 > 0.0),
            };
            assert!(
                expected,
                "{f_ghz:e} GHz, range {range_m} m: expected {outcome:?}, got {got:?}"
            );
        }
    }

    /// With no oxygen equivalent height configured, a slant path returns
    /// `None` from every provider built on this model:
    /// `ClearAirAtmosphere::new()` and `default()`,
    /// `CachingClearAirAtmosphere::new()`, `default()` and
    /// `wrapping(ClearAirAtmosphere::new())`, and `RainAtmosphere` over an
    /// unconfigured clear-air model, cached or not, with rain falling.  A path
    /// that rises 1.9 m over 20 km (Δh/range just below 10⁻⁴) is horizontal
    /// and gets a loss from all of them; 2 m over 20 km, exactly 10⁻⁴, is a
    /// slant path.
    ///
    /// **Why:** h_o is the caller's to configure, and nothing else holds a
    /// provider to that.  A default or guessed h_o (`h_o.unwrap_or(5.0)`, for
    /// example) would give every slant path a plausible loss from a
    /// constructor documented to have none; every other slant-path test
    /// configures h_o first.  The 1.9 m / 2 m pair catches a horizontal test
    /// written `≤ 10⁻⁴`, or one on the absolute height difference.
    #[test]
    fn unconfigured_slant_path_returns_none() {
        use crate::p676::CachingClearAirAtmosphere;
        use crate::p838::RainAtmosphere;
        use crate::polarisation::Polarisation;

        fn rain_over<A>(inner: A) -> RainAtmosphere<A> {
            RainAtmosphere {
                inner,
                rain_height_km: 5.0,
                polarisation: Polarisation::RightCircular,
            }
        }
        let providers: [(&str, Box<dyn RfAtmosphereProvider>); 7] = [
            (
                "ClearAirAtmosphere::new",
                Box::new(ClearAirAtmosphere::new()),
            ),
            (
                "ClearAirAtmosphere::default",
                Box::new(ClearAirAtmosphere::default()),
            ),
            (
                "CachingClearAirAtmosphere::new",
                Box::new(CachingClearAirAtmosphere::new()),
            ),
            (
                "CachingClearAirAtmosphere::default",
                Box::new(CachingClearAirAtmosphere::default()),
            ),
            (
                "CachingClearAirAtmosphere::wrapping",
                Box::new(CachingClearAirAtmosphere::wrapping(
                    ClearAirAtmosphere::new(),
                )),
            ),
            (
                "RainAtmosphere<ClearAirAtmosphere>",
                Box::new(rain_over(ClearAirAtmosphere::new())),
            ),
            (
                "RainAtmosphere<CachingClearAirAtmosphere>",
                Box::new(rain_over(CachingClearAirAtmosphere::new())),
            ),
        ];
        let rain = AtmosphericConditions {
            rain_rate_mm_hr: 25.0,
            ..defaults()
        };
        for (name, provider) in &providers {
            for target_alt_m in [1_000.0, 2.0] {
                assert_eq!(
                    provider.one_way_loss(freq(10.0), 0.0, target_alt_m, 20_000.0, &rain),
                    None,
                    "{name}: 0 → {target_alt_m} m over 20 km is a slant path",
                );
            }
            assert!(
                provider
                    .one_way_loss(freq(10.0), 0.0, 1.9, 20_000.0, &rain)
                    .is_some_and(|loss| loss.0 > 0.0),
                "{name}: 0 → 1.9 m over 20 km is horizontal",
            );
        }
    }

    /// A temperature, pressure, relative humidity, frequency or range that is
    /// NaN or infinite gives `None`, on a horizontal and a slant path, and at
    /// 0.5 GHz below the 1 GHz floor as well (the cases are listed on
    /// `non_finite_test_calls`).
    ///
    /// **Why:** a struct literal skips `AtmosphericConditions::new`, so such a
    /// value can reach the model, which has no loss for it.  Each guard must
    /// sit before the sub-1 GHz shortcut: one that is missing, or placed after
    /// the shortcut, returns `Some(0 dB)` at 0.5 GHz for a non-finite
    /// condition or range, and for a frequency of −∞ on every path.
    #[test]
    fn non_finite_inputs_give_none() {
        for (f, a, b, r, c) in super::non_finite_test_calls() {
            assert_eq!(
                clear_air().one_way_loss(f, a, b, r, &c),
                None,
                "{:?} GHz, ({a}, {b}) m, range {r} m, {c:?}",
                f.get::<gigahertz>(),
            );
        }
    }

    /// A finite temperature below absolute zero passes the guards but makes
    /// the line sums NaN (θ = 300/T_K is negative, and eq. 6a raises it to a
    /// fractional power); the result is `None`, on the horizontal and on the
    /// slant branch.
    ///
    /// **Why:** this pins the finiteness check at the end of `apply_path`.
    /// `f64::max(0.0)` in its place would turn the NaN total into a plausible
    /// `Some(0 dB)`, and the input guards cannot see a finite value.
    #[test]
    fn nan_total_gives_none() {
        let below_absolute_zero = AtmosphericConditions {
            temperature_c: -300.0,
            ..defaults()
        };
        for target_alt_m in [0.0, 3_000.0] {
            assert_eq!(
                clear_air().one_way_loss(
                    freq(22.235),
                    0.0,
                    target_alt_m,
                    10_000.0,
                    &below_absolute_zero,
                ),
                None,
                "upper endpoint at {target_alt_m} m",
            );
        }
    }

    /// A sea-level horizontal 10 km path at 22.235 GHz (water-vapour peak) in
    /// the default atmosphere produces ≈ 2.0 dB total one-way loss.
    ///
    /// Why: this is the primary end-to-end smoke test for the horizontal
    /// integration branch (`A = (γ_o + γ_w) · r₀`). It exercises the full
    /// stack — LBL specific attenuation for both species, the horizontal
    /// branch selector, and the `Decibel` output — in a single call. The
    /// 22.235 GHz frequency makes the result large enough (~2 dB rather than
    /// <0.1 dB at 10 GHz) that a factor-of-2 error in b₁ or a swapped branch
    /// would be immediately visible. A tolerance of ±0.5 dB is deliberately
    /// generous to accommodate genuine f64 accumulation errors across the
    /// 35-line H₂O sum, while still catching the ~6 dB shift that a missing
    /// ×10⁻¹ factor on b₁ would produce.
    #[test]
    fn horizontal_10km_22ghz() {
        let Decibel(a) = clear_air()
            .one_way_loss(freq(22.235), 0.0, 0.0, 10_000.0, &defaults())
            .expect("22.235 GHz is inside the model's valid range");
        assert_abs_diff_eq!(a, 2.0, epsilon = 0.5);
    }

    /// A 45° slant path from sea level to 10 km altitude at 60 GHz accumulates
    /// less total attenuation than a purely horizontal path of the same length
    /// at sea level.
    ///
    /// Why: this tests the slant-path branch of the integration. O₂ density
    /// falls exponentially with altitude, so a path that climbs through the
    /// atmosphere "uses up" the dense lower layers and then passes through
    /// thinner air above — reducing the total integral compared to a flat path
    /// at maximum density. If the branch selection (`dh_km / range_km < EPSILON`)
    /// incorrectly routed the slant call into the horizontal formula, both
    /// values would be identical and the assertion would fail. The 60 GHz band
    /// is chosen because O₂ attenuation is highest there (~14 dB/km), making
    /// the altitude-decay effect large and unambiguous.
    #[test]
    fn slant_less_than_horizontal_60ghz() {
        let range_m = (10_000.0_f64.powi(2) + 10_000.0_f64.powi(2)).sqrt(); // 45° elevation
        let a_slant = clear_air()
            .one_way_loss(freq(60.0), 0.0, 10_000.0, range_m, &defaults())
            .expect("60 GHz is inside the model's valid range");
        let a_horiz = clear_air()
            .one_way_loss(freq(60.0), 0.0, 0.0, range_m, &defaults())
            .expect("60 GHz is inside the model's valid range");
        assert!(
            a_slant.0 < a_horiz.0,
            "slant A ({:.2} dB) should be < horizontal A ({:.2} dB) at 60 GHz",
            a_slant.0,
            a_horiz.0
        );
    }

    /// For a dry-air path from h_low = 0 to h_high = 200 km (far exceeding
    /// h_o ≈ 5 km) at 30° elevation, the generalised integral recovers the
    /// standard Annex 2 formula `A_o = γ_o · h_o / sin θ_el` to within 5 %.
    ///
    /// Why: this closes the mathematical loop between our generalised formula
    /// and the ITU-R Annex 2 reference. The formula
    /// `A = γ·h·(1 − exp(−Δh/h)) / sin_el`
    /// must degenerate to `γ·h / sin_el` when Δh → ∞.
    /// Using RH = 0 removes the H₂O contribution so the comparison is purely
    /// algebraic. If the exponent sign is wrong, the sin_el divisor is omitted,
    /// or the branch selector puts a steep slant into the horizontal formula,
    /// the ratio `A_integrated / A_ref` would be far outside [0.95, 1.05].
    /// The 5 % tolerance accounts only for the finite h_high = 200 km
    /// approximation (exp(−200/5) ≈ 4 × 10⁻¹⁸ ≈ 0 — negligible).
    #[test]
    fn surface_to_space_recovers_formula() {
        let dry = AtmosphericConditions {
            relative_humidity: 0.0,
            ..defaults()
        };
        let h_high_m = 200_000.0_f64; // 200 km — h_high >> h_o ≈ 5 km
        let sin_el = 0.5_f64; // 30° elevation
        let range_m = h_high_m / sin_el;
        let Decibel(a_integrated) = clear_air()
            .one_way_loss(freq(10.0), 0.0, h_high_m, range_m, &dry)
            .expect("10 GHz / 200 km path is inside the model's valid range");

        let theta = 300.0 / (dry.temperature_c + 273.15);
        let p = dry.pressure_hpa;
        let gamma_o = specific_attenuation_o2(10.0, p, 0.0, theta);
        let h_o = TEST_H_O_KM;
        let a_ref = gamma_o * h_o / sin_el;

        let rel_err = (a_integrated - a_ref).abs() / a_ref.max(1e-6);
        assert!(
            rel_err < 0.05,
            "surface-to-space recovery: A_integrated = {a_integrated:.3} dB, \
             A_ref = {a_ref:.3} dB, err = {:.1} %",
            rel_err * 100.0
        );
    }

    // --- LblCoefficients / apply_path unit tests ---

    /// `lbl_coefficients` in the default atmosphere at sea level, 10 GHz, gives the
    /// same `gamma_o` and `gamma_w` as the individual attenuation functions
    /// called with the same thermodynamic inputs.
    ///
    /// **Why:** confirms that `lbl_coefficients` and the individual functions
    /// follow the same thermodynamic paths.
    /// A broken barometric correction or dropped `rho_ws` term would silently
    /// shift gamma by ~10 %; the epsilon here catches any such regression
    /// before it propagates into the full path integral.
    #[test]
    fn lbl_coefficients_match_direct_attenuation_fns() {
        let c = defaults();
        let (theta, e, p) = thermo(&c);
        // h_low_m = 0 → p_dry_hpa = p (no barometric correction at sea level).
        let coeff = lbl_coefficients(
            10.0,
            0.0,
            &c,
            &super::OxygenEquivalentHeight::Fixed(TEST_H_O_KM),
        );
        assert_abs_diff_eq!(
            coeff.gamma_o,
            specific_attenuation_o2(10.0, p, e, theta),
            epsilon = 1e-6
        );
        assert_abs_diff_eq!(
            coeff.gamma_w,
            specific_attenuation_h2o(10.0, p, e, theta),
            epsilon = 1e-6
        );
    }

    /// Swapping observer and target gives the identical loss — the model
    /// normalises the endpoints via `min`/`max`, so the provider must be
    /// exactly reciprocal.
    ///
    /// **Why:** one-way gas attenuation has no preferred direction.  An
    /// asymmetry would mean the altitude normalisation accidentally
    /// distinguishes observer from target — e.g. a future change that uses
    /// `observer_alt_m` directly for the barometric correction.
    #[test]
    fn endpoint_swap_is_symmetric() {
        for (f_ghz, a, b, range_m) in [
            (10.0, 0.0, 0.0, 50_000.0),          // horizontal, sea level
            (22.235, 0.0, 10_000.0, 20_000.0),   // ground-to-air slant
            (60.0, 5_000.0, 12_000.0, 30_000.0), // elevated air-to-air slant
        ] {
            assert_eq!(
                clear_air().one_way_loss(freq(f_ghz), a, b, range_m, &defaults()),
                clear_air().one_way_loss(freq(f_ghz), b, a, range_m, &defaults()),
                "loss must be reciprocal at {f_ghz} GHz, {a} m ↔ {b} m",
            );
        }
    }

    /// Splitting a straight slant path at an intermediate altitude gives
    /// approximately the same total loss as integrating it in one piece:
    /// `A(0 → 10 km) ≈ A(0 → 5 km) + A(5 km → 10 km)` at 30° elevation.
    ///
    /// **Why:** this is the integral-semantics property behind anchoring the
    /// slant integral at h_low.  Exact equality is not expected — the segment
    /// integral models the profile as `exp(−Δh/h_o)` from its own lower
    /// endpoint, while the barometric correction applied to γ at 5 km
    /// follows the (steeper) pressure-squared decay — but the residual is
    /// about 4 %.  The absolute-altitude form would apply the sea-level decay
    /// twice to the upper segment and leave a shortfall of about 19 %, which
    /// this 10 % tolerance rejects.  Dry air (RH = 0)
    /// keeps the comparison O₂-only: the water-vapour term mixes a
    /// surface-anchored `e` with altitude-corrected pressure, which would
    /// blur the property without adding coverage.
    #[test]
    fn slant_path_splitting_is_consistent() {
        let dry = AtmosphericConditions {
            relative_humidity: 0.0,
            ..defaults()
        };
        // 30° elevation (sin θ_el = 0.5): 0 → 10 km over 20 km of range,
        // split into two 5 km climbs of 10 km range each.
        let full = clear_air()
            .one_way_loss(freq(10.0), 0.0, 10_000.0, 20_000.0, &dry)
            .expect("inside the model domain");
        let lower = clear_air()
            .one_way_loss(freq(10.0), 0.0, 5_000.0, 10_000.0, &dry)
            .expect("inside the model domain");
        let upper = clear_air()
            .one_way_loss(freq(10.0), 5_000.0, 10_000.0, 10_000.0, &dry)
            .expect("inside the model domain");
        let rel = ((lower.0 + upper.0) - full.0).abs() / full.0;
        assert!(
            rel < 0.10,
            "path splitting must be ~additive: full = {:.4} dB, \
             lower + upper = {:.4} dB ({:.1} % mismatch)",
            full.0,
            lower.0 + upper.0,
            rel * 100.0
        );
    }

    /// Sweep a grid over the validated `AtmosphericConditions` domain,
    /// 1–350 GHz and endpoints from 0 to 20 km: every call returns `Some`, and
    /// the coefficients behind it, γ_o, γ_w and h_w from `lbl_coefficients`,
    /// are finite, γ_o and γ_w ≥ 0 and h_w > 0.
    ///
    /// **Why:** the anchor tests pin a handful of points; this guards the
    /// whole grid.  A NaN or infinite total gives `None`, which fails the
    /// sweep.  A negative coefficient would not show in the result, which is
    /// clamped at 0 dB and dominated by the other gas at most points, so the
    /// coefficients are checked before the clamp: a sign error or a NaN that
    /// appears only at one corner fails here.  The corners are deliberately
    /// hostile: −90 °C (θ = 1.64), +60 °C with RH = 1 (e ≈ 199 hPa), the
    /// 800 and 1 100 hPa bounds of `AtmosphericConditions::new`, and the
    /// 118.75 / 183.31 GHz resonance lines where the LBL terms are largest.
    /// Conditions are built via `AtmosphericConditions::new` so the sweep
    /// also documents that the validated domain and the model domain compose
    /// safely.
    #[test]
    fn domain_sweep_is_finite_and_non_negative() {
        let freqs = [1.0_f64, 5.0, 10.0, 22.235, 60.0, 118.75, 183.31, 350.0];
        let alt_pairs = [(0.0_f64, 0.0_f64), (0.0, 20_000.0), (5_000.0, 20_000.0)];
        let temps = [-90.0_f64, -40.0, 15.0, 60.0];
        let rhs = [0.0_f64, 0.5, 1.0];
        let pressures = [800.0_f64, 1_013.25, 1_100.0];

        for f_ghz in freqs {
            for (a, b) in alt_pairs {
                for t_c in temps {
                    for rh in rhs {
                        for p_hpa in pressures {
                            let c = AtmosphericConditions::new(p_hpa, t_c, rh, 0.0)
                                .expect("inside the validated domain");
                            let at = format!(
                                "{f_ghz} GHz, ({a}, {b}) m, {t_c} °C, RH {rh}, {p_hpa} hPa"
                            );
                            clear_air()
                                .one_way_loss(freq(f_ghz), a, b, 50_000.0, &c)
                                .unwrap_or_else(|| panic!("no loss at {at}"));
                            let coeff = lbl_coefficients(
                                f_ghz,
                                a,
                                &c,
                                &super::OxygenEquivalentHeight::Fixed(TEST_H_O_KM),
                            );
                            assert!(
                                coeff.gamma_o.is_finite()
                                    && coeff.gamma_o >= 0.0
                                    && coeff.gamma_w.is_finite()
                                    && coeff.gamma_w >= 0.0
                                    && coeff.h_w.is_finite()
                                    && coeff.h_w > 0.0,
                                "bad coefficients {coeff:?} at {at}",
                            );
                        }
                    }
                }
            }
        }
    }

    /// An elevated, almost-level path must be continuous across the
    /// horizontal/slant branch threshold: raising one endpoint of a 100 km
    /// path at 10 km altitude by 20 m (sin θ_el = 2×10⁻⁴, just above
    /// ε = 10⁻⁴) must not change the loss by more than ~1 %.
    ///
    /// **Why:** γ is evaluated at h_low, so the slant integral must be
    /// anchored there.  The absolute-altitude form
    /// `exp(−h_low/h) − exp(−h_high/h)` would re-apply the sea-level altitude
    /// decay on top of the barometric correction and drop this path from
    /// ≈ 480 dB (level) to ≈ 64 dB (tilted), 7.5× lower, across the branch
    /// threshold.  Most other path tests use h_low = 0, where the two forms
    /// coincide; `slant_path_splitting_is_consistent` catches the absolute
    /// form too, by a smaller margin.
    #[test]
    fn elevated_path_branches_are_continuous() {
        let level = clear_air()
            .one_way_loss(freq(60.0), 10_000.0, 10_000.0, 100_000.0, &defaults())
            .expect("60 GHz is inside the model's valid range");
        let tilted = clear_air()
            .one_way_loss(freq(60.0), 10_000.0, 10_020.0, 100_000.0, &defaults())
            .expect("60 GHz is inside the model's valid range");
        let rel = (tilted.0 - level.0).abs() / level.0;
        assert!(
            rel < 0.01,
            "20 m of altitude over 100 km must not change the loss \
             discontinuously: level = {:.2} dB, tilted = {:.2} dB ({:.2} % jump)",
            level.0,
            tilted.0,
            rel * 100.0
        );
    }

    /// `apply_path` on a horizontal sea-level path equals `(gamma_o + gamma_w) * range_km`.
    ///
    /// **Why:** the `dh_km / range_km < EPSILON` branch selector must fire for
    /// a flat path (`h_low == h_high == 0`).  A wrong threshold would route
    /// the call into the slant formula, producing a zero divide via `sin_el = 0`.
    #[test]
    fn apply_path_horizontal_equals_gamma_times_range() {
        let c = defaults();
        let coeff = lbl_coefficients(
            10.0,
            0.0,
            &c,
            &super::OxygenEquivalentHeight::Fixed(TEST_H_O_KM),
        );
        let loss = apply_path(coeff, 0.0, 0.0, 50_000.0)
            .expect("a horizontal path never consults h_o, so it always resolves");
        let expected = (coeff.gamma_o + coeff.gamma_w) * 50.0; // 50 km
        assert_abs_diff_eq!(loss.0, expected, epsilon = 1e-4);
    }
}
