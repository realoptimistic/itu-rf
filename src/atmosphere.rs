//! The atmospheric-loss trait and the conditions it takes, and the trait for
//! vertical profiles of the atmosphere.
//!
//! [`RfAtmosphereProvider`] is the trait for an atmospheric-loss model that
//! takes a path as two altitudes and a range: given a carrier frequency, a
//! path geometry and an [`AtmosphericConditions`] state, it returns the
//! one-way loss along the path.  The concrete models live next to it —
//! [`ClearAirAtmosphere`] in [`crate::p676`] (ITU-R P.676-13 oxygen and
//! water-vapour absorption from the surface values of the conditions, over
//! a straight chord), [`LayeredAtmosphere`] in [`crate::p676`] (the layered
//! slant path of ITU-R P.676-13 Annex 1 § 2.2 through a vertical profile,
//! along the refracted ray between the two endpoints) and [`RainAtmosphere`]
//! in [`crate::p838`] (ITU-R P.838-3 rain attenuation, wrapped around either
//! of them).  [`TransparentAtmosphere`], defined below, is the zero-loss
//! implementation.
//!
//! [`VerticalProfile`] is the trait for a profile source: temperature, total
//! pressure and water-vapour density as functions of height, one
//! [`ProfilePoint`] per height.  [`ReferenceAtmosphere`] in [`crate::p835`]
//! implements it with the ITU-R P.835-7 reference atmospheres,
//! [`TabulatedProfile`] in [`crate::p676`] with a caller's table of levels
//! read by the rules of ITU-R P.676-13 Annex 1 § 5, and
//! [`LayeredAtmosphere`] reads one, layer by layer or at the nodes of its
//! integral.
//!
//! Both traits are implemented for `&P`, `Box<P>` and `Arc<P>` wherever `P`
//! implements them, trait objects included, so a model or a profile can be
//! shared or chosen at run time; each trait's docs say how.  Neither asks an
//! implementation for `Debug`, but each trait object is `Debug`, bare or with
//! `Send`, `Sync` or both after the trait's name, so a struct that holds one
//! behind a pointer can derive it.
//!
//! The dominant mechanisms above L-band are oxygen absorption (~60 GHz band)
//! and water-vapour absorption (22 GHz, 183 GHz).  Below 1 GHz gas absorption
//! is small, and the P.676-13 model returns 0 dB there (a floor of this
//! crate's, not of the Recommendation).
//!
//! ITU-R P.676-13 gives specific attenuation `γ` in dB/km as a function of
//! frequency and atmospheric state.  Integrating `γ` along a slant path
//! (observer altitude to target altitude) gives the total one-way loss.
//!
//! [`ClearAirAtmosphere`]: crate::p676::ClearAirAtmosphere
//! [`LayeredAtmosphere`]: crate::p676::LayeredAtmosphere
//! [`RainAtmosphere`]: crate::p838::RainAtmosphere
//! [`ReferenceAtmosphere`]: crate::p835::ReferenceAtmosphere
//! [`TabulatedProfile`]: crate::p676::TabulatedProfile

use std::fmt;
use std::sync::Arc;

use crate::units::{Decibel, Frequency};

/// Validation error from [`AtmosphericConditions::new`], naming the
/// offending field.
///
/// Later releases may add variants: the enum is `#[non_exhaustive]`, so a
/// `match` on it outside this crate needs a wildcard arm.
///
/// ```
/// use itu_rf::atmosphere::{AtmosphericConditions, ConditionsError};
///
/// // A relative humidity of 60 % given as a percentage, not as 0.6.
/// let field = match AtmosphericConditions::new(1_013.25, 15.0, 60.0, 0.0) {
///     Ok(_) => "none",
///     Err(ConditionsError::RelativeHumidity) => "relative_humidity",
///     Err(_) => "another field",
/// };
/// assert_eq!(field, "relative_humidity");
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ConditionsError {
    /// `pressure_hpa` non-finite or outside 800–1 100 hPa.
    Pressure,
    /// `temperature_c` non-finite or outside −90…+60 °C.
    Temperature,
    /// `relative_humidity` non-finite or outside 0–1.
    RelativeHumidity,
    /// `rain_rate_mm_hr` non-finite or outside 0–500 mm/h.
    RainRate,
}

impl std::fmt::Display for ConditionsError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let msg = match self {
            Self::Pressure => "pressure_hpa must be within 800–1 100 hPa",
            Self::Temperature => "temperature_c must be within −90…+60 °C",
            Self::RelativeHumidity => "relative_humidity must be within 0–1",
            Self::RainRate => "rain_rate_mm_hr must be within 0–500 mm/h",
        };
        f.write_str(msg)
    }
}

impl std::error::Error for ConditionsError {}

/// Pins `#[non_exhaustive]` on `ConditionsError` and `ProfilePoint` from outside
/// the crate, where doctests are compiled and the attribute binds: each
/// `compile_fail` block differs from the compiling block before it only in the
/// wildcard arm it leaves out or the struct literal it writes, so it fails for
/// that reason alone.  Without the attribute the `match` would be exhaustive and
/// the literal allowed, and the `compile_fail` blocks would compile.  Not part
/// of the public surface.
///
/// Rustdoc checks the error code after `compile_fail` only on a nightly
/// toolchain; on stable a block passes whatever error stops it.  So each
/// block differs from its compiling twin in one place only, and
/// `cargo +nightly test --doc --all-features NonExhaustivePins` also checks
/// the codes.
///
/// ```
/// use itu_rf::atmosphere::ConditionsError;
///
/// fn field(error: ConditionsError) -> &'static str {
///     match error {
///         ConditionsError::Pressure => "pressure_hpa",
///         ConditionsError::Temperature => "temperature_c",
///         ConditionsError::RelativeHumidity => "relative_humidity",
///         ConditionsError::RainRate => "rain_rate_mm_hr",
///         _ => "another field",
///     }
/// }
/// ```
///
/// ```compile_fail,E0004
/// use itu_rf::atmosphere::ConditionsError;
///
/// fn field(error: ConditionsError) -> &'static str {
///     match error {
///         ConditionsError::Pressure => "pressure_hpa",
///         ConditionsError::Temperature => "temperature_c",
///         ConditionsError::RelativeHumidity => "relative_humidity",
///         ConditionsError::RainRate => "rain_rate_mm_hr",
///     }
/// }
/// ```
///
/// ```
/// use itu_rf::atmosphere::ProfilePoint;
///
/// let point = ProfilePoint::new(288.15, 1_013.25, 7.5);
/// ```
///
/// ```compile_fail,E0639
/// use itu_rf::atmosphere::ProfilePoint;
///
/// let point = ProfilePoint {
///     temperature_k: 288.15,
///     pressure_hpa: 1_013.25,
///     water_vapour_density_g_m3: 7.5,
/// };
/// ```
#[cfg(doctest)]
struct NonExhaustivePins;

/// Atmospheric state along a propagation path, supplied per link pair.
///
/// `pressure_hpa` is the sea-level total pressure for this weather system.
/// The single-layer P.676-13 providers ([`ClearAirAtmosphere`],
/// [`CachingClearAirAtmosphere`]) scale it to the lower endpoint themselves,
/// with this crate's barometric approximation
/// `p(h) = pressure_hpa · exp(−h / 8 500 m)`.
///
/// ## Which models read which field
///
/// | Field | Read by |
/// |---|---|
/// | `pressure_hpa`, `relative_humidity` | [`ClearAirAtmosphere`] and [`CachingClearAirAtmosphere`] |
/// | `temperature_c` | [`ClearAirAtmosphere`] and [`CachingClearAirAtmosphere`]; also [`sky_noise_temperature`], which takes T_mr from it by ITU-R P.372-16 eq. 11 whichever provider gave the loss |
/// | `rain_rate_mm_hr` | [`RainAtmosphere`] |
///
/// [`LayeredAtmosphere`] and [`TransparentAtmosphere`] read none of them:
/// the layered model takes the temperature, pressure and water vapour at
/// every height from its vertical profile.  A provider built on it, or a
/// [`RainAtmosphere`] around it, therefore gives the same gas attenuation
/// whatever the three surface fields hold, NaN included; `temperature_c`
/// still sets the sky noise that [`sky_noise_temperature`] derives from that
/// attenuation.
///
/// ## Construction
///
/// Prefer [`AtmosphericConditions::new`], which rejects values outside the
/// domain the ITU-R providers are well-behaved in (see the field ranges
/// below).  The fields stay public for struct-update ergonomics
/// (`AtmosphericConditions { rain_rate_mm_hr: 25.0, ..Default::default() }`),
/// but literal construction bypasses validation.  The single-layer P.676-13
/// providers ([`ClearAirAtmosphere`], [`CachingClearAirAtmosphere`]) return
/// `None` for a temperature, pressure or relative humidity that is `NaN` or
/// infinite, and [`RainAtmosphere`] passes that `None` on.  A finite value
/// outside the ranges goes into the formulas unchecked (the Magnus formula
/// has a singularity at −237.3 °C, for example): it gives a loss with no
/// meaning, or `None` when the result is not finite.  A `NaN` rain rate adds
/// no rain term at all.
///
/// [`ClearAirAtmosphere`]: crate::p676::ClearAirAtmosphere
/// [`CachingClearAirAtmosphere`]: crate::p676::CachingClearAirAtmosphere
/// [`LayeredAtmosphere`]: crate::p676::LayeredAtmosphere
/// [`RainAtmosphere`]: crate::p838::RainAtmosphere
/// [`sky_noise_temperature`]: crate::p372::sky_noise_temperature
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AtmosphericConditions {
    /// Sea-level total pressure (hPa), not the pressure at either endpoint.
    /// ISA standard = 1 013.25.
    /// Valid: 800–1 100 hPa (Earth sea-level extremes 870–1 084 hPa with margin).
    /// Read by [`ClearAirAtmosphere`] and [`CachingClearAirAtmosphere`];
    /// ignored by [`LayeredAtmosphere`], whose profile gives the pressure at
    /// every height.
    ///
    /// [`ClearAirAtmosphere`]: crate::p676::ClearAirAtmosphere
    /// [`CachingClearAirAtmosphere`]: crate::p676::CachingClearAirAtmosphere
    /// [`LayeredAtmosphere`]: crate::p676::LayeredAtmosphere
    pub pressure_hpa: f64,
    /// Temperature (°C).  ISA standard = 15.0.
    /// Valid: −90…+60 °C (Earth surface extremes; keeps the Magnus formula
    /// far from its −237.3 °C singularity).  Read by
    /// [`ClearAirAtmosphere`] and [`CachingClearAirAtmosphere`]; ignored by
    /// [`LayeredAtmosphere`], whose profile gives the temperature at every
    /// height.  Also read by [`sky_noise_temperature`], which takes T_mr
    /// from it by ITU-R P.372-16 eq. 11, whichever provider gave the loss.
    ///
    /// [`ClearAirAtmosphere`]: crate::p676::ClearAirAtmosphere
    /// [`CachingClearAirAtmosphere`]: crate::p676::CachingClearAirAtmosphere
    /// [`LayeredAtmosphere`]: crate::p676::LayeredAtmosphere
    /// [`sky_noise_temperature`]: crate::p372::sky_noise_temperature
    pub temperature_c: f64,
    /// Relative humidity as a fraction (0.0–1.0), not a percentage.  This
    /// crate's default is 0.60 (60 %).  Valid: 0–1.  Read by
    /// [`ClearAirAtmosphere`] and [`CachingClearAirAtmosphere`]; ignored by
    /// [`LayeredAtmosphere`], whose profile gives the water-vapour density at
    /// every height.
    ///
    /// [`ClearAirAtmosphere`]: crate::p676::ClearAirAtmosphere
    /// [`CachingClearAirAtmosphere`]: crate::p676::CachingClearAirAtmosphere
    /// [`LayeredAtmosphere`]: crate::p676::LayeredAtmosphere
    pub relative_humidity: f64,
    /// Rain rate (mm/hr).  0.0 = no rain.  Valid: 0–500 mm/h (beyond
    /// recorded peak rainfall rates).  Consumed by [`RainAtmosphere`]
    /// (ITU-R P.838-3 specific rain attenuation) when wrapped around a
    /// gas-attenuation provider; ignored by [`TransparentAtmosphere`],
    /// [`ClearAirAtmosphere`], [`CachingClearAirAtmosphere`] and
    /// [`LayeredAtmosphere`].
    ///
    /// [`RainAtmosphere`]: crate::p838::RainAtmosphere
    /// [`ClearAirAtmosphere`]: crate::p676::ClearAirAtmosphere
    /// [`CachingClearAirAtmosphere`]: crate::p676::CachingClearAirAtmosphere
    /// [`LayeredAtmosphere`]: crate::p676::LayeredAtmosphere
    pub rain_rate_mm_hr: f64,
}

impl AtmosphericConditions {
    /// Build validated conditions; rejects non-finite values and values
    /// outside the documented field ranges.
    ///
    /// `NaN` fails every range check (all comparisons with `NaN` are
    /// false), so it is rejected without an explicit `is_nan` test.
    ///
    /// ```rust
    /// use itu_rf::prelude::AtmosphericConditions;
    ///
    /// let c = AtmosphericConditions::new(1_013.25, 15.0, 0.6, 0.0).unwrap();
    /// assert_eq!(c, AtmosphericConditions::default());
    ///
    /// assert!(AtmosphericConditions::new(1_013.25, f64::NAN, 0.6, 0.0).is_err());
    /// ```
    pub fn new(
        pressure_hpa: f64,
        temperature_c: f64,
        relative_humidity: f64,
        rain_rate_mm_hr: f64,
    ) -> Result<Self, ConditionsError> {
        if !(800.0..=1_100.0).contains(&pressure_hpa) {
            return Err(ConditionsError::Pressure);
        }
        if !(-90.0..=60.0).contains(&temperature_c) {
            return Err(ConditionsError::Temperature);
        }
        if !(0.0..=1.0).contains(&relative_humidity) {
            return Err(ConditionsError::RelativeHumidity);
        }
        if !(0.0..=500.0).contains(&rain_rate_mm_hr) {
            return Err(ConditionsError::RainRate);
        }
        Ok(Self {
            pressure_hpa,
            temperature_c,
            relative_humidity,
            rain_rate_mm_hr,
        })
    }
}

impl Default for AtmosphericConditions {
    /// This crate's default: 1 013.25 hPa, 15 °C, a relative humidity of
    /// 0.60 and no rain.  The pressure and temperature are the sea-level
    /// values of the International Standard Atmosphere; the humidity is this
    /// crate's own choice and comes to about 7.7 g/m³ of water vapour through
    /// the Magnus formula.
    ///
    /// The "Standard" atmosphere of ITU-R P.676-13 Annex 1 § 1 (Fig. 1) is a
    /// different one: it has 7.5 g/m³.
    fn default() -> Self {
        Self {
            pressure_hpa: 1_013.25,
            temperature_c: 15.0,
            relative_humidity: 0.60,
            rain_rate_mm_hr: 0.0,
        }
    }
}

/// Provides frequency-dependent atmospheric attenuation along a propagation
/// path.
///
/// The provider is **read-only** and thread-safe (`Send + Sync`); what a
/// call costs is each model's own, from next to nothing to milliseconds.
/// Implementations range from zero loss ([`TransparentAtmosphere`]) to the
/// ITU-R P.676-13 line-by-line specific attenuation with an equivalent-height
/// path integral ([`ClearAirAtmosphere`]) and the ITU-R P.676-13 layered
/// slant path along the refracted ray through a vertical profile
/// ([`LayeredAtmosphere`], up to a few hundred times slower), and
/// [`RainAtmosphere`] adds rain on top of any of them.
///
/// `slant_range_m` is the straight-line distance between the two endpoints.
/// `ClearAirAtmosphere` uses it as a straight chord over a flat Earth;
/// `LayeredAtmosphere` places both endpoints on a spherical Earth and solves
/// for the refracted ray that joins them.
///
/// ## Behind a reference or a pointer
///
/// A shared reference `&P`, a `Box<P>` and an [`Arc<P>`] are providers
/// wherever `P` is one, `dyn RfAtmosphereProvider` included: each passes
/// [`one_way_loss`](Self::one_way_loss) on to the provider behind it, with its
/// arguments unchanged, so the result is that provider's own.  One model can
/// then serve several callers without a copy, and a model chosen at run time
/// can sit behind one type, inside a [`RainAtmosphere`] as anywhere else:
///
/// ```
/// use std::sync::Arc;
///
/// use itu_rf::prelude::*;
/// use itu_rf::units::{Frequency, gigahertz};
///
/// let clear_air: Arc<dyn RfAtmosphereProvider> =
///     Arc::new(ClearAirAtmosphere::with_oxygen_equivalent_height(5.0));
/// let wet = RainAtmosphere {
///     inner:          Arc::clone(&clear_air),
///     rain_height_km: 3.5,
///     polarisation:   Polarisation::Horizontal,
/// };
/// let rain = AtmosphericConditions { rain_rate_mm_hr: 10.0, ..Default::default() };
/// let f = Frequency::new::<gigahertz>(20.0);
///
/// let dry = clear_air.one_way_loss(f, 0.0, 3_000.0, 30_000.0, &rain).expect("an h_o");
/// let with_rain = wet.one_way_loss(f, 0.0, 3_000.0, 30_000.0, &rain).expect("an h_o");
/// assert!(with_rain.value() > dry.value());
/// ```
///
/// ## In a struct that derives `Debug`
///
/// The trait does not ask a model to implement `Debug`, but the trait object
/// implements it: `dyn RfAtmosphereProvider` formats as
/// `dyn RfAtmosphereProvider { .. }`, its name and a sign that the model
/// behind it is not shown, and so does a reference, a `Box` or an `Arc`
/// holding one, whether `Send`, `Sync` or both follow the trait's name or
/// not.  A struct of the caller's that holds such a handle can therefore
/// derive `Debug`, and a [`RainAtmosphere`] around one is `Debug` too.  The
/// model behind the handle is not shown: the trait object has no way to reach
/// a `Debug` of the model's own, since the trait does not require one.
///
/// ```
/// use std::sync::Arc;
///
/// use itu_rf::prelude::*;
///
/// #[derive(Debug)]
/// struct Hop {
///     name: &'static str,
///     atmosphere: Arc<dyn RfAtmosphereProvider>,
/// }
///
/// let hop = Hop {
///     name: "valley crossing",
///     atmosphere: Arc::new(ClearAirAtmosphere::with_oxygen_equivalent_height(5.0)),
/// };
/// assert_eq!(
///     format!("{hop:?}"),
///     r#"Hop { name: "valley crossing", atmosphere: dyn RfAtmosphereProvider { .. } }"#,
/// );
/// ```
///
/// [`ClearAirAtmosphere`]: crate::p676::ClearAirAtmosphere
/// [`LayeredAtmosphere`]: crate::p676::LayeredAtmosphere
/// [`RainAtmosphere`]: crate::p838::RainAtmosphere
pub trait RfAtmosphereProvider: Send + Sync {
    // A method added to this trait, with a default body or without, needs a
    // line in each of the impls for `&P`, `Box<P>` and `Arc<P>` below and a
    // check in `rf_atmosphere_provider_forwards_behind_a_reference_or_pointer`:
    // an impl that lacks a method with a default body still compiles.

    /// One-way atmospheric loss along a path from `observer_alt_m` to
    /// `target_alt_m` at the given carrier frequency.
    ///
    /// Returns `Some(Decibel)` (positive magnitude of the loss) when the
    /// path is inside the provider's validity envelope, including the
    /// trivial case of a low-frequency transparent atmosphere
    /// (`Some(Decibel(0.0))`).
    ///
    /// Returns `None` when the request falls outside the model's supported
    /// domain.  For example, [`ClearAirAtmosphere`] returns `None` above
    /// 350 GHz: that is the upper limit of the ITU-R P.676-13 Annex 2
    /// slant-path method, and this crate applies it to horizontal paths too,
    /// although Annex 1 alone covers 1–1 000 GHz.  It also returns `None` for a
    /// range of zero or less, and for a frequency, range, temperature, pressure
    /// or relative humidity that is `NaN` or infinite.  [`LayeredAtmosphere`]
    /// returns `None` above 1 000 GHz, for a range of zero or less, for a
    /// frequency, range or altitude that is `NaN` or infinite, and wherever no
    /// ray of its method reaches the other endpoint within 1 mm: beyond the
    /// radio horizon of its profile's refraction (so always for two endpoints
    /// on the profile's ground, 0 m in the ITU-R P.835-7 profiles), where the
    /// ray would reach the ground or only a ducted ray would reach the other
    /// endpoint, for the ranges that no ray reaches next to a height where its
    /// profile steps down with height, and for every path through a profile
    /// whose ground breaks the [`VerticalProfile`] contract or whose top lies
    /// above 1 000 km, and where its line sums would give a negative loss (a
    /// profile far outside the conditions of ITU-R P.676-13 Annex 1).  The
    /// seasonal ITU-R P.835-7 profiles step down at 15 km (at low latitude, and
    /// in summer) and at 10 km at high latitude in winter, and with an endpoint
    /// just above such a height some level links a few kilometres long have no
    /// ray: from about 230 m to 3.8 km 1 mm above 15 km at mid-latitude in
    /// summer, from 7.3 to 9.7 km 1 m above it.  These fall inside the links a
    /// caller of `ClearAirAtmosphere` may pass, so a caller that swaps it in
    /// must handle them; so must a caller that tests line of sight over an
    /// effective Earth radius, whose horizon is not the profile's.  In a
    /// profile with a trapping layer, over bands of range next to the ray that
    /// runs level at the layer's least n·r, it gives `Some` and `None` in turn,
    /// every few tens of metres, where no `f64` elevation reaches the range
    /// within 1 mm; [`between`](crate::p676::LayeredAtmosphere::between) lists
    /// them all.  Callers should treat `None` as "model does not apply" rather
    /// than "zero loss".
    ///
    /// [`ClearAirAtmosphere`]: crate::p676::ClearAirAtmosphere
    /// [`LayeredAtmosphere`]: crate::p676::LayeredAtmosphere
    fn one_way_loss(
        &self,
        frequency: Frequency,
        observer_alt_m: f64,
        target_alt_m: f64,
        slant_range_m: f64,
        conditions: &AtmosphericConditions,
    ) -> Option<Decibel>;
}

/// Passes [`one_way_loss`](RfAtmosphereProvider::one_way_loss) on to the
/// provider behind the reference.
impl<P: RfAtmosphereProvider + ?Sized> RfAtmosphereProvider for &P {
    fn one_way_loss(
        &self,
        frequency: Frequency,
        observer_alt_m: f64,
        target_alt_m: f64,
        slant_range_m: f64,
        conditions: &AtmosphericConditions,
    ) -> Option<Decibel> {
        (**self).one_way_loss(
            frequency,
            observer_alt_m,
            target_alt_m,
            slant_range_m,
            conditions,
        )
    }
}

/// Passes [`one_way_loss`](RfAtmosphereProvider::one_way_loss) on to the
/// boxed provider.
impl<P: RfAtmosphereProvider + ?Sized> RfAtmosphereProvider for Box<P> {
    fn one_way_loss(
        &self,
        frequency: Frequency,
        observer_alt_m: f64,
        target_alt_m: f64,
        slant_range_m: f64,
        conditions: &AtmosphericConditions,
    ) -> Option<Decibel> {
        (**self).one_way_loss(
            frequency,
            observer_alt_m,
            target_alt_m,
            slant_range_m,
            conditions,
        )
    }
}

/// Passes [`one_way_loss`](RfAtmosphereProvider::one_way_loss) on to the
/// shared provider.
impl<P: RfAtmosphereProvider + ?Sized> RfAtmosphereProvider for Arc<P> {
    fn one_way_loss(
        &self,
        frequency: Frequency,
        observer_alt_m: f64,
        target_alt_m: f64,
        slant_range_m: f64,
        conditions: &AtmosphericConditions,
    ) -> Option<Decibel> {
        (**self).one_way_loss(
            frequency,
            observer_alt_m,
            target_alt_m,
            slant_range_m,
            conditions,
        )
    }
}

// Implements `fmt::Debug` for the trait object of `$trait` through the
// function `$fmt`, at any lifetime, four times: bare, and with `Send`, `Sync`
// or both after the trait's name.  Both traits of this module have
// `Send + Sync` as supertraits, yet the compiler treats `dyn T`,
// `dyn T + Send`, `dyn T + Sync` and `dyn T + Send + Sync` as four types (one
// coerces into another, but an impl for one does not cover the rest), and
// each of them can sit inside a `Box` or an `Arc`.  A trait object that names
// another auto trait (`Unpin`, `UnwindSafe`, `RefUnwindSafe`) is a further
// type again, and gets no impl here.
macro_rules! debug_for_trait_objects {
    ($trait:ident, $fmt:ident, $doc:literal) => {
        debug_for_trait_objects!(@one $trait, $fmt, $doc,);
        debug_for_trait_objects!(@one $trait, $fmt, $doc, + Send);
        debug_for_trait_objects!(@one $trait, $fmt, $doc, + Sync);
        debug_for_trait_objects!(@one $trait, $fmt, $doc, + Send + Sync);
    };
    (@one $trait:ident, $fmt:ident, $doc:literal, $($auto:tt)*) => {
        #[doc = $doc]
        impl fmt::Debug for dyn $trait $($auto)* + '_ {
            fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                $fmt(self, f)
            }
        }
    };
}

/// The `Debug` form of the four trait objects of [`RfAtmosphereProvider`]:
/// the trait's name with no field, ended by `..` as for a profile.  The one
/// method of the trait computes a loss for a given path, so a model exposes
/// no state through it to show.
fn debug_provider(_provider: &dyn RfAtmosphereProvider, f: &mut fmt::Formatter<'_>) -> fmt::Result {
    f.debug_struct("dyn RfAtmosphereProvider")
        .finish_non_exhaustive()
}

debug_for_trait_objects!(
    RfAtmosphereProvider,
    debug_provider,
    "Formats the provider as `dyn RfAtmosphereProvider { .. }`, the trait's \
     name and no field: the trait does not require `Debug` of a model, so the one behind \
     the trait object cannot be shown."
);

/// Transparent atmosphere — returns zero loss for every path.
///
/// Suitable for:
/// - Frequencies below 1 GHz, where gas absorption is small (the P.676-13
///   model returns 0 dB there too).
/// - Unit tests that isolate FSPL and antenna gain from propagation effects.
#[derive(Debug, Clone, Copy, Default)]
pub struct TransparentAtmosphere;

impl RfAtmosphereProvider for TransparentAtmosphere {
    fn one_way_loss(
        &self,
        _frequency: Frequency,
        _observer_alt_m: f64,
        _target_alt_m: f64,
        _slant_range_m: f64,
        _conditions: &AtmosphericConditions,
    ) -> Option<Decibel> {
        Some(Decibel(0.0))
    }
}

/// The state of the atmosphere at one height of a [`VerticalProfile`].
///
/// The three quantities are the ones ITU-R P.835-7 gives its reference
/// atmospheres in: temperature, total (barometric) pressure and water-vapour
/// density.  The pressure is the **total** pressure, dry air and water vapour
/// together; the dry-air pressure is `pressure_hpa − vapour_pressure_hpa()`.
///
/// The pressure is the one **at this point's height**, not a sea-level
/// value, so it does not belong in [`AtmosphericConditions::pressure_hpa`]:
/// the single-layer P.676-13 providers scale that field from sea level to
/// the lower endpoint themselves, and would scale a height's pressure a
/// second time.
///
/// ## Construction
///
/// Build a point with [`ProfilePoint::new`], which takes the three quantities
/// in the order of the fields.  Outside this crate it is the only way to
/// build one from values: the struct is `#[non_exhaustive]`, which rules out
/// a struct literal there (a point taken from a profile's `at` can still be
/// changed field by field).  That leaves room for another quantity in a later
/// release: `new` keeps its three parameters and would give such a field its
/// value itself, so a [`VerticalProfile`] written against this release still
/// compiles.  The fields stay public: read them by name, or change one in a
/// point you hold.
///
/// Neither `new` nor the fields check anything, so a point can hold any
/// values, NaN included.  What a profile's points must satisfy is in the
/// [`VerticalProfile`] contract; [`TabulatedProfile::new`] checks the levels
/// of a table against it.
///
/// [`TabulatedProfile::new`]: crate::p676::TabulatedProfile::new
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct ProfilePoint {
    /// Temperature (K).
    pub temperature_k: f64,
    /// Total (barometric) pressure (hPa) at this point's height, water vapour
    /// included.  Unlike [`AtmosphericConditions::pressure_hpa`], it is not a
    /// sea-level value.
    pub pressure_hpa: f64,
    /// Water-vapour density (g/m³).
    pub water_vapour_density_g_m3: f64,
}

impl ProfilePoint {
    /// A point with the temperature `temperature_k` (K), the total pressure
    /// `pressure_hpa` (hPa, at the point's own height, water vapour included)
    /// and the water-vapour density `water_vapour_density_g_m3` (g/m³): the
    /// fields, in their order.
    ///
    /// It checks no value (see [Construction](Self#construction)).  It is a
    /// `const fn`, so a fixed point can be a constant.
    ///
    /// ```
    /// use itu_rf::atmosphere::ProfilePoint;
    ///
    /// const WARM_AND_HUMID: ProfilePoint = ProfilePoint::new(300.0, 1_005.0, 20.0);
    /// assert_eq!(WARM_AND_HUMID.temperature_k, 300.0);
    /// assert_eq!(WARM_AND_HUMID.pressure_hpa, 1_005.0);
    /// assert_eq!(WARM_AND_HUMID.water_vapour_density_g_m3, 20.0);
    /// ```
    pub const fn new(
        temperature_k: f64,
        pressure_hpa: f64,
        water_vapour_density_g_m3: f64,
    ) -> Self {
        Self {
            temperature_k,
            pressure_hpa,
            water_vapour_density_g_m3,
        }
    }

    /// Water-vapour partial pressure e (hPa) from the density and the
    /// temperature, e = ρ·T / 216.7: ITU-R P.835-7 Annex 1 § 1.2 eq. 7, the
    /// same relation as ITU-R P.676-13 Annex 1 § 1 eq. 4.
    ///
    /// ```
    /// use itu_rf::atmosphere::ProfilePoint;
    ///
    /// let surface = ProfilePoint::new(288.15, 1_013.25, 7.5);
    /// assert!((surface.vapour_pressure_hpa() - 9.973).abs() < 1e-3);
    /// ```
    pub const fn vapour_pressure_hpa(&self) -> f64 {
        self.water_vapour_density_g_m3 * self.temperature_k / 216.7
    }
}

/// A vertical profile of the atmosphere: a profile source that gives
/// temperature, total pressure and water-vapour density as functions of
/// height.
///
/// This trait is the interface through which a height-resolved model, such
/// as a layered slant-path sum, reads a profile, whatever the profile source.
/// [`LayeredAtmosphere`](crate::p676::LayeredAtmosphere), the ITU-R P.676-13
/// Annex 1 § 2.2 slant path, reads one at the mid-point of every layer, or
/// at the nodes of its integral and at the
/// [`breakpoints_km`](Self::breakpoints_km) it lists.
/// [`ReferenceAtmosphere`] implements it with the ITU-R P.835-7 reference
/// atmospheres, and [`TabulatedProfile`] with a table of levels that the
/// caller supplies, such as a sounding.
///
/// ## Heights
///
/// Heights are **geometric heights above mean sea level**, in kilometres, as
/// ITU-R P.835-7 defines its profiles.  A height from a satellite navigation
/// receiver may be a WGS84 ellipsoidal height, which differs from a height
/// above mean sea level by the geoid undulation, up to about a hundred metres:
/// remove the undulation first.
///
/// A profile covers the heights from its ground,
/// [`surface_km`](Self::surface_km), to its top, [`top_km`](Self::top_km),
/// both included.  The ground is 0 km, mean sea level, unless the
/// implementation gives another: a sounding from a station above sea level,
/// say, starts at the station.
///
/// ## Implementing it
///
/// An implementation must meet these, and a consumer may rely on them:
///
/// - [`top_km`](Self::top_km) is finite and positive, and
///   [`surface_km`](Self::surface_km) finite, at least 0 and below the top.
/// - [`at`](Self::at) returns `Some` for every height in
///   `surface_km()..=top_km()`, with finite values, a temperature and a
///   pressure above zero, a water-vapour density of zero or more, and a
///   water-vapour pressure ρT / 216.7 (see
///   [`ProfilePoint::vapour_pressure_hpa`]) below the pressure, so that the
///   dry-air pressure stays above zero, and `None` at every height below
///   `surface_km()` and above `top_km()`.
/// - The profile is **read-only**: the same height gives the same point, and
///   [`breakpoints_km`](Self::breakpoints_km) the same list, for the life of
///   the value.
///
/// An implementation that breaks this and returns `None` inside that range
/// anyway is treated by a consumer as not applying there, as any other
/// `None` would be; [`LayeredAtmosphere`](crate::p676::LayeredAtmosphere)
/// gives `None` for every path through a profile whose ground is not a
/// finite height from 0 km up to below its top.  The layered models also
/// read no profile whose top lies above 1 000 km, this crate's ceiling (ten
/// times the 100 km top of ITU-R P.835-7): every path through one is
/// `None`.
///
/// ```
/// use itu_rf::atmosphere::VerticalProfile;
/// use itu_rf::p835::ReferenceAtmosphere;
///
/// let profile: &dyn VerticalProfile = &ReferenceAtmosphere::global();
/// let at_5_km = profile.at(5.0).expect("5 km is inside the profile");
/// assert!(at_5_km.pressure_hpa < 1_013.25);
/// assert_eq!(profile.at(profile.top_km() + 1.0), None);
/// ```
///
/// ## Behind a reference or a pointer
///
/// A shared reference `&P`, a `Box<P>` and an [`Arc<P>`] are profiles
/// wherever `P` is one, `dyn VerticalProfile` included.  They answer
/// [`surface_km`](Self::surface_km) and
/// [`breakpoints_km`](Self::breakpoints_km) by asking the profile they hold,
/// as they do [`at`](Self::at) and [`top_km`](Self::top_km), so a raised
/// ground and its breakpoints reach a layered model whichever of them it is
/// given.  Both layered models can then read one table without a copy, and a
/// `Box<dyn VerticalProfile>` can hold whichever profile is chosen at run
/// time:
///
/// ```
/// use std::sync::Arc;
///
/// use itu_rf::atmosphere::{ProfilePoint, VerticalProfile};
/// use itu_rf::p676::{CachingLayeredAtmosphere, LayeredAtmosphere, TabulatedProfile};
/// use itu_rf::p835::ReferenceAtmosphere;
/// use itu_rf::units::{Frequency, gigahertz};
///
/// let sounding = Arc::new(TabulatedProfile::new(
///     vec![0.5, 2.0, 10.0, 30.0],
///     vec![
///         ProfilePoint::new(285.0, 955.0, 8.0),
///         ProfilePoint::new(276.0, 795.0, 4.5),
///         ProfilePoint::new(225.0, 265.0, 0.1),
///         ProfilePoint::new(227.0, 12.0, 0.0),
///     ],
/// )?);
/// let exact = LayeredAtmosphere::new(Arc::clone(&sounding));
/// let cached = CachingLayeredAtmosphere::new(Arc::clone(&sounding));
/// let f = Frequency::new::<gigahertz>(22.235);
/// let a = exact.earth_space(f, 500.0, 10.0).expect("a path to the top");
/// let b = cached.earth_space(f, 500.0, 10.0).expect("a path to the top");
/// assert_eq!(a.bending_rad, b.bending_rad); // the same ray
///
/// // The sounding when there is one, else the global reference atmosphere.
/// fn chosen(sounding: Option<Arc<TabulatedProfile>>) -> Box<dyn VerticalProfile> {
///     match sounding {
///         Some(table) => Box::new(table),
///         None => Box::new(ReferenceAtmosphere::global()),
///     }
/// }
/// assert_eq!(chosen(Some(Arc::clone(&sounding))).surface_km(), 0.5);
/// assert_eq!(chosen(None).surface_km(), 0.0);
/// assert!(LayeredAtmosphere::new(chosen(None)).earth_space(f, 500.0, 10.0).is_some());
/// # Ok::<(), itu_rf::p676::TabulatedProfileError>(())
/// ```
///
/// ## In a struct that derives `Debug`
///
/// The trait does not ask a profile to implement `Debug`, but the trait
/// object implements it: `dyn VerticalProfile` formats as its ground and its
/// top, the values of [`surface_km`](Self::surface_km) and
/// [`top_km`](Self::top_km), and ends in `..` for the rest.  Formatting calls
/// those two methods and no other: it reads no point, and it leaves out the
/// breakpoints, a list that grows with a table's levels.  A reference, a
/// `Box` or an `Arc` holding the trait object formats the same way, whether
/// `Send`, `Sync` or both follow the trait's name or not.  A struct of the
/// caller's that holds such a handle can therefore derive `Debug`, and
/// [`LayeredAtmosphere`](crate::p676::LayeredAtmosphere) and
/// [`CachingLayeredAtmosphere`](crate::p676::CachingLayeredAtmosphere) over
/// one are `Debug` too:
///
/// ```
/// use std::sync::Arc;
///
/// use itu_rf::atmosphere::{ProfilePoint, VerticalProfile};
/// use itu_rf::p676::{LayeredAtmosphere, TabulatedProfile};
///
/// #[derive(Debug)]
/// struct Site {
///     profile: Arc<dyn VerticalProfile>,
/// }
///
/// let sounding = TabulatedProfile::new(
///     vec![0.5, 2.0, 10.0, 30.0],
///     vec![
///         ProfilePoint::new(285.0, 955.0, 8.0),
///         ProfilePoint::new(276.0, 795.0, 4.5),
///         ProfilePoint::new(225.0, 265.0, 0.1),
///         ProfilePoint::new(227.0, 12.0, 0.0),
///     ],
/// )?;
/// let site = Site { profile: Arc::new(sounding) };
/// assert_eq!(
///     format!("{site:?}"),
///     "Site { profile: dyn VerticalProfile { surface_km: 0.5, top_km: 30.0, .. } }",
/// );
///
/// let model = LayeredAtmosphere::new(Arc::clone(&site.profile));
/// assert_eq!(
///     format!("{model:?}"),
///     "LayeredAtmosphere { profile: dyn VerticalProfile { surface_km: 0.5, top_km: 30.0, .. } }",
/// );
/// # Ok::<(), itu_rf::p676::TabulatedProfileError>(())
/// ```
///
/// [`ReferenceAtmosphere`]: crate::p835::ReferenceAtmosphere
/// [`TabulatedProfile`]: crate::p676::TabulatedProfile
pub trait VerticalProfile: Send + Sync {
    // A method added to this trait, with a default body or without, needs a
    // line in each of the impls for `&P`, `Box<P>` and `Arc<P>` below and a
    // check in `vertical_profile_forwards_every_method_behind_a_reference_or_pointer`:
    // an impl that lacks a method with a default body still compiles.

    /// The state of the atmosphere at `height_km`, a geometric height above
    /// mean sea level in kilometres.
    ///
    /// Returns `None` for a height that is NaN or outside
    /// `self.surface_km()..=self.top_km()`: below the ground (below mean sea
    /// level, for a profile whose ground is 0 km), above the top of the
    /// profile, or infinite.
    fn at(&self, height_km: f64) -> Option<ProfilePoint>;

    /// The highest height (km above mean sea level) at which
    /// [`at`](Self::at) returns a point.
    fn top_km(&self) -> f64;

    /// Where the profile starts: the height (km above mean sea level) of its
    /// lowest point, below which [`at`](Self::at) has none.  A consumer reads
    /// it as the Earth's surface under the profile, which a ray going down
    /// meets there.  The default is 0 km, mean sea level, as for the ITU-R
    /// P.835-7 reference atmospheres.
    ///
    /// ITU-R P.676-13 Annex 1 § 5, item 5, runs the sum of eq. 13 "from the
    /// height of the surface of the Earth above mean sea level to the maximum
    /// height in the data set".  A profile known only from some height up, as
    /// a sounding from a station above sea level is, returns that height here
    /// and has no point below it;
    /// [`TabulatedProfile`](crate::p676::TabulatedProfile) returns its lowest
    /// level.  How [`LayeredAtmosphere`](crate::p676::LayeredAtmosphere) uses
    /// it (the endpoints below it, the rays that reach it, the layers of
    /// eq. 14 from it) is in that type's docs.
    ///
    /// The method is provided, so an implementation whose ground is mean sea
    /// level needs nothing.
    ///
    /// ```
    /// use itu_rf::atmosphere::VerticalProfile;
    /// use itu_rf::p835::ReferenceAtmosphere;
    ///
    /// // The reference atmospheres start at mean sea level.
    /// let global = ReferenceAtmosphere::global();
    /// assert_eq!(global.surface_km(), 0.0);
    /// assert!(global.at(global.surface_km()).is_some());
    /// assert_eq!(global.at(-0.001), None);
    /// ```
    fn surface_km(&self) -> f64 {
        0.0
    }

    /// The heights (km above mean sea level) at which the profile changes
    /// formula: where the temperature, the pressure or the water-vapour
    /// density jumps, or its slope or curvature changes at once.  The default
    /// lists none.
    ///
    /// A consumer that integrates along the profile, as
    /// [`LayeredAtmosphere`](crate::p676::LayeredAtmosphere) does in every
    /// method but its printed layer sum, puts the edges of its integration
    /// panels at these heights: a Gauss–Legendre panel across such a change
    /// loses most of its accuracy.
    ///
    /// The contract:
    ///
    /// - The heights may come in any order and may repeat; a consumer
    ///   ignores any that is NaN or not strictly between
    ///   [`surface_km`](Self::surface_km) and [`top_km`](Self::top_km), and
    ///   the ends of the profile need not be listed.
    /// - Where only a slope or a curvature changes, a height good to about a
    ///   metre is enough.  Leaving such a height out costs accuracy near it
    ///   and nothing more.  For the ITU-R P.835-7 global reference atmosphere
    ///   with its whole list left out (the slope changes and its small steps
    ///   alike), this crate measured the attenuation off by up to 5.1 × 10⁻⁴
    ///   of its value and the central angle by up to 2.5 × 10⁻⁶ rad; with the
    ///   list, within 10⁻¹⁰ of the attenuation and 10⁻¹³ rad of a finer rule
    ///   (see the [`LayeredAtmosphere`](crate::p676::LayeredAtmosphere)
    ///   docs).
    /// - Where a value itself jumps, list the height where `at` switches from
    ///   one side to the other, to a unit or two in the last place: the
    ///   layered model reads the profile 4 units in the last place below and
    ///   above each listed height to see both sides of a step, which can
    ///   leave rays with no grazing height or act as a duct of no thickness;
    ///   from an endpoint just beside the step, that is most of the rays that
    ///   leave nearly level.  An endpoint within those 4 units counts as on
    ///   the step: its climbs read the profile just above it and its dips
    ///   just below it.  A step listed only roughly, or not at all, falls
    ///   inside a panel, where a ray ducted by it can go unseen.
    /// - Each listed height costs a little: it splits an integration panel,
    ///   so a path that crosses it takes up to 8 more line-sum evaluations in
    ///   the layered model, and each call reads the profile a few more times
    ///   near it.  List the heights where a formula changes, and no others.
    ///   A table interpolated piecewise between its levels changes formula at
    ///   each of them, and
    ///   [`TabulatedProfile`](crate::p676::TabulatedProfile) lists them all:
    ///   its docs give what that costs against what leaving them out would
    ///   lose.
    ///
    /// The method is provided, so an implementation that has no such heights
    /// needs nothing; it takes `&self` and returns a `Vec`, so the trait
    /// stays usable as `dyn VerticalProfile`.
    ///
    /// ```
    /// use itu_rf::atmosphere::VerticalProfile;
    /// use itu_rf::p835::ReferenceAtmosphere;
    ///
    /// // The global reference atmosphere changes formula at, among others,
    /// // the 86 km boundary of its second height regime.
    /// let breaks = ReferenceAtmosphere::global().breakpoints_km();
    /// assert!(breaks.iter().any(|&h| (h - 86.0).abs() < 1e-3));
    /// ```
    fn breakpoints_km(&self) -> Vec<f64> {
        Vec::new()
    }
}

/// Answers each method, [`surface_km`](VerticalProfile::surface_km) and
/// [`breakpoints_km`](VerticalProfile::breakpoints_km) as well, by calling
/// the profile behind the reference.
impl<P: VerticalProfile + ?Sized> VerticalProfile for &P {
    fn at(&self, height_km: f64) -> Option<ProfilePoint> {
        (**self).at(height_km)
    }

    fn top_km(&self) -> f64 {
        (**self).top_km()
    }

    fn surface_km(&self) -> f64 {
        (**self).surface_km()
    }

    fn breakpoints_km(&self) -> Vec<f64> {
        (**self).breakpoints_km()
    }
}

/// Answers each method, [`surface_km`](VerticalProfile::surface_km) and
/// [`breakpoints_km`](VerticalProfile::breakpoints_km) as well, by calling
/// the boxed profile.
impl<P: VerticalProfile + ?Sized> VerticalProfile for Box<P> {
    fn at(&self, height_km: f64) -> Option<ProfilePoint> {
        (**self).at(height_km)
    }

    fn top_km(&self) -> f64 {
        (**self).top_km()
    }

    fn surface_km(&self) -> f64 {
        (**self).surface_km()
    }

    fn breakpoints_km(&self) -> Vec<f64> {
        (**self).breakpoints_km()
    }
}

/// Answers each method, [`surface_km`](VerticalProfile::surface_km) and
/// [`breakpoints_km`](VerticalProfile::breakpoints_km) as well, by calling
/// the shared profile.
impl<P: VerticalProfile + ?Sized> VerticalProfile for Arc<P> {
    fn at(&self, height_km: f64) -> Option<ProfilePoint> {
        (**self).at(height_km)
    }

    fn top_km(&self) -> f64 {
        (**self).top_km()
    }

    fn surface_km(&self) -> f64 {
        (**self).surface_km()
    }

    fn breakpoints_km(&self) -> Vec<f64> {
        (**self).breakpoints_km()
    }
}

/// The `Debug` form of the four trait objects of [`VerticalProfile`]: the
/// ground and the top, the two values the trait gives without a height, and
/// `..` for the points and the breakpoints, which it does not read.
fn debug_profile(profile: &dyn VerticalProfile, f: &mut fmt::Formatter<'_>) -> fmt::Result {
    f.debug_struct("dyn VerticalProfile")
        .field("surface_km", &profile.surface_km())
        .field("top_km", &profile.top_km())
        .finish_non_exhaustive()
}

debug_for_trait_objects!(
    VerticalProfile,
    debug_profile,
    "Formats the profile as \
     `dyn VerticalProfile { surface_km: …, top_km: …, .. }`: its ground and \
     its top, from `surface_km` and `top_km`, the only methods it calls.  It \
     reads no point and lists no breakpoint."
);

#[cfg(test)]
mod tests {
    use super::*;

    /// `new` with the default values (1 013.25 hPa, 15 °C, 60 % RH, no rain)
    /// reproduces `Default` exactly.
    ///
    /// **Why:** `Default` is the de-facto canonical instance throughout the
    /// crate; if the validated constructor ever rejected or altered it, every
    /// call site that used `new` instead would silently change behaviour.
    #[test]
    fn new_accepts_the_default_values_and_matches_default() {
        let c = AtmosphericConditions::new(1_013.25, 15.0, 0.6, 0.0)
            .expect("the default atmosphere is valid");
        assert_eq!(c, AtmosphericConditions::default());
    }

    /// Each field rejects out-of-range and `NaN` inputs with the error
    /// variant naming that field; boundary values are accepted.
    ///
    /// **Why:** the constructor is the only range check in front of the
    /// providers.  The single-layer P.676-13 providers return `None` for a
    /// non-finite temperature, pressure or humidity, but a finite value out
    /// of range would reach the formulas unchecked, and a `NaN` rain rate
    /// would add no rain at all.  The per-field error mapping is asserted so
    /// a reordered check cannot silently misreport which input was bad.
    #[test]
    fn new_rejects_out_of_range_and_nan_per_field() {
        use ConditionsError as E;
        let cases: [(f64, f64, f64, f64, E); 9] = [
            (799.9, 15.0, 0.6, 0.0, E::Pressure),
            (1_100.1, 15.0, 0.6, 0.0, E::Pressure),
            (f64::NAN, 15.0, 0.6, 0.0, E::Pressure),
            (1_013.25, -90.1, 0.6, 0.0, E::Temperature),
            (1_013.25, f64::NAN, 0.6, 0.0, E::Temperature),
            (1_013.25, 15.0, -0.1, 0.0, E::RelativeHumidity),
            (1_013.25, 15.0, 1.1, 0.0, E::RelativeHumidity),
            (1_013.25, 15.0, 0.6, -1.0, E::RainRate),
            (1_013.25, 15.0, 0.6, 500.1, E::RainRate),
        ];
        for (p, t, rh, r, expected) in cases {
            assert_eq!(
                AtmosphericConditions::new(p, t, rh, r),
                Err(expected),
                "({p}, {t}, {rh}, {r}) must be rejected with {expected:?}",
            );
        }

        // Boundary values are inside the valid (inclusive) ranges.
        for (p, t, rh, r) in [(800.0, -90.0, 0.0, 0.0), (1_100.0, 60.0, 1.0, 500.0)] {
            assert!(
                AtmosphericConditions::new(p, t, rh, r).is_ok(),
                "boundary ({p}, {t}, {rh}, {r}) must be accepted",
            );
        }
    }

    /// `vapour_pressure_hpa` is ρ·T / 216.7: 7.5 g/m³ at 288.15 K gives
    /// 9.972 889 hPa, 12 g/m³ at 250 K gives 13.844 024 hPa, and no vapour
    /// gives exactly 0 hPa.  It is a `const fn`.
    ///
    /// **Why:** the relation (ITU-R P.835-7 Annex 1 § 1.2 eq. 7, ITU-R
    /// P.676-13 Annex 1 § 1 eq. 4) turns a profile's density into the partial
    /// pressure the attenuation sums take.  Multiplying by 216.7 instead of
    /// dividing, dividing by T, or leaving out the temperature gives a value
    /// off by orders of magnitude or by the ratio of the two temperatures; the
    /// second point, at another temperature and density, catches a constant
    /// that happens to fit one of them.  The constant stops compiling if the
    /// method loses its `const`.
    #[test]
    fn vapour_pressure_is_rho_t_over_216_7() {
        let point = |t_k: f64, rho: f64| ProfilePoint {
            temperature_k: t_k,
            pressure_hpa: 1_000.0,
            water_vapour_density_g_m3: rho,
        };
        approx::assert_relative_eq!(
            point(288.15, 7.5).vapour_pressure_hpa(),
            9.972_888_786,
            max_relative = 1e-9
        );
        approx::assert_relative_eq!(
            point(250.0, 12.0).vapour_pressure_hpa(),
            13.844_023_996,
            max_relative = 1e-9
        );
        assert_eq!(point(288.15, 0.0).vapour_pressure_hpa(), 0.0);

        const SURFACE_E_HPA: f64 = ProfilePoint {
            temperature_k: 288.15,
            pressure_hpa: 1_013.25,
            water_vapour_density_g_m3: 7.5,
        }
        .vapour_pressure_hpa();
        assert_eq!(SURFACE_E_HPA, point(288.15, 7.5).vapour_pressure_hpa());
    }

    /// `ProfilePoint::new(250.0, 540.0, 1.5)` holds 250 K, 540 hPa and
    /// 1.5 g/m³ in the fields of those names, and `new` is a `const fn`.
    /// Values no profile may hold, a negative temperature, a NaN pressure, a
    /// negative density, ±∞ and −0.0, come back in their fields with the same
    /// bits.
    ///
    /// **Why:** outside this crate `new` is the only way to build a point, the
    /// struct being `#[non_exhaustive]`, so every profile written there goes
    /// through it.  A `new` that swapped two of its arguments would read a
    /// pressure as a temperature or a density as a pressure in all of them;
    /// the three values differ, so any swap fails here.  A `new` that clamped
    /// a value (a density to 0, say) or replaced a NaN would hand
    /// `TabulatedProfile::new` a point it accepts where the caller's level
    /// breaks its rules, so the table would no longer be refused; the bits
    /// catch it, NaN included.  The constants stop compiling if `new` loses
    /// its `const`.
    #[test]
    fn profile_point_new_takes_the_fields_in_order() {
        const POINT: ProfilePoint = ProfilePoint::new(250.0, 540.0, 1.5);
        assert_eq!(
            POINT,
            ProfilePoint {
                temperature_k: 250.0,
                pressure_hpa: 540.0,
                water_vapour_density_g_m3: 1.5,
            }
        );

        let bits = |p: ProfilePoint| {
            [
                p.temperature_k.to_bits(),
                p.pressure_hpa.to_bits(),
                p.water_vapour_density_g_m3.to_bits(),
            ]
        };
        const OUT_OF_RANGE: ProfilePoint = ProfilePoint::new(-1.0, f64::NAN, -0.5);
        assert_eq!(
            bits(OUT_OF_RANGE),
            [
                (-1.0_f64).to_bits(),
                f64::NAN.to_bits(),
                (-0.5_f64).to_bits()
            ]
        );
        for (t_k, p_hpa, rho_g_m3) in [
            (f64::INFINITY, -0.0, f64::NEG_INFINITY),
            (0.0, -1_013.25, f64::NAN),
            (f64::NAN, f64::INFINITY, -0.0),
        ] {
            assert_eq!(
                bits(ProfilePoint::new(t_k, p_hpa, rho_g_m3)),
                [t_k.to_bits(), p_hpa.to_bits(), rho_g_m3.to_bits()],
                "new({t_k}, {p_hpa}, {rho_g_m3})"
            );
        }
    }

    /// A table from a ground at 0.3 km to a top at 30 km, which overrides both
    /// provided methods of `VerticalProfile`: its ground is its lowest level,
    /// not the default 0 km, and it lists its five inner levels as
    /// breakpoints, not none.
    fn raised_table() -> crate::p676::TabulatedProfile {
        crate::p676::TabulatedProfile::new(
            vec![0.3, 1.0, 2.0, 5.0, 10.0, 20.0, 30.0],
            vec![
                ProfilePoint::new(290.0, 980.0, 11.0),
                ProfilePoint::new(286.0, 900.0, 8.5),
                ProfilePoint::new(280.0, 795.0, 5.5),
                ProfilePoint::new(262.0, 540.0, 1.6),
                ProfilePoint::new(228.0, 265.0, 0.1),
                ProfilePoint::new(217.0, 55.0, 0.0),
                ProfilePoint::new(227.0, 12.0, 0.0),
            ],
        )
        .expect("valid levels")
    }

    /// The bits of every output of a layered path, or `None`.
    fn path_bits(path: Option<crate::p676::LayeredPathBreakdown>) -> Option<[u64; 5]> {
        path.map(|p| {
            [
                p.attenuation.value().to_bits(),
                p.bending_rad.to_bits(),
                p.excess_path_length_m.to_bits(),
                p.apparent_elevation_deg.to_bits(),
                p.central_angle_rad.to_bits(),
            ]
        })
    }

    /// What `profile` gives through its four methods, as bits: the ground,
    /// the top, the breakpoints, and the point at heights below the ground,
    /// on it, between and on levels, at and above the top, and at NaN.
    fn readings<P: VerticalProfile>(profile: &P) -> (u64, u64, Vec<u64>, Vec<Option<[u64; 3]>>) {
        let heights = [0.0, 0.299, 0.3, 0.65, 1.0, 7.5, 30.0, 30.5, f64::NAN];
        (
            profile.surface_km().to_bits(),
            profile.top_km().to_bits(),
            profile
                .breakpoints_km()
                .iter()
                .map(|h| h.to_bits())
                .collect(),
            heights
                .iter()
                .map(|&h| {
                    profile.at(h).map(|p| {
                        [
                            p.temperature_k.to_bits(),
                            p.pressure_hpa.to_bits(),
                            p.water_vapour_density_g_m3.to_bits(),
                        ]
                    })
                })
                .collect(),
        )
    }

    /// The layered paths through `profile`, exact and cached, as bits: climbs
    /// from below the ground (placed on it), from it and from inside the
    /// table, a dip that reaches the ground, two links by `between` and
    /// `one_way_loss`, and the exact model's printed layer sums, whose layers
    /// count from the ground.
    fn layered_bits<P: VerticalProfile>(profile: P) -> Vec<Option<[u64; 5]>> {
        use crate::p676::{CachingLayeredAtmosphere, LayeredAtmosphere};
        use crate::units::gigahertz;

        let f = Frequency::new::<gigahertz>(22.235);
        let conditions = AtmosphericConditions::default();
        let exact = LayeredAtmosphere::new(profile);
        let mut bits = vec![
            path_bits(exact.slant_path(f, 100.0, 5_000.0, 10.0)),
            path_bits(exact.slant_path(f, 500.0, 12_000.0, 1.0)),
            path_bits(exact.slant_path(f, 800.0, 3_000.0, -2.0)),
            path_bits(exact.earth_space(f, 0.0, 30.0)),
            path_bits(exact.earth_space(f, 300.0, 3.0)),
            path_bits(exact.between(f, 1_000.0, 8_000.0, 100_000.0)),
            path_bits(exact.between(f, 2_000.0, 2_000.0, 150_000.0)),
            path_bits(exact.slant_path_layer_sum(f, 300.0, 20_000.0, 10.0)),
            path_bits(exact.earth_space_layer_sum(f, 1_000.0, 20.0)),
            exact
                .one_way_loss(f, 1_000.0, 8_000.0, 100_000.0, &conditions)
                .map(|loss| [loss.value().to_bits(); 5]),
        ];
        let cached = CachingLayeredAtmosphere::from(exact);
        bits.extend([
            path_bits(cached.slant_path(f, 100.0, 5_000.0, 10.0)),
            path_bits(cached.slant_path(f, 800.0, 3_000.0, -2.0)),
            path_bits(cached.earth_space(f, 0.0, 30.0)),
            path_bits(cached.between(f, 1_000.0, 8_000.0, 100_000.0)),
            cached
                .one_way_loss(f, 2_000.0, 2_000.0, 150_000.0, &conditions)
                .map(|loss| [loss.value().to_bits(); 5]),
        ]);
        bits
    }

    /// A table whose ground is at 0.3 km and whose inner levels are listed as
    /// breakpoints reads the same, bit for bit, through `&P`, `&dyn`,
    /// `Box<P>`, `Box<dyn>`, `Arc<P>` and `Arc<dyn>` as by value: each of the
    /// four methods at a set of heights, and every output of the exact and the
    /// cached layered model over it on climbs, a dip, links and layer sums.
    /// Among the paths, some are `Some` and some `None`.
    ///
    /// **Why:** an impl that wrote only `at` and `top_km` would compile all
    /// the same and quietly use the trait's own `surface_km` and
    /// `breakpoints_km`, which no compiler check reports.  Without
    /// `surface_km` the table's ground drops to 0 km, where it has no point:
    /// every path of the integral here turns `None`, and the layer sums,
    /// whose layers then count from 0 km, change.  Without `breakpoints_km`
    /// the table's levels fall inside the integral's panels, which moves the
    /// attenuation of these paths by up to 9 × 10⁻⁵ of its value.  Either
    /// shows in the readings and in the layered paths alike.  A wrapper that
    /// called `at` or `top_km` of anything but the profile behind it fails
    /// the readings.
    #[test]
    fn vertical_profile_forwards_every_method_behind_a_reference_or_pointer() {
        let table = raised_table();
        assert_eq!(table.surface_km(), 0.3, "the ground is not the default");
        assert_eq!(table.breakpoints_km().len(), 5, "the list is not empty");

        let want = readings(&table);
        let as_dyn: &dyn VerticalProfile = &table;
        let boxed_dyn: Box<dyn VerticalProfile> = Box::new(raised_table());
        let arc_dyn: Arc<dyn VerticalProfile> = Arc::new(raised_table());
        for (name, got) in [
            ("&P", readings(&&table)),
            ("&dyn", readings(&as_dyn)),
            ("Box<P>", readings(&Box::new(raised_table()))),
            ("Box<dyn>", readings(&boxed_dyn)),
            ("Arc<P>", readings(&Arc::new(raised_table()))),
            ("Arc<dyn>", readings(&arc_dyn)),
        ] {
            assert_eq!(got, want, "the readings through {name}");
        }

        let want = layered_bits(raised_table());
        assert!(want.iter().any(Option::is_some) && want.iter().any(Option::is_none));
        for (name, got) in [
            ("&P", layered_bits(&table)),
            ("&dyn", layered_bits(as_dyn)),
            ("Box<P>", layered_bits(Box::new(raised_table()))),
            ("Box<dyn>", layered_bits(boxed_dyn)),
            ("Arc<P>", layered_bits(Arc::new(raised_table()))),
            ("Arc<dyn>", layered_bits(arc_dyn)),
        ] {
            assert_eq!(got, want, "the layered paths through {name}");
        }
    }

    /// A provider whose loss is a weighted sum of every argument it receives,
    /// each with its own weight, and `None` for a range of zero or less.  It
    /// clamps and screens nothing: a negative altitude counts as it is, and a
    /// NaN one gives a NaN loss.  A wrapper that swapped, dropped or changed
    /// an argument on the calls of `provider_bits` changes it.
    struct Recorder;

    impl RfAtmosphereProvider for Recorder {
        fn one_way_loss(
            &self,
            frequency: Frequency,
            observer_alt_m: f64,
            target_alt_m: f64,
            slant_range_m: f64,
            conditions: &AtmosphericConditions,
        ) -> Option<Decibel> {
            let f_ghz = frequency.get::<crate::units::gigahertz>();
            (slant_range_m > 0.0).then_some(Decibel(
                f_ghz
                    + 2.0 * observer_alt_m
                    + 3.0 * target_alt_m
                    + 5.0 * slant_range_m
                    + 7.0 * conditions.pressure_hpa
                    + 11.0 * conditions.temperature_c
                    + 13.0 * conditions.relative_humidity
                    + 17.0 * conditions.rain_rate_mm_hr,
            ))
        }
    }

    /// The losses of `provider`, and of a `RainAtmosphere` around it, as bits,
    /// on a set of calls: a climb and a descent in rain, a level link without
    /// rain, one below 1 GHz, a range of zero, and climbs from an altitude
    /// below 0 m and from a NaN one.  Every NaN loss maps to the one bit
    /// pattern of `f64::NAN`, since Rust leaves a NaN's payload unspecified.
    fn provider_bits<A: RfAtmosphereProvider>(provider: A) -> Vec<Option<u64>> {
        use crate::units::gigahertz;

        let rain = AtmosphericConditions {
            rain_rate_mm_hr: 10.0,
            temperature_c: 12.0,
            ..AtmosphericConditions::default()
        };
        let dry = AtmosphericConditions::default();
        let calls = [
            (22.235, 100.0, 2_000.0, 30_000.0, rain),
            (60.0, 5_000.0, 0.0, 20_000.0, rain),
            (10.0, 0.0, 0.0, 10_000.0, dry),
            (0.5, 0.0, 1_000.0, 5_000.0, rain),
            (22.235, 0.0, 1_000.0, 0.0, rain),
            (22.235, -50.0, 1_000.0, 5_000.0, rain),
            (22.235, f64::NAN, 1_000.0, 5_000.0, rain),
        ];
        let losses = |model: &dyn RfAtmosphereProvider| -> Vec<Option<u64>> {
            calls
                .iter()
                .map(|&(f_ghz, a, b, range_m, c)| {
                    model
                        .one_way_loss(Frequency::new::<gigahertz>(f_ghz), a, b, range_m, &c)
                        .map(|loss| {
                            let db = loss.value();
                            if db.is_nan() { f64::NAN } else { db }.to_bits()
                        })
                })
                .collect()
        };
        let mut bits = losses(&provider);
        bits.extend(losses(&crate::p838::RainAtmosphere {
            inner: provider,
            rain_height_km: 3.0,
            polarisation: crate::polarisation::Polarisation::Horizontal,
        }));
        bits
    }

    /// A provider gives the same losses, bit for bit, through `&P`, `&dyn`,
    /// `Box<P>`, `Box<dyn>`, `Arc<P>` and `Arc<dyn>` as by value, and so does a
    /// `RainAtmosphere` around each: for `Recorder`, whose loss weighs each
    /// argument differently, and for the P.676-13 clear-air model with a fixed
    /// oxygen equivalent height.
    ///
    /// **Why:** the trait has one method and no provided one, so what a
    /// forwarding impl can get wrong is its arguments: swapping the two
    /// altitudes, which a reciprocal model hides but `Recorder` does not,
    /// passing the range as an altitude, passing default conditions in place
    /// of the caller's, which drops the rain rate and the temperature, or
    /// cleaning the altitudes up before the call: clamping them to 0 m or
    /// more, which would hide the layered model's `None` for a NaN altitude,
    /// or returning `None` for a NaN one, where the clear-air model takes the
    /// other endpoint's altitude.  Each changes `Recorder`'s loss.  The
    /// clear-air model shows the same for a model of this crate, and the rain
    /// model shows that a wrapper works inside the decorator like any other
    /// provider.
    #[test]
    fn rf_atmosphere_provider_forwards_behind_a_reference_or_pointer() {
        let recorder_bits = provider_bits(Recorder);
        assert!(recorder_bits.iter().any(Option::is_none));
        assert!(
            recorder_bits.contains(&Some(f64::NAN.to_bits())),
            "a NaN altitude reaches Recorder as NaN"
        );
        let as_dyn: &dyn RfAtmosphereProvider = &Recorder;
        for (name, got) in [
            ("&P", provider_bits(&Recorder)),
            ("&dyn", provider_bits(as_dyn)),
            ("Box<P>", provider_bits(Box::new(Recorder))),
            (
                "Box<dyn>",
                provider_bits(Box::new(Recorder) as Box<dyn RfAtmosphereProvider>),
            ),
            ("Arc<P>", provider_bits(Arc::new(Recorder))),
            (
                "Arc<dyn>",
                provider_bits(Arc::new(Recorder) as Arc<dyn RfAtmosphereProvider>),
            ),
        ] {
            assert_eq!(got, recorder_bits, "Recorder through {name}");
        }

        let clear_air = || crate::p676::ClearAirAtmosphere::with_oxygen_equivalent_height(5.0);
        let clear_air_bits = provider_bits(clear_air());
        assert!(clear_air_bits.iter().any(Option::is_some));
        let model = clear_air();
        let model_dyn: &dyn RfAtmosphereProvider = &model;
        for (name, got) in [
            ("&P", provider_bits(&model)),
            ("&dyn", provider_bits(model_dyn)),
            ("Box<P>", provider_bits(Box::new(clear_air()))),
            (
                "Box<dyn>",
                provider_bits(Box::new(clear_air()) as Box<dyn RfAtmosphereProvider>),
            ),
            ("Arc<P>", provider_bits(Arc::new(clear_air()))),
            (
                "Arc<dyn>",
                provider_bits(Arc::new(clear_air()) as Arc<dyn RfAtmosphereProvider>),
            ),
        ] {
            assert_eq!(got, clear_air_bits, "the clear-air model through {name}");
        }
    }

    /// `raised_table()` behind a counter of the calls to `at` and
    /// `breakpoints_km`, the two methods that read more of the profile than
    /// its ground and its top.
    struct CountedReads {
        table: crate::p676::TabulatedProfile,
        reads: std::sync::atomic::AtomicUsize,
    }

    impl CountedReads {
        fn new() -> Self {
            Self {
                table: raised_table(),
                reads: std::sync::atomic::AtomicUsize::new(0),
            }
        }

        fn reads(&self) -> usize {
            self.reads.load(std::sync::atomic::Ordering::Relaxed)
        }

        fn count(&self) {
            self.reads
                .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        }
    }

    impl VerticalProfile for CountedReads {
        fn at(&self, height_km: f64) -> Option<ProfilePoint> {
            self.count();
            self.table.at(height_km)
        }

        fn top_km(&self) -> f64 {
            self.table.top_km()
        }

        fn surface_km(&self) -> f64 {
            self.table.surface_km()
        }

        fn breakpoints_km(&self) -> Vec<f64> {
            self.count();
            self.table.breakpoints_km()
        }
    }

    /// The `Debug` form of `raised_table()` as a trait object.
    const RAISED_TABLE_DEBUG: &str = "dyn VerticalProfile { surface_km: 0.3, top_km: 30.0, .. }";

    /// A table whose ground is 0.3 km and whose top is 30 km, behind a
    /// `Box<dyn VerticalProfile>`, formats as
    /// `dyn VerticalProfile { surface_km: 0.3, top_km: 30.0, .. }`, over one
    /// line or, with `{:#?}`, several, and a table from 0.3125 km to
    /// 29.987654321 km shows both heights to their last digit.  The first
    /// table behind an `Arc` of each of the four trait objects (bare,
    /// `+ Send`, `+ Sync`, `+ Send + Sync`) formats the same way, and
    /// formatting it calls neither `at` nor `breakpoints_km`.
    ///
    /// **Why:** the two values are all the trait can tell without a height,
    /// and the tables' differ from the default ground and from each other.
    /// A `Debug` that printed the default ground of 0 km, the top in the
    /// ground's place, or either one rounded to a few digits gives another
    /// string; one that called `at` (at the ground, say) or `breakpoints_km`,
    /// whose list grows with a table's levels, shows in the count.  An impl
    /// for one of the four forms that differed from the rest shows in the
    /// comparison, and one left out stops the test from compiling.
    #[test]
    fn profile_trait_object_debug_prints_surface_km_and_top_km() {
        let boxed: Box<dyn VerticalProfile> = Box::new(raised_table());
        assert_eq!(format!("{boxed:?}"), RAISED_TABLE_DEBUG);
        assert_eq!(
            format!("{boxed:#?}"),
            "dyn VerticalProfile {\n    surface_km: 0.3,\n    top_km: 30.0,\n    ..\n}"
        );

        let fine = crate::p676::TabulatedProfile::new(
            vec![0.312_5, 29.987_654_321],
            vec![
                ProfilePoint::new(290.0, 980.0, 11.0),
                ProfilePoint::new(227.0, 12.0, 0.0),
            ],
        )
        .expect("valid levels");
        assert_eq!(
            format!("{:?}", &fine as &dyn VerticalProfile),
            "dyn VerticalProfile { surface_km: 0.3125, top_km: 29.987654321, .. }"
        );

        let counted = Arc::new(CountedReads::new());
        for (name, got) in [
            (
                "dyn",
                format!("{:?}", Arc::clone(&counted) as Arc<dyn VerticalProfile>),
            ),
            (
                "dyn + Send",
                format!(
                    "{:?}",
                    Arc::clone(&counted) as Arc<dyn VerticalProfile + Send>
                ),
            ),
            (
                "dyn + Sync",
                format!(
                    "{:?}",
                    Arc::clone(&counted) as Arc<dyn VerticalProfile + Sync>
                ),
            ),
            (
                "dyn + Send + Sync",
                format!(
                    "{:?}",
                    Arc::clone(&counted) as Arc<dyn VerticalProfile + Send + Sync>
                ),
            ),
        ] {
            assert_eq!(got, RAISED_TABLE_DEBUG, "{name}");
        }
        assert_eq!(counted.reads(), 0, "formatting read the profile");
    }

    /// Compiles only if each of the two trait objects is `Debug` in its four
    /// forms (bare, `+ Send`, `+ Sync`, `+ Send + Sync`) at the lifetime
    /// `'a`, whichever it is.  A trait object that also names another auto
    /// trait, `+ Unpin` say, is a further type, which these impls leave out.
    fn four_forms_of_each_trait_object_are_debug<'a>(_: &'a ()) {
        fn is_debug<T: fmt::Debug + ?Sized>() {}
        is_debug::<dyn VerticalProfile + 'a>();
        is_debug::<dyn VerticalProfile + Send + 'a>();
        is_debug::<dyn VerticalProfile + Sync + 'a>();
        is_debug::<dyn VerticalProfile + Send + Sync + 'a>();
        is_debug::<dyn RfAtmosphereProvider + 'a>();
        is_debug::<dyn RfAtmosphereProvider + Send + 'a>();
        is_debug::<dyn RfAtmosphereProvider + Sync + 'a>();
        is_debug::<dyn RfAtmosphereProvider + Send + Sync + 'a>();
    }

    /// `TransparentAtmosphere` behind a counter of the calls to
    /// `one_way_loss`.
    struct CountedCalls(std::sync::atomic::AtomicUsize);

    impl CountedCalls {
        fn calls(&self) -> usize {
            self.0.load(std::sync::atomic::Ordering::Relaxed)
        }
    }

    impl RfAtmosphereProvider for CountedCalls {
        fn one_way_loss(
            &self,
            frequency: Frequency,
            observer_alt_m: f64,
            target_alt_m: f64,
            slant_range_m: f64,
            conditions: &AtmosphericConditions,
        ) -> Option<Decibel> {
            self.0.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            TransparentAtmosphere.one_way_loss(
                frequency,
                observer_alt_m,
                target_alt_m,
                slant_range_m,
                conditions,
            )
        }
    }

    /// A struct that derives `Debug` and holds trait objects of both traits,
    /// in an `Arc` and in a `Box`, bare and with `Send + Sync` or `Send`,
    /// formats each profile as its ground and top and each provider as
    /// `dyn RfAtmosphereProvider { .. }`, as does each of the four forms of the
    /// provider's trait object on its own, and formatting calls no
    /// `one_way_loss`.  The four forms of each of the two trait objects are
    /// `Debug` at a lifetime other than `'static` too.
    ///
    /// **Why:** the derive compiles only if each field's trait object has an
    /// impl, and `four_forms_of_each_trait_object_are_debug` only if all eight
    /// forms have one at any lifetime: an impl left out, or one written for
    /// `dyn Trait + 'static` alone, which a trait object that borrows its
    /// profile or model does not meet, stops the test module from compiling.
    /// The strings pin that each field formats as its own trait object and not
    /// as another field's, and that no form of the provider's prints
    /// differently.  The count fails a `Debug` that ran the model, to show a
    /// sample loss say, which behind a caching model would also store an entry
    /// each time the handle is formatted.
    #[test]
    fn struct_holding_profile_and_provider_handles_derives_debug() {
        #[derive(Debug)]
        #[allow(dead_code)] // read only through `Debug`
        struct Link {
            profile: Arc<dyn VerticalProfile>,
            reference: Box<dyn VerticalProfile + Send>,
            provider: Arc<dyn RfAtmosphereProvider + Send + Sync>,
            fallback: Box<dyn RfAtmosphereProvider>,
        }

        four_forms_of_each_trait_object_are_debug(&());
        let counted = Arc::new(CountedCalls(std::sync::atomic::AtomicUsize::new(0)));
        for (name, got) in [
            (
                "dyn",
                format!(
                    "{:?}",
                    Arc::clone(&counted) as Arc<dyn RfAtmosphereProvider>
                ),
            ),
            (
                "dyn + Send",
                format!(
                    "{:?}",
                    Arc::clone(&counted) as Arc<dyn RfAtmosphereProvider + Send>
                ),
            ),
            (
                "dyn + Sync",
                format!(
                    "{:?}",
                    Arc::clone(&counted) as Arc<dyn RfAtmosphereProvider + Sync>
                ),
            ),
            (
                "dyn + Send + Sync",
                format!(
                    "{:?}",
                    Arc::clone(&counted) as Arc<dyn RfAtmosphereProvider + Send + Sync>
                ),
            ),
        ] {
            assert_eq!(got, "dyn RfAtmosphereProvider { .. }", "{name}");
        }

        let link = Link {
            profile: Arc::new(raised_table()),
            reference: Box::new(crate::p835::ReferenceAtmosphere::global()),
            provider: Arc::clone(&counted) as Arc<dyn RfAtmosphereProvider + Send + Sync>,
            fallback: Box::new(crate::p676::ClearAirAtmosphere::with_oxygen_equivalent_height(5.0)),
        };
        assert_eq!(
            format!("{link:?}"),
            format!(
                "Link {{ profile: {RAISED_TABLE_DEBUG}, \
                 reference: dyn VerticalProfile {{ surface_km: 0.0, top_km: 100.0, .. }}, \
                 provider: dyn RfAtmosphereProvider {{ .. }}, \
                 fallback: dyn RfAtmosphereProvider {{ .. }} }}"
            )
        );
        assert_eq!(counted.calls(), 0, "formatting ran the model");
    }

    /// `LayeredAtmosphere` over an `Arc<dyn VerticalProfile>` and over a
    /// `Box<dyn VerticalProfile + '_>` that holds a reference to a local table,
    /// `CachingLayeredAtmosphere` over an `Arc<dyn VerticalProfile>`, and a
    /// `RainAtmosphere` around an `Arc<dyn RfAtmosphereProvider>` are `Debug`,
    /// and show the trait object in their profile or inner field.  Formatting
    /// the cached model reads its profile no further.
    ///
    /// **Why:** each model's `Debug` asks its type parameter for `Debug`, so
    /// without the impls for the trait objects none of the four would
    /// compile, and without an impl at every lifetime the one over the
    /// borrowing trait object, whose lifetime is the local table's, would not.
    /// The strings pin that the models pass the trait object's form on
    /// as their field; the count fails if formatting the cached model, which
    /// took what it needs from its profile when it was built, calls `at` or
    /// `breakpoints_km` once more.
    #[test]
    fn layered_and_rain_models_over_trait_objects_are_debug() {
        use crate::p676::{CachingLayeredAtmosphere, LayeredAtmosphere};

        let shared: Arc<dyn VerticalProfile> = Arc::new(raised_table());
        assert_eq!(
            format!("{:?}", LayeredAtmosphere::new(Arc::clone(&shared))),
            format!("LayeredAtmosphere {{ profile: {RAISED_TABLE_DEBUG} }}")
        );

        let table = raised_table();
        let borrowing: Box<dyn VerticalProfile + '_> = Box::new(&table);
        assert_eq!(
            format!("{:?}", LayeredAtmosphere::new(borrowing)),
            format!("LayeredAtmosphere {{ profile: {RAISED_TABLE_DEBUG} }}")
        );

        let counted = Arc::new(CountedReads::new());
        let cached =
            CachingLayeredAtmosphere::new(Arc::clone(&counted) as Arc<dyn VerticalProfile>);
        let reads_when_built = counted.reads();
        assert!(
            reads_when_built > 0,
            "the cached model reads its profile once"
        );
        assert_eq!(
            format!("{cached:?}"),
            format!(
                "CachingLayeredAtmosphere {{ profile: {RAISED_TABLE_DEBUG}, len: 0, \
                 max_entries: 64, .. }}"
            )
        );
        assert_eq!(
            counted.reads(),
            reads_when_built,
            "formatting read the profile"
        );

        let inner: Arc<dyn RfAtmosphereProvider> = Arc::new(TransparentAtmosphere);
        let wet = crate::p838::RainAtmosphere {
            inner,
            rain_height_km: 3.0,
            polarisation: crate::polarisation::Polarisation::Horizontal,
        };
        assert_eq!(
            format!("{wet:?}"),
            "RainAtmosphere { inner: dyn RfAtmosphereProvider { .. }, rain_height_km: 3.0, \
             polarisation: Horizontal }"
        );
    }
}
