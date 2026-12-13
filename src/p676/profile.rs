//! ITU-R P.676-13 Annex 1 § 5: a vertical profile given as a table of levels.
//!
//! [`TabulatedProfile`] holds the caller's levels and reads them at any height
//! by the rules of § 5, item 6, for the layered slant path of Annex 1 § 2.2
//! ([`LayeredAtmosphere`](super::LayeredAtmosphere) and
//! [`CachingLayeredAtmosphere`](super::CachingLayeredAtmosphere)).  Its docs
//! give the source, this crate's choices, and what the listing of every level
//! as a breakpoint costs and buys.

use std::fmt;

use super::layered::MAX_TOP_KM;
use crate::atmosphere::{ProfilePoint, VerticalProfile};

/// Validation error from [`TabulatedProfile::new`], naming the rule broken
/// and, for a rule about one level, the index of that level (0 for the
/// lowest).
///
/// Later releases may add variants, and fields to a variant: the enum and each
/// of its variants, all of which have fields, are `#[non_exhaustive]`.
/// Outside this crate, a `match` on it therefore needs a wildcard arm, and a
/// pattern for a variant ends in `..`, as below; a variant can be matched
/// there but not built.
///
/// ```
/// use itu_rf::atmosphere::ProfilePoint;
/// use itu_rf::p676::{TabulatedProfile, TabulatedProfileError};
///
/// // Heights in metres by mistake: 1 500 km lies above the highest top the
/// // layered models read.
/// let level = ProfilePoint::new(288.0, 1_000.0, 5.0);
/// match TabulatedProfile::new(vec![0.0, 1_500.0], vec![level, level]) {
///     Err(TabulatedProfileError::Height { index, .. }) => assert_eq!(index, 1),
///     Err(other) => panic!("another error: {other}"),
///     Ok(_) => panic!("a level at 1 500 km accepted"),
/// }
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum TabulatedProfileError {
    /// `heights_km` and `points` differ in length.
    #[non_exhaustive]
    LengthMismatch {
        /// Length of `heights_km`.
        heights: usize,
        /// Length of `points`.
        points: usize,
    },
    /// Fewer than 2 levels: a table needs one interval at least.
    #[non_exhaustive]
    TooFewLevels {
        /// Number of levels supplied.
        len: usize,
    },
    /// The level's height is NaN, below 0 km or above 1 000 km, the highest
    /// top the layered models read.
    #[non_exhaustive]
    Height {
        /// Index of the level.
        index: usize,
    },
    /// The level's height is not above that of the level before it.
    #[non_exhaustive]
    NotIncreasing {
        /// Index of the level.
        index: usize,
    },
    /// The level's temperature is NaN, infinite, or not above 0 K.
    #[non_exhaustive]
    Temperature {
        /// Index of the level.
        index: usize,
    },
    /// The level's pressure is NaN, infinite, or not above 0 hPa.
    #[non_exhaustive]
    Pressure {
        /// Index of the level.
        index: usize,
    },
    /// The level's water-vapour density is NaN, infinite or below 0 g/m³.
    #[non_exhaustive]
    WaterVapourDensity {
        /// Index of the level.
        index: usize,
    },
    /// The water-vapour pressure e = ρT / 216.7 reaches the total pressure at
    /// the level, or somewhere between it and the level below, so that the
    /// dry-air pressure P − e would not stay above 0.
    #[non_exhaustive]
    VapourPressure {
        /// Index of the level.
        index: usize,
    },
}

impl fmt::Display for TabulatedProfileError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::LengthMismatch { heights, points } => write!(
                f,
                "{heights} heights and {points} points: a level needs one of each"
            ),
            Self::TooFewLevels { len } => {
                write!(f, "{len} levels: a table needs at least 2")
            }
            Self::Height { index } => write!(
                f,
                "the height of level {index} must lie from 0 km to 1 000 km"
            ),
            Self::NotIncreasing { index } => write!(
                f,
                "the height of level {index} must be above that of the level before it"
            ),
            Self::Temperature { index } => write!(
                f,
                "the temperature of level {index} must be finite and above 0 K"
            ),
            Self::Pressure { index } => write!(
                f,
                "the pressure of level {index} must be finite and above 0 hPa"
            ),
            Self::WaterVapourDensity { index } => write!(
                f,
                "the water-vapour density of level {index} must be finite and at least 0 g/m³"
            ),
            Self::VapourPressure { index } => write!(
                f,
                "the water-vapour pressure reaches the total pressure at level {index} \
                 or between it and the level below"
            ),
        }
    }
}

impl std::error::Error for TabulatedProfileError {}

/// Pins `#[non_exhaustive]` on `TabulatedProfileError` and on each of its
/// variants from outside the crate, where doctests are compiled and the
/// attribute binds.  The first `compile_fail` block differs from the compiling
/// block before it only in the wildcard arm it leaves out, so it fails for that
/// reason alone: without the attribute on the enum the `match` would be
/// exhaustive and the block would compile.
///
/// Every variant has fields.  The second compiling block binds all of them,
/// each pattern ending in `..`, and each `compile_fail` block after it drops
/// the `..` from one pattern and changes nothing else: without the attribute
/// on that variant, a pattern naming all its fields would need no `..`, and the
/// block would compile.  Not part of the public surface.
///
/// Rustdoc checks the error code after `compile_fail` only on a nightly
/// toolchain; on stable a block passes whatever error stops it.  So each
/// block differs from its compiling twin in one place only, and
/// `cargo +nightly test --doc --all-features NonExhaustivePins` also checks
/// the codes.
///
/// ```
/// use itu_rf::p676::TabulatedProfileError as E;
///
/// fn rule(error: E) -> u8 {
///     match error {
///         E::LengthMismatch { .. } => 0,
///         E::TooFewLevels { .. } => 1,
///         E::Height { .. } => 2,
///         E::NotIncreasing { .. } => 3,
///         E::Temperature { .. } => 4,
///         E::Pressure { .. } => 5,
///         E::WaterVapourDensity { .. } => 6,
///         E::VapourPressure { .. } => 7,
///         _ => 8,
///     }
/// }
/// ```
///
/// ```compile_fail,E0004
/// use itu_rf::p676::TabulatedProfileError as E;
///
/// fn rule(error: E) -> u8 {
///     match error {
///         E::LengthMismatch { .. } => 0,
///         E::TooFewLevels { .. } => 1,
///         E::Height { .. } => 2,
///         E::NotIncreasing { .. } => 3,
///         E::Temperature { .. } => 4,
///         E::Pressure { .. } => 5,
///         E::WaterVapourDensity { .. } => 6,
///         E::VapourPressure { .. } => 7,
///     }
/// }
/// ```
///
/// ```
/// use itu_rf::p676::TabulatedProfileError as E;
///
/// fn field(error: E) -> usize {
///     match error {
///         E::LengthMismatch { heights, points, .. } => heights.max(points),
///         E::TooFewLevels { len, .. } => len,
///         E::Height { index, .. } => index,
///         E::NotIncreasing { index, .. } => index,
///         E::Temperature { index, .. } => index,
///         E::Pressure { index, .. } => index,
///         E::WaterVapourDensity { index, .. } => index,
///         E::VapourPressure { index, .. } => index,
///         _ => 0,
///     }
/// }
/// ```
///
/// ```compile_fail,E0638
/// use itu_rf::p676::TabulatedProfileError as E;
///
/// fn field(error: E) -> usize {
///     match error {
///         E::LengthMismatch { heights, points } => heights.max(points),
///         E::TooFewLevels { len, .. } => len,
///         E::Height { index, .. } => index,
///         E::NotIncreasing { index, .. } => index,
///         E::Temperature { index, .. } => index,
///         E::Pressure { index, .. } => index,
///         E::WaterVapourDensity { index, .. } => index,
///         E::VapourPressure { index, .. } => index,
///         _ => 0,
///     }
/// }
/// ```
///
/// ```compile_fail,E0638
/// use itu_rf::p676::TabulatedProfileError as E;
///
/// fn field(error: E) -> usize {
///     match error {
///         E::LengthMismatch { heights, points, .. } => heights.max(points),
///         E::TooFewLevels { len } => len,
///         E::Height { index, .. } => index,
///         E::NotIncreasing { index, .. } => index,
///         E::Temperature { index, .. } => index,
///         E::Pressure { index, .. } => index,
///         E::WaterVapourDensity { index, .. } => index,
///         E::VapourPressure { index, .. } => index,
///         _ => 0,
///     }
/// }
/// ```
///
/// ```compile_fail,E0638
/// use itu_rf::p676::TabulatedProfileError as E;
///
/// fn field(error: E) -> usize {
///     match error {
///         E::LengthMismatch { heights, points, .. } => heights.max(points),
///         E::TooFewLevels { len, .. } => len,
///         E::Height { index } => index,
///         E::NotIncreasing { index, .. } => index,
///         E::Temperature { index, .. } => index,
///         E::Pressure { index, .. } => index,
///         E::WaterVapourDensity { index, .. } => index,
///         E::VapourPressure { index, .. } => index,
///         _ => 0,
///     }
/// }
/// ```
///
/// ```compile_fail,E0638
/// use itu_rf::p676::TabulatedProfileError as E;
///
/// fn field(error: E) -> usize {
///     match error {
///         E::LengthMismatch { heights, points, .. } => heights.max(points),
///         E::TooFewLevels { len, .. } => len,
///         E::Height { index, .. } => index,
///         E::NotIncreasing { index } => index,
///         E::Temperature { index, .. } => index,
///         E::Pressure { index, .. } => index,
///         E::WaterVapourDensity { index, .. } => index,
///         E::VapourPressure { index, .. } => index,
///         _ => 0,
///     }
/// }
/// ```
///
/// ```compile_fail,E0638
/// use itu_rf::p676::TabulatedProfileError as E;
///
/// fn field(error: E) -> usize {
///     match error {
///         E::LengthMismatch { heights, points, .. } => heights.max(points),
///         E::TooFewLevels { len, .. } => len,
///         E::Height { index, .. } => index,
///         E::NotIncreasing { index, .. } => index,
///         E::Temperature { index } => index,
///         E::Pressure { index, .. } => index,
///         E::WaterVapourDensity { index, .. } => index,
///         E::VapourPressure { index, .. } => index,
///         _ => 0,
///     }
/// }
/// ```
///
/// ```compile_fail,E0638
/// use itu_rf::p676::TabulatedProfileError as E;
///
/// fn field(error: E) -> usize {
///     match error {
///         E::LengthMismatch { heights, points, .. } => heights.max(points),
///         E::TooFewLevels { len, .. } => len,
///         E::Height { index, .. } => index,
///         E::NotIncreasing { index, .. } => index,
///         E::Temperature { index, .. } => index,
///         E::Pressure { index } => index,
///         E::WaterVapourDensity { index, .. } => index,
///         E::VapourPressure { index, .. } => index,
///         _ => 0,
///     }
/// }
/// ```
///
/// ```compile_fail,E0638
/// use itu_rf::p676::TabulatedProfileError as E;
///
/// fn field(error: E) -> usize {
///     match error {
///         E::LengthMismatch { heights, points, .. } => heights.max(points),
///         E::TooFewLevels { len, .. } => len,
///         E::Height { index, .. } => index,
///         E::NotIncreasing { index, .. } => index,
///         E::Temperature { index, .. } => index,
///         E::Pressure { index, .. } => index,
///         E::WaterVapourDensity { index } => index,
///         E::VapourPressure { index, .. } => index,
///         _ => 0,
///     }
/// }
/// ```
///
/// ```compile_fail,E0638
/// use itu_rf::p676::TabulatedProfileError as E;
///
/// fn field(error: E) -> usize {
///     match error {
///         E::LengthMismatch { heights, points, .. } => heights.max(points),
///         E::TooFewLevels { len, .. } => len,
///         E::Height { index, .. } => index,
///         E::NotIncreasing { index, .. } => index,
///         E::Temperature { index, .. } => index,
///         E::Pressure { index, .. } => index,
///         E::WaterVapourDensity { index, .. } => index,
///         E::VapourPressure { index } => index,
///         _ => 0,
///     }
/// }
/// ```
#[cfg(doctest)]
struct NonExhaustivePins;

/// How the water-vapour density runs across an interval between two levels.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Vapour {
    /// Both ends above 0: ln ρ linear in height (item 6 c), with this
    /// ln(ρ_upper / ρ_lower).
    Logarithmic(f64),
    /// One end at 0: ρ linear in height, this crate's rule.
    Linear,
    /// Both ends at 0: no water vapour.
    Dry,
}

/// One interval between two levels: the two levels and how the quantities
/// run across it.
#[derive(Debug, Clone, Copy)]
struct Interval<'a> {
    lower: (f64, &'a ProfilePoint),
    upper: (f64, &'a ProfilePoint),
    /// ln(P_upper / P_lower).
    ln_pressure_ratio: f64,
    vapour: Vapour,
}

impl<'a> Interval<'a> {
    fn new(lower: (f64, &'a ProfilePoint), upper: (f64, &'a ProfilePoint)) -> Self {
        let (a, b) = (lower.1, upper.1);
        let vapour = match (
            a.water_vapour_density_g_m3 > 0.0,
            b.water_vapour_density_g_m3 > 0.0,
        ) {
            (true, true) => Vapour::Logarithmic(ln_ratio(
                b.water_vapour_density_g_m3,
                a.water_vapour_density_g_m3,
            )),
            (false, false) => Vapour::Dry,
            _ => Vapour::Linear,
        };
        Self {
            lower,
            upper,
            ln_pressure_ratio: ln_ratio(b.pressure_hpa, a.pressure_hpa),
            vapour,
        }
    }

    /// The state at `height_km`, between the two levels: T linear, ln P
    /// linear and ln ρ linear in height (ρ linear, or 0, where an end has
    /// none), each written from the nearer of the two levels, so that the
    /// state next to a level is that level's to its last digits.
    fn point(&self, height_km: f64) -> ProfilePoint {
        let ((h_a, a), (h_b, b)) = (self.lower, self.upper);
        let width = h_b - h_a;
        // The share of the interval from the anchor: negative from the upper
        // level down.
        let (anchor, share) = if height_km - h_a <= h_b - height_km {
            (a, (height_km - h_a) / width)
        } else {
            (b, (height_km - h_b) / width)
        };
        let water_vapour_density_g_m3 = match self.vapour {
            Vapour::Logarithmic(ln_ratio) => {
                anchor.water_vapour_density_g_m3 * (share * ln_ratio).exp()
            }
            Vapour::Linear => {
                anchor.water_vapour_density_g_m3
                    + share * (b.water_vapour_density_g_m3 - a.water_vapour_density_g_m3)
            }
            Vapour::Dry => 0.0,
        };
        ProfilePoint {
            temperature_k: anchor.temperature_k + share * (b.temperature_k - a.temperature_k),
            pressure_hpa: anchor.pressure_hpa * (share * self.ln_pressure_ratio).exp(),
            water_vapour_density_g_m3,
        }
    }

    /// Whether the water-vapour pressure stays below the total pressure from
    /// `from_km` to `to_km` by these relations.  Across that span ρ, T and P
    /// each lie between their values at its ends, which bound e/P; where the
    /// bound does not settle it, e/P, which is log-concave in height (ln P
    /// linear, ln T concave, and ln ρ linear or the logarithm of a linear ρ)
    /// and so has one peak, is maximised by a golden-section search.
    fn keeps_dry_air(&self, from_km: f64, to_km: f64) -> bool {
        let share = |at: &ProfilePoint| at.vapour_pressure_hpa() / at.pressure_hpa;
        let (low, high) = (self.point(from_km), self.point(to_km));
        let bound = low
            .water_vapour_density_g_m3
            .max(high.water_vapour_density_g_m3)
            * low.temperature_k.max(high.temperature_k)
            / VAPOUR_CONSTANT
            / low.pressure_hpa.min(high.pressure_hpa);
        if bound < 1.0 {
            return true;
        }
        let at = |h: f64| share(&self.point(h));
        let (mut a, mut b) = (from_km, to_km);
        let (mut x_lo, mut x_hi) = (a + GOLDEN_SHARE * (b - a), b - GOLDEN_SHARE * (b - a));
        let (mut s_lo, mut s_hi) = (at(x_lo), at(x_hi));
        let mut peak = share(&low).max(share(&high)).max(s_lo).max(s_hi);
        for _ in 0..GOLDEN_STEPS {
            if s_lo >= s_hi {
                // The peak lies below `x_hi`.
                b = x_hi;
                (x_hi, s_hi) = (x_lo, s_lo);
                x_lo = a + GOLDEN_SHARE * (b - a);
                s_lo = at(x_lo);
                peak = peak.max(s_lo);
            } else {
                // The peak lies above `x_lo`.
                a = x_lo;
                (x_lo, s_lo) = (x_hi, s_hi);
                x_hi = b - GOLDEN_SHARE * (b - a);
                s_hi = at(x_hi);
                peak = peak.max(s_hi);
            }
        }
        peak < 1.0
    }
}

/// ln(b / a) for two finite values above 0, from the two logarithms where
/// the ratio itself is not a normal `f64` (it overflows, or falls to a
/// subnormal or to 0), so that the result stays finite for any two such
/// values.
fn ln_ratio(b: f64, a: f64) -> f64 {
    let ratio = b / a;
    if ratio.is_normal() {
        ratio.ln()
    } else {
        b.ln() - a.ln()
    }
}

/// The constant of ITU-R P.676-13 Annex 1 § 1 eq. 4, e = ρT / 216.7, which
/// [`ProfilePoint::vapour_pressure_hpa`] evaluates.
const VAPOUR_CONSTANT: f64 = 216.7;

/// 1 − 1/φ, φ the golden ratio: the share of a bracket from either end at
/// which a golden-section search places its trial points.
const GOLDEN_SHARE: f64 = 0.381_966_011_250_105_1;

/// The steps of the golden-section search for the peak of e/P over an
/// interval: 0.618⁸⁰, about 2 × 10⁻¹⁷, of the interval is left.
const GOLDEN_STEPS: u32 = 80;

/// A vertical profile known at a set of heights, its levels, and read between
/// them by the rules of ITU-R P.676-13 Annex 1 § 5, item 6: a table of heights
/// and, at each, the temperature, the total pressure and the water-vapour
/// density, as a [`ProfilePoint`] holds them, for
/// [`LayeredAtmosphere`](super::LayeredAtmosphere) and
/// [`CachingLayeredAtmosphere`](super::CachingLayeredAtmosphere).
///
/// ```
/// use itu_rf::atmosphere::{ProfilePoint, VerticalProfile};
/// use itu_rf::p676::{LayeredAtmosphere, TabulatedProfile};
/// use itu_rf::units::{Frequency, gigahertz};
///
/// // A sounding from a station at 0.3 km, up to 30 km.
/// let sounding = TabulatedProfile::new(
///     vec![0.3, 1.0, 2.0, 5.0, 10.0, 20.0, 30.0],
///     vec![
///         ProfilePoint::new(290.0, 980.0, 11.0),
///         ProfilePoint::new(286.0, 900.0, 8.5),
///         ProfilePoint::new(280.0, 795.0, 5.5),
///         ProfilePoint::new(262.0, 540.0, 1.6),
///         ProfilePoint::new(228.0, 265.0, 0.1),
///         ProfilePoint::new(217.0, 55.0, 0.0),
///         ProfilePoint::new(227.0, 12.0, 0.0),
///     ],
/// )?;
/// // Between two levels the pressure falls exponentially and the temperature
/// // linearly...
/// let at_1_5 = sounding.at(1.5).expect("inside the table");
/// assert!((at_1_5.pressure_hpa - (900.0_f64 * 795.0).sqrt()).abs() < 1e-9);
/// assert!((at_1_5.temperature_k - 283.0).abs() < 1e-12);
/// // ...the lowest level is the ground, below which there is nothing, as
/// // there is nothing above the highest level.
/// assert_eq!(sounding.surface_km(), 0.3);
/// assert_eq!(sounding.at(0.2), None);
/// assert_eq!(sounding.at(30.5), None);
///
/// let atmosphere = LayeredAtmosphere::new(sounding);
/// let f = Frequency::new::<gigahertz>(22.235);
/// let path = atmosphere.earth_space(f, 300.0, 10.0).expect("a path to the top");
/// assert!(path.attenuation.value() > 0.0);
/// # Ok::<(), itu_rf::p676::TabulatedProfileError>(())
/// ```
///
/// Both layered models can read one table without a copy: pass each a
/// reference to it, or an [`Arc`](std::sync::Arc) of it (see
/// [`VerticalProfile`]).
///
/// # The source
///
/// Annex 1 § 5, on slant-path attenuation from vertical profiles, adapts the
/// method of § 2.2 to an atmosphere known only at a set of heights.  It was
/// written for the profiles in Annex 3 of the Recommendation on reference
/// atmospheres, which it cites without a revision (in ITU-R P.835-7, the
/// edition this crate implements, Annex 3 holds such profiles as separately
/// distributed maps, which this crate does not ship).  This type applies its
/// rules:
///
/// - **Items 1 and 2.**  The layered model derives the water-vapour pressure
///   from ρ by Annex 1 § 1 eq. 4, e = ρT / 216.7, and takes the total pressure
///   less e as the dry pressure, wherever it reads a profile, this one
///   included.
/// - **Item 5.**  The sum runs from the height of the Earth's surface above
///   mean sea level to the highest height in the data.  The lowest level is
///   that surface, [`surface_km`](VerticalProfile::surface_km), and the
///   highest the top, [`top_km`](VerticalProfile::top_km); below the one and
///   above the other [`at`](VerticalProfile::at) gives `None` (see *The
///   ground* and *Above the top*, below).  A table that stops short of the
///   upper atmosphere leaves out what lies above it.
/// - **Item 6.**  Between two levels the pressure is interpolated with its
///   logarithm linear in height (a), the temperature linear in height (b) and
///   the water-vapour density with its logarithm linear in height (c).  At a
///   level [`at`](VerticalProfile::at) gives the level as given, bit for bit.
///   Item 6 interpolates onto the layers of eq. 14; this type reads the table
///   at any height, and the layered model reads it wherever its method needs a
///   state, on those layers in its layer sum and at the nodes of its integral
///   (this crate's choice).
///
/// Items 3, 4, 7 and 8 concern the layer sum of eq. 13 on the layers of
/// eq. 14, where to find the height of the ground above mean sea level when
/// local data do not give it, the apparent elevation angle, and the
/// interpolation between the grid points of the Annex 3 maps of the
/// attenuations computed at each; this type takes none of them.  The layered
/// model reads this type's lowest level as the Earth's surface: its layers of
/// eq. 14 start from it, a ray that would pass beneath it has no path, and an
/// endpoint lower down is placed on it; its docs say how it handles the layers
/// and the elevation.
///
/// # This crate's choices
///
/// None of these is printed in P.676-13:
///
/// - **Any table.**  § 5 states its rules for the profiles of Annex 3; this
///   type applies them to any caller's levels, such as a radiosonde sounding or
///   the output of a weather model.
/// - **Above the top.**  The layered model takes the air above the highest
///   level as empty: n = 1 and no absorption.  § 2.2.3 takes n = 1 above
///   100 km, where n − 1 is negligible; a table whose top lies lower ends in a
///   step down of n·r by (n − 1)·r at the top, 26 m for the table of the
///   example above, whose top at 30 km has N = 4.1.  A ray that reaches such a
///   top within about √(2(n − 1)) rad of level (0.16° there) cannot go on above
///   it in this model: [`slant_path`](super::LayeredAtmosphere::slant_path) to
///   an endpoint above the top gives `None` for it, while
///   [`earth_space`](super::LayeredAtmosphere::earth_space), whose path ends at
///   the top, still gives it.  A table extended to 100 km, with the levels of a
///   reference atmosphere above the sounding, say, has neither the step nor the
///   gap.
/// - **The ground.**  Item 6 extrapolates the levels to the surface of the
///   Earth where that is required.  This type takes its lowest level as that
///   surface, whatever its height (its choice), so it never is, and it does not
///   extrapolate: below the lowest level there is no state.  A sounding
///   released from a station starts at the station, which is the ground there,
///   and the layered model then takes the heights below it as the Earth itself.
///   Continuing the lowest interval down would carry the slopes of the two
///   lowest levels over the whole height below them, the height over the
///   interval's width times over: from a station at 1.5 km whose two lowest
///   levels lie 5 m apart, 300 times, so that a density 10 % lower at the upper
///   level would grow some 5 × 10¹³-fold by 0 km.  A caller whose ground lies
///   lower than the lowest level, or who wants the air below it read in some
///   way, adds a level at the ground's height with the state chosen there.
///   Every level lies from 0 km, mean sea level, to 1 000 km, the highest top
///   the layered models read: a profile whose surface lies below mean sea level
///   (a depression, or a gridded orography that dips below the sea) drops the
///   levels below 0 km, or starts at 0 km, and a table whose heights were given
///   in metres is refused rather than read as reaching thousands of kilometres
///   up.
/// - **Levels without water vapour.**  The logarithm of ρ = 0 has no value, so
///   item 6 c cannot hold across an interval with a dry end.  Across an
///   interval with one dry end ρ runs linearly in height; across one with two
///   there is no water vapour.  So ρ stays between its values at the two
///   levels, never negative, and continuous in height: a step would make n·r
///   step, which the layered model treats as a duct of no thickness, and a
///   density put to 0 across the whole interval, or kept at its moist value up
///   to the dry level, would add or remove water vapour the table does not
///   show.
/// - **Validation.**  See [`new`](Self::new): the levels are checked, never
///   clamped or sorted.
/// - **Breakpoints.**  Every level strictly between the lowest and the highest
///   is a height where the interpolation changes slope, and
///   [`breakpoints_km`](VerticalProfile::breakpoints_km) lists them all, so
///   that the layered model's integration panels end at each (see below).  The
///   lowest and the highest levels end the profile, as its ground and its
///   top, and are not listed.
///
/// # Breakpoints: accuracy against cost
///
/// A Gauss–Legendre panel across a change of slope loses most of its
/// accuracy, which is why the layered model puts a panel edge at every height
/// a profile lists; each listed height inside a leg costs it one more panel,
/// 8 more evaluations of the line sums.  This crate measured three listings
/// on tables sampled from the ITU-R P.835-7 global reference atmosphere at
/// 32, 100, 1 000 and 5 000 levels from 0 to 100 km, spaced more closely
/// near the ground (the lowest two 530 m, 160 m, 16 m and 3 m apart),
/// against the same table integrated on panels of 0.25 km with 16 nodes and
/// every level listed: every level listed; none; and those whose change of
/// slope, of n·r relative to its slope or of the logarithms of T, P − e and
/// e weighted as strongly as γ can depend on them, times the fixed panel of
/// the integral at their height, exceeds a tolerance τ.  The attenuation is
/// the largest gap over 13 paths (from the surface, 5 km and 20 km to the
/// top at 0.3° to 90°, short spans at 0° to 1°, dips from 2, 10 and 12 km)
/// at 22.235, 60 and 183.31 GHz; the far end is that of `between`'s ray
/// traced by the finer rule, from the endpoint, over five links (level at
/// 50 m, 2, 10 and 12 km over 30 to 300 km, and from the surface to 3 km
/// over 50 km), which includes the solver's own 1 mm; the time is one
/// `slant_path` from the surface to the top at 1° and 22.235 GHz, on one
/// core:
///
/// | Levels | Listed | Line sums, surface to top | Time | Attenuation off by | Far end off by |
/// |---|---|---|---|---|---|
/// | 32 | all 30 | 320 | 0.9 ms | 1.6 × 10⁻¹³ | < 1 mm |
/// | 32 | none | 1 456 | 4.0 ms | 2.4 × 10⁻⁴ | 92 mm |
/// | 100 | all 98 | 824 | 2.3 ms | 2.3 × 10⁻¹³ | < 1 mm |
/// | 100 | none | 1 264 | 4.3 ms | 3.8 × 10⁻⁴ | 422 mm |
/// | 100 | 78 (τ = 10⁻³) | 1 016 | 2.9 ms | 3.8 × 10⁻⁷ | < 1 mm |
/// | 1 000 | all 998 | 7 992 | 22 ms | 4.7 × 10⁻¹³ | < 1 mm |
/// | 1 000 | none | 656 | 2.1 ms | 3.2 × 10⁻⁴ | 165 mm |
/// | 1 000 | 770 (τ = 10⁻⁴) | 6 592 | 25 ms | 9.2 × 10⁻⁹ | < 1 mm |
/// | 1 000 | 530 (τ = 10⁻³) | 4 688 | 17 ms | 3.3 × 10⁻⁷ | 81 mm |
/// | 5 000 | all 4 998 | 39 992 | 116 ms | 1.4 × 10⁻¹² | < 1 mm |
/// | 5 000 | none | 408 | 1.3 ms | 4.2 × 10⁻⁴ | 98 mm |
/// | 5 000 | 3 283 (τ = 10⁻⁴) | 26 456 | 85 ms | 8.9 × 10⁻⁸ | 15 mm |
/// | 5 000 | 834 (τ = 10⁻³) | 6 920 | 23 ms | 8.9 × 10⁻⁸ | 32 mm |
///
/// Listing every level keeps the integral as accurate on a table as on the
/// profiles of P.835-7 (about 10⁻¹² against a finer rule).  Leaving the
/// levels out moves the attenuation by some 10⁻⁴ and the far end of the
/// rays of `between` by tens to hundreds of millimetres, and on the coarser
/// tables it even costs more: the layered model then meets each change of
/// slope inside a panel, and reads many of them as layers of strong
/// gradient (bends), whose graded panels outnumber the levels.  A tolerance
/// that keeps the far end within the solver's millimetre saves less than a
/// fifth of the line sums on these smooth tables, one that saves a third
/// already puts it 15 mm off, and leaving out a fifth of 100 levels costs
/// more line sums, not fewer, where the levels left out read as bends.  On a
/// sounding with measurement noise it saves nothing: on the 100- and
/// 1 000-level tables with ±0.3 K, ±5 % of ρ and ±0.02 % of P added at each
/// level, both tolerances list every level, and with none listed the
/// 1 000-level one puts the far end 18.6 m off and the attenuation
/// 4.5 × 10⁻³.  So every level is listed.  A call's cost then grows with the
/// size of the table, not only with the levels its path crosses: each call
/// reads the profile at every level from the surface up to the upper end of
/// its path, and goes through the whole list of levels.  This crate timed a
/// `slant_path` from 90 to 90.2 km at 45° at 0.035 ms through 32 levels,
/// 0.49 ms through 1 000 and 2.6 ms through 5 000 (a warm call of
/// [`CachingLayeredAtmosphere`](super::CachingLayeredAtmosphere) 8 µs,
/// 0.18 ms and 1.1 ms), and one from the surface to 0.5 km at 0.07, 0.72 and
/// 3.4 ms.  A caller who needs speed more than the table's full detail can
/// pass fewer levels.  The search of
/// [`between`](super::LayeredAtmosphere::between) for the highest dipping
/// ray grows with them too, since it tries the rays that level off beside
/// every listed breakpoint below the lower endpoint (see that model's docs
/// for what this costs, and for its cap of 1 000 traces).
///
/// # Ducts and inversions
///
/// A table can hold a trapping layer or a strong inversion across a few
/// levels, as a sounding does.  Where its levels resolve the layer, so that
/// the slope of n·r keeps one sign across each interval, the least n·r of
/// the layer lies on a level, a breakpoint, and the layered model treats it
/// through its panels there
/// ([Profiles with a duct](super::LayeredAtmosphere#profiles-with-a-duct));
/// an interval coarse enough to hold a least value of n·r inside it holds a
/// trough, which the model treats as in any profile.  On 122 rays of
/// `between` through this crate's test tables (a sounding with an inversion
/// of 5.8 K and 9.5 g/m³ over 20 m at 0.8 km, and a surface duct, an
/// elevated duct and two layers of strong gradient sampled every 5 m across
/// their layers), against an evaluation of the same tables in 40-digit
/// arithmetic, the far end agrees to 0.13 mm (to 0.02 mm save for rays that
/// turn a few micrometres below a level) and the path length to
/// 1.2 × 10⁻⁹ of its value.  A leg that ends nearly level inside a layer
/// where n·r falls with height, as from an endpoint inside the inversion,
/// takes panels of its own there, and such rays agree with that evaluation
/// to about 0.07 mm, 0.13 mm for the rays nearest level, and less closely
/// next to a least n·r (see the layered model's docs linked above).  Over
/// 11 377 ranges on 19 paths through those tables and through tables of
/// 100 levels sampled from the global profile, a brute force found no ray
/// wherever `between` gave `None`, and `between` returned the highest ray at
/// every other range save 19, at the edge of its 1 mm tolerance.  A table
/// resolves a layer only as finely as its levels do: against the smooth test
/// profiles the tables were sampled from, `between` gives rays up to 0.002°
/// and 0.4 % of the attenuation apart on most paths (through the surface
/// duct, and the elevated duct from 1.9 and from 2.5 km), but next to a
/// trapping layer the smooth least n·r lets rays reach ever farther, which
/// the corner at a level does not, so beyond some range only the profile has
/// a ray, and short of it the highest ray can be another one (up to 0.9°
/// apart through the elevated duct, level at 2.1 km, and 0.09° through the
/// layer of 1 g/m³, level at 1.05 km).
#[derive(Debug, Clone, PartialEq)]
pub struct TabulatedProfile {
    /// The heights of the levels (km above mean sea level), increasing.
    heights_km: Box<[f64]>,
    /// The state at each level.
    points: Box<[ProfilePoint]>,
    /// For each interval between two levels, ln(P_upper / P_lower).
    ln_pressure_ratios: Box<[f64]>,
    /// For each interval, how the water-vapour density runs across it.
    vapour: Box<[Vapour]>,
}

impl TabulatedProfile {
    /// Validate the levels and build the profile: `heights_km` (geometric
    /// heights above mean sea level, km) and the state at each, `points`,
    /// in the same order, from the lowest level up.  Heights reported as
    /// geopotential heights, as many soundings give them, must be turned
    /// into geometric heights first (ITU-R P.835-7 Annex 1 eq. 1b gives one
    /// such conversion).
    ///
    /// The checks run in this order, and the first that fails gives the
    /// error:
    ///
    /// 1. the two lengths agree ([`LengthMismatch`](TabulatedProfileError::LengthMismatch));
    /// 2. there are at least 2 levels ([`TooFewLevels`](TabulatedProfileError::TooFewLevels));
    /// 3. level by level from the lowest, each check of a level before the next
    ///    level's: its height lies from 0 km to 1 000 km
    ///    ([`Height`](TabulatedProfileError::Height)) and above the height
    ///    before it ([`NotIncreasing`](TabulatedProfileError::NotIncreasing)),
    ///    its temperature is finite and above 0 K
    ///    ([`Temperature`](TabulatedProfileError::Temperature)), its pressure
    ///    finite and above 0 hPa
    ///    ([`Pressure`](TabulatedProfileError::Pressure)), its water-vapour
    ///    density finite and at least 0 g/m³
    ///    ([`WaterVapourDensity`](TabulatedProfileError::WaterVapourDensity)),
    ///    and its water-vapour pressure ρT / 216.7 below its pressure, there
    ///    and on the way up from the level below
    ///    ([`VapourPressure`](TabulatedProfileError::VapourPressure)).
    ///
    /// Each error with an index names the first level that fails.  A height
    /// of −0.0 counts as 0 km and is kept as +0.0.  The lowest level, at any
    /// height from 0 km up, is the ground of the profile (see *The ground* in
    /// the type's docs).
    pub fn new(
        heights_km: Vec<f64>,
        points: Vec<ProfilePoint>,
    ) -> Result<Self, TabulatedProfileError> {
        use TabulatedProfileError as E;
        if heights_km.len() != points.len() {
            return Err(E::LengthMismatch {
                heights: heights_km.len(),
                points: points.len(),
            });
        }
        if heights_km.len() < 2 {
            return Err(E::TooFewLevels {
                len: heights_km.len(),
            });
        }
        let mut heights_km = heights_km;
        if heights_km[0] == 0.0 {
            // −0.0 as well; keep +0.0 whatever the sign bit.
            heights_km[0] = 0.0;
        }
        let mut ln_pressure_ratios = Vec::with_capacity(points.len() - 1);
        let mut vapour = Vec::with_capacity(points.len() - 1);
        for (index, point) in points.iter().enumerate() {
            let h = heights_km[index];
            // `contains` is false for NaN and ±∞ as well.
            if !(0.0..=MAX_TOP_KM).contains(&h) {
                return Err(E::Height { index });
            }
            // Both heights are finite here.
            if index > 0 && h <= heights_km[index - 1] {
                return Err(E::NotIncreasing { index });
            }
            if !(point.temperature_k.is_finite() && point.temperature_k > 0.0) {
                return Err(E::Temperature { index });
            }
            if !(point.pressure_hpa.is_finite() && point.pressure_hpa > 0.0) {
                return Err(E::Pressure { index });
            }
            let rho = point.water_vapour_density_g_m3;
            if !(rho.is_finite() && rho >= 0.0) {
                return Err(E::WaterVapourDensity { index });
            }
            // Every input of e is finite here; e itself can overflow to +∞
            // (a huge temperature times ρ), which this check refuses too.
            if point.vapour_pressure_hpa() >= point.pressure_hpa {
                return Err(E::VapourPressure { index });
            }
            if index > 0 {
                let below = (heights_km[index - 1], &points[index - 1]);
                let interval = Interval::new(below, (h, point));
                if !interval.keeps_dry_air(below.0, h) {
                    return Err(E::VapourPressure { index });
                }
                ln_pressure_ratios.push(interval.ln_pressure_ratio);
                vapour.push(interval.vapour);
            }
        }
        Ok(Self {
            heights_km: heights_km.into_boxed_slice(),
            points: points.into_boxed_slice(),
            ln_pressure_ratios: ln_pressure_ratios.into_boxed_slice(),
            vapour: vapour.into_boxed_slice(),
        })
    }

    /// The heights of the levels (km above mean sea level), increasing.
    pub fn heights_km(&self) -> &[f64] {
        &self.heights_km
    }

    /// The state at each level, in the order of
    /// [`heights_km`](Self::heights_km).
    pub fn points(&self) -> &[ProfilePoint] {
        &self.points
    }

    /// The number of levels, at least 2.
    pub fn level_count(&self) -> usize {
        self.heights_km.len()
    }

    /// The interval between levels `k` and `k + 1`.
    fn interval(&self, k: usize) -> Interval<'_> {
        Interval {
            lower: (self.heights_km[k], &self.points[k]),
            upper: (self.heights_km[k + 1], &self.points[k + 1]),
            ln_pressure_ratio: self.ln_pressure_ratios[k],
            vapour: self.vapour[k],
        }
    }
}

impl VerticalProfile for TabulatedProfile {
    fn at(&self, height_km: f64) -> Option<ProfilePoint> {
        if !(self.surface_km()..=self.top_km()).contains(&height_km) {
            return None;
        }
        // The first level above the height.
        let above = self.heights_km.partition_point(|&h| h <= height_km);
        if above > 0 && self.heights_km[above - 1] == height_km {
            return Some(self.points[above - 1]);
        }
        let k = above.saturating_sub(1).min(self.vapour.len() - 1);
        Some(self.interval(k).point(height_km))
    }

    fn top_km(&self) -> f64 {
        self.heights_km[self.heights_km.len() - 1]
    }

    /// The lowest level: the ground of the profile (see
    /// [The ground](TabulatedProfile#this-crates-choices)).
    fn surface_km(&self) -> f64 {
        self.heights_km[0]
    }

    /// Every level strictly between the lowest and the highest, where the
    /// interpolation changes slope (see
    /// [Breakpoints](TabulatedProfile#breakpoints-accuracy-against-cost)).
    fn breakpoints_km(&self) -> Vec<f64> {
        self.heights_km[1..self.heights_km.len() - 1].to_vec()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    fn point(temperature_k: f64, pressure_hpa: f64, rho: f64) -> ProfilePoint {
        ProfilePoint {
            temperature_k,
            pressure_hpa,
            water_vapour_density_g_m3: rho,
        }
    }

    /// A level as (height km, T K, P hPa, ρ g/m³).
    type Row = (f64, f64, f64, f64);

    /// A table from rows of levels.
    fn table(rows: &[Row]) -> Result<TabulatedProfile, TabulatedProfileError> {
        TabulatedProfile::new(
            rows.iter().map(|r| r.0).collect(),
            rows.iter().map(|r| point(r.1, r.2, r.3)).collect(),
        )
    }

    /// Three valid levels from 1 km, the lowest above 0 km.
    const RAISED: [Row; 3] = [
        (1.0, 280.0, 900.0, 6.0),
        (3.0, 260.0, 700.0, 2.0),
        (5.0, 250.0, 540.0, 1.0),
    ];

    /// Each rule of `new` refuses a table that breaks it, with the error that
    /// names it and the index of the first level that breaks it, and the
    /// checks run in the documented order: the lengths, the count, then level
    /// by level (height, order, temperature, pressure, water-vapour density,
    /// vapour pressure at the level and on the way up to it).  Every two
    /// neighbouring rules meet at one level at least once: a height below
    /// 0 km that is also below the level before, a height equal to the one
    /// before with a temperature of 0 K, a temperature and a pressure of 0, a
    /// pressure of 0 with a negative density, an infinite density (whose
    /// vapour pressure is infinite too), one level against two points.  The
    /// error's message names the level.  Three tables pin the search for the
    /// peak of e/P between two levels that pass: one that peaks halfway (1.09
    /// against 0.9 and 0.99 at the levels), one that peaks near the lower
    /// level (2.0 about a tenth of the way up, against 0.5 there, 0.43 and
    /// 0.06 at the first two trial points of the search), and one whose
    /// pressure grows 369-fold across the interval (a peak of 1.6 that a
    /// bound taking the larger pressure, 0.90, would clear).
    ///
    /// **Why:** the table is the caller's, and a bad level must fail where it
    /// is, not surface as a NaN or a silent `None` in a slant path.  A check
    /// that skipped NaN (a comparison that NaN passes), let a level above
    /// 1 000 km through (a table whose heights were given in metres, say, which
    /// the layered models would then refuse at every call), accepted 0 K or a
    /// pressure of 0, let a negative density through, compared only the ends of
    /// an interval for e < P, or ran the checks field by field over every level
    /// (so that a later level's height error hid an earlier level's temperature
    /// error, or the other way round) fails here; so does any two neighbouring
    /// checks swapped (the pressure before the temperature, the temperature
    /// before the order, the order before the height, the count before the
    /// lengths), e = P at the lowest level let through to the interval check
    /// (which names the level above), a golden-section search that takes no
    /// step or narrows toward the lower of its two trial values, and a bound
    /// divided by the larger of the two pressures.
    #[test]
    fn each_rule_names_the_first_level_that_breaks_it() {
        use TabulatedProfileError as E;
        let good = [
            (0.0, 288.0, 1_013.0, 7.5),
            (1.0, 281.5, 900.0, 4.5),
            (2.0, 275.0, 795.0, 2.7),
        ];
        assert!(table(&good).is_ok());
        let with = |index: usize, change: &dyn Fn(&mut Row)| {
            let mut rows = good;
            change(&mut rows[index]);
            table(&rows)
        };
        let cases: Vec<(Result<TabulatedProfile, E>, E)> = vec![
            (
                TabulatedProfile::new(vec![0.0, 1.0, 2.0], vec![point(288.0, 1_013.0, 7.5); 2]),
                E::LengthMismatch {
                    heights: 3,
                    points: 2,
                },
            ),
            (table(&good[..1]), E::TooFewLevels { len: 1 }),
            (table(&[]), E::TooFewLevels { len: 0 }),
            (with(1, &|r| r.0 = f64::NAN), E::Height { index: 1 }),
            (with(0, &|r| r.0 = -0.1), E::Height { index: 0 }),
            (with(2, &|r| r.0 = f64::INFINITY), E::Height { index: 2 }),
            // Heights given in metres, say: above the 1 000 km ceiling.
            (with(2, &|r| r.0 = 2_000.0), E::Height { index: 2 }),
            (
                with(2, &|r| r.0 = 1_000.000_000_000_1),
                E::Height { index: 2 },
            ),
            (with(2, &|r| r.0 = 1.0), E::NotIncreasing { index: 2 }),
            (with(2, &|r| r.0 = 0.5), E::NotIncreasing { index: 2 }),
            (with(1, &|r| r.1 = 0.0), E::Temperature { index: 1 }),
            (with(0, &|r| r.1 = f64::NAN), E::Temperature { index: 0 }),
            (with(2, &|r| r.1 = -5.0), E::Temperature { index: 2 }),
            (with(2, &|r| r.2 = 0.0), E::Pressure { index: 2 }),
            (with(1, &|r| r.2 = f64::INFINITY), E::Pressure { index: 1 }),
            (with(1, &|r| r.3 = -0.1), E::WaterVapourDensity { index: 1 }),
            (
                with(2, &|r| r.3 = f64::NAN),
                E::WaterVapourDensity { index: 2 },
            ),
            (
                with(0, &|r| r.3 = f64::INFINITY),
                E::WaterVapourDensity { index: 0 },
            ),
            // e = 5 · 275 / 216.7 = 6.3 hPa against 5 hPa.
            (
                with(2, &|r| (r.2, r.3) = (5.0, 5.0)),
                E::VapourPressure { index: 2 },
            ),
            // Several faults: the first level's, and the first rule's.
            (
                with(1, &|r| (r.0, r.1) = (f64::NAN, 0.0)),
                E::Height { index: 1 },
            ),
            (
                with(1, &|r| (r.2, r.3) = (0.0, -1.0)),
                E::Pressure { index: 1 },
            ),
            (
                with(1, &|r| (r.1, r.2) = (0.0, 0.0)),
                E::Temperature { index: 1 },
            ),
            (with(1, &|r| r.0 = -1.0), E::Height { index: 1 }),
            (
                with(2, &|r| (r.0, r.1) = (1.0, 0.0)),
                E::NotIncreasing { index: 2 },
            ),
            (
                TabulatedProfile::new(vec![0.0], vec![point(288.0, 1_013.0, 7.5); 2]),
                E::LengthMismatch {
                    heights: 1,
                    points: 2,
                },
            ),
            // e = 1 · 216.7 / 216.7 = 1 hPa, the pressure itself.
            (
                table(&[(0.0, 216.7, 1.0, 1.0), (1.0, 216.7, 0.9, 0.1)]),
                E::VapourPressure { index: 0 },
            ),
        ];
        for (got, want) in cases {
            assert_eq!(got, Err(want));
            let message = want.to_string();
            if let E::Height { index }
            | E::NotIncreasing { index }
            | E::Temperature { index }
            | E::Pressure { index }
            | E::WaterVapourDensity { index }
            | E::VapourPressure { index } = want
            {
                assert!(message.contains(&format!("level {index}")), "{message}");
            }
        }
        // A top level at 1 000 km itself is accepted.
        let mut rows = good;
        rows[2].0 = 1_000.0;
        assert!(table(&rows).is_ok());
        // A bad temperature at level 1 comes before a bad height at level 2.
        let mut rows = good;
        rows[1].1 = 0.0;
        rows[2].0 = f64::NAN;
        assert_eq!(table(&rows), Err(E::Temperature { index: 1 }));

        // e/P peaks halfway between two levels that each pass: with ρ falling
        // by e and the temperature tripling from 100 K, ln(e/P) = C − u +
        // ln(100 + 200u) rises by ln 2 − ½ to u = ½, 1.21 times its value at
        // the lower level, which is 0.9.
        let rho_a = 0.9 * 1_000.0 * 216.7 / 100.0;
        let peaked = [
            (0.0, 100.0, 1_000.0, rho_a),
            (1.0, 300.0, 1_000.0, rho_a / std::f64::consts::E),
        ];
        assert_eq!(table(&peaked), Err(E::VapourPressure { index: 1 }));
        // With 0.8 at the lower level the peak, 0.97, stays below 1.
        let rho_b = rho_a * 0.8 / 0.9;
        let lower_share = [
            (0.0, 100.0, 1_000.0, rho_b),
            (1.0, 300.0, 1_000.0, rho_b / std::f64::consts::E),
        ];
        assert!(table(&lower_share).is_ok());
        // ln(e/P) = C − 10u + ln(10 + 990u) peaks at u = 0.09, where e/P is
        // 2.0, against 0.5 at the lower level and 0.43 and 0.06 at the
        // search's first trial points, u = 0.38 and 0.62.
        let early_peak = [
            (0.0, 10.0, 1_000.0, 10_835.0),
            (1.0, 1_000.0, 1_000.0, 10_835.0 * (-10.0_f64).exp()),
        ];
        assert_eq!(table(&early_peak), Err(E::VapourPressure { index: 1 }));
        // e/P is 0.27 and 0.90 at the levels and peaks at 1.6 near u = 0.38;
        // the pressure at the upper level, 57.6 hPa, would bound it by 0.90.
        let rising_pressure = [
            (0.0, 15.066, 0.156_05, 0.605_01),
            (1.0, 586.454, 57.568, 19.182_6),
        ];
        assert_eq!(table(&rising_pressure), Err(E::VapourPressure { index: 1 }));
    }

    /// A table whose lowest level lies above 0 km is accepted as it is, with
    /// its lowest level as its ground: `surface_km` is that level, `at` gives
    /// the level there and `None` a unit in the last place below it and at
    /// 0 km.  This holds for the tables that a continuation of the lowest
    /// interval down to 0 km would take out of the valid states: a
    /// temperature that would reach 0 K (a lapse of +100 K/km from 100 K at
    /// 1 km) or overflow (from 10³⁰⁸ K to 1 K over a millimetre at 5 km), a
    /// density that would turn negative (a dry lowest level under a moist
    /// one), a pressure that would overflow or underflow (two levels a
    /// millimetre apart at 5 km whose pressures differ by a factor of 2), and
    /// a vapour pressure that would reach the total (e/P = 0.5 at 3 km, with ρ
    /// halving going up while P barely changes).  A table from 0 km has its
    /// ground there, and reads its lowest level at −0.0.
    ///
    /// **Why:** the lowest level is the ground (P.676-13 § 5 item 5 sums from
    /// the height of the surface, and this crate does not extrapolate below
    /// it).  A profile that read the lowest interval on down, or clamped
    /// it, would give these tables states below their ground that the table
    /// does not imply, or refuse them; one whose ground stayed at 0 km would
    /// let the layered model send rays below the lowest level.
    #[test]
    fn a_raised_lowest_level_is_the_ground() {
        let tables: [&[Row]; 7] = [
            &[(1.0, 100.0, 900.0, 0.0), (2.0, 200.0, 800.0, 0.0)],
            &[
                (5.0, 1e308, 1_000.0, 0.0),
                (5.000_001, 1.0, 1_000.0, 0.0),
                (10.0, 200.0, 300.0, 0.0),
            ],
            &[(1.0, 280.0, 900.0, 0.0), (2.0, 275.0, 800.0, 1.0)],
            &[(5.0, 250.0, 540.0, 1.0), (5.000_001, 250.0, 1_080.0, 1.0)],
            &[(5.0, 250.0, 1_080.0, 1.0), (5.000_001, 250.0, 540.0, 1.0)],
            &[(3.0, 280.0, 700.0, 270.9), (4.0, 275.0, 699.0, 135.45)],
            &RAISED,
        ];
        for rows in tables {
            let t = table(rows).unwrap_or_else(|e| panic!("{rows:?}: {e}"));
            let lowest_km = rows[0].0;
            assert_eq!(t.surface_km(), lowest_km);
            assert_eq!(t.at(lowest_km), Some(t.points()[0]));
            assert_eq!(t.at(f64::from_bits(lowest_km.to_bits() - 1)), None);
            assert_eq!(t.at(0.0), None);
        }
        let from_0 = table(&[(0.0, 288.0, 1_013.0, 7.5), (2.0, 275.0, 795.0, 2.7)]).unwrap();
        assert_eq!(from_0.surface_km(), 0.0);
        assert_eq!(from_0.at(-0.0), Some(from_0.points()[0]));
    }

    /// A sounding from a station at 1.5 km whose two lowest levels lie 5 m
    /// apart, with ρ 10 % lower at the upper one, is accepted with its ground
    /// at 1.5 km, and read as given from there up; with a level at 0 km under
    /// it, the ground is 0 km and the station's levels read as in the table
    /// from the station.
    ///
    /// **Why:** a raised sounding with a little noise between its lowest
    /// levels is the common case: carried 300 such intervals down to 0 km,
    /// its density would grow some 5 × 10¹³-fold and pass the total pressure,
    /// so a profile that continued the lowest interval would have to refuse
    /// it or invent states below the station.  A ground left at 0 km, or one
    /// taken from the second level, fails here.
    #[test]
    fn a_sounding_from_a_raised_station_starts_at_the_station() {
        let from_station: [Row; 4] = [
            (1.5, 278.0, 845.0, 5.0),
            (1.505, 278.1, 844.5, 4.5),
            (1.51, 278.0, 844.0, 4.6),
            (3.0, 268.0, 700.0, 2.5),
        ];
        let t = table(&from_station).expect("a raised sounding is a valid table");
        assert_eq!(t.surface_km(), 1.5);
        assert_eq!(t.at(1.5), Some(t.points()[0]));
        assert_eq!(t.at(1.499), None);
        assert_eq!(t.at(1.505), Some(t.points()[1]));
        let mut with_ground = vec![(0.0, 288.0, 1_013.0, 8.0)];
        with_ground.extend(from_station);
        let t = table(&with_ground).expect("a level at 0 km is a valid ground");
        assert_eq!(t.surface_km(), 0.0);
        assert_eq!(t.at(1.505), Some(t.points()[2]));
        let between = t.at(0.75).unwrap();
        assert!(between.water_vapour_density_g_m3 > 5.0 && between.water_vapour_density_g_m3 < 8.0);
    }

    /// Accepted edge cases: a table of two levels, whose top is its upper
    /// level and which lists no breakpoint; a lowest level at 0 km, given as
    /// −0.0 and kept as +0.0; a table with no water vapour at any level,
    /// which is dry at every height; the highest level as the top, where
    /// `at` gives that level; and a water-vapour density that rises from
    /// 10⁻³¹⁰ to 1 g/m³ across one interval, a ratio beyond the range of
    /// `f64`, read on its exponential (10⁻¹⁵⁵ g/m³ halfway).
    ///
    /// **Why:** these are the smallest and the plainest tables a caller can
    /// pass, and the extreme one is still valid.  A rule that asked for three
    /// levels (one inner level), refused −0.0 as below 0 km, or kept its sign
    /// bit (so that two equal tables compared unequal), took the logarithm of
    /// a dry level (NaN), or ended the profile one interval early, fails
    /// here; so does the logarithm of the ratio of the two densities, which
    /// overflows to +∞ there and puts NaN into the interval, so that the
    /// table is refused for its vapour pressure.
    #[test]
    fn plain_tables_are_accepted() {
        let two = table(&[(0.0, 288.0, 1_013.0, 7.5), (2.0, 275.0, 795.0, 2.7)]).unwrap();
        assert_eq!(two.level_count(), 2);
        assert_eq!(two.top_km(), 2.0);
        assert_eq!(two.breakpoints_km(), Vec::<f64>::new());
        assert_eq!(two.at(2.0), Some(two.points()[1]));

        let signed = table(&[(-0.0, 288.0, 1_013.0, 7.5), (2.0, 275.0, 795.0, 2.7)]).unwrap();
        assert_eq!(signed.heights_km()[0].to_bits(), 0.0_f64.to_bits());
        assert_eq!(signed, two);

        let dry = table(&[
            (0.0, 288.0, 1_013.0, 0.0),
            (2.0, 275.0, 795.0, 0.0),
            (4.0, 262.0, 616.0, 0.0),
        ])
        .unwrap();
        for h in [0.0, 0.5, 2.0, 3.3, 4.0] {
            let at = dry.at(h).unwrap();
            assert_eq!(at.water_vapour_density_g_m3, 0.0, "{h} km");
            assert!(at.temperature_k.is_finite() && at.pressure_hpa.is_finite());
        }

        let steep = table(&[
            (0.0, 288.0, 1_013.0, 1e-310),
            (1.0, 281.0, 900.0, 1.0),
            (2.0, 275.0, 800.0, 0.5),
        ])
        .expect("a density ratio beyond f64 is still a valid table");
        assert_relative_eq!(
            steep.at(0.5).unwrap().water_vapour_density_g_m3,
            1e-155,
            max_relative = 1e-9
        );
    }

    /// Between two levels the pressure and the water-vapour density follow
    /// exponentials in height and the temperature a straight line (item 6):
    /// halfway, P and ρ are the geometric means of the levels' and T the
    /// arithmetic mean; a quarter of the way up, P = P_a^¾·P_b^¼ and the
    /// same for ρ; and a height in the second interval takes that interval's
    /// relations.
    ///
    /// **Why:** these are the three relations § 5 item 6 prints.  Pressure
    /// interpolated linearly (800 hPa halfway between 900 and 700, not
    /// 793.7), the logarithm of T interpolated (269.8 K, not 270), ρ linear
    /// (4, not 3.46 g/m³), or the relations of the wrong interval (off by one
    /// in the search) fail here.
    #[test]
    fn between_levels_ln_p_t_and_ln_rho_are_linear() {
        let t = table(&RAISED).unwrap();
        let mid = t.at(2.0).unwrap();
        assert_relative_eq!(
            mid.pressure_hpa,
            (900.0_f64 * 700.0).sqrt(),
            max_relative = 1e-14
        );
        assert_relative_eq!(mid.temperature_k, 270.0, max_relative = 1e-15);
        assert_relative_eq!(
            mid.water_vapour_density_g_m3,
            (6.0_f64 * 2.0).sqrt(),
            max_relative = 1e-14
        );
        let quarter = t.at(1.5).unwrap();
        assert_relative_eq!(
            quarter.pressure_hpa,
            900.0_f64.powf(0.75) * 700.0_f64.powf(0.25),
            max_relative = 1e-14
        );
        assert_relative_eq!(quarter.temperature_k, 275.0, max_relative = 1e-15);
        assert_relative_eq!(
            quarter.water_vapour_density_g_m3,
            6.0_f64.powf(0.75) * 2.0_f64.powf(0.25),
            max_relative = 1e-14
        );
        let upper = t.at(4.0).unwrap();
        assert_relative_eq!(
            upper.pressure_hpa,
            (700.0_f64 * 540.0).sqrt(),
            max_relative = 1e-14
        );
        assert_relative_eq!(upper.temperature_k, 255.0, max_relative = 1e-15);
        assert_relative_eq!(
            upper.water_vapour_density_g_m3,
            2.0_f64.sqrt(),
            max_relative = 1e-14
        );
    }

    /// Across an interval with one dry end the water-vapour density runs
    /// linearly in height (2 g/m³ halfway from 4 to 0, 1 g/m³ three quarters
    /// of the way; rising from 0 to 1 g/m³ on the way up to a moist level),
    /// across one with two dry ends it is 0, and it is continuous at the dry
    /// level (within 10⁻⁸ g/m³ a nanometre below it).
    ///
    /// **Why:** ln ρ has no value at 0, and P.676-13 gives no rule for it;
    /// this crate's rule keeps ρ between the two levels' values and
    /// continuous.  Taking the logarithm anyway gives NaN; putting the whole
    /// interval at 0, or at the moist value up to the dry level, makes ρ and
    /// with it n·r step at a level, which the layered model would read as a
    /// duct of no thickness.
    #[test]
    fn a_dry_end_makes_the_water_vapour_linear() {
        let t = table(&[
            (0.0, 290.0, 1_000.0, 8.0),
            (2.0, 275.0, 790.0, 4.0),
            (4.0, 262.0, 610.0, 0.0),
            (6.0, 248.0, 470.0, 0.0),
            (8.0, 236.0, 360.0, 1.0),
        ])
        .unwrap();
        let rho = |h: f64| t.at(h).unwrap().water_vapour_density_g_m3;
        assert_relative_eq!(rho(3.0), 2.0, max_relative = 1e-14);
        assert_relative_eq!(rho(3.5), 1.0, max_relative = 1e-14);
        assert_eq!(rho(5.0), 0.0);
        assert_relative_eq!(rho(7.0), 0.5, max_relative = 1e-14);
        assert_eq!(rho(4.0), 0.0);
        assert!(rho(4.0 - 1e-12) >= 0.0 && rho(4.0 - 1e-12) < 1e-8);
        assert_relative_eq!(rho(1.0), (8.0_f64 * 4.0).sqrt(), max_relative = 1e-14);
    }

    /// `at` gives each level exactly as given, the lowest and the top
    /// included, and `None` below the lowest level (0 km, and one unit in the
    /// last place below it, for a table from 1 km), above the top (one unit
    /// in the last place above it too), for NaN and for ±∞.
    ///
    /// **Why:** the trait's contract: `Some` over `surface..=top`, `None`
    /// outside and for NaN.  A range test written `<` at either end would
    /// lose the lowest or the highest level, one that let NaN through would
    /// put it into the binary search, and a search that read a level through
    /// the wrong interval would give another level's values there.
    #[test]
    fn levels_are_read_as_given_and_nothing_outside() {
        let t = table(&RAISED).unwrap();
        for (h, p) in t.heights_km().iter().zip(t.points()) {
            assert_eq!(t.at(*h), Some(*p));
        }
        for h in [
            0.0,
            -0.0,
            f64::from_bits(1.0_f64.to_bits() - 1),
            -1e-12,
            f64::from_bits(5.0_f64.to_bits() + 1),
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ] {
            assert_eq!(t.at(h), None, "{h}");
        }
    }

    /// `breakpoints_km` lists every level strictly between the lowest and
    /// the highest, whether the lowest lies at 0 km or above it.
    ///
    /// **Why:** each inner level is where the interpolation changes slope,
    /// and the layered model integrates across a change of slope accurately
    /// only on a panel that ends there (the measurements in the type's docs).
    /// The lowest and the highest levels end the profile, as its ground and
    /// its top, and the trait asks for neither.  A list that left out the
    /// inner levels, or added the ends, fails here.
    #[test]
    fn every_inner_level_is_a_breakpoint() {
        let raised = table(&RAISED).unwrap();
        assert_eq!(raised.breakpoints_km(), vec![3.0]);
        let from_0 = table(&[
            (0.0, 288.0, 1_013.0, 7.5),
            (0.5, 285.0, 955.0, 6.0),
            (1.0, 281.5, 900.0, 4.5),
            (2.0, 275.0, 795.0, 2.7),
        ])
        .unwrap();
        assert_eq!(from_0.breakpoints_km(), vec![0.5, 1.0]);
    }

    /// The type is `Send + Sync` (the trait needs it), a clone equals the
    /// original, and two tables compare equal only when their levels are
    /// equal.
    ///
    /// **Why:** `LayeredAtmosphere` is `PartialEq` through its profile and
    /// is shared across threads through `RfAtmosphereProvider`.  An equality
    /// that looked at the heights alone would call two different soundings
    /// the same profile.
    #[test]
    fn tables_are_send_sync_and_compare_by_their_levels() {
        fn assert_send_sync<T: Send + Sync>() {}
        assert_send_sync::<TabulatedProfile>();
        let t = table(&RAISED).unwrap();
        assert_eq!(t.clone(), t);
        let mut warmer = RAISED;
        warmer[1].1 += 1.0;
        assert_ne!(table(&warmer).unwrap(), t);
    }
}
