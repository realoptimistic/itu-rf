//! ITU-R P.835-7 (08/2024) — reference atmospheres.
//!
//! Vertical profiles of temperature, total (barometric) pressure and
//! water-vapour density from mean sea level to 100 km, as a
//! [`ReferenceAtmosphere`] that implements [`VerticalProfile`].
//!
//! | Constructor | Annex | Profile |
//! |---|---|---|
//! | [`ReferenceAtmosphere::global`] | Annex 1 | The ITU-R reference atmosphere, which recommends 1 names for when a single global vertical profile is needed |
//! | [`ReferenceAtmosphere::seasonal`] | Annex 2 | The seasonal reference atmospheres, for a latitude and a [`Season`] |
//!
//! Annex 3's mean annual and monthly profiles are digital maps, distributed
//! separately, that Annex 3 calls an integral part of the Recommendation.
//! This crate does not implement or bundle them.
//!
//! [`LayeredAtmosphere`](crate::p676::LayeredAtmosphere), the ITU-R P.676-13
//! Annex 1 § 2.2 slant path, reads these profiles at the mid-point of every
//! layer or at the nodes of its integral; its default is the global
//! reference atmosphere of Annex 1.
//!
//! # Heights
//!
//! Heights are geometric heights above mean sea level, in kilometres, from
//! 0 km to 100 km, both included; [`VerticalProfile::at`] returns `None` for
//! any other height and for NaN. Subtract the local geoid undulation from an
//! ellipsoidal (WGS84) height to get one.
//!
//! # Annex 1
//!
//! Below 86 km the height is converted to geopotential height (eq. 1a) and
//! T and P come from eqs. 2a–2g and 3a–3g; from 86 km, T is eq. 4a or 4b and
//! P is eq. 5. The printed geopotential ranges end at 84.852 km′, just below
//! the 84.852 05 km′ that eq. 1a gives for 86 km, so this crate applies the
//! last of them (eqs. 2g and 3g) to every height below 86 km. The water-vapour
//! density is eq. 6 up to the height where the mixing ratio e/P (e from
//! eq. 7) falls below 2 × 10⁻⁶, about 23.3 km, and eq. 8 above it.
//!
//! The printed ranges put each geopotential boundary in the regime below it.
//! This crate evaluates eq. 1b once in `f64` arithmetic for the six
//! boundaries, and picks the regime by comparing the height with those
//! values, the heights that [`VerticalProfile::breakpoints_km`] lists. Each
//! value stands for its boundary: on it the regime below applies, and from
//! the next `f64` up the regime above. Comparing H from eq. 1a with the
//! printed boundaries instead would put the listed 71.802 km in the regime
//! above: evaluated in `f64`, eq. 1b puts that height a fraction of a unit
//! in the last place above the exact boundary, and eq. 1a gives
//! 71.000 000 000 000 01 km′ for it.
//!
//! The printed base pressures of eqs. 3b–3g are close to, but not equal to,
//! what the regime below gives at its upper boundary, and eq. 5 does not
//! meet eq. 3g exactly at 86 km either. So the pressure steps by up to
//! 1.6 × 10⁻⁵ of its value at the regime boundaries: up at each geopotential
//! boundary, down at 86 km. The temperature is continuous except at 86 km,
//! where eq. 2g's 186.946 K meets eq. 4a's 186.8673 K.
//!
//! # Annex 2
//!
//! Five printed profiles: low latitude (15° N) for all seasons, and mid
//! latitude (45° N) and high latitude (60° N) for summer and for winter.
//! [`ReferenceAtmosphere::seasonal`] applies § 1's latitude rule:
//!
//! | Latitude | Profile |
//! |---|---|
//! | 0°–15° | Low latitude, in either season |
//! | above 15°, below 45° | Linear interpolation between low latitude (15°) and mid latitude (45°) of the season |
//! | 45° and above, below 60° | Linear interpolation between mid latitude (45°) and high latitude (60°) of the season |
//! | 60° and above | High latitude of the season |
//!
//! § 1 says to obtain the profile "by linearly interpolating" the two
//! reference atmospheres. This crate reads that as interpolating the
//! temperature, the pressure and the water-vapour density each linearly in
//! latitude, at the same height.
//!
//! The profiles were derived for the northern hemisphere, and § 1 says they
//! "may also be applicable to the corresponding southern hemisphere
//! latitudes". This crate applies them that way: a southern latitude uses its
//! magnitude, with the caller's local season.
//!
//! # Breakpoints
//!
//! [`VerticalProfile::breakpoints_km`] lists the heights at which a profile
//! changes equation, which an integration along the profile uses as panel
//! edges:
//!
//! - Annex 1: the geopotential boundaries of eqs. 2 and 3 at 11, 20, 32, 47,
//!   51 and 71 km′, as geometric heights by eq. 1b (11.019, 20.063, 32.162,
//!   47.350, 51.412 and 71.802 km), where the temperature's slope changes and
//!   the pressure steps; the switch from eq. 6 to eq. 8, about 23.3065 km,
//!   found by bisection on the mixing ratio to about a micrometre; 86 km,
//!   where the second height regime begins; and 91 km, where eq. 4b takes
//!   over from eq. 4a.
//! - Annex 2: each profile's temperature range bounds, the 10 km and 72 km
//!   joins of its pressure, and the height above which its water-vapour
//!   density is zero (15 km, or 10 km for both winter profiles).  An
//!   interpolated latitude lists the heights of both profiles it
//!   interpolates, and one on an anchor (15°, 45°, 60°) those of the one
//!   profile it equals.
//!
//! Where the printed equations do not meet, the profile steps, and several
//! Annex 2 steps lie at round heights: 8.5, 10, 13, 15 and 17 km.  On such a
//! height an Annex 2 profile takes the temperature of the range that starts
//! there and the water vapour of the range that ends there.  The Annex 1
//! profile takes the regime below on each listed geopotential boundary, and
//! eqs. 4a and 5 on 86 km, where their ranges start.  The layered
//! slant path has no ray for many nearly level paths from an endpoint just
//! beside a step; from an endpoint on it, whose climbs read the profile just
//! above the step and whose dips just below it, far fewer have none.  Its
//! [docs](crate::p676::LayeredAtmosphere#an-endpoint-on-or-next-to-a-step)
//! give the extent.
//!
//! # Example
//!
//! ```
//! use itu_rf::atmosphere::VerticalProfile;
//! use itu_rf::p835::{ReferenceAtmosphere, Season};
//!
//! let global = ReferenceAtmosphere::global();
//! let surface = global.at(0.0).expect("0 km is inside the profile");
//! assert_eq!(surface.temperature_k, 288.15);
//! assert_eq!(surface.pressure_hpa, 1_013.25);
//!
//! // 52° S in the local winter: between the mid- and high-latitude winter
//! // profiles.
//! let winter = ReferenceAtmosphere::seasonal(-52.0, Season::Winter)?;
//! let at_3_km = winter.at(3.0).expect("3 km is inside the profile");
//! assert!(at_3_km.temperature_k < 288.15);
//! assert_eq!(winter.at(-0.1), None); // below mean sea level
//! # Ok::<(), itu_rf::p835::ReferenceAtmosphereError>(())
//! ```

mod global;
mod seasonal;

use std::fmt;

use crate::atmosphere::{ProfilePoint, VerticalProfile};

use self::seasonal::SeasonalProfile;

/// Top of every reference atmosphere (km above mean sea level): Annex 1 § 1
/// gives its profile to 100 km, and the equations of Annex 2 end at
/// Z = 100 km.
const TOP_KM: f64 = 100.0;

/// The season of an Annex 2 reference atmosphere, at the location in
/// question.
///
/// Annex 2 gives the mid- and high-latitude profiles for summer and for
/// winter, and one low-latitude profile for all four seasons. It gives no
/// spring or autumn profile for mid and high latitudes, so neither does this
/// crate; the choice between the two is the caller's. The season is local:
/// in the southern hemisphere, January is summer.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Season {
    /// The summer profiles, Annex 2 § 1.2.1 and § 1.3.1.
    Summer,
    /// The winter profiles, Annex 2 § 1.2.2 and § 1.3.2.
    Winter,
}

/// Validation error from [`ReferenceAtmosphere::seasonal`].
///
/// Later releases may add variants: the enum is `#[non_exhaustive]`, so a
/// `match` on it outside this crate needs a wildcard arm, even while it has
/// one variant.
///
/// ```
/// use itu_rf::p835::{ReferenceAtmosphere, ReferenceAtmosphereError, Season};
///
/// match ReferenceAtmosphere::seasonal(f64::NAN, Season::Summer) {
///     Err(ReferenceAtmosphereError::Latitude) => {} // NaN is no latitude
///     Err(other) => panic!("another error: {other}"),
///     Ok(_) => panic!("a NaN latitude accepted"),
/// }
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum ReferenceAtmosphereError {
    /// The latitude is NaN or infinite, or its magnitude is above 90°.
    Latitude,
}

impl fmt::Display for ReferenceAtmosphereError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let msg = match self {
            Self::Latitude => "latitude must be finite and within −90…+90°",
        };
        f.write_str(msg)
    }
}

impl std::error::Error for ReferenceAtmosphereError {}

/// Pins `#[non_exhaustive]` on `ReferenceAtmosphereError` from outside the
/// crate, where doctests are compiled and the attribute binds: each
/// `compile_fail` block differs from the compiling block before it only in the
/// wildcard arm it leaves out, so it fails for that reason alone. Without the
/// attribute the `match` would be exhaustive and the `compile_fail` block would
/// compile. Not part of the public surface.
///
/// Rustdoc checks the error code after `compile_fail` only on a nightly
/// toolchain; on stable a block passes whatever error stops it. So each
/// block differs from its compiling twin in one place only, and
/// `cargo +nightly test --doc --all-features NonExhaustivePins` also checks
/// the codes.
///
/// ```
/// use itu_rf::p835::ReferenceAtmosphereError;
///
/// fn input(error: ReferenceAtmosphereError) -> &'static str {
///     match error {
///         ReferenceAtmosphereError::Latitude => "latitude_deg",
///         _ => "another input",
///     }
/// }
/// ```
///
/// ```compile_fail,E0004
/// use itu_rf::p835::ReferenceAtmosphereError;
///
/// fn input(error: ReferenceAtmosphereError) -> &'static str {
///     match error {
///         ReferenceAtmosphereError::Latitude => "latitude_deg",
///     }
/// }
/// ```
#[cfg(doctest)]
struct NonExhaustivePins;

/// An ITU-R P.835-7 reference atmosphere: temperature, total pressure and
/// water-vapour density from 0 km to 100 km above mean sea level.
///
/// Build it with [`global`](Self::global) (Annex 1) or
/// [`seasonal`](Self::seasonal) (Annex 2), and read it through
/// [`VerticalProfile`]. The [module docs](crate::p835) list the equations and
/// this crate's reading of them.
///
/// Two values compare equal when they are both global, or were built from the
/// same latitude magnitude and season. At 15° and below the season does not
/// change the profile, but it still takes part in the comparison.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReferenceAtmosphere {
    kind: Kind,
}

/// Which Annex a [`ReferenceAtmosphere`] follows.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Kind {
    /// Annex 1.
    Global,
    /// Annex 2, at `abs_latitude_deg`, the magnitude of the caller's
    /// latitude.
    Seasonal {
        abs_latitude_deg: f64,
        season: Season,
    },
}

impl ReferenceAtmosphere {
    /// The ITU-R reference atmosphere of Annex 1: one global profile.
    ///
    /// Recommends 1 names it for determining temperature, total pressure and
    /// water-vapour density against height "when a single global vertical
    /// profile of atmospheric parameters is needed". ITU-R P.676-13 calls it
    /// the mean annual global reference atmosphere. Annex 1 § 1.1 says its
    /// temperature and pressure are derived from the U.S. Standard
    /// Atmosphere, 1976.
    pub const fn global() -> Self {
        Self { kind: Kind::Global }
    }

    /// The seasonal reference atmosphere of Annex 2 at `latitude_deg`
    /// (degrees, positive north), in the local `season`.
    ///
    /// Up to 15° the low-latitude profile applies in either season; between
    /// 15° and 60° the profile is interpolated linearly in latitude; from 60°
    /// the high-latitude profile of the season applies (the
    /// [module docs](crate::p835) give the rule). A southern latitude uses its
    /// magnitude: Annex 2 says its profiles "may also be applicable" to the
    /// corresponding southern latitudes, and this crate applies them that way.
    ///
    /// Returns [`ReferenceAtmosphereError::Latitude`] for a latitude that is
    /// NaN or infinite, or whose magnitude is above 90°.
    ///
    /// It is `const`, so a fixed location's profile can be a constant.
    pub const fn seasonal(
        latitude_deg: f64,
        season: Season,
    ) -> Result<Self, ReferenceAtmosphereError> {
        let abs_latitude_deg = latitude_deg.abs();
        // NaN fails the comparison, and so does ±∞.
        if abs_latitude_deg <= 90.0 {
            Ok(Self {
                kind: Kind::Seasonal {
                    abs_latitude_deg,
                    season,
                },
            })
        } else {
            Err(ReferenceAtmosphereError::Latitude)
        }
    }
}

impl Default for ReferenceAtmosphere {
    /// The global reference atmosphere, [`ReferenceAtmosphere::global`]:
    /// recommends 1 names it for when a single global vertical profile is
    /// needed, and the seasonal profiles need a latitude and a season that
    /// only the caller knows.
    fn default() -> Self {
        Self::global()
    }
}

impl VerticalProfile for ReferenceAtmosphere {
    fn at(&self, height_km: f64) -> Option<ProfilePoint> {
        if !(0.0..=TOP_KM).contains(&height_km) {
            return None;
        }
        Some(match self.kind {
            Kind::Global => global::point(height_km),
            Kind::Seasonal {
                abs_latitude_deg,
                season,
            } => seasonal_point(abs_latitude_deg, season, height_km),
        })
    }

    fn top_km(&self) -> f64 {
        TOP_KM
    }

    /// The heights at which the profile's equations change, as the
    /// [module docs](crate::p835#breakpoints) list them.
    fn breakpoints_km(&self) -> Vec<f64> {
        match self.kind {
            Kind::Global => global::breakpoints_km(),
            Kind::Seasonal {
                abs_latitude_deg,
                season,
            } => {
                let (mid, high) = seasonal_pair(season);
                let low = SeasonalProfile::LowLatitude;
                // The profiles that `seasonal_point` gives a weight above 0
                // at this latitude; at 45° the high-latitude one has none.
                let read: &[SeasonalProfile] = if abs_latitude_deg <= 15.0 {
                    &[low]
                } else if abs_latitude_deg < 45.0 {
                    &[low, mid]
                } else if abs_latitude_deg == 45.0 {
                    &[mid]
                } else if abs_latitude_deg < 60.0 {
                    &[mid, high]
                } else {
                    &[high]
                };
                let mut heights: Vec<f64> = read
                    .iter()
                    .flat_map(|profile| profile.breakpoints_km().iter().copied())
                    .collect();
                heights.sort_by(f64::total_cmp);
                heights.dedup();
                heights
            }
        }
    }
}

/// The mid- and high-latitude profiles of `season`.
fn seasonal_pair(season: Season) -> (SeasonalProfile, SeasonalProfile) {
    match season {
        Season::Summer => (
            SeasonalProfile::MidLatitudeSummer,
            SeasonalProfile::HighLatitudeSummer,
        ),
        Season::Winter => (
            SeasonalProfile::MidLatitudeWinter,
            SeasonalProfile::HighLatitudeWinter,
        ),
    }
}

/// The Annex 2 profile at latitude magnitude `abs_latitude_deg` (0–90°), by
/// the latitude rule of Annex 2 § 1, at height `z_km` (0–100 km).
fn seasonal_point(abs_latitude_deg: f64, season: Season, z_km: f64) -> ProfilePoint {
    let (mid, high) = seasonal_pair(season);
    let low = SeasonalProfile::LowLatitude;
    if abs_latitude_deg <= 15.0 {
        low.point(z_km)
    } else if abs_latitude_deg < 45.0 {
        interpolate(
            low.point(z_km),
            mid.point(z_km),
            (abs_latitude_deg - 15.0) / (45.0 - 15.0),
        )
    } else if abs_latitude_deg < 60.0 {
        interpolate(
            mid.point(z_km),
            high.point(z_km),
            (abs_latitude_deg - 45.0) / (60.0 - 45.0),
        )
    } else {
        high.point(z_km)
    }
}

/// `a + weight·(b − a)` for each of the three quantities: this crate's reading
/// of "linearly interpolating" two reference atmospheres (Annex 2 § 1).
fn interpolate(a: ProfilePoint, b: ProfilePoint, weight: f64) -> ProfilePoint {
    let lerp = |from: f64, to: f64| from + weight * (to - from);
    ProfilePoint {
        temperature_k: lerp(a.temperature_k, b.temperature_k),
        pressure_hpa: lerp(a.pressure_hpa, b.pressure_hpa),
        water_vapour_density_g_m3: lerp(a.water_vapour_density_g_m3, b.water_vapour_density_g_m3),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    const SEASONS: [Season; 2] = [Season::Summer, Season::Winter];

    /// Heights for the comparisons below: the surface, each Annex 2 join and
    /// cut height, points inside the layers, and the top.
    const HEIGHTS_KM: [f64; 12] = [
        0.0, 4.0, 8.5, 10.0, 12.5, 15.0, 17.0, 30.0, 47.0, 72.0, 85.0, 100.0,
    ];

    fn seasonal(latitude_deg: f64, season: Season) -> ReferenceAtmosphere {
        ReferenceAtmosphere::seasonal(latitude_deg, season).expect("a valid latitude")
    }

    fn printed(season: Season) -> (SeasonalProfile, SeasonalProfile) {
        match season {
            Season::Summer => (
                SeasonalProfile::MidLatitudeSummer,
                SeasonalProfile::HighLatitudeSummer,
            ),
            Season::Winter => (
                SeasonalProfile::MidLatitudeWinter,
                SeasonalProfile::HighLatitudeWinter,
            ),
        }
    }

    /// The latitude rule returns the printed profiles exactly at its anchors:
    /// 0° and 15° give the low-latitude profile in both seasons, 45° the
    /// mid-latitude profile of the season, and 60° and 90° the high-latitude
    /// one.
    ///
    /// **Why:** Annex 2 § 1 puts 15° in the low-latitude range and 45° and 60° at the
    /// start of theirs, so each anchor returns its printed profile exactly.
    /// The interpolation run past 60° instead of holding the high-latitude
    /// profile (it would extrapolate at 90°), the low-latitude profile kept
    /// up to 45°, the season ignored or swapped at mid and high latitudes, or
    /// a `<=` at 45° or 60° (which hands the anchor to an interpolation that
    /// reproduces the printed profile only to rounding) fails here. A strict
    /// `<` at 15° would not: the interpolation weight there is 0.
    #[test]
    fn latitude_rule_returns_the_printed_profiles_at_its_anchors() {
        for season in SEASONS {
            let (mid, high) = printed(season);
            for z in HEIGHTS_KM {
                let low_point = Some(SeasonalProfile::LowLatitude.point(z));
                assert_eq!(seasonal(0.0, season).at(z), low_point);
                assert_eq!(seasonal(15.0, season).at(z), low_point);
                assert_eq!(seasonal(45.0, season).at(z), Some(mid.point(z)));
                assert_eq!(seasonal(60.0, season).at(z), Some(high.point(z)));
                assert_eq!(seasonal(90.0, season).at(z), Some(high.point(z)));
            }
        }
        // The seasons differ at 45° and 60°, so a swapped season shows.
        assert_ne!(
            seasonal(45.0, Season::Summer).at(0.0),
            seasonal(45.0, Season::Winter).at(0.0)
        );
    }

    /// 30° gives the mean of the low- and mid-latitude profiles, and 52.5°
    /// the mean of the mid- and high-latitude profiles of the season, in
    /// temperature, pressure and water-vapour density, at every test height;
    /// 20° gives one sixth of the way from low to mid latitude, and 50° one
    /// third of the way from mid to high latitude.
    ///
    /// **Why:** 30° and 52.5° are the midpoints of the two interpolation
    /// ranges, and 20° and 50° are off centre, so a weight measured from the
    /// wrong end of either range fails at them. A range of 30° used for the
    /// 45°–60° span, interpolation between the wrong pair (low and high), or a
    /// quantity left out of the interpolation fails at the midpoints too.
    #[test]
    fn interpolates_each_quantity_linearly_in_latitude() {
        let check = |got: ProfilePoint, a: ProfilePoint, b: ProfilePoint, weight: f64| {
            let expected = |x: f64, y: f64| (1.0 - weight) * x + weight * y;
            assert_relative_eq!(
                got.temperature_k,
                expected(a.temperature_k, b.temperature_k),
                max_relative = 1e-12
            );
            assert_relative_eq!(
                got.pressure_hpa,
                expected(a.pressure_hpa, b.pressure_hpa),
                max_relative = 1e-12
            );
            assert_relative_eq!(
                got.water_vapour_density_g_m3,
                expected(a.water_vapour_density_g_m3, b.water_vapour_density_g_m3),
                max_relative = 1e-12
            );
        };
        let low = SeasonalProfile::LowLatitude;
        for season in SEASONS {
            let (mid, high) = printed(season);
            for z in HEIGHTS_KM {
                let at = |latitude_deg: f64| seasonal(latitude_deg, season).at(z).unwrap();
                check(at(30.0), low.point(z), mid.point(z), 0.5);
                check(at(52.5), mid.point(z), high.point(z), 0.5);
                check(at(20.0), low.point(z), mid.point(z), 1.0 / 6.0);
                check(at(50.0), mid.point(z), high.point(z), 1.0 / 3.0);
            }
        }
    }

    /// A southern latitude gives the same profile as the northern latitude of
    /// the same magnitude in the same season: −30° equals 30°, −52.5° equals
    /// 52.5° and −90° equals 90°, as values and at every test height.
    ///
    /// **Why:** this crate applies the Annex 2 profiles to the southern
    /// hemisphere by magnitude. Passing the signed latitude to the rule would
    /// put every southern latitude in the low-latitude profile, and flipping
    /// the season for the southern hemisphere would give the other season's
    /// profile at mid latitudes.
    #[test]
    fn southern_latitudes_use_their_magnitude_and_the_callers_season() {
        for season in SEASONS {
            for latitude_deg in [30.0, 52.5, 90.0] {
                let north = seasonal(latitude_deg, season);
                let south = seasonal(-latitude_deg, season);
                assert_eq!(north, south);
                for z in HEIGHTS_KM {
                    assert_eq!(north.at(z), south.at(z));
                }
            }
        }
    }

    /// `seasonal` rejects a NaN or infinite latitude and one whose magnitude
    /// is above 90°, and accepts ±90°, 0° and −0°.
    ///
    /// **Why:** NaN fails every comparison of the latitude rule and would
    /// fall through to the high-latitude profile, and a latitude of 100°
    /// would be read as a high latitude; the error puts the fault at the call
    /// that caused it. ±90° are the poles, not errors.
    #[test]
    fn seasonal_rejects_non_finite_and_out_of_range_latitudes() {
        for bad in [
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            90.000_001,
            -90.5,
            180.0,
        ] {
            for season in SEASONS {
                assert_eq!(
                    ReferenceAtmosphere::seasonal(bad, season),
                    Err(ReferenceAtmosphereError::Latitude),
                    "{bad}"
                );
            }
        }
        for good in [90.0, -90.0, 0.0, -0.0] {
            assert!(ReferenceAtmosphere::seasonal(good, Season::Winter).is_ok());
        }
        assert_eq!(
            ReferenceAtmosphereError::Latitude.to_string(),
            "latitude must be finite and within −90…+90°"
        );
    }

    /// `at` returns a point at 0 km and at 100 km, and `None` for NaN, ±∞, a
    /// height just below 0 km and one just above 100 km, for the global and
    /// for a seasonal atmosphere; `top_km` is 100 km.
    ///
    /// **Why:** the trait promises `None` outside `0..=top_km`, both ends
    /// included. Without the check, a negative height would extrapolate the
    /// polynomials below the surface, a height above 100 km would run eq. 5
    /// or the exponentials past where they are printed, and NaN would fall
    /// through the regime tests to the last formula of each profile.
    #[test]
    fn heights_outside_0_to_100_km_give_none() {
        let profiles: [&dyn VerticalProfile; 2] = [
            &ReferenceAtmosphere::global(),
            &seasonal(37.0, Season::Summer),
        ];
        for profile in profiles {
            assert_eq!(profile.top_km(), 100.0);
            assert!(profile.at(0.0).is_some());
            assert!(profile.at(100.0).is_some());
            for bad in [
                f64::NAN,
                f64::INFINITY,
                f64::NEG_INFINITY,
                -1e-12,
                f64::from_bits(100.0_f64.to_bits() + 1),
                150.0,
            ] {
                assert_eq!(profile.at(bad), None, "{bad}");
            }
        }
    }

    /// Every reference atmosphere stands on mean sea level: its ground,
    /// `surface_km`, is 0 km, the default of the trait, where it has a point,
    /// and it has none a unit in the last place below it (the global profile,
    /// and the seasonal ones at 0°, 30°, 45°, 52.5° and 60° in both seasons).
    ///
    /// **Why:** P.835-7 defines its profiles from 0 km up, and the layered
    /// model takes its floor and the start of the layers of ITU-R P.676-13
    /// Annex 1 eq. 14 from the ground; a ground above 0 km would cut off the
    /// lowest part of every path from the surface, one below it would send
    /// rays where the profile has no point.
    #[test]
    fn every_profile_stands_on_mean_sea_level() {
        let mut profiles = vec![ReferenceAtmosphere::global()];
        for latitude in [0.0, 30.0, 45.0, 52.5, 60.0] {
            for season in SEASONS {
                profiles.push(seasonal(latitude, season));
            }
        }
        for profile in profiles {
            assert_eq!(profile.surface_km().to_bits(), 0.0_f64.to_bits());
            assert!(profile.at(profile.surface_km()).is_some());
            assert_eq!(profile.at(-f64::from_bits(1)), None);
        }
    }

    /// `Default` is the global reference atmosphere, and `global` and
    /// `seasonal` are `const fn`s: a constant built by `seasonal` at 45° S in
    /// summer is the mid-latitude summer profile.
    ///
    /// **Why:** recommends 1 names Annex 1 for a single global profile, and
    /// the seasonal profiles need inputs no default can supply; a default
    /// that picked a latitude would be this crate's invention. `const`
    /// lets a caller keep a profile in a constant; this stops compiling if
    /// either constructor loses it.
    #[test]
    fn default_is_the_global_atmosphere() {
        const GLOBAL: ReferenceAtmosphere = ReferenceAtmosphere::global();
        const MID_SUMMER: ReferenceAtmosphere =
            match ReferenceAtmosphere::seasonal(-45.0, Season::Summer) {
                Ok(atmosphere) => atmosphere,
                Err(_) => panic!("45° S is a valid latitude"),
            };
        assert_eq!(ReferenceAtmosphere::default(), GLOBAL);
        assert_eq!(
            ReferenceAtmosphere::default().at(12.0),
            Some(global::point(12.0))
        );
        assert_eq!(
            MID_SUMMER.at(12.0),
            Some(SeasonalProfile::MidLatitudeSummer.point(12.0))
        );
    }

    /// Over 0–100 km in steps of 50 m, every profile (global; each printed
    /// Annex 2 profile; the interpolated ones at 30° and 52.5°; and 75° S,
    /// which by its magnitude is the high-latitude profile) gives finite
    /// values with T > 0, P > 0 and falling strictly with height, and ρ ≥ 0.
    ///
    /// **Why:** the other tests look at chosen heights; this one sweeps the
    /// whole range, the interpolated profiles included. A pressure
    /// exponential with the wrong sign, or an Annex 1 pressure regime carried
    /// a layer past its bound, makes P rise somewhere on the grid, and a
    /// value that turns NaN, infinite or negative (eq. 4b's square root of a
    /// negative number, say) fails here wherever it happens. It does not look
    /// at the shape of T: the spot-value and bound tests pin that. The upward
    /// steps where the Annex 1 regimes meet (up to 1.6 × 10⁻⁵ of P) are far
    /// smaller than the fall over one 50 m step.
    #[test]
    fn every_profile_is_physical_from_0_to_100_km() {
        let mut profiles = vec![ReferenceAtmosphere::global()];
        for season in SEASONS {
            for latitude_deg in [0.0, 30.0, 45.0, 52.5, 60.0, -75.0] {
                profiles.push(seasonal(latitude_deg, season));
            }
        }
        for profile in profiles {
            let mut previous_pressure = f64::INFINITY;
            for step in 0..=2_000 {
                let z = f64::from(step) * 0.05;
                let p = profile.at(z).expect("inside 0–100 km");
                assert!(
                    p.temperature_k.is_finite() && p.temperature_k > 0.0,
                    "{profile:?} at {z} km: {p:?}"
                );
                assert!(
                    p.pressure_hpa.is_finite() && p.pressure_hpa > 0.0,
                    "{profile:?} at {z} km: {p:?}"
                );
                assert!(
                    p.pressure_hpa < previous_pressure,
                    "{profile:?} at {z} km: {p:?}"
                );
                assert!(
                    p.water_vapour_density_g_m3.is_finite() && p.water_vapour_density_g_m3 >= 0.0,
                    "{profile:?} at {z} km: {p:?}"
                );
                previous_pressure = p.pressure_hpa;
            }
        }
    }

    /// A scan of every profile (global; each printed Annex 2 profile; the
    /// interpolated ones at 30° and 52.5° in each season; and 15° and 45°,
    /// anchors) at 10 m steps from 10 m to 99.99 km for a change of formula:
    /// a second difference over the 10 m steps of the temperature above
    /// 10⁻³ K, of ln P above 5 × 10⁻⁶ or of ln ρ above 10⁻³, or the
    /// water-vapour density falling to zero, where the smooth parts give at
    /// most 3.1 × 10⁻⁴ K, 2.6 × 10⁻⁶ and 6.1 × 10⁻⁵ (this crate's
    /// measurement).  Every change it finds lies within 11 m of a listed
    /// breakpoint, and every listed breakpoint shows a change within 10 m,
    /// except the global profile's 91 km, where only the curvature of the
    /// temperature changes (eq. 4b starts level from eq. 4a).  The
    /// interpolated profiles list the union of their two neighbours', the
    /// anchor at 15° only the low-latitude profile's and the anchor at 45°
    /// only the mid-latitude profile's.
    ///
    /// **Why:** a change of formula that is not listed leaves a kink or a
    /// step inside an integration panel, and a listed height where nothing
    /// changes, one that is off by more than the scan's step, or one of a
    /// neighbour with no weight, costs a panel for nothing.  The scan is
    /// independent of the lists: it looks at the profile's values only.
    #[test]
    fn every_change_of_formula_is_a_listed_breakpoint() {
        let mut profiles = vec![ReferenceAtmosphere::global()];
        for season in SEASONS {
            for latitude_deg in [0.0, 15.0, 30.0, 45.0, 52.5, 60.0] {
                profiles.push(seasonal(latitude_deg, season));
            }
        }
        let step = 0.01;
        for profile in profiles {
            let listed = profile.breakpoints_km();
            let values = |z: f64| {
                let p = profile.at(z.min(100.0)).unwrap();
                (
                    p.temperature_k,
                    p.pressure_hpa.ln(),
                    p.water_vapour_density_g_m3,
                )
            };
            let mut found = Vec::new();
            for k in 1..10_000 {
                let z = f64::from(k) * step;
                let (below, at, above) = (values(z - step), values(z), values(z + step));
                let second =
                    |f: fn(&(f64, f64, f64)) -> f64| (f(&above) - 2.0 * f(&at) + f(&below)).abs();
                let wet = below.2 > 0.0 && at.2 > 0.0 && above.2 > 0.0;
                let ln_rho = |v: &(f64, f64, f64)| v.2.ln();
                let changes = second(|v| v.0) > 1e-3
                    || second(|v| v.1) > 5e-6
                    || (wet && (ln_rho(&above) - 2.0 * ln_rho(&at) + ln_rho(&below)).abs() > 1e-3)
                    || (below.2 > 0.0 && above.2 == 0.0);
                if changes {
                    found.push(z);
                }
            }
            for z in &found {
                assert!(
                    listed.iter().any(|b| (b - z).abs() <= step + 1e-3),
                    "{profile:?}: a change near {z} km is not listed in {listed:?}"
                );
            }
            for b in &listed {
                if profile == ReferenceAtmosphere::global() && *b == 91.0 {
                    continue;
                }
                assert!(
                    found.iter().any(|z| (b - z).abs() <= step * 1.001),
                    "{profile:?}: nothing changes near the listed {b} km"
                );
            }
        }
        for season in SEASONS {
            let (mid, high) = seasonal_pair(season);
            let low = SeasonalProfile::LowLatitude;
            let union = |a: SeasonalProfile, b: SeasonalProfile| {
                let mut heights = [a.breakpoints_km(), b.breakpoints_km()].concat();
                heights.sort_by(f64::total_cmp);
                heights.dedup();
                heights
            };
            assert_eq!(seasonal(30.0, season).breakpoints_km(), union(low, mid));
            assert_eq!(seasonal(52.5, season).breakpoints_km(), union(mid, high));
            assert_eq!(
                seasonal(15.0, season).breakpoints_km(),
                low.breakpoints_km()
            );
            assert_eq!(
                seasonal(45.0, season).breakpoints_km(),
                mid.breakpoints_km()
            );
        }
    }
}
