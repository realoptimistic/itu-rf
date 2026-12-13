//! ITU-R P.676-13 Annex 1 § 2.2 — slant paths through a layered atmosphere.
//!
//! [`LayeredAtmosphere`], [`CachingLayeredAtmosphere`] and
//! [`LayeredPathBreakdown`] are the public items; the method, its guards and
//! this crate's choices are documented on [`LayeredAtmosphere`], and what the
//! caching form keeps and how closely on [`CachingLayeredAtmosphere`], where
//! the published documentation shows them.
//!
//! The core is split so that its parts can be reused and tested alone:
//!
//! - the layer grid of eqs. 14–16d (`printed_grid`, `surface_grid`,
//!   `eq16_grid`), as a list of boundaries;
//! - the state at a height (`LayerState`): T, the dry and the vapour
//!   pressure, and N and n from ITU-R P.453-14 eqs. 1 and 2;
//! - the layer sum: the ray trace (`trace`), eqs. 17, 19b, 19c, 22b and 23
//!   and the central angle, from the boundaries and n alone, and the path
//!   (`path`) of § 2.2.1 on any grid rule with any source of γ, plus the
//!   straight part above the profile.  The climb is traced before any γ is
//!   evaluated, so a ray that has no path costs no line sums.  On the
//!   printed grid (`layer_sum_path`) it is the method of
//!   `slant_path_layer_sum` and `earth_space_layer_sum`;
//! - the integral of eq. 11 (`integral`, `integrated_path`): the climb of
//!   § 2.2.1 and the two legs of § 2.2.2, with the grazing height of eq. 20,
//!   by composite Gauss–Legendre quadrature, for any source of γ: the method
//!   of `slant_path`, `earth_space` and the two-endpoint form.
//!   `LayeredAtmosphere` takes γ from `layer_gamma_db_per_km`: the Annex 1
//!   § 1 line sums at every layer mid-point or quadrature node;
//! - the readings of the profile at the heights fixed by the profile alone,
//!   its breakpoints, the boundaries of eq. 15, the integral's edges and the
//!   fits about its troughs and bends (`integral::Readings`): from the
//!   profile itself, or from tables read from it once
//!   (`tables::ProfileTables`), which hold the same values bit for bit; and
//!   the table of γ per frequency (`tables::GammaTable`) from which
//!   `CachingLayeredAtmosphere` (`caching`) takes γ.  The entry points of both
//!   providers share one implementation (`guarded_path`,
//!   `two_endpoint_path`) and differ only in where these readings and γ come
//!   from;
//! - the two-endpoint form (`EndpointPair`), this crate's own step, which
//!   P.676-13 does not print: the central angle of the straight-line range
//!   on the sphere of eq. 12 (`chord_central_angle`), and the highest
//!   apparent elevation at the lower endpoint whose ray, by the integral with
//!   n alone, reaches the upper endpoint at that angle to within 1 mm
//!   (`elevation_for`: the climbing rays first; then the dipping ones, by one
//!   bracket (`first_dip`) where the profile shows that no higher one can
//!   join the endpoints (`Column::dips_are_monotone`, or, between the steps
//!   up of n·r below the lower endpoint, `no_higher_group_reaches`), and
//!   otherwise by a scan from 0° down (`highest_dip`); each root by Brent's
//!   method in `brent`).  What the integral needs of the profile seen from
//!   the lower endpoint does not depend on the elevation and is built once
//!   per call.
//!
//! The solver, its tolerance and every `None` of the two-endpoint form are
//! documented on [`LayeredAtmosphere`] and [`LayeredAtmosphere::between`].

use crate::atmosphere::{AtmosphericConditions, RfAtmosphereProvider, VerticalProfile};
use crate::p453::radio_refractivity;
use crate::p835::ReferenceAtmosphere;
use crate::units::{Decibel, Frequency, gigahertz};

use self::integral::{Column, DipMark, FromProfile, Quadrature, Readings};
use super::{specific_attenuation_h2o, specific_attenuation_o2};

pub use self::caching::CachingLayeredAtmosphere;

mod caching;
mod integral;
mod tables;

/// R_E (km), the average Earth radius of eq. 12, which § 2.2.1 also gives as
/// the usual r_1 of a path from the surface.
pub(crate) const EARTH_RADIUS_KM: f64 = 6_371.0;

/// The solver of [`LayeredAtmosphere::between`] stops once the ray it traces
/// reaches the upper endpoint's radius within this distance (km), 1 mm,
/// along the sphere through that endpoint: |ψ(φ) − ψ*|·r_upper at most
/// 10⁻⁶ km.  This crate's choice: far below any path length that matters for
/// the attenuation, and far above the round-off in ψ, which is near
/// 10⁻¹⁴ rad.
const POSITION_TOLERANCE_KM: f64 = 1e-6;

/// A straight-line range shorter than the difference of the endpoint heights
/// by at most this much (km), 1 mm, is taken as the vertical path, which it
/// can only be up to round-off in the caller's positions; a range shorter by
/// more is `None`.  This crate's choice, the same 1 mm as
/// [`POSITION_TOLERANCE_KM`].
const VERTICAL_TOLERANCE_KM: f64 = 1e-6;

/// The largest number of trial elevations the solver of
/// [`LayeredAtmosphere::between`] evaluates in Brent's method, which gives
/// `None` rather than a result once they are used up, and in each bisection
/// that finds the lowest elevation with a ray, which then keeps the lowest
/// elevation it has found with one.  Bisection alone would halve a 180°
/// bracket to 10⁻¹⁵° in 58 steps.
const MAX_SOLVER_ITERATIONS: u32 = 100;

/// How many even steps of sin(φ/2) the scan for the highest dipping ray takes
/// from 0° down to the lowest dipping ray, beside the trial elevations of
/// `Column::dip_marks`.  This crate's choice: over 7 787 ranges through its
/// duct and layer test profiles, checked against a brute force, the scan left
/// 3 ranges with a ray below the highest with 8 steps (through the layer of
/// 1 g/m³, 0.07° to 0.08° lower) and none with 16 or 32 (with 32, one ray at
/// the edge of the 1 mm tolerance, 10⁻⁹° below, the rays between it and the
/// highest ending 1.0 mm from the far endpoint), at a mean of 30.1, 33.3 and
/// 37.7 traces per call; over 41 930 ranges next to the steps of the ITU-R
/// P.835-7 profiles all three gave the same ray at every range, at a mean of
/// 27.1, 30.6 and 37.7.  The marks and the searches about the extrema and
/// poles of ψ find most of the rays the steps alone would miss.
const DIP_SCAN_STEPS: u32 = 16;

/// The most rays the scan for the highest dipping ray traces, its
/// bisections and Brent's method included, before it stops and returns the
/// ray of the first bracket (`None` where that found none).
const MAX_DIP_TRACES: u32 = 1_000;

/// The smallest bracket (degrees) the solver still splits, on top of the
/// relative resolution of `f64`: 10⁻¹⁵°, where a trial elevation moves the
/// ray's far end by far less than [`POSITION_TOLERANCE_KM`] on any path away
/// from a pole of ψ (see `DipMarks::poles`) and from the rays just past the
/// jump next to a step down.  It keeps Brent's method from halving a bracket
/// around 0° down into the subnormal numbers.  Next to a pole, or below a
/// ray just past a jump, where neighbouring `f64` elevations can reach
/// ranges millimetres to kilometres apart, [`brent`] runs without it, down to
/// the resolution of `f64` ([`Resolution::Fine`]).
const ELEVATION_RESOLUTION_DEG: f64 = 1e-15;

/// The effective Earth-radius factor of the solver's first guess, the
/// straight line to the upper endpoint over an Earth of radius k·R_E.
/// k = 1/(1 + R_E·dn/dh) is 4/3 for a refractivity that falls by about
/// 39 N-units/km; the ITU-R P.835-7 reference atmospheres fall by 36 to
/// 53 N-units/km over their lowest kilometre (this crate's computation with
/// ITU-R P.453-14 eq. 2).  Only a starting point: the solver converges on
/// the traced ray whatever the factor, and its second guess is the straight
/// line with no refraction.
const FIRST_GUESS_RADIUS_FACTOR: f64 = 4.0 / 3.0;

/// The top (km) of the profiles that take the printed surface grid of
/// eqs. 14 and 15: § 2.2.1 gives i_max = 922 for the six reference standard
/// atmospheres it names, which it cites without a revision, whose profiles
/// are "defined for geometric heights up to 100 km".  The ITU-R P.835-7
/// profiles implemented in this crate end at 100 km too.
const PRINTED_TOP_KM: f64 = 100.0;

/// Thickness (km) of the first layer at the surface, the 0.0001 of eq. 14.
const FIRST_LAYER_KM: f64 = 0.0001;

/// The highest top (km) of a profile that the layered models read, and the
/// highest level of a `TabulatedProfile`: a profile whose top lies higher,
/// or is not finite, gives `None` at every entry point, and the cached model
/// reads nothing from it.  This crate's choice, ten times the 100 km top of
/// the ITU-R P.835-7 profiles and of the printed grid of § 2.2.1, above which
/// § 2.2.3 counts a path as in free space.  The integral's work and the
/// cached model's tables grow with the height of the top, whatever the path
/// (one reading of γ per kilometre up to the top, per frequency), so a far
/// top, such as a table whose heights were given in metres, would ask for
/// time and memory without bound.
pub(super) const MAX_TOP_KM: f64 = 1_000.0;

// ---------------------------------------------------------------------------
// Public types
// ---------------------------------------------------------------------------

/// The result of a layered slant path, from
/// [`LayeredAtmosphere::slant_path`], [`LayeredAtmosphere::earth_space`] or
/// [`LayeredAtmosphere::between`], or from
/// [`LayeredAtmosphere::slant_path_layer_sum`] or
/// [`LayeredAtmosphere::earth_space_layer_sum`].
///
/// ITU-R P.676-13 Annex 1 § 2.2.1 gives the attenuation two ways: the
/// integral of eq. 11, evaluated numerically, which `slant_path`,
/// `earth_space` and `between` take at every apparent elevation, and the
/// layer sum of eq. 13, which the two `_layer_sum` methods take (see
/// [`LayeredAtmosphere`]).  The bending and the excess path length come with
/// the method: with the integral, this crate's continuous forms of eqs. 22b
/// and 23 of §§ 2.2.4 and 2.2.5, and with the layer sum, those equations as
/// printed, as each field says.
///
/// Every field is finite: the methods return `None` rather than a value that
/// is NaN or infinite.  The struct is `#[non_exhaustive]` so that a later
/// field does not break code outside this crate.  Equation and section
/// numbers are those of ITU-R P.676-13 Annex 1.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct LayeredPathBreakdown {
    /// The gaseous attenuation A_gas, as a positive magnitude: the layer sum of
    /// eq. 13, Σ a_i γ_i, or the integral of eq. 11, ∫ γ / sin φ dh. 0 dB below
    /// 1 GHz, this crate's floor.  Never negative: a profile whose states lie
    /// so far outside the conditions of Annex 1 that its line sums give a
    /// negative total (a table of temperatures some tens of kelvin, or degrees
    /// Celsius passed as kelvin) gives `None` instead.
    pub attenuation: Decibel,
    /// The atmospheric bending (rad) of § 2.2.4, positive when the ray bends
    /// toward the Earth.  From the layer sum it is eq. 22b, the sum of
    /// β_{i+1} − α_i over the interfaces between layers.  From the integral
    /// it is the change of the ray's direction, φ_1 − φ_end + ψ: the
    /// elevation where the ray starts, less its elevation at the last height
    /// it reaches inside the profile (the top, or the upper endpoint below
    /// it), plus the central angle it covers up to there.  Eq. 22b sums to
    /// the same identity over its layers, so the two forms are one quantity;
    /// the second is this crate's.
    ///
    /// The layer sum counts the bending only between the mid-points of the
    /// first and the last layer, so on a span of k layers it misses about
    /// 1/k of it (17 % from 10.0 to 10.5 km, 6 layers); the integral covers
    /// the whole span.
    ///
    /// For a negative elevation it is the sum over both parts of the path
    /// of § 2.2.2.  § 2.2.2 states that sum for the attenuation; applying
    /// it to the bending in the same way is this crate's reading.
    pub bending_rad: f64,
    /// The excess atmospheric path length (m) of § 2.2.5: the layer sum of
    /// eq. 23, Σ a_i (n_i − 1), or the integral that eq. 23 sums,
    /// ∫ (n − 1) / sin φ dh, whose form is this crate's; eq. 23 gives it in
    /// km.
    ///
    /// For a negative elevation it is the sum over both parts of the path,
    /// this crate's reading, as for [`bending_rad`](Self::bending_rad).
    pub excess_path_length_m: f64,
    /// The apparent elevation angle (degrees) at the lower endpoint: as the
    /// call gave it, or, from [`between`](LayeredAtmosphere::between), as
    /// its solver found it.  At a lower endpoint on a step of the profile,
    /// the integral measures it in the air just above the step for 0° and
    /// more, and just below it for a dip (see
    /// [Profiles that step](LayeredAtmosphere#profiles-that-step)).  The
    /// layer sum measures it in its first layer, with n at that layer's
    /// mid-point, whatever the endpoint's height.
    pub apparent_elevation_deg: f64,
    /// The angle (rad) at the Earth's centre between the two ends of the
    /// ray: the lower endpoint and the upper one.
    ///
    /// From [`between`](LayeredAtmosphere::between) it is the traced ray's,
    /// which matches the angle of the given range to within 1 mm along the
    /// sphere through the upper endpoint (see its docs).
    ///
    /// Not a P.676-13 output but this crate's geometry.  In the layer sum,
    /// the ray and the radii r_i and r_{i+1} to the ends of each layer form
    /// the triangle of eq. 17, whose angle at the centre is β_i − α_i; the
    /// central angle is the sum of these over the layers.  In the integral
    /// it is ∫ cot φ / r dh.  For a negative elevation it covers both parts
    /// of the path.  Above the top of the profile the ray is a straight line
    /// (n = 1, with the same Snell's invariant), whose central angle from r
    /// to r′ is the zenith angle at r minus the zenith angle at r′, taken in
    /// a form that keeps its digits between nearby radii (see
    /// [Above the profile](LayeredAtmosphere#above-the-profile)).  The
    /// printed 922-layer grid from the surface ends 0.457 km above a 100 km
    /// top; for an upper endpoint below that, the part of the last layer
    /// above the endpoint is taken back as such a straight line, where
    /// n − 1 is about 10⁻¹⁰.
    pub central_angle_rad: f64,
}

/// Gaseous attenuation, atmospheric bending and excess path length along a
/// slant path through a layered atmosphere, by ITU-R P.676-13 Annex 1 § 2.2,
/// from the apparent elevation angle at the lower endpoint or from two
/// endpoints and the straight-line range between them.
///
/// The atmosphere is a [`VerticalProfile`], chosen at construction: the
/// ITU-R P.835-7 Annex 1 reference atmosphere by default, which P.676-13
/// calls the mean annual global reference atmosphere, and any other through
/// [`new`](Self::new), such as a table of levels, a
/// [`TabulatedProfile`](super::TabulatedProfile) read by the rules of
/// Annex 1 § 5.  Temperature, pressure and water-vapour density come
/// from the profile at every height the method looks at;
/// [`AtmosphericConditions`] plays no part.  The Earth's surface is the
/// profile's ground, [`surface_km`](VerticalProfile::surface_km): mean sea
/// level for the P.835-7 profiles, the lowest level of a table (see
/// [Heights](#heights)).  The entry points are
/// [`slant_path`](Self::slant_path), between two altitudes, and
/// [`earth_space`](Self::earth_space), from a station to the top of the
/// profile, both from an apparent elevation angle; and
/// [`between`](Self::between), from two altitudes and a range, which is also
/// how the type implements [`RfAtmosphereProvider`].  All three take the
/// integral of eq. 11; [`slant_path_layer_sum`](Self::slant_path_layer_sum)
/// and [`earth_space_layer_sum`](Self::earth_space_layer_sum) give the
/// printed layer sum of eq. 13 instead (see [Two methods](#two-methods)).
/// Equation and section numbers below are those of P.676-13 Annex 1.
///
/// The type holds its profile and nothing else, so it is `Copy` and
/// `PartialEq` when the profile is, and two of them are equal when their
/// profiles are; [`RainAtmosphere`](crate::p838::RainAtmosphere) is `Copy`
/// and `PartialEq` in the same way when its inner provider is.  Its type
/// parameter has no bound on the struct, nor on [`new`](Self::new) and
/// [`profile`](Self::profile); the methods that trace a path need a
/// [`VerticalProfile`].
///
/// `slant_path`, `earth_space` and their layer-sum forms take the apparent
/// elevation angle at the lower endpoint, the input of the P.676-13 method
/// (Annex 1 § 5, item 7, calls it the apparent rather than the free-space
/// elevation angle); converting a free-space elevation is not part of this
/// crate.  `between` solves for that angle itself: see
/// [Two endpoints and a range](#two-endpoints-and-a-range).
///
/// As an [`RfAtmosphereProvider`], `one_way_loss` is the attenuation of
/// `between`, and the [`AtmosphericConditions`] it is given are not read: the
/// profile replaces their temperature, pressure and humidity, and the rain
/// rate is for [`RainAtmosphere`](crate::p838::RainAtmosphere), which wraps
/// this type like any other provider.
///
/// Unlike [`ClearAirAtmosphere`](super::ClearAirAtmosphere), it needs no
/// oxygen equivalent height, covers 1–1 000 GHz, the range of Annex 1
/// (recommends 1), and takes the water vapour at every height from the
/// profile rather than from the surface.  It is far slower: the line sums
/// run once per quadrature node, 224 times on a path from the surface to a
/// 100 km top (the layer sum, once per layer, 922 times), where one uncached
/// `ClearAirAtmosphere` call runs them once.  For many calls at a frequency,
/// [`CachingLayeredAtmosphere`] traces the same rays, bit for bit, and takes
/// γ from a table per frequency, at a fraction of the cost; in this crate's
/// measurements the table stayed within 3.4 × 10⁻⁷ of these line sums, and
/// the bound it states is 5 × 10⁻⁷ (see [`CachingLayeredAtmosphere`] for
/// where and how it was measured).
///
/// ```
/// use itu_rf::p676::LayeredAtmosphere;
/// use itu_rf::units::{Frequency, gigahertz};
///
/// let atmosphere = LayeredAtmosphere::default(); // ITU-R P.835-7 Annex 1
/// let f = Frequency::new::<gigahertz>(20.0);
///
/// // A station 200 m above mean sea level, 10° above the horizon, to the
/// // top of the profile.
/// let up = atmosphere.earth_space(f, 200.0, 10.0).expect("a path the method covers");
/// assert!(up.attenuation.value() > 0.0);
/// assert!(up.bending_rad > 0.0); // the ray bends toward the Earth
///
/// // From 9 km at 0.5° below the horizontal to 11 km: the ray dips first.
/// let dip = atmosphere.slant_path(f, 9_000.0, 11_000.0, -0.5).expect("clears the surface");
/// assert!(dip.attenuation.value() > 0.0);
///
/// // No ray leaves the surface downward.
/// assert!(atmosphere.slant_path(f, 0.0, 11_000.0, -0.5).is_none());
///
/// // Two endpoints and the straight-line range between them.
/// let link = atmosphere.between(f, 200.0, 11_000.0, 150_000.0).expect("in sight");
/// assert!(link.apparent_elevation_deg > 0.0);
/// // It is `slant_path` at the elevation it solves for.
/// let elevation = link.apparent_elevation_deg;
/// assert_eq!(atmosphere.slant_path(f, 200.0, 11_000.0, elevation), Some(link));
///
/// // The printed layer sum of the first path, which approximates the integral.
/// let printed = atmosphere.earth_space_layer_sum(f, 200.0, 10.0).expect("0° or more");
/// assert!((printed.attenuation.value() / up.attenuation.value() - 1.0).abs() < 1e-3);
/// ```
///
/// # Two methods
///
/// § 2.2.1 gives the attenuation of a path as the integral of eq. 11 and
/// says it may be evaluated numerically; it then approximates that integral
/// by the sum of eq. 13 over thin layers.  This type offers both:
///
/// | Entry point | Apparent elevation at the lower endpoint | Method |
/// |---|---|---|
/// | `slant_path`, `earth_space` | every elevation, the dips of § 2.2.2 included | [The integral](#the-integral) of eq. 11, evaluated numerically |
/// | `between`, `one_way_loss` | every elevation, solved for | The integral: `slant_path` at the solved elevation, bit for bit |
/// | `slant_path_layer_sum`, `earth_space_layer_sum` | 0° and above; `None` for a dip into the profile | [The layer sum](#the-layer-sum), as printed |
///
/// Why the integral everywhere: a path computed by one method throughout
/// changes smoothly as its elevation changes, through 0° as well, save next
/// to the heights the profile lists as breakpoints, where it can jump (see
/// [The integral](#the-integral)).  The solver of `between` depends on that,
/// since it homes in on a ray by comparing where neighbouring trial rays
/// end, and with the same method on both sides its breakdown is exactly what
/// `slant_path` returns at the elevation it found.  The quadrature is also
/// the cheaper route from the surface: it evaluates γ at 224 nodes up to a
/// 100 km top, where the printed grid evaluates it in each of 922 layers
/// (0.67 ms against 2.5 ms per path at 22.235 GHz, as this crate timed it).
///
/// Eq. 13 replaces the integral by one term per layer, with γ and n read at
/// the layer's mid-point and the ray bent only where it crosses from one layer
/// into the next.  The integral is evaluated far more closely than that, to
/// about 10⁻¹¹ of the attenuation at 1° and above (see [Accuracy of the
/// integral](#accuracy-of-the-integral)), so the difference between the two
/// methods is the discretisation error of eq. 13.  How large it is depends on
/// where the path runs (details under [Accuracy of the layer
/// sum](#accuracy-of-the-layer-sum), all this crate's measurements):
///
/// - at 1° and above, from the surface of the global reference atmosphere,
///   whose first layers are 10 cm thick, about 10⁻⁵ of the attenuation;
/// - at 1° and above, from a raised lower endpoint, where the first layer is as
///   thick as the printed grid makes it at that height: at 1°, up to 2.5 × 10⁻³
///   below 75 km and 4 × 10⁻³ above it; at 90°, up to 1.4 × 10⁻³;
/// - across a step of the profile, far more, and at every elevation alike:
///   each layer takes the profile at its mid-point for its whole thickness,
///   so a layer that straddles a step counts the air on one side as if it
///   were on the other.  In the seasonal ITU-R P.835-7 profiles at 183.31
///   GHz, the layer sum from 14.95 to 15.45 km at 45° in summer, across the
///   15 km end of the water vapour, misses 96 to 97 % of the attenuation (11
///   to 12 % at 22.235 GHz), and from 9.95 km to the top at 45° in winter,
///   across the 10 km step, it is 60 % too high at 1° and 50 % at 90°;
/// - toward the horizontal, far more: at 0°, up to 14 % of the attenuation on a
///   span within one printed layer (1 to 10 m), about 5 % over 100 m, 4 % over
///   0.2 km, 2 × 10⁻² from 97.5 km to the top and 1.8 × 10⁻³ from the surface
///   to the top; at 0.5°, up to 7.5 × 10⁻³ from 97.5 km to the top.
///
/// The bending of eq. 22b leaves out the refraction in the lower half of
/// the first layer and the upper half of the last: roughly 1/k of it on a
/// span of k layers, about a sixth (17 %) from 10.0 to 10.5 km.  A layer
/// sum of the dips of § 2.2.2 would rebuild its layers from the grazing
/// height by eqs. 16a–16d, which move whenever that height crosses a
/// boundary of eq. 15, so its result would step; this crate implements no
/// such form.
///
/// The two `_layer_sum` methods are there for a caller who needs the
/// printed procedure exactly, for instance to reproduce results computed
/// with it.  They stop at 0°, and give `None` for a ray that would dip
/// into the profile.  § 2.2.1 notes one more limit of the layer sum: below
/// 1°, eqs. 19a–19c may have no solution in a ducting profile.
///
/// # The layer sum
///
/// What [`slant_path_layer_sum`](Self::slant_path_layer_sum) and
/// [`earth_space_layer_sum`](Self::earth_space_layer_sum) evaluate, at every
/// apparent elevation of 0° or more, below the top of the profile:
///
/// 1. **Layers.** A path from the surface (0 km) to the top of a profile
///    that ends at 100 km, as every ITU-R P.835-7 reference atmosphere does,
///    takes the layers of eqs. 14 and 15: δ_i = 0.0001·e^{(i−1)/100} km, from
///    10 cm at the surface, with i_max = 922.  The last layer, δ_922 =
///    0.999 66 km thick from h_922 = 99.457 km, ends at 100.457 km; its
///    mid-point, 99.957 km, is inside the profile.  Every other path takes
///    eqs. 16a–16d between its lower height and its upper height, or the top
///    of the profile when that is lower: i_lower by floor (eq. 16a), i_upper
///    by ceiling (eq. 16b), the layers i_lower to i_upper − 1, and the
///    thicknesses rescaled by m (eq. 16c) so that the layers of eq. 16d fill
///    the span exactly.  The layers count from the profile's ground, since
///    § 5 item 5 starts the sum at the height of the Earth's surface: over a
///    ground above 0 km, as a table's lowest level is, eqs. 16a and 16b take
///    each height above the ground, which preserves the progression
///    "relative to the surface of the Earth" that § 2.2.1 asks of them, and
///    a path from the ground starts with the 10 cm of eq. 14, rescaled by
///    eq. 16c.  The 922 printed layers are those of a ground at 0 km.
/// 2. **Layer values.** Each layer takes the profile at its mid-point,
///    h_i + δ_i/2: the temperature T, the total pressure P and the
///    water-vapour density ρ.  From them come e = ρT/216.7 (eq. 4), the dry
///    pressure P − e (§ 5, item 2), the refractive index n_i of ITU-R
///    P.453-14 eqs. 1 and 2, as § 2.2.1 prescribes, and the specific
///    attenuation γ_i = γ_o + γ_w from the line sums of § 1 (eqs. 1–9), the
///    sums that [`specific_attenuation`](super::specific_attenuation) runs.
/// 3. **The ray.** β_1 = 90° − φ, where φ is the apparent elevation angle;
///    r_1 = R_E + h_lower with R_E = 6 371 km (eq. 12); β_i by eq. 19b and
///    α_i by eq. 19c, Snell's law in polar coordinates, which keeps
///    n_i·r_i·sin β_i equal to n_1·r_1·sin β_1; and the path length a_i
///    through each layer by eq. 17.  Eq. 18a, which P.676-13 deprecates, is
///    not used.
/// 4. **Sums.** A = Σ a_i γ_i (eq. 13), the bending Σ (β_{i+1} − α_i) over
///    the interfaces between layers (eq. 22b), and ΔL = Σ a_i (n_i − 1)
///    (eq. 23).
///
/// A few expressions are evaluated in exact rewrites of their printed forms,
/// which keep their digits in `f64`.  cos β_i is √(1 − s²), s the arcsine
/// argument of eq. 19b, written √((1 − s)(1 + s)).  Eq. 17 is
/// δ_i(2r_i + δ_i) / (r_i cos β_i + √(r_i² cos² β_i + 2r_iδ_i + δ_i²)), the
/// printed form multiplied through by its conjugate: in the printed form the
/// two terms nearly cancel on a thin layer of a steep path.  In eqs. 15,
/// 16a, 16c and 16d the differences of nearly equal exponentials are taken
/// with `exp_m1` and `ln_1p`, and the last boundary of eq. 16d is the upper
/// height itself, which the equation gives there in exact arithmetic.
///
/// # The integral
///
/// With r = R_E + h and n(h) from the profile by ITU-R P.453-14 eqs. 1 and
/// 2, eq. 12 keeps n·r·cos φ equal to its value c at the lower endpoint,
/// n_1·r_1·cos φ_1.  Write G(h) = n(h)·r − c, which is 0 where the ray runs
/// level and positive where it climbs; then sin φ = √(G·(2c + G)) / (c + G).
/// Along the ray, from its start to the top of the profile, or to the upper
/// endpoint if that is lower:
///
/// - the attenuation is eq. 11, ∫ γ(h) / sin φ(h) dh, with γ from the same
///   line sums as the layer sum;
/// - the excess path length is ∫ (n − 1) / sin φ dh, the integral that
///   eq. 23 sums over layers; this form is this crate's;
/// - the central angle is ∫ cot φ / r dh, this crate's geometry;
/// - the bending is φ_1 − φ_end + ψ, the change of the ray's direction: its
///   elevation at the start, less its elevation at the last height it
///   reaches inside the profile (the top, or the upper endpoint below it),
///   plus the central angle it covers up to there.  Eq. 22b sums to the same
///   identity over its layers.  This form is this crate's.
///
/// This crate's numerics:
///
/// - **The turning point.**  1/sin φ grows as (h − h_p)^(−1/2) near a height
///   h_p where the ray runs level, which no quadrature rule in h resolves.
///   Each panel (below) is integrated in its own variable v, h = h_p + v²,
///   dh = 2v dv, about the turning point h_p of the part of the profile it
///   lies in, which leaves a smooth integrand; with any h_p at or below the
///   panel the substitution leaves the integral as it is, and h_p only
///   decides how well the rule converges.  A
///   leg that starts level takes h_p there.  A climb that starts at φ > 0
///   takes the turning point that the same profile, continued below the
///   endpoint, gives the ray: the grazing height of the ray at −φ, if it
///   lies at or above the next breakpoint below (or the ground), and
///   otherwise the point where G, continued below that breakpoint as a
///   quadratic, falls to 0.  The quadratic starts from G at the breakpoint
///   as the part of the profile above meets it, G at the breakpoint's own
///   value plus the step of n·r there where the profile steps, with the
///   slope and curvature G has just above it.  A panel that starts at a
///   breakpoint takes the same continuation of the part of the profile above
///   it, so that a kink just above a turning point does not spoil the panel
///   above the kink, and so does a leg that starts on a listed breakpoint (a
///   climb from an endpoint there, at 0° too, or the leg back up of a dip too
///   shallow to leave it; the leg down of such a dip lies below the
///   breakpoint and turns at its own start).  The continuation takes a slope
///   of n·r of at least 0.25 (only a layer of strong gradient or a duct has
///   less), save at a breakpoint where the profile only changes slope and
///   the part above rises more slowly than that, as at the levels of a table
///   through such a layer: there it takes that part's own slope.  A panel
///   over which G falls toward a listed breakpoint at its top, as it does
///   below the least n·r of a trapping layer that lies on a breakpoint (a
///   level of a table), is integrated the other way up, h = h_q − v², about
///   the point above the breakpoint where G, continued up from the part
///   below with its slope and curvature at the top, falls to 0: there
///   1/sin φ peaks at the top of the panel.  Neither rule touches a profile
///   whose n·r rises with height, at least as fast as that, below and above
///   each of its breakpoints, as the ITU-R P.835-7 profiles do.  Through the
///   tables of [`TabulatedProfile`](super::TabulatedProfile)'s docs, a ray
///   that passes such a least n·r nearly level is 2.3 km off at the far end
///   over 315 km without the second rule, and one that turns just below a
///   level where n·r rises slowly above it 0.34 m off over 60 km without the
///   first (this crate's measurements).  Where a climb's turning point
///   passes from the one choice to the other, the two agree: this crate
///   measured the central angle there to change by at most 2.4 × 10⁻¹⁷ rad
///   more than its slope gives, 1.6 × 10⁻⁷ mm at the far end.  Near the
///   endpoint the rule converges only on a turning point close to the ray's
///   own: over a climb's first panel, from a turning point a few units in
///   the last place below the endpoint, this crate measured that one taken
///   a quarter of a metre too deep moves the far end by a kilometre, and
///   one taken at the breakpoint below, up to 4 units lower than the ray's,
///   by up to 6 mm.  So the search for the grazing height does not read past
///   a breakpoint where the part of the profile above it could already have
///   met the ray's invariant (see
///   [Negative apparent elevation angles](#negative-apparent-elevation-angles--222)).
/// - **No cancellation.**  Near grazing, n·r and c agree to many digits, so
///   G is assembled from small terms about an anchor height h_a where the
///   leg starts: (n(h) − n_a)·r + n_a·(h − h_a) + (n_a·r_a − c).  The first
///   subtracts two refractivities, the second takes the height offset from
///   the quadrature itself, and the third is n_a·r_a·sin²φ / (1 + cos φ).
///   Within 1 mm of the anchor, closer than `f64` heights resolve the
///   subtraction, n(h) − n_a is a parabola with the slope and curvature of
///   the anchor's side of the profile, joining the subtraction 1 mm away; a
///   listed breakpoint nearer than that cuts the parabola short there.  Its
///   curvature is that at the anchor, from a difference centred on it over
///   2 m on either side, wherever the anchor's part of the profile reaches
///   that far both ways, and otherwise, next to a breakpoint, the top or the
///   ground, from two steps of 2 m to the side where it does; where it
///   reaches that far on neither side, as between the levels of a table a
///   few metres apart, from two steps of half its reach on the side where
///   it reaches farther (at least a millimetre in all; with no curvature
///   there, a ray through a table's surface duct, turning between two levels
///   5 m apart, is 2.8 mm off at the far end over 60 km).  Through a
///   layer only tens of metres thick the curvature changes over a few metres,
///   and the value two metres off would put a ray that turns up to a few
///   metres below a panel edge or an endpoint up to 0.51 mm off at the far
///   end; with the curvature at the anchor, 3.1 µm (this crate's measurements
///   through the test layers of 1, 2 and 3 g/m³ of water vapour at 1 km and
///   the surface duct, against an evaluation of their formulas in 40-digit
///   arithmetic).  A
///   dip of 10⁻²⁴ km still has a depth, and the central angle follows the
///   elevation smoothly all the way to 0°.
/// - **Turning points next to a breakpoint.**  `f64` heights next to a
///   listed breakpoint lie a unit in the last place apart, while the part of
///   a leg between its turning point and a breakpoint just above it adds a
///   central angle that grows as the square root of their distance, fully
///   where the profile steps there and in proportion to the change of the
///   slope of n·r where it only changes formula.  So a ray that turns below a
///   listed breakpoint (below the lower endpoint), closer to it than the span
///   of the near forms of the part of the profile below (1 mm, or less where
///   the next breakpoint down is nearer), is taken in the frame of the
///   breakpoint: the search for the grazing height solves its depth under
///   the breakpoint from G of the part below, carried up to it, and that
///   part's parabola, which keeps every digit however small the depth is;
///   both legs start at that depth, run up through the part below on its
///   parabola, and cross the breakpoint where it lies, reading the part
///   above, plus the step of n·r there, on that part's parabola for their
///   first millimetre above it.  A ray that turns at the breakpoint or above
///   it, within half a unit in the last place, is placed on it and turns in
///   the part above: its legs start at that part's reading, with that part's
///   slope and curvature for their first millimetre.  Where the profile steps
///   there, the ray's invariant c is compared with n·r of the part above and
///   of the part below, each carried to the breakpoint, and the nearer part
///   is the ray's: the rays of the part below that the search puts on the
///   breakpoint from above (from a lower endpoint more than 1 mm above it,
///   where the search reads the heights next to the breakpoint by
///   differences of the refractivities) start from the breakpoint's own
///   value, of that part, as rays that turn on it.  Where the own value is
///   the part above, or the profile only changes formula there, and the lower
///   endpoint's parabola reaches down to the breakpoint, the search for the
///   grazing height reads that parabola at the heights that round onto the
///   breakpoint too, where the difference of the refractivities would move a
///   root by a fifth of a unit in the last place.  Where n·r steps down going
///   up, the rays just past the jump of ψ there cross the breakpoint with G
///   of the part above within the rounding of 0; their legs take that G as
///   the search found it, and G of the part below from it less the step, so
///   that the difference of the two readings, which rounds, neither takes it
///   to 0 nor moves it.  Those that turn farther below the breakpoint than
///   that span start from their grazing height as an `f64` height, where n·r
///   misses the ray's invariant by up to half a unit in the last place of the
///   height times the slope of n·r, some 3 × 10⁻¹⁵ km at 47 km.  Where G at a
///   breakpoint above that start, one where the profile steps, comes within
///   10⁻⁵ km of 0 as that start reads it, their legs read G there and on up
///   in the lower endpoint's frame instead, from the ray's own drop below n·r
///   at the lower endpoint, and end at their end's own height, not at the
///   depth the search found above the rounded start: the square root of G at
///   the breakpoint sets how far such a ray reaches past it, and the part of
///   the leg between the breakpoint and an endpoint a few units in the last
///   place above it covers millimetres of range.  Where a ray's legs change
///   to that frame, at G of 10⁻⁵ km at the breakpoint, the far end moves by
///   about 0.1 µm (this crate's measurement).  In this crate's sweeps from 5
///   units in the last place to 1 µm above every breakpoint of the ITU-R
///   P.835-7 profiles (level links, links rising 2 km and paths to the top),
///   the far end moved between neighbouring `f64` elevations by at most 3.3 nm
///   among the rays that level off on a step's breakpoint or above it, by at
///   most 3 nm among those that turn next to a breakpoint where the profile
///   only changes formula, on either side of it, and by about 0.2 µm at most
///   among those that turn just below a step up of the global profile.  Started
///   from the `f64` height their grazing height rounds to, the last would jump
///   by 9 to 41 mm; started from an anchor on a breakpoint where the profile
///   only changes formula without a parabola, the rays there would jump by up
///   to 1.4 mm.  From 1 mm above, where the lower endpoint's parabola gives way
///   to the difference of the refractivities as it does above any height, the
///   far end of the rays that turn on a breakpoint or above it, or next to one
///   where the profile only changes formula, moved by up to about 50 nm.  What
///   remains, in this crate's measurements:
///   - As the turning point passes below a breakpoint, the far end moves as
///     the square root of its depth there, with a vertical tangent: fully
///     where the profile steps, where the rays that turn below it start at
///     the edge of the step gap, and in proportion to the change of the slope
///     of n·r where it only changes formula, so that there the far end need
///     not move out as the elevation falls (at 10 km at 45° in summer, where
///     n·r rises 1.7 % faster just below the breakpoint than just above it,
///     it falls back by up to 0.04 mm from 1 000 units in the last place
///     above).  `f64` elevations resolve that depth only to the rounding of G
///     at the breakpoint, about 10⁻¹⁶ of the ray's drop below the lower
///     endpoint and of the step there, so the far end jumps between the first
///     of them past the breakpoint, and from more than 1 mm above between
///     the rays that the search puts on the breakpoint and the first one
///     below it, by an amount that grows about as the square root of the
///     height of the lower endpoint above the breakpoint.  Over the steps up of
///     the P.835-7 profiles (level links and links rising 2 km, 0.5 GHz) that
///     is up to 6 µm from 1 mm above the global profile's steps, and up to
///     0.16 mm from 1 m, 1.4 mm from 100 m, 6 mm from 1 km and 12 mm from 5 km
///     above a step.  At 10 km in the winter profiles at 30° and 45°, where the
///     breakpoint's own value lies metres above the part below and the step
///     sets the rounding of G, it is some tens of µm already from a few units
///     in the last place above the step, and 0.09 mm from 1 mm above.  Next to
///     a breakpoint where the profile only changes formula it is up to 0.05 µm
///     from 1 mm, 2 µm from 1 m, 0.02 mm from 100 m, 0.05 mm from 1 km and
///     0.21 mm from 5 km above (at 10 km in the seasonal profiles at low and
///     mid latitudes in summer).
///   - Past the jump next to a step down, the far end falls as the square
///     root of G at the breakpoint's side above, which `f64` elevations
///     resolve only to the rounding of the ray's drop there: next to the jump
///     it steps between neighbouring `f64` elevations by up to 3 µm from 1 mm
///     above the 47 km steps down of the seasonal profiles at 52.5° and 45°
///     in summer, 0.07 mm from 1 m, 1 mm from 100 m and 3.3 mm from 1 km
///     above, along a curve that the rays past it follow to within 0.5 µm,
///     falling as the elevation falls.
///   - From a lower endpoint exactly on a step, dips shallower than about
///     10⁻⁷° level off below the step within less than the resolution of
///     `f64` heights there, and where they climb on through the step the
///     central angle moves in small jumps, up to about 7 mm at the far end
///     2 km higher (from the global profile's 20.063 km), and up to a quarter
///     of a millimetre between two endpoints on the step.  Below the endpoint
///     no `f64` height separates those dips' legs from it, so n·r there rises
///     at the rate n alone, without the gradient of n.  The far end therefore
///     moves with the elevation less than from 5 units in the last place
///     below the step, up to 4.3 % less (at 8.5 km at high latitude in
///     winter, where that is 5 µm for a dip to −2 × 10⁻⁹° and 0.1 mm for one
///     to −2 × 10⁻⁸°), 1.4 × 10⁻³ less at 32.162 km, up to 1.8 × 10⁻⁴ less at
///     47 and 48 km, and under 10⁻⁵ less from 71 km up.
///   - From a lower endpoint exactly on a breakpoint where the profile only
///     changes formula (every inner level of a table; 10 km in the seasonal
///     profiles at low and mid latitudes in summer, the listed 23.3065 km
///     switch of the water vapour in the global one), the dips take the
///     anchor of the side below, as on a step, and a root within its near
///     forms is traced in the frame of the breakpoint, from that anchor.
///     From the 0.5 km level of a table whose least n·r lies below it, the
///     2 km level of a sounding, 10 km at 0° and 45° in summer, 23.3065 km in
///     the global profile and 30 km at 60° in winter, over 2 001 dips from
///     −10⁻¹⁰° to −10⁻⁶° the far end never moved back toward the endpoint as
///     the dip deepened, and every level link from 0.1 to 20 mm had a ray;
///     the far end lies up to 0.59 mm from that of the same dip from 1 mm
///     below (0.06 mm at 23.3065 km), the square root of the depth below a
///     breakpoint above.  From an anchor on the breakpoint itself, which has
///     no near forms on either side, those far ends would jump by up to
///     11 mm, and up to 41 of 200 such level links would have no ray (this
///     crate's measurements).
/// - **Panels.**  Composite 8-point Gauss–Legendre quadrature on panels
///   whose edges are fixed heights: every 6 km from the profile's ground
///   (0 km in the ITU-R P.835-7 profiles), the first panel halved five times
///   toward the ground (to 187.5 m), and the heights the profile lists as
///   [`breakpoints_km`](VerticalProfile::breakpoints_km), where it changes
///   formula.  A fixed edge gives way to a breakpoint that lies within
///   0.75 km of it and also within half its own height above the ground of
///   it.  The edges do not depend on the ray: only the panel at each end of a
///   leg moves with it, and a panel that shrinks to nothing adds nothing.
///   Across the zone of a trough (below) the panels are those of the ray's
///   own change of variable, which also end at the edges inside the zone,
///   about a bend (below) they also end at heights graded about it, which
///   follow from the profile and the leg's own span, and toward an end where
///   n·r falls with height (below) they end at heights graded toward it.
/// - **Troughs.**  Where n·r has a local minimum between listed
///   breakpoints, as in a trapping layer, the rays whose invariant lies
///   close to that least value pass it nearly level.  With G_m, G at the
///   least value, and a, half the curvature of n·r there, 1/sin φ peaks
///   over a height of about √(G_m/a), a few metres or much less for the rays
///   that reach farthest, which no rule on a panel hundreds of metres long
///   resolves.  Where n·r at one of the heights at which a ray is checked
///   for a duct lies below that at both neighbours, by more than the
///   rounding of n·r, the least value is found by a golden-section search
///   on n·r in a difference form, and n·r about it is fitted by least squares
///   with a Chebyshev series of degree 16, over 64 heights spread across the
///   metres in which it rises by 1 m, with the series' Taylor expansion
///   within half the fit's span of the least value.  The fit leaves out the height the
///   search found, whose own value the search tends to pick where the
///   rounding of the profile is low, and averages that rounding over its
///   heights.  The trough's zone runs from the height below where n·r stops
///   rising going down (or the breakpoint or the ground there) to the one
///   above where it stops rising going up (or the breakpoint, the top or the
///   end of the legs).  A least value that no such height separates from the
///   end of the legs, where n·r at the end lies below that at the last height
///   below it and rises with height at the end, or where that last height
///   lies below both the one before it and the end, is found the same way,
///   and the legs end in its zone; its fit may reach above the end, where the
///   profile carries on.  A dip from a lower endpoint just above such a least
///   value, whose invariant lies above it, turns between the two.  Across the
///   zone a leg is integrated in a variable t, about the least value h_m:
///   h − h_m = s·sinh t with s = √(G_m/a) for a ray that passes it,
///   h − h_m = u_G·cosh t for a ray that turns u_G above it, and
///   h − h_m = u_0·e^t for a ray whose invariant is the least value itself.
///   G there is the ray's own G at the least value, from its drop below n·r
///   at the lower endpoint, plus n·r less its least value from the fit, or
///   from the difference of the refractivities beyond it, so that nothing of
///   the size of n·r at the start of the leg enters it.  The panels in t are
///   one unit wide and also end at every eighth of the zone's depth below the
///   least value and at the fixed edges inside the zone, so that none is
///   longer than the panel it stands in for; below the zone the panels end an
///   eighth of that depth under its floor, and twice as far down each time.
///   A trough above the lower endpoint is found once per call, one below it
///   only where a ray's own search for its grazing height passes it or reads
///   on just below its root (see [Negative apparent elevation
///   angles](#negative-apparent-elevation-angles--222)), so that neighbouring
///   rays take the same troughs.  A trough thinner than the spacing of those
///   heights can go unseen, as a duct can.
/// - **Bends.**  A layer tens of metres thick between listed breakpoints, of
///   water vapour say, can make the slope of n·r dip to a least value while
///   n·r itself still grows with height.  For a ray that crosses such a layer
///   at a small elevation, or turns next to it, G and 1/sin φ then change by a
///   large share within those tens of metres, too fast for the rule on a panel
///   of several hundred metres to follow.  The integral looks for such layers
///   in windows of four successive boundaries of eq. 15 (about 1 % of the
///   height apart) between listed breakpoints: where the slope of n·r across
///   the middle span of a window lies below that across the span under it and
///   no higher than that across the span over it, and curves there on a scale
///   √(|s|/κ) shorter than half the fixed panel that holds it (s the slope, κ
///   the second derivative of the slope with height), the window shows a bend.
///   The legs then end their panels at heights graded about it: u, 2u, 4u, …
///   above and below the middle of the span of least slope, u the spacing of
///   the boundaries there, while that is shorter than the panel.  The same
///   holds where the least slope lies below 0, on the flank of a trapping
///   layer, whose trough (above) the legs cross in its own variable; there the
///   graded heights serve the parts of the legs outside the trough's zone.
///   Where the least slope is above 0, a leg that starts inside the layer
///   takes G there from a least-squares fit of n·r about it, a Chebyshev
///   series of degree 32 over 128 heights spread across ±8u, halved until its
///   last terms fall to the rounding of (n − 1)·r, whose rise between two
///   heights comes from a recurrence of the differences of the Chebyshev
///   polynomials, which keeps its digits however close the two are: next to
///   the turning point of a ray that runs nearly level, G read from the
///   profile's refractivities would carry their rounding, a few 10⁻¹⁵ km, and
///   the fit averages it out.  The integral examines the windows along the
///   path, those below the lower endpoint as the searches for grazing heights
///   read them, and those past either end of the path and below a dipping
///   ray's turning point while they lie within a bend's reach: while the slope
///   of n·r across each changes on a scale shorter than 1.5 times the panel,
///   the lesser of √(|s|/|κ|) and |s|/|s′| (s′ the first derivative of the
///   slope), which for the test profiles' layers runs out some nine times
///   their width from them.  A leg that starts within one spacing of the
///   boundaries below the top of a bend's reach takes the graded heights above
///   the bend moved part of the way onto the next fixed panel edge above them,
///   and one that starts at that top or above it takes none of them; the same
///   holds at the bottom of the reach for a leg that ends near it.  A leg
///   takes a moved height by where it has moved to, so that the height comes
///   into the leg or leaves it only where its panel has no width.  So the
///   heights a leg takes follow from the profile and its own span alone,
///   whichever rays have met the bend, and the results move continuously with
///   the elevation and the endpoint heights: in this crate's sweeps across the
///   reaches of the test layers' bends, with rays turning and endpoints lying
///   at the graded heights inside the ramps among them, the far end departed
///   from a smooth curve by at most 0.9 µm between neighbouring `f64`
///   elevations (next to the elevated duct's trough, whose rays there jitter
///   by up to 3.2 µm with or without the graded heights, aside) and by about
///   0.2 µm between neighbouring `f64` endpoint heights.  The ITU-R P.835-7
///   profiles have no bend, and none of their windows lies within a reach:
///   their slope of n·r has a least value only over the lowest kilometre of
///   the seasonal profiles up to 34° of latitude in summer and 42° in winter,
///   where it curves on at least 3.3 times the panel, and it nowhere changes
///   on less than 2.17 times the panel (this crate's computation over every
///   window up to the top, for the seasonal profiles at every 0.5° of
///   latitude).  There the search costs a division and a few comparisons for
///   each boundary the integral reads anyway (see [Cost](#cost)).  A layer
///   thinner than about three quarters of the spacing of the boundaries is
///   resolved only in part, or goes unseen (see [Profiles with a
///   duct](#profiles-with-a-duct)).
/// - **Ends where n·r falls.**  Where n·r falls with height at the end of a
///   leg, as at an endpoint inside a trapping layer or a strong inversion, G
///   falls toward the end, and for a ray that arrives nearly level 1/sin φ
///   peaks there over a height of about G/s (s the fall of G per km), from
///   metres down to nanometres, far less than a panel, or over √(2G/q) just
///   below a least n·r, where G curves up (q its curvature) and that is
///   less.  The leg reads the slope and curvature of G at the end from the
///   cubic through G there and at three heights below it, a third of a
///   millimetre apart (a fifth of the way to the next listed breakpoint,
///   zone or start of the leg below the end, where that is nearer, with the
///   curvature then weighted by the square of that spacing's share of a
///   third of a millimetre, so that the rounding of G over closer points does
///   not rule it), and where G falls toward the end it takes every panel
///   outside a trough's zone in a variable θ with u = L·sin²θ: u the height
///   above the turning point that the panel's part of the profile gives the
///   ray, as for any panel, and L the distance from there to the point above
///   the end where G, continued up on that cubic's quadratic, falls to 0.
///   G is about proportional to the distance from either point next to it,
///   so the integrand in θ stays smooth at both ends of each panel, however
///   nearly level the ray arrives.  Its panels also end at heights graded
///   toward the end, at the smaller of that point's distance above the end
///   and √(2G/q), 1 mm at least, below the end, then twice, four times as far
///   and so on, down to the next listed breakpoint below the end or to the
///   start of the leg: across a layer the profile's own shape changes G
///   faster than a panel hundreds of metres long follows.  Below the end, the
///   rule stands again at each listed breakpoint toward which G falls from
///   below, reading the part of the profile below it the same way, for as
///   long as those parts fall: each takes its own point above its top and
///   its own graded heights, since a breakpoint may change the slope of n·r.
///   Within those three spacings of the end, G comes from the cubic rather
///   than from differences of the refractivities, whose rounding at `f64`
///   heights, some 10⁻¹⁶ km, is a large share of G there; at the lower
///   endpoint of a dip, G is the ray's K itself.  Whether a leg takes the
///   rule follows from the profile at its end alone.  As n·r at the end stops
///   falling, the point above the end rises without bound and the form tends
///   to the plain one; where G does not curve up going down, the graded
///   heights move down out of the leg, each where its panel has no width.
///   Where it does, as just above a least n·r, they keep starting at
///   √(2G/q), and the rule holds on in its limit, with no point above the end
///   and G next to the end still from the cubic, while the slope of G going
///   down at the end lies less than 10⁻⁶ per km below 0; beyond that, some
///   10 µm above the least n·r of this crate's test profile with an elevated
///   duct, the least value lies below the end, and the leg ends in its
///   trough's zone (above), whose change of variable resolves the peak of
///   1/sin φ just below the end.  The far end moves across that change by
///   about 1.5 µm for a level link at −0.003° (this crate's measurement),
///   about as much as either form differs from a 40-digit evaluation there.
///   A listed breakpoint within 4 units in the last place below the end, as a
///   level of a table that the endpoint repeats in another rounding, counts
///   as the end; one less than 10⁻¹⁰ km below it leaves the part of the
///   profile the end stands in too thin for the cubic, and the rule then
///   reads the part below the breakpoint, while the sliver above it is a
///   panel of its own, about the point above the end where G falls to 0 on
///   the sliver's own secant.  No leg of the ITU-R P.835-7 profiles takes the
///   rule, since their n·r rises at every end.  How closely such legs agree
///   with a 40-digit evaluation is under [Profiles with a
///   duct](#profiles-with-a-duct).
/// - **Ducts.**  A ray is ducted where G falls to 0 or below above its
///   turning point: at a node, at a panel edge, at the end of a leg, or at
///   any boundary of eq. 15, panel edge or breakpoint inside the leg, on
///   both sides of each listed breakpoint, where the profile may step.
/// - **Steps.**  Where n·r jumps down going down, at a breakpoint where the
///   profile steps, a descending ray whose invariant lies inside the jump
///   finds no height where eq. 20 holds (see
///   [Profiles that step](#profiles-that-step)).  The search for the
///   grazing height then closes on the jump itself; this crate tells it
///   from a root by the residual of eq. 20 there, far above the rounding of
///   its terms, and gives `None`.
///
/// ## Negative apparent elevation angles (§ 2.2.2)
///
/// A ray that leaves the lower endpoint below the horizontal first descends
/// to the grazing height h_G, where it runs level.  Eq. 20,
/// n(h_G)·(R_E + h_G) = n(h_1)·(R_E + h_1)·sin β_1, gives h_G, the first
/// height below h_1 where it holds, since the height decreases from the
/// station to the grazing height.  Where n·r rises with height without a
/// jump, eq. 20 has no other root; below a duct, where n·r falls with
/// height, it can have more, and where n·r jumps it can have none (see
/// [Profiles that step](#profiles-that-step)).  This crate solves eq. 20 for
/// the depth h_1 − h_G in the difference form of G: the boundaries of
/// eq. 15, the panel edges and both sides of the breakpoints below h_1,
/// taken downward, bracket the first root (the first at which G is at or
/// below 0, and the one above it), and bisection inside the bracket, on the
/// geometric mean while the ends differ by more than a factor of 4, finds it
/// to the resolution of `f64` relative to the depth, however small.  A duct
/// thinner than the spacing of those heights there (from 10 cm at the
/// ground to about 100 m 10 km above it) can go unseen.  Next to a trough (see
/// [The integral](#the-integral)) the search watches for a height where n·r
/// lies below its neighbours: where the ray's invariant lies above that
/// least value, the ray turns in the part of the trough's zone above it,
/// which those heights may have stepped over, and the root is solved in the
/// trough's frame.  Having found a root as usual, the search also reads n·r
/// at heights below it twice as far down each, and on down through the
/// heights it checks where n·r there comes back above the invariant: a
/// trough just below the root, whose zone the root lies in, is solved in its
/// frame too.  Where the profile steps
/// at a breakpoint whose own value lies above the part of the profile above
/// it (it belongs to the part below, as where the water vapour of the ITU-R
/// P.835-7 seasonal profiles ends at 15 km, and at 10 km at high latitude in
/// winter, or to neither part, as at 10 km at mid-latitude in winter), a ray
/// can level off in that part closer to the breakpoint than the first height
/// above it at which the search checks, 4 units in the last place up, while
/// n·r at the own value is still above its invariant.  The search therefore
/// takes n·r of the part above, carried down to the breakpoint, first: where
/// the ray's invariant has reached it, the root lies between the two
/// heights, and bisection finds it there, reading only the part above.  A
/// search that read on below would take a root a quarter of a metre under
/// the 15 km step at mid-latitude in summer, that of a ray that dips through
/// the step (this crate's measurement).  Which reading of a stepping
/// breakpoint the legs start from, where h_G lands on one, follows from the
/// ray's invariant (see [The integral](#the-integral)).  The result is the
/// sum of two legs that each start level at h_G, one up to the lower
/// endpoint and one up to the upper endpoint, both by the integral.
/// P.676-13 states this sum for the attenuation of a path from an elevated
/// earth station to the top of the atmosphere.  Applying the same sum when
/// the upper endpoint is inside the atmosphere, and to the bending and the
/// excess path length, is this crate's reading.  The layer-sum methods have
/// no form of this path and give `None` for it (see
/// [Two methods](#two-methods)).
///
/// ## Above the profile
///
/// Above the top of the profile the refractive index is 1 (§ 2.2.3 takes
/// n = 1 above 100 km) and nothing is absorbed: for an upper endpoint above
/// the top, the attenuation, the bending and the excess length end at the
/// top, and the central angle runs on in a straight line to the endpoint.
/// That line's central angle between two radii r and r′ is taken from the
/// distances s = √((r − p)(r + p)) along it from its lowest point, p from
/// the Earth's centre (p = c, the ray's invariant): atan2(p·(s′ − s),
/// p² + s·s′), with s′ − s = (r′ − r)(r′ + r)/(s + s′), and through the
/// lowest point atan2(p·(s + s′), p² − s·s′).  This form is this crate's;
/// the difference of the zenith angles at the two radii, the same angle,
/// cancels between nearby radii of a nearly level line.  The integral takes
/// r′ − r as the difference of the two heights, which R_E + h would round
/// away between heights less than a unit in the last place of the radius
/// apart, and the height r − p from the ray itself: r·(1 − cos φ) written
/// r·sin²φ/(1 + cos φ) for a line that leaves a lower endpoint above the
/// top, and G at the top less (n − 1)·r there for a ray that leaves the
/// profile.  The layer sum takes both as differences of the radii, r − c at
/// the top of its last layer, which its own error far exceeds.
/// From a lower endpoint at or above the top the whole ray is such a
/// straight line, with 0 dB, no bending and no excess length: a climb, or a
/// dip whose lowest point, r_1 cos φ at the central angle |φ|, stays at or
/// above the top, from where it climbs again to the upper endpoint.  From a
/// station there, nothing lies between it and space: `earth_space` gives the
/// empty path, every field 0 but the elevation.  A ray that would dip into
/// the profile from above is not covered, `None`, just as `between` does not
/// join two endpoints above the top whose straight line dips into it.  The
/// layer-sum methods give the same straight line, empty path and `None`.
///
/// # Guards and `None`
///
/// For `slant_path` and `earth_space`, and for their layer-sum forms, in this
/// order (`between` adds its own, under
/// [Two endpoints and a range](#two-endpoints-and-a-range)):
///
/// 1. A frequency that is NaN, infinite or above 1 000 GHz, the upper limit
///    of Annex 1: `None`.
/// 2. An altitude or the elevation that is NaN or infinite, or an elevation
///    whose magnitude is above 90°: `None`.
/// 3. A profile whose ground is not a height from 0 km up to below its top,
///    against the [`VerticalProfile`] contract, or whose top lies above
///    1 000 km (or is not finite): `None`.  An altitude below the ground counts
///    as the ground (0 m, mean sea level, in the ITU-R P.835-7 profiles; see
///    [Heights](#heights)).  The 1 000 km is this crate's ceiling: ten times
///    the 100 km top of the P.835-7 profiles, above which § 2.2.3 counts a path
///    as in free space, and it keeps a table whose heights were given in metres
///    from asking for time and memory that grow with its top whatever the path.
/// 4. A lower altitude above the upper one: `None`.
/// 5. Below 1 GHz, the lower limit of Annex 1, the attenuation is 0 dB:
///    this crate's floor, as in `ClearAirAtmosphere`, a step and not a
///    physical zero.  The bending, the excess path length and the central
///    angle do not depend on the frequency and are still computed.
/// 6. A lower endpoint at or above the top of the profile: the loss-free
///    straight line of [Above the profile](#above-the-profile) for an
///    elevation of 0° or more, and for a negative one while its lowest
///    point stays at or above the top; `None` for a negative elevation whose
///    line would dip into the profile (a ray that enters the atmosphere from
///    above is not covered).
/// 7. For a negative elevation from below the top: `None` from the
///    layer-sum methods, which have no form of § 2.2.2.  From `slant_path`
///    and `earth_space`, `None` from a lower endpoint on the ground, and
///    whenever the ray reaches the ground before it levels off, that is
///    when G stays above 0 at every one of the heights that bracket eq. 20
///    down to the ground (a ray that would level off within the rounding
///    of `f64` below the ground grazes the ground itself), and whenever it
///    meets a step of n·r that it cannot level off at, where eq. 20 has no
///    root ([Profiles that step](#profiles-that-step)).  The model knows no
///    terrain: the surface is the profile's ground, one height for the whole
///    path.
/// 8. A ducted ray: `None`.  In the layer sum, an arcsine argument of
///    eq. 19b or 19c is above 1; in the integral, G falls to 0 or below
///    above the turning point.  § 2.2.1 says this can happen at apparent
///    elevations below 1° where dN/dh < −157 N-units/km, as in some
///    radiosonde profiles, and not with the six reference standard
///    atmospheres it names (it cites them without a revision).  Between
///    their breakpoints the ITU-R P.835-7 profiles implemented in this crate
///    have no such gradient either, but where one of them steps down in n·r
///    going up, it acts as a duct of no thickness for the rays that reach it
///    nearly level.
/// 9. A profile with no point at a height the method needs, which the
///    [`VerticalProfile`] contract rules out inside
///    `surface_km()..=top_km()`: `None`.
/// 10. An attenuation, bending, excess path length or central angle that is
///     not finite, or a negative attenuation (from a profile far outside the
///     conditions of Annex 1; see
///     [`attenuation`](LayeredPathBreakdown::attenuation)): `None`.
///
/// # Heights
///
/// Altitudes are heights above mean sea level, as the P.835-7 profiles are.
/// A height from a satellite navigation receiver may be a WGS84 ellipsoidal
/// height, which differs from a height above mean sea level by the geoid
/// undulation, up to about a hundred metres: remove the undulation first.
///
/// The Earth's surface is the ground of the profile,
/// [`surface_km`](VerticalProfile::surface_km): 0 km in the P.835-7 profiles,
/// the lowest level of a [`TabulatedProfile`](super::TabulatedProfile), as
/// § 5 item 5 starts the sum of eq. 13 at the height of the Earth's surface
/// above mean sea level.  Everything the model takes from the surface it
/// takes from there: an altitude below the ground counts as the ground, as
/// an altitude below 0 m counts as 0 m over a ground at sea level; a ray that
/// would dip below it reaches the ground, and has no path; the radio horizon
/// is that of rays that graze it; the layers of eqs. 14 and 15, and the
/// boundaries of eq. 15 and the halved panels of the integral, count from
/// it.  Over a table from a station at 1.5 km, two endpoints at 2 km see each
/// other up to about 180 km, where they would up to 376 km over the global
/// profile from sea level (this crate's measurement).  The ground is one
/// height for the whole path; terrain along it is not part of this
/// model.  An endpoint placed on the ground moves the path: `between` then
/// reads the range as the chord between the two endpoints as placed, and the
/// apparent elevation it returns is that at the ground.  Over a table from
/// 1.5 km, a 2 km chord from 1 km up to 3 km is taken as a slant path from
/// 1.5 km to 3 km over a 2 km chord (48.6°, not the vertical path the
/// altitudes give), and two endpoints below the ground are two on it, with
/// no path.  A caller whose station lies below a sounding's lowest level
/// adds a level at the station's height instead (see
/// [`TabulatedProfile`](super::TabulatedProfile)).
///
/// # Two endpoints and a range
///
/// [`between`](Self::between), and through it
/// [`one_way_loss`](RfAtmosphereProvider::one_way_loss), take two altitudes
/// and the straight-line distance between the endpoints (the length of the
/// chord joining them, not a distance along the ground).  The method of
/// P.676-13 needs the apparent elevation angle at the lower endpoint as an
/// input; `between` solves for it, which is this crate's own step, not part
/// of the Recommendation:
///
/// 1. **Guards**, in this order: a range that is NaN, infinite, zero or
///    negative, a frequency that is NaN, infinite or above 1 000 GHz, an
///    altitude that is NaN or infinite, and a ground that is not a height
///    from 0 km up to below the top, or a top above 1 000 km or not finite,
///    give `None`.  An altitude below the ground counts as the ground (0 m in
///    the ITU-R P.835-7 profiles), and the range as the chord between the
///    endpoints so placed (see [Heights](#heights)); the lower of the two
///    altitudes is the lower endpoint, so swapping the endpoints cannot
///    change the result.  [`ClearAirAtmosphere`](super::ClearAirAtmosphere)
///    differs here: its min/max clamp takes the other endpoint's altitude in
///    place of a NaN one.
/// 2. **The central angle.**  Both endpoints are placed on the sphere of
///    eq. 12, r = R_E + h with R_E = 6 371 km, and the angle ψ* at the
///    Earth's centre between them follows from the range d by the law of
///    cosines, sin²(ψ*/2) = (d − Δh)(d + Δh) / (4 r_1 r_2), Δh the difference
///    of the heights.  A range shorter than Δh by up to 1 mm is the vertical
///    path, ψ* = 0, which it can only differ from by the rounding of the
///    caller's positions.  A range shorter still, or longer than r_1 + r_2,
///    joins no two points at those heights: `None`.
/// 3. **The rays.**  ψ(φ), the central angle at which the ray that leaves
///    the lower endpoint at the apparent elevation φ reaches the height of
///    the upper endpoint, comes from the integral with n alone, at every
///    elevation.  What the integral needs of the profile seen from the lower
///    endpoint (its panel edges, and the heights at which a ray is checked
///    for a duct) does not depend on φ and is built once per call.  Where
///    n·r rises with height without a jump, and ever more steeply (the test
///    under [Several rays](#several-rays)), ψ(φ) is continuous and falls
///    strictly from the lowest ray to 0 at the zenith, so one ray at most
///    joins the endpoints.  The ITU-R P.835-7 global profile meets that
///    between its breakpoints, in this crate's checks; at some breakpoints
///    the P.835-7 profiles step, and ψ(φ) jumps there (see
///    [Profiles that step](#profiles-that-step)).
/// 4. **The climbing rays** come first.  ψ falls as φ rises, from the lowest
///    climbing ray (the one at 0°, or, where that one is ducted, the lowest
///    that is not, found by bisection) to 0 at the zenith, and every elevation
///    in between has a ray, in any profile, steps included: a steeper ray has
///    the smaller cot φ at every height.  No two climbing rays therefore reach
///    the same range, and each lies above every dipping ray.  A ψ* in that
///    range is solved by Brent's method, started from the straight line over an
///    Earth of radius (4/3)·R_E and over R_E itself, until the traced ray's ψ
///    is within 1 mm of ψ* along the sphere through the upper endpoint,
///    |ψ − ψ*|·r_upper ≤ 1 mm: after four to seven traces, mostly five, the
///    0° ray included, in this crate's sweeps of climbs in the global profile
///    (see [Traces per call of `between`](#traces-per-call-of-between) for
///    whole calls).  A solver that uses up its 100 trial elevations gives
///    `None`, never its last guess.  Next to a band of ducted climbs, under a
///    trough above the lower endpoint whose least n·r lies below n·r there
///    (or such a least value on a listed breakpoint, as on a level of a
///    table), the climbs just above the band pass that least value nearly
///    level and reach ever farther, and neighbouring `f64` elevations reach
///    ranges from millimetres to kilometres apart (see [Profiles with a
///    duct](#profiles-with-a-duct)): Brent's method then runs down to the
///    resolution of `f64` and tries every elevation of its last bracket, and
///    where still no climb ends within 1 mm, the dipping rays are searched as
///    in step 5.
/// 5. **The dipping rays** reach further, from a lower endpoint above the
///    ground.  One bracket comes first, solved as for the climbing rays: from
///    the ray whose invariant is n·r at the ground (where n·r rises with
///    height, the ray that grazes the ground, eq. 20 with h_G on the ground,
///    whose ψ is then the largest) to 0°.  Where a duct, a strong gradient or
///    a step lets several dipping rays join the endpoints, `between` returns
///    the highest of them, which a scan looks for, down to the least n·r
///    below the lower endpoint, unless the profile shows that no higher
///    dipping ray can join them (see [Several rays](#several-rays)).  A ψ*
///    that no dipping ray reaches lies beyond the radio horizon: `None`.  So
///    does every ψ* beyond the 0° ray's from a lower endpoint on the ground,
///    which has no dipping rays.
/// 6. **The result** is the integral at the solved elevation, with the line
///    sums at every node: `slant_path` there, bit for bit.  Below 1 GHz the
///    attenuation is 0 dB, but only after the geometry, so a path with no
///    ray is `None` at every frequency.
///
/// Where n·r rises with height without a jump, every range from the vertical to
/// the radio horizon therefore has a ray within 1 mm, from a lower endpoint
/// exactly on a listed breakpoint too (see the breakpoints under [The
/// integral](#the-integral)).  Next to a step down of n·r some ranges have
/// none: the rays that dip through the step level off at once far below it, and
/// ψ jumps over them.  With the lower endpoint just above such a step, or on it
/// for the links that climb on past it, those ranges are wider, and from just
/// beside a step, as at the round heights where the ITU-R P.835-7 seasonal
/// profiles step, a band of nearly level elevations has no ray (see [An
/// endpoint on or next to a step](#an-endpoint-on-or-next-to-a-step)).  From an
/// endpoint on a step, a trial climb and a trial dip see the profile on
/// opposite sides of the step (see [Profiles that step](#profiles-that-step)).
/// Two endpoints at one height below the top of the profile, less than 1 mm
/// apart, are joined by the empty path at 0°, which ends within 1 mm of the
/// other endpoint.
///
/// **The radio horizon** is that of the profile's own refraction over its
/// ground: the range of the farthest ray the method has.  A horizon worked out
/// over an Earth of effective radius k·R_E lies elsewhere.  In the global
/// reference atmosphere this crate measured the horizon 3.7 % beyond the
/// straight-line horizon over an Earth of radius (4/3)·R_E, √(2kR_E
/// h_1) + √(2kR_E h_2), for endpoints within 100 m of the surface, 2.9 % beyond
/// it for two endpoints at 1 km, 1.6 % from the surface to 3 km, and short of
/// it for high endpoints: by 1.1 % for two at 10 km and 3.0 % for two at 20 km.
/// So a path inside the 4/3-Earth horizon, between high endpoints above all,
/// can still have no ray: `None`, which never means 0 dB.
///
/// Two endpoints both at or above the top of the profile are joined by a
/// straight line, n = 1: the result is `slant_path` at the straight line's
/// elevation at the lower endpoint, bit for bit, with 0 dB, no bending, no
/// excess length and that line's central angle, as long as the line stays
/// at or above the top.  One that dips below it would enter the atmosphere
/// from above, which is not covered: `None`.  The elevation comes from the
/// geometry in closed form, and rounding moves the far end by a few units in
/// the last place of the range and of the upper radius: in this crate's
/// checks, by under 10⁻⁴ mm between heights of 100 to 10 000 km over ranges
/// of 1 mm to 1 000 km, heights 1 unit in the last place apart included; by
/// under 0.3 mm up to 10⁸ km; and by more than the solver's 1 mm from about
/// 10⁹ km, where `f64` no longer resolves 1 mm, not even in ψ*.
///
/// `ClearAirAtmosphere` takes the same two altitudes and range but uses them
/// as a straight chord over a flat Earth, sin θ = Δh / range.  `between`
/// places them on a sphere and traces the refracted ray, which differs on a
/// long or a low path: two endpoints at the same height are a level path to
/// the flat chord, and a ray that dips between them here.  The rain term of
/// [`RainAtmosphere`](crate::p838::RainAtmosphere) keeps its flat chord when
/// it wraps this type.
///
/// ## Several rays
///
/// Where n·r falls with height somewhere (a duct), where it rises ever more
/// slowly over a layer (a strong gradient that is no duct yet), or where it
/// steps, ψ(φ) of the dipping rays is not monotone, and more than one ray of
/// the method can join the same two endpoints.  **`between` returns the ray
/// that leaves the lower endpoint at the greatest apparent elevation.**
/// Where n·r rises smoothly and ever more steeply that is the only ray.  A
/// duct or a strong gradient that forms below the height where it levels
/// off leaves it as it is, and the rays that pass through the layer appear
/// below it, so the rule keeps to one ray as the profile changes there.  A layer that
/// the ray itself passes moves it continuously, until the rays that level
/// off in the layer come to reach the range from above it, and the result
/// moves to that higher ray.  The rule picks a ray by geometry, not by
/// signal: rays that join the same two endpoints lose much the same to the
/// gases, and which of them arrives with the most power turns on how each
/// spreads or focuses on its way, which the method does not follow.
///
/// **The search.**  Every climbing ray lies above every dipping ray, and no
/// two climbing rays reach the same range (step 4 above).  For the dipping
/// rays, the bracket of step 5 finds one ray, or none.  The solver then
/// tests the profile, tracing no ray, for a condition under which no
/// dipping ray above the one found (or none at all, where it found none)
/// can join the endpoints: roughly, that n·r rises with height ever more
/// steeply below the lower endpoint, with no step there, and not much less
/// steeply above it.  The design notes (`docs/p676-13.md` in the source
/// repository) give the test in full.  Where it holds, the bracket's answer
/// stands, `None` included.  In the global reference atmosphere it holds for
/// every path below the 11.019 km breakpoint.  It fails:
///
/// - for the rays that level off below a breakpoint where n·r steps or its
///   slope drops, as at every breakpoint of the global profile but the
///   23.3065 km switch of the water vapour (at 91 km the step it reads is
///   2 × 10⁻¹⁹ km);
/// - where the refractivity falls ever faster with height, as over the
///   lowest kilometre of the ITU-R P.835-7 low-latitude profile and at the
///   latitudes up to about 40° that the seasonal profiles interpolate from
///   it;
/// - wherever a profile has a duct or a layer of strong gradient;
/// - from a lower endpoint on a breakpoint where n·r steps, whose own height
///   the test counts as below the endpoint.
///
/// Where the test fails only at steps up of n·r below the lower endpoint,
/// across which g = n / (dM/dh) does not grow going up, or at a step up at
/// the lower endpoint's own height, the dipping rays fall into groups: those
/// that level off between two such steps, above the highest and below the
/// lowest (the rays whose invariant lies inside a step have no grazing
/// height).  The same test, with those steps let through, shows ψ changing
/// strictly with the elevation within each group: the bracket's ray is the
/// only one of its group that joins the endpoints, and in each group above
/// it ψ is largest at the group's deepest ray, the one that levels off on
/// the step from the part of the profile above it.  The solver traces that
/// ray for each step between the bracket's ray and the lower endpoint, and
/// where each falls short of the range by more than twice the 1 mm, the
/// bracket's answer stands too, `None` beyond the radio horizon included.
/// In the ITU-R P.835-7 profiles it held only for a lower endpoint on, or
/// less than a metre above, the lowest step up of the global profile
/// (11.019 km) and of five seasonal ones (10 km at 45° in winter and at 52.5°
/// and 60° in summer, 8.5 km at 52.5° and 60° in winter), where the test
/// takes no slope between the step and the endpoint; from 3 m above those
/// steps, and next to every other step, it fails as the strict test does.
/// From 3 m above 11.019 km, for one, the rays that level off below the step
/// pass a growth of g of about 2 % across it, where the slope of n·r drops
/// as the temperature stops falling.  Over 4 000 ranges from 0° to beyond
/// the radio horizon, level links traced 7.0 rays per call from the global
/// profile's 11.019 km step and 8.0 from 1 mm above it, against 15.4 and
/// 30.4 for the scan alone, and gave the scan's ray at every range (this
/// crate's measurement).
///
/// Where it fails, a scan looks for the highest dipping ray, from 0° down to
/// the one found (or to the lowest dipping ray, where the bracket found
/// none):
///
/// - **Trial elevations.**  16 even steps of sin(φ/2), where
///   2 sin²(φ/2) = K / M_1 for the drop K of the invariant below n·r at the
///   lower endpoint, from 0° to the lowest dipping ray; and the rays that
///   level off at each listed breakpoint below the lower endpoint (at its
///   sides, 4 units in the last place away, and where the part of the
///   profile below it meets it), at the least n·r below the endpoint and at
///   the weakest slope of n·r there, on either side of the jump next to a
///   step down of n·r below the endpoint, next to a step up of n·r below it
///   (below), and just clear of the least n·r above it, beyond which the
///   rays near the endpoint's level are ducted; and, for each trough (see
///   [The integral](#the-integral)) below the lower endpoint, or above it
///   with its least n·r below n·r there, the ray whose invariant is that
///   least value, a pole of ψ (below), which is not traced.
/// - **Rays with no path** (ducted, with no grazing height, or none at
///   all) join nothing and are skipped, but the scan closes in on the edge of
///   each run of them by bisection, from the ray above the run and from the
///   ray below it, to the resolution of `f64`: next to a duct the rays reach
///   ever farther toward its edge.  It does not search a step gap, the
///   invariants inside a step up of n·r below the lower endpoint, nor the
///   jump next to a step down.  The invariants of a step gap have no grazing
///   height, save those next to the breakpoint that the search for it takes
///   within its rounding, which level off on the breakpoint as the ray the
///   scan tries there, the deepest that turns above the step.
/// - **Next to a step up.**  The rays that level off in the few units in the
///   last place between a step up of n·r below the lower endpoint and the
///   check height 4 units above it are the deepest that turn above the
///   step; from a lower endpoint a few units in the last place above the
///   step they are most of those rays, and the ones next to the breakpoint
///   reach farthest.  The deepest of them levels off on the breakpoint, where
///   its invariant makes it start from the part of the profile above (see
///   [The integral](#the-integral)).  The scan tries it wherever, by an
///   estimate from the profile alone, those rays can reach more than 10 µm
///   beyond the ray at the check height: in the global profile up to about
///   11 µm above its 11.019 km step, and up to 0.65 mm above its steps at
///   71.802 and 86 km; and within 1 mm above any step up, whatever the
///   estimate.  Elsewhere, more than 1 mm above the step, it leaves them
///   out, this crate's choice for the cost (each would add a trace to every
///   call whose scan passes the step), and over a band of range under 10 µm
///   wide just beyond 1 mm past the reach of the ray at the check height,
///   `between` returns a lower ray, one that dips through the step (up to
///   0.05° lower, at 10 km in the winter profiles at 30° to 52.5°).
/// - **Poles.**  ψ grows without bound toward the ray whose invariant is a
///   trough's least n·r, from either side (see
///   [Profiles with a duct](#profiles-with-a-duct)).  Where the trial ray on
///   one side falls short of ψ*, the scan closes in on the pole from it, at
///   a quarter, a sixteenth and so on of the way, until a trial ray reaches
///   ψ* or beyond it, has no path, or lies within the resolution of `f64` of
///   the pole, the side above the pole first.  Next to a trough above the
///   lower endpoint whose least n·r lies above n·r there, ψ can peak just
///   below 0°, before the first even step, where the rays that pass it
///   nearly level reach farther the deeper they dip until the dip itself
///   costs more: the scan searches below 0° as below any trial ray flagged
///   for it (below).  So it does next to a least n·r above the lower
///   endpoint that lies on a listed breakpoint where the profile only
///   changes slope, as on a level of a table
///   ([Profiles with a duct](#profiles-with-a-duct)), which is no trough.
/// - **Past the jump next to a step down.**  The rays just past the jump
///   reach the farther the nearer they pass level to the breakpoint's side
///   above, as the square root of G there, and next to the jump the far end
///   moves by up to some tenths of a millimetre from one `f64` elevation to
///   the next.  Where the trial ray past the jump falls short of ψ*, the scan
///   finds the first ray past the jump, by bisection over `f64` elevations on
///   the search for the grazing height alone, and searches the pair it forms
///   with the trial ray; it still does not search across the jump itself.
///   The pairs below either ray are solved to the resolution of `f64`
///   (below).
/// - **Extrema.**  A golden-section search looks for ψ to reach ψ* where
///   three neighbouring trial rays show ψ turning on the far side of ψ*,
///   below a trial ray that levels off at a least n·r (where ψ grows without
///   bound as the invariant approaches it) or just past the jump next to a
///   step down (where ψ falls back before it rises again), and between the
///   bracket's ray and a trial ray above it that reaches beyond ψ*: just
///   above the bracket's ray ψ falls short of ψ*, so ψ meets ψ* in between.
/// - **The root.**  The first pair of neighbouring trial elevations from the
///   top, both with a ray and no run without one between them, where ψ − ψ*
///   changes sign is solved by Brent's method, which next to a pole, and
///   below the trial ray past a jump or the first ray past it, runs down to
///   the resolution of `f64` and tries every elevation of its last bracket.
///   A ray with no path met by
///   Brent's method becomes a trial elevation of the scan, and a pair across
///   which ψ jumps over ψ* gives no ray; the scan goes on below either.  A
///   trial ray within the 1 mm is taken as it is, save that one above the
///   bracket's ray counts as another ray only where a trial ray between the
///   two, or one halfway, misses by more than the 1 mm or has no path, or
///   where the bracket's ray lies in a step gap or jump that starts at that
///   trial ray; otherwise the two are one ray, and the scan returns the
///   bracket's, bit for bit.  (The search for the grazing height puts the
///   invariants of a step gap within its rounding on the breakpoint, so each
///   is traced as the ray that levels off there and ends within the 1 mm
///   where that ray does; the bracket can stop on one of them, up to about
///   2 × 10⁻⁶° below that ray from a lower endpoint a few units in the last
///   place above a step up of the global ITU-R P.835-7 profile, by this
///   crate's measurement.)  The scan returns the bracket's ray where it finds
///   none higher, and also once it has traced 1 000 rays.
///
/// The scan resolves no finer than its trial elevations: where two rays that
/// reach the endpoint lie between the same two neighbours, about a turn of ψ
/// that no three trial rays reveal, it can pass over both, and returns a lower
/// ray it did find, or `None`.  The rays that dip through a step up of n·r
/// below the lower endpoint and turn just below it move continuously with the
/// elevation (see [The integral](#the-integral)), so a lone joining ray among
/// them is found.  This crate checked the scan against a brute force (ψ at
/// 50 000 to 60 500 trial rays on each path, 30 000 of them even steps of
/// sin(φ/2), 20 000 spread in logarithm, and more about the rays that level
/// off next to each breakpoint, past each jump, at each least n·r and least
/// slope of n·r below the lower endpoint, and about every trial ray of the
/// scan, bisected at the edges of every run without a ray, and a
/// golden-section search about every extremum; a ray counts as the highest
/// where every ray between it and the highest the brute force finds ends
/// within 1 mm).  On 70 paths next to the steps of the ITU-R P.835-7
/// profiles (the global profile and the seasonal ones at 0°, 30°, 45°, 52.5°
/// and 60°: level links and links rising 2 km from an endpoint on each of 19
/// steps, and from 1 mm and 0.5 to 1 km above 8 breakpoints, 7 of them steps,
/// 599 ranges each up to 1.25 times the 4/3-Earth horizon), `between` returned
/// the highest ray at all 41 930 ranges, and `None` only where the brute force
/// found no ray.  Over this crate's sweeps of 435 660 ranges next to the steps
/// up of those profiles, from 5 units in the last place to 100 m above them, it
/// returned the highest ray a brute force found at each of the 186 354 ranges
/// up to 1 000 units above the steps whose breakpoint takes the value of the
/// part above, and at each of the 1 252 ranges where the only joining ray dips
/// through a step up and turns just below it (1 132 level links just above the
/// global profile's 71.802 km), which the scan could pass over with those rays
/// traced from the `f64` height their grazing height rounds to.  Across the
/// band under 10 µm wide that only the rays next to a step up reach, it
/// returned a lower ray only from 1 mm above the step or farther, where the
/// scan leaves those rays out (above), and there the ray left out ends just
/// inside the 1 mm tolerance: 0.999 mm or more from the far end, at the 19 200
/// of the 130 450 ranges of this crate's sweep of that band where `between`
/// returned the lower ray.  Across the band of range at the top of ψ just past
/// the jumps next to the steps down of those profiles (level links from 5
/// units in the last place to 1 km above each of 25 steps down, 64 ranges
/// each), it returned the highest ray a brute force found at all but 44 of the
/// 11 200 ranges, and at those the brute force's higher ray ends within
/// 2 × 10⁻⁴ mm of the 1 mm tolerance, on one side of it or the other (the
/// brute force measures the chord, the solver the arc along the sphere).
/// About the reach of the trial ray past each of those jumps (level links 1 m
/// to 1 km above each step down; 81 ranges over 4 mm either side of that
/// reach, and 201 over the millimetre just short of it, where that ray passes
/// the far endpoint by just over the tolerance), it returned the highest ray
/// at every range but two, where its ray lies 10 units in the last place
/// (10⁻¹⁵°) below the brute force's, both within the 1 mm with a ray between
/// them just outside it.  On 13 paths through this crate's duct and layer
/// test profiles (7 787 ranges) it returned `None` only where the brute force
/// found no ray (1 059 ranges), and the highest ray at every other range,
/// save one in the surface duct, where its ray lies 1.1 × 10⁻⁹° above the
/// highest the brute force found, with the rays between the two ending just
/// over 1 mm from the far endpoint.
/// Next to a pole, a range that no `f64` elevation reaches within 1 mm has no
/// ray (see [Profiles with a duct](#profiles-with-a-duct)).  A `Some` is always
/// a ray of the method that ends within 1 mm of the endpoint, save for two
/// endpoints above the top more than about 10⁹ km apart (see the straight
/// line above).
///
/// # Accuracy of the integral
///
/// This crate measured the integral in the global reference atmosphere at
/// 1, 10, 22.235, 50, 60, 118.75, 118.76, 183.31, 325.15, 556.936, 752.03 and
/// 1 000 GHz, on 209 paths at each (spans from 1 m to 400 km, lower
/// endpoints from 0 to 99 km, elevations from −3° to 90°, both legs of
/// every dip), against two finer versions of the same integral: panels a
/// quarter as long with 12 nodes, and panels of 0.25 km with 16 nodes.  The
/// attenuation and the excess path length agree to 8.5 × 10⁻¹¹ of their value
/// and the central angle to 5.9 × 10⁻¹⁴ rad (far below the 1 mm at the far
/// end, 1.6 × 10⁻¹⁰ rad, of the two-endpoint form).  For climbs and dips
/// that start or level off within 4 m of the 11.019 km breakpoint, against
/// panels of 93.75 m with 16 nodes, they agreed to 1.1 × 10⁻¹² and
/// 4.6 × 10⁻¹⁴ rad, and for climbs at 0° and 10⁻⁹° from exactly that
/// breakpoint and the low-latitude profile's 52 km one, to 2.5 × 10⁻¹³ and
/// 5.3 × 10⁻¹⁵ rad.  (For the rays through a trapping layer, see
/// [Profiles with a duct](#profiles-with-a-duct).)  At apparent elevations of
/// 1°, 5°, 30° and 90°, at 10, 22.235, 60, 118.75 and 183.31 GHz, in the
/// global profile and the nine distinct seasonal ones of ITU-R P.835-7
/// Annex 2 (at 0°, 30°, 45°, 52.5° and 60° of latitude), on spans from 1 m to
/// 10 km and to the top, from lower endpoints every 250 m up to 20 km and
/// every kilometre above, and from on and up to 64 units in the last place
/// beside every breakpoint, against panels of 50 m with 16 nodes (of 1.5 km
/// on the paths to the top): the attenuation agrees to 1.5 × 10⁻¹¹ of its
/// value (at low latitude from 12 to 15 km at 1°, 183.31 GHz; to 2 × 10⁻¹² in
/// the global profile), the excess path length to 10⁻¹³ of its value, and the
/// bending and the central angle to 2 × 10⁻¹⁵ rad.  Compared with layer sums
/// on grids whose layers are split 16 and 32 times, at 1° and above, the
/// integral lies at the refined sums' limit: within 1.3 × 10⁻⁷ of the
/// attenuation from the surface, where the two refined sums differ by
/// 1.5 × 10⁻⁷.  A profile that lists no breakpoints is integrated less
/// accurately: with the list of the global reference atmosphere left out, the
/// attenuation moved by up to 5.1 × 10⁻⁴ and the central angle by up to
/// 2.5 × 10⁻⁶ rad.
///
/// # Accuracy of the layer sum
///
/// Eq. 13 approximates the integral of eq. 11.  This crate measured the gap
/// by running the same core on grids that split every printed layer into k
/// equal sublayers, cut at the top of the profile, which converge on eq. 11
/// as k grows.  From the surface to the 100 km top of the global reference
/// atmosphere, at 10, 22.235, 60, 118.75 and 183.31 GHz, the printed grid's
/// attenuation differs from the k = 32 grid's by at most 1.1 × 10⁻⁵ of its
/// value at apparent elevations from 1° to 90°, and the k = 16 and k = 32
/// results agree to 1.5 × 10⁻⁷.  At 0° the refined results converge slowly
/// (about as 1/√k), because the integrand of eq. 11 is singular where the
/// ray runs level, so their gap to the printed grid, 1.5 × 10⁻³, is a lower
/// bound; against the integral, which has no such trouble, the printed grid
/// is off by 1.8 × 10⁻³ there.
///
/// On short spans the gap grows as the layers get fewer.  P.676-13 warns
/// that "Equations (16a) to (16d) should be used with caution due to
/// possible degraded accuracy for slant paths where i_upper − i_lower < 50
/// (e.g. paths between two airborne platforms)".  Measured the same way at
/// the same frequencies, from 10.0 to 10.5 km (6 layers) and from 2.0 to
/// 2.2 km (11 layers): at most 3.4 × 10⁻⁵ of the attenuation at 30° and
/// above, 9.5 × 10⁻⁵ at 5° and 1.3 × 10⁻³ at 1° against the k = 32 grids;
/// at 0°, against the integral, 2.2 × 10⁻² and 4.2 × 10⁻².
///
/// Against the integral, which is converged far below these gaps (see [Accuracy
/// of the integral](#accuracy-of-the-integral)), this crate also swept the
/// layer sum over the same five frequencies at 1°, 2°, 5°, 10°, 30° and 90°:
/// lower endpoints at 0 m, 1 m, every 50 m up to 20 km and every 500 m above,
/// spans of 1 m, 10 m, 100 m, 0.5, 1, 2, 5 and 10 km and to the top, in the
/// global reference atmosphere and the nine distinct seasonal ITU-R P.835-7
/// profiles.  In the global profile the attenuation is off by at most
/// 1.1 × 10⁻⁵ of its value from 0 m and 1 m.  A raised lower endpoint starts on
/// a layer as thick as the printed grid makes it at that height, and the gap
/// there is larger: at 1°, 8 × 10⁻⁵ from 100 m, up to 2.5 × 10⁻³ from endpoints
/// below 75 km, and up to 4.1 × 10⁻³ from those at 75 km and above (from
/// 97.5 km to the top at 118.75 GHz); at 90°, up to 1.4 × 10⁻³ (from 86.5 to
/// 96.5 km at 22.235 GHz).  Below 1° the gap grows toward 0°, where the same
/// sweep in the global profile (lower endpoints from 0 m to 97.5 km, spans of
/// 1 m to 5 km and to the top) found, at 0°, up to 14 % on spans of 1 and 10 m,
/// 5.5 % on 100 m, 4.2 % on 0.2 km, 1.9 × 10⁻² from 97.5 km to the top and
/// 1.8 × 10⁻³ from the surface to the top; at 0.1°, up to 3.7 × 10⁻² on 10 m
/// and 1.6 × 10⁻² from 97.5 km to the top; at 0.5°, up to 7.5 × 10⁻³ from
/// 97.5 km to the top, and 1.6 × 10⁻⁵ from the surface.  A span inside one
/// printed layer is not refracted at all by the layer sum: level at its lower
/// end, the straight chord needs a path of √(2rδ) to rise by δ, where the
/// refracted ray needs about √(2krδ) with k ≈ 1.37 near the surface, so the
/// layer sum there is short by about 1 − 1/√k.  The mid-point of a layer can
/// also lie across a step of the profile from most of the layer, and then the
/// layer sum counts that part of the air with the values of the other side,
/// whatever the elevation.  Each seasonal profile has a span where this puts
/// the attenuation off by 10 % or more.  The largest cases lie at the 15 km
/// cut-off of the water vapour at 183.31 GHz, where a layer that straddles the
/// cut counts all its air as wet or all as dry, by the side its mid-point lies
/// on: at 45° in summer, from 14.95 to 15.45 km (first layer's mid-point above
/// the cut), the layer sum gives 3 to 4 % of the attenuation (at 22.235 GHz, 88
/// to 89 %); to the top, it gives 42 % too much from 14.9 km (mid-point below
/// the cut) and 90 % too little from 14.93 km (above it), at 1°.  At 45° in
/// winter, across the 10 km step, it gives 60 % too much at 183.31 GHz from
/// 9.95 km to the top at 1°, and 50 % at 90°.  The excess path length is off by
/// up to 3.8 × 10⁻³ of its value (from 97.5 km to the top), the bending by up
/// to 7 × 10⁻⁵ rad and the central angle by up to 3.7 × 10⁻⁵ rad, about 240 m
/// at the top of the profile (all at 1°); on a span that one layer covers, the
/// layer sum does not bend the ray at all.  This is why `slant_path` and
/// `earth_space` take the integral, while the layer-sum methods keep the
/// printed grid at every elevation they cover.
///
/// ## The grid at the ground and at the top
///
/// § 2.2.1 prints its 922 layers for the path from exactly 0 km to the top
/// of a 100 km profile, where the last layer ends at 100.457 km; any other
/// span takes eqs. 16a–16d, which rescale every layer so that the last one
/// ends at the upper height.  In the layer sum of `slant_path_layer_sum` and
/// `earth_space_layer_sum`, a lower endpoint moved off 0 km, or an upper one
/// moved below the top, therefore steps the result, by up to 9 × 10⁻⁶ of the
/// attenuation and of the bending (this crate's measurement over 1–500 GHz
/// and 0°–90°), about the accuracy of the layer sum itself there.  An upper
/// endpoint above the top keeps the printed grid.  Over a ground above 0 km
/// every span takes eqs. 16a–16d, counted from the ground (see
/// [The layer sum](#the-layer-sum)): over a table from 1.5 km sampled from
/// the global profile, the layer sum from the ground to the top agreed with
/// the integral to 1.0 × 10⁻⁵ of the attenuation at 1° to 90°, as from the
/// surface of the global profile, where the same heights counted from sea
/// level, whose first layer there is 15 m thick, leave 4.3 × 10⁻⁴ at 1°
/// (this crate's measurements).  The integral has no such step.
///
/// # Profiles that step
///
/// A profile may jump at a height where it changes formula, and the ITU-R
/// P.835-7 profiles do so at some of their breakpoints: in Annex 1 the
/// printed base pressures of eqs. 3b–3g do not quite meet the regime below,
/// and the temperature jumps at 86 km; in Annex 2 some temperature ranges
/// start off where the range below ends, and the water vapour falls to zero
/// above 15 km (10 km for both winter profiles).  n·r jumps with them.  This
/// crate's computation, 4 units in the last place either side of each
/// breakpoint: in the global profile n·r steps up with height by 4.6 mm at
/// 11.019 km, 1.0 mm at 20.063 km and 0.2 mm at 32.162 km, and by less than
/// 0.03 mm higher up; in the Annex 2 profiles the temperature steps move it
/// by up to about 2 m (up with height, at 10 km at mid-latitude in winter),
/// and the end of the water vapour moves it down with height by up to
/// 0.24 m (at 15 km at mid-latitude in summer).
///
/// - **n·r steps up with height.**  A descending ray whose invariant lies
///   between n·r below and above the step cannot level off: above the step
///   n·r is still above the invariant, below it already below.  No height
///   solves eq. 20, the method's rays do not reflect, and the ray gives
///   `None`.  From 12 km, the rays that reach the global profile's
///   11.019 km step this way span about 2.4 × 10⁻⁶° of elevation; those
///   that reach the 10 km step at mid-latitude in winter, about 8 × 10⁻⁴°.
///   The search for the grazing height accepts a root within its rounding, and
///   next to the breakpoint that takes in some of these invariants: they are
///   placed on the breakpoint and traced as the ray that levels off there from
///   above.  From a lower endpoint just above such a step, `slant_path` and
///   `earth_space` therefore give that ray's totals (all but the elevation,
///   which is the one given) over a band of nearly level dips, whatever the
///   elevation within it, and `None` only past it: about 2 × 10⁻⁶° wide from a
///   few units in the last place above the global profile's steps up, 0.5 to
///   1.1 × 10⁻⁶° from 128 units, and under 3 × 10⁻⁹° from 1 mm (this crate's
///   measurements).
/// - **n·r steps down with height.**  The step acts as a duct of no
///   thickness: a climbing ray whose n·r just above the step is at or below
///   its invariant is ducted, `None`, and a descending ray may level off just
///   above the step.  The integral checks both sides of each listed
///   breakpoint for this.
///
/// Either way ψ(φ) jumps at the elevations whose rays graze the step, and
/// is not monotone next to it.  Next to a step up, the rays that dip
/// through the step and level off below it reach the ranges that the rays
/// with no grazing height leave out, and several rays can share a range;
/// `between` returns the highest ([Several rays](#several-rays)).  Next to a
/// step down, the rays that dip through the step level off at once well
/// below it, and ψ jumps over a band of ranges that no ray of the method
/// reaches: `None`.  Just past the jump ψ falls back before it rises again,
/// so the ranges beyond the band can have two rays, and `between` returns
/// the higher.  With both endpoints well away from a step these bands are
/// narrow: in this crate's sweeps of 20 000 ranges at 0.5 GHz, from 231.30
/// to 232.16 km between two endpoints at 16 km at mid-latitude in summer,
/// the jump at the 15 km step, where a brute force finds no ray either,
/// while every range around the ray that grazes the global profile's
/// 11.019 km step from 12 km has a ray.  Between those two endpoints, the
/// ranges from 232.17 to about 235 km have two rays, about 0.001° to 0.015°
/// apart.
///
/// **An endpoint on a step.**  P.676-13 does not say which n_1 eq. 12 takes
/// at an endpoint where the profile jumps; the rule here is this crate's.  An
/// endpoint within 4 units in the last place of a listed breakpoint where the
/// profile steps (of its height in kilometres: about 7 × 10⁻¹² m at 10 km, so
/// only a height that is the breakpoint up to rounding; one given a
/// micrometre off is beside the step) is moved onto the breakpoint, and the
/// profile there is read twice, 4 units in the last place below and above the
/// jump, each reading carried to the breakpoint.  A ray at 0° or more starts
/// from the upper reading and a ray below 0° from the lower one: its
/// invariant n_1·r_1·cos φ_1, the state G is measured from with the gradient
/// and bow of n next to it, the turning point of its leg and, for the dips,
/// the search for the grazing height and the lowest dipping ray of `between`
/// all come from that reading.  An elevation given at such an endpoint, or
/// returned by `between`, is therefore measured just above the step for a
/// climb and just below it for a dip.  A ray reaches an upper endpoint on a
/// step through the air below it, so the elevation it ends with, which the
/// bending takes, comes from the lower reading.  Between two endpoints on one
/// such breakpoint every ray dips, so the lower reading applies at each of
/// them.  The profile's own value on the breakpoint is left unused.  In the
/// ITU-R P.835-7 profiles it equals one of the readings, except at 10 km at
/// mid-latitude in winter (and the latitudes interpolated from it), where the
/// temperature and the water vapour switch together and it lies above both.
/// A breakpoint where n·r differs from its own value on either side by no
/// more than 10⁻¹² of (n − 1)·r there, the rounding of a profile's formulas,
/// counts as no step and moves no endpoint, like one where the profile only
/// changes formula.  The move is the integral's, in `slant_path`,
/// `earth_space` and `between` alike: the layer-sum methods keep the height
/// as given, which changes their result in the last bits only, and take n
/// from the mid-points of their layers, which lie inside the two sides of
/// the step already.
///
/// The two readings give the climb at 0° and the dips just below it different
/// invariants, so ψ(φ) is discontinuous at 0° from an endpoint on a step.
/// Where n·r steps up, a dip that leaves level finds n·r above its invariant
/// as soon as it is back above the step, like a ray that climbs at a small
/// elevation, and it reaches less far than the climb at 0°: a range in
/// between is reached by a climb and by a dip, and `between` returns the
/// climb.  Where n·r steps down, a dip that comes back up through the step is
/// ducted there until its invariant is below n·r just above the step, and the
/// links that rise past such a step leave a band of ranges without a ray,
/// like the one from a lower endpoint just under the step.
///
/// ## An endpoint on or next to a step
///
/// The bands of elevations with no ray are widest where the lower endpoint
/// lies just beside a step, since every ray that leaves it nearly level then
/// meets the step at once, and the Annex 2 profiles step at round heights:
/// n·r steps
/// up with height at 8.5 km (high latitude, winter), 10 km (mid-latitude
/// winter, where the water vapour ends as well, and high latitude in
/// summer), 13 km (mid-latitude summer) and 17 km (low latitude), and down
/// where the water vapour ends, at 15 km (summer, and low latitude) and
/// 10 km (high latitude, winter); at 47, 48, 79 and 80 km it steps by less
/// than 4 mm.  On the breakpoint itself an Annex 2 profile takes the
/// temperature of the range that starts there and the water vapour of the
/// range that ends there, as they are printed, so its own value lies on one
/// side of the step, or, at 10 km at mid-latitude in winter (and the
/// latitudes interpolated from it), where both change, above both: by 2.5 m
/// of n·r above the side below and 0.5 m above the side above.  No ray from
/// an endpoint on the breakpoint uses that value (see
/// [Profiles that step](#profiles-that-step)).
///
/// This crate swept every breakpoint of the ITU-R P.835-7 profiles (the
/// global one, the five of Annex 2, and those interpolated at 30° and 52.5°
/// in both seasons), with the lower endpoint on it, 1 mm, 1 m, 10 m, 100 m
/// and 1 km above it and 1 mm to 100 m below it: `slant_path` to 2 km
/// higher at elevations from −0.1° to 0.1°, 2.5 × 10⁻⁵° apart, and
/// `between` for level links and for links rising 2 km, at 801 ranges
/// spread evenly in logarithm from 1 mm (2 km for the rising links) to
/// 300 km, and the rising links again at ranges 0.01 % apart, with 1 m to
/// 5 m steps across each band that sweep found; with the endpoint on the
/// breakpoint, the level links also at ranges 0.1 % apart.  The geometry
/// does not depend on the frequency.  It found:
///
/// - **On the breakpoint.**  Where n·r steps up, and at 10 km at mid-latitude
///   in winter, whose own value lies above both sides, `slant_path` has a
///   path at every swept elevation, and `between` a ray for every link rising
///   2 km and for every level link but those from 226.642 to 226.675 km
///   between two endpoints on 48 km at 52.5° in summer (a step up of 8.5 µm),
///   whose dips go down through the step down at 47 km: those ranges lie in
///   the jump of ψ next to it.  Where n·r steps down, the dips that climb
///   back through the step are ducted until their invariant falls below n·r
///   of the side above: `slant_path` to 2 km higher is `None` for the dips
///   from −0.016° to 0° from 15 km at mid-latitude in summer, from −0.011°
///   from 10 km at high latitude in winter and from 15 km at 30° and 52.5° in
///   summer, and within about 0.002° of 0° where the step is smaller (15 km
///   at low latitude and at high latitude in summer, 47 km, and, at one swept
///   elevation, 80 km), while its climbs have a path.  The level links all
///   have a ray there, and the links rising 2 km have none over one unbroken
///   band of ranges, from 163.47 to 166.67 km on 15 km at mid-latitude in
///   summer and from 166.38 to 168.68 km on 10 km at high latitude in winter,
///   narrower where the step is smaller: 0.30 km on 15 km at low latitude,
///   0.18 km at high latitude in summer, 160.26 to 160.63 km on 47 km, and
///   about 5 m near 160.65 km on 80 km, where n·r steps down by less than a
///   micrometre in some of the summer profiles.
/// - **Just above a step.**  1 mm above the 10 km step at mid-latitude in
///   winter, the dips from −0.001° to −0.045° are `None`, 1 m above it the
///   dips from −0.030° to −0.054°, and 10 m above it those from −0.096° to
///   −0.106°; every level link and link rising 2 km swept above a step up
///   has a ray.  Above a step down no ray reaches some level links: about
///   230 m to 3.8 km 1 mm above the 15 km step at mid-latitude in summer,
///   7.3 to 9.7 km 1 m above it, 23 to 25 km 10 m above it and 73 to 74 km
///   100 m above it (the edges from a finer sweep, of ranges 0.1 % apart;
///   at high latitude in winter, above its 10 km step, the bands are
///   narrower, save 74.6 to 75.3 km 100 m above it).  Nor does one reach a
///   band of links rising 2 km, which lies farther out and is narrower the
///   higher the endpoint: about 163.6 to 166.7 km 1 mm above the 15 km step
///   at mid-latitude in summer, 167.2 to 169.1 km 1 m, 175.4 to 176.9 km
///   10 m and 204.1 to 205.2 km 100 m above it, and 166.5 to 168.7, 170.2 to
///   171.4, 178.6 to 179.5 and 207.8 to 208.4 km at the same heights above
///   the 10 km step at high latitude in winter.  1 mm above a step down of
///   less than 4 mm, the level links from 230 to 570 m, and the links rising
///   2 km from 160.38 to 160.67 km, a band that moves out in the same way
///   (200.05 to 200.12 km 100 m above 47 km).
/// - **Below a step.**  Within about 0.3 m below the step down at 15 km at
///   mid-latitude in summer, the climbs that leave nearly level are ducted
///   where they reach it, from −0.016° to +0.016° 1 mm below it together
///   with the dips that climb back through it, and the links rising 2 km
///   have a band without a ray, like the one from the step but narrower
///   (about 163.9 to 166.3 km 0.1 m below the step; none was found 0.3 m
///   below).  From 1 m or more below a breakpoint, no swept path gave
///   `None`.
///
/// At the 801 ranges of that sweep, 15 of the level links and links rising
/// 2 km from an endpoint on a breakpoint have no ray, all of them rising
/// links from a step down, and 701 over every endpoint height of the sweep.
/// Brute forces (ψ at 30 000 to 55 000 elevations, dense about the rays that
/// level off at the sides of each breakpoint, and, for the bands of the links
/// rising 2 km, at 400 001 elevations from −0.6° to 0.4° at up to three
/// ranges inside each band; then bisection) found no ray for these ranges,
/// save one range at the edge of a band next to a step down, which a ray
/// reaches only where ψ is least, within the 1 mm.
///
/// # Profiles with a duct
///
/// Where n·r falls with height somewhere, as in a trapping layer, rays in a
/// band of elevations are ducted and several rays can join the same
/// endpoints; `between` returns the highest ([Several rays](#several-rays)).
/// The climbing rays still form one band up to 90° with ψ falling, and when
/// the ray at 0° is itself ducted (a least n·r above the lower endpoint,
/// below n·r there), the dipping rays next to it are too, down to the edge
/// of that band.
///
/// The rays whose invariant lies next to a trough's least n·r (see
/// [The integral](#the-integral)), on either side of it, pass that least
/// value nearly level and reach ever farther: ψ grows as the logarithm of G
/// at the least value, without bound toward the ray whose invariant is that
/// value, a pole of ψ(φ).  The climbs next to a band of ducted ones, and the
/// dips on either side of the ray that levels off at a least n·r below the
/// lower endpoint, are such rays.  In this crate's measurements the reach
/// grows by about 38 km for each factor of e in G through the test profile
/// with a layer of 2 g/m³ of water vapour at 1 km (level links at 1 050 m)
/// and by about 13 km through the elevated duct (level links at 2.1 km); from
/// the surface through the surface duct, each halving of the distance of a
/// climb from the edge of the ducted band, from 2³⁹ down to 2¹⁰ units in the
/// last place of the elevation, adds 9.3 km to its reach.  Two limits of
/// `f64` follow from that growth:
///
/// - Neighbouring `f64` elevations next to a pole reach ranges ever farther
///   apart: from the surface through the surface duct, the climb one unit
///   in the last place above the edge of the ducted band reaches 840 km, the
///   next 836 km, and the edge itself 854 km.  A range that no `f64`
///   elevation reaches within 1 mm has no ray, `None`, although rays of the
///   method on either side of it reach beyond it and short of it.  Over a
///   band of range next to a pole, `Some` and `None` then alternate: through
///   the elevated duct between two endpoints at 3 km, where the rays that
///   turn just above its least n·r reach every range beyond 243 km, 683 of
///   3 200 ranges from 340 to 372 km, every 10 m, have a ray and the rest
///   are `None`, the two changing every few tens of metres.
/// - G at the least value is the ray's drop less that of the least value,
///   and both carry the rounding of the profile's own refractivities, at
///   the lower endpoint and about the least value: against an evaluation of
///   the formulas of the test profiles in 40-digit arithmetic, the least
///   value's drop was 0.8 to 14 × 10⁻¹⁶ km off on 11 paths through their
///   layers and ducts.  So the far end of a ray that passes a least value,
///   or turns just above it, is known only to the growth of its reach times
///   that over G: up to about 20 mm at G = 10⁻⁹ km, 2 mm at 10⁻⁸ km and
///   0.2 mm at 10⁻⁷ km on those paths.
///
/// Accuracy, in this crate's measurements through the gradient layers of 2
/// and 3 g/m³ (level at 1 050 m, from 1 050 to 1 300 m and from 950 to
/// 1 200 m), the elevated duct (level at 1.9, 2.1, 2.5 and 3 km, from 1.9 to
/// 2.5 and 5 km and from 2.1 to 3 km) and the surface duct (level at 50 and
/// 100 m, from 50 to 200 m and from the surface to 10 km):
///
/// - Over up to 201 neighbouring `f64` elevations about rays with G from
///   10⁻¹ to 10⁻¹² km at a least value, on either side of it, the far end
///   departs from a parabola in the invariant by at most 0.75 µm, save
///   1.6 µm for the rays that turn a few metres above the elevated duct's
///   least n·r (G = −10⁻³ km, level at 2.5 and 3 km).
/// - Against that 40-digit evaluation, integrated on panels graded about
///   each turning point and least value, the far end of the rays with G of
///   10⁻⁴ to 10⁻¹ km at a least value, on either side of it, agrees to
///   0.06 mm (0.003 mm through the ducts); closer to the least value the
///   error follows the uncertainty of G there (above).  A ray that turns a
///   few metres below a panel edge or the lower endpoint, where it reads the
///   first millimetre above its turning point from the near forms of the
///   profile, agrees to 3 µm (0.1 to 5 m below, level at 1 050 m through the
///   layers of 2 and 3 g/m³ and level at 100 m through the surface duct).
/// - Steep rays (5° to 90°) across a trough's zone, from the surface to
///   10 km through the surface duct and from 1 to 5 km through the elevated
///   duct, agree with the printed layer sum to 1.3 × 10⁻⁴ of the attenuation
///   and the excess path length (the layer sum's own error across the
///   layer), and with panels of 20 m with 16 nodes to 1.8 × 10⁻⁹.
/// - A climb from above a least n·r that lies below its lower endpoint starts
///   inside that trough's zone.  Where n·r falls with height between the floor
///   of its change of variable and the lower endpoint (as in a surface duct,
///   where n·r at the ground lies above n·r higher up), its virtual turning
///   point is the grazing height of the dip at the opposite elevation, and it
///   takes the trough's frame as that dip does.  Climbs from 10⁻⁴° to 30°
///   through the surface duct from 81 m to 1 km, the elevated duct from 2.04 to
///   5 km and the layers of 2 and 3 g/m³ from 1.021 to 3 km agree with the
///   40-digit evaluation to 0.07 mm (0.008 mm through the surface duct); nearer
///   level the start is known only to the rounding of G there, up to 0.8 mm at
///   10⁻⁶° and 29 mm at 10⁻⁸° from 1.1 m above the surface duct's least value
///   (0.3 mm and 26 mm from 1 m above that of the layer of 3 g/m³).  A climb
///   that took its turning point from the continuation below the floor alone
///   would start from a point far below the ground and end up to kilometres off
///   (this crate's measurements).
///
/// Where the slope of n·r dips across a layer while n·r still grows (a bend,
/// see [The integral](#the-integral)), this crate measured, against the
/// 40-digit evaluation, on 215 rays that cross the test layers at small
/// elevations, turn in them, below them, just above them or a few metres or
/// millimetres below a panel edge or the lower endpoint, or climb from within
/// them (the layers of 1 g/m³ of water vapour over 20 m and of 2 and 3 g/m³ at
/// 1 km, of 0.5 and 1 g/m³ over 30 m at 3 km, the layers of 1 and 2.4 g/m³
/// below a step at 1.2 km and the surface duct of the tests, and layers of
/// 0.5 and 1 g/m³ over 15 to 40 m at 1, 2 and 5 km):
///
/// - the far end agrees to 3.1 µm (0.43 µm but for the rays that turn within
///   a few metres of a panel edge or the lower endpoint) and the attenuation
///   agrees with a rule of 23.4 m panels with 16 nodes to 2.5 × 10⁻¹⁰ of its
///   value, where the fixed panels alone would put such rays up to 10 m off
///   on a level link at 1 050 m, 98 m from 950 m to 1 200 m and 0.72 km on a
///   level link at 2 km;
/// - a ray that does not cross a layer but turns just above the top of its
///   bend's reach, where the heights graded about it are moved onto the fixed
///   edges, or a leg that ends just below the bottom of the reach, is left to
///   the fixed panel, over which the layer's flank still changes: through the
///   layers at 3 km, whose panel is 3 km long, such rays were up to 1.8 mm off
///   (0.81 mm for dips from 3.6 km turning 280 m above the layer, 0.2 mm for
///   climbs to upper endpoints 210 m below it), with the attenuation to
///   3.5 × 10⁻⁸; through those at 1 km, whose panel is 0.75 km long, within
///   0.01 mm;
/// - a layer thinner than the spacing of the boundaries of eq. 15 is resolved
///   only in part: with logistic layers of width w (e-folding) and that
///   spacing u, the far end was within 0.03 mm (µm for most) where w is at
///   least about 0.75u, and 0.09 mm to 35 mm where w is 0.4u to 0.7u, which
///   can also leave the layer unseen (on 83 rays through 8 such layers at 1
///   to 8 km).
///
/// Between their breakpoints the ITU-R P.835-7 profiles have no duct and no
/// trough; at some breakpoints they step (see
/// [Profiles that step](#profiles-that-step)).
///
/// **Tables of levels.**  A [`TabulatedProfile`](super::TabulatedProfile) lists
/// every level as a breakpoint, and n·r is smooth between two levels.  Where
/// the levels resolve a trapping layer, so that the slope of n·r keeps one sign
/// across each interval, the least n·r of the layer lies on a level: no trough,
/// but a breakpoint below which n·r falls with height and above which it rises.
/// (An interval coarse enough to hold a least value of n·r inside it holds a
/// trough, treated as in any other profile.)  The integral handles the least
/// value on a level through the panels on either side ([The
/// integral](#the-integral)): the panel below is integrated the other way up,
/// about the point above the level where G falls to 0, and the one above about
/// the continuation of the part above, with that part's own slope, however
/// small.  Unlike a smooth trough, whose rays reach ever farther toward its
/// least n·r, a corner there leaves ψ finite as the invariant approaches the
/// least n·r, with a vertical tangent.  The scan of `between` treats such a
/// corner above the lower endpoint as a trough there: it searches below 0°
/// ([Several rays](#several-rays)).  In this crate's test tables (a sounding
/// with an inversion of 5.8 K and 9.5 g/m³ over 20 m at 0.8 km, and its surface
/// duct, elevated duct and layers of strong gradient sampled every 5 m across
/// their layers), the far end of 122 of `between`'s rays agreed with an
/// evaluation of the same tables in 40-digit arithmetic to 0.13 mm, and to
/// 0.02 mm save for rays that turn a few micrometres below a level, and their
/// path length to 1.2 × 10⁻⁹; the rays that end inside a layer where n·r
/// falls with height are treated below.  Over 19 paths through those tables and
/// through tables of 100 levels sampled from the global profile
/// (11 377 ranges), `between` returned `None` only where a brute force found no
/// ray, and the highest ray at every other range save 19 at the edge of the
/// 1 mm tolerance, 1.5 × 10⁻¹¹ to 3.5 × 10⁻⁹° from the brute force's.  A table
/// resolves a layer only as finely as its levels do: next to a trapping layer
/// the smooth least n·r of the profile a table samples lets rays reach ever
/// farther, and the corner at a level does not.
///
/// **An endpoint inside a trapping layer.**  A leg that ends nearly level
/// where n·r falls with height, inside a trapping layer or a strong
/// inversion, takes the panels of an end where n·r falls ([The
/// integral](#the-integral)).  Against the 40-digit evaluation, on 306 rays
/// whose legs end so (level links, dips to an endpoint 0.4 km higher and
/// climbs from below, ending at five heights across the falling part of the
/// elevated duct, of the layers of 2 and 3 g/m³ of water vapour at 1 km, of
/// their tables of levels and of the test sounding's inversion, with G at
/// the end from 10⁻³ to 10⁻¹¹ km, that is at elevations from about −0.03°
/// to −3 × 10⁻⁶° for the level links), the far end agreed to 0.07 mm where
/// G at the end is 10⁻⁹ km or more (the median ray to 10⁻⁴ mm; the largest
/// gaps next to the base of the elevated duct's layer, below) and to
/// 0.13 mm at 10⁻¹¹ km (the median ray to 6 × 10⁻⁴ mm), and the path length
/// to 2 × 10⁻⁹ of its value.  With panels about the turning point alone, as
/// other legs take them, the same rays were up to 5.6 km off at the far
/// end, 1.7 km for a level link at 2.033 km through the elevated duct at
/// −0.0032° and 15 m for one from 0.81 km inside the sounding's inversion
/// at −0.05°, and up to 9 % off in the path length.  On 181 rays from
/// endpoints on, a few units in the last place to 5 m above, and up to 1 m
/// below a level of a table inside the falling part of the elevated duct, or
/// a step that a profile lists there, the far end agreed to 0.001 mm where G
/// at the end is 10⁻⁹ km or more and to 0.015 mm at 10⁻¹¹ km.  Next to a
/// least n·r, where n·r falls ever more slowly toward it, the rays with G at
/// the end of 10⁻⁵ km or more agreed to 4 × 10⁻⁴ mm (1 and 8 cm below the
/// least n·r of the elevated duct), where heights graded from the point above
/// the end alone, without the scale √(2G/q), would leave them up to 12 m off.
/// `between` finds such rays where they are: level links at 2.035 km through
/// the table of the elevated duct, over 191, 192 and 193 km, end within
/// 0.04 mm of the far endpoint by the 40-digit evaluation, where panels about
/// the turning point alone put them 0.12 m, 2.8 m and 46 m off; level links 1
/// and 8 cm below the elevated duct's least n·r, over 199.6 to 226.5 km,
/// within 0.22 mm; and one above the step, over 160 km, within 0.15 mm.  A
/// brute force over 4 193 ranges of seven such links (level and rising, from
/// endpoints inside the falling layers) found the ray `between` returns to be
/// the highest, within its 1 mm, at every range but one, where the scan
/// stepped over a pair of nearly level rays: 170.4 km from 2.0242 km in the
/// elevated duct, −0.0836° returned where a ray at −0.0013° also ends within
/// 1 mm (the far end of those rays moves by some 24 mm per 10⁻⁶°; see
/// [Several rays](#several-rays)).  The far end of these rays is known only
/// to the rounding of G next to the end: an offset δG there moves it by
/// δG·r / (√(2c)·s·√G) per leg, some 0.002 mm for δG = 10⁻¹⁶ km at
/// G = 10⁻¹¹ km where G falls by 1 km per km, and more as G falls, as 1/√G,
/// and as the fall of G at the end slows, as 1/s.  At the lower endpoint of a
/// dip the rule takes G to be the ray's K, which it is, but the legs read G
/// from their own anchors elsewhere.  So next to a least n·r nearly level
/// rays are off by more: 1 cm below the elevated duct's, where s is 2 × 10⁻³,
/// level links by 0.015 mm at G = 10⁻¹¹ km, and climbs from 1.95 km to 8 cm
/// below it by 0.15 mm at 10⁻⁹ km and 2.1 mm at 10⁻¹¹ km; 6 cm below the weak
/// least of the layer of 2 g/m³, where s is 10⁻³, level links by 1.4 mm at
/// 10⁻⁹ km and 9 mm at 10⁻¹¹ km, and `between` returns such a ray over 346 km
/// that ends 7.6 mm from the far endpoint.  The rounding of the profile at
/// the heights graded toward the end also makes the far end jitter between
/// endpoint heights 10⁻¹² km apart: through the test layers by up to about
/// 5 µm where G at the end is 10⁻⁵ km or more, and up to 16 µm at 10⁻⁹ km,
/// where panels about the turning point alone jitter by up to 4 µm; between
/// neighbouring `f64` elevations and endpoint heights, by up to about 1 µm.
/// Where the rule takes over, as the endpoint rises through the base of the
/// elevated duct's trapping layer, where n·r turns from rising to falling,
/// the far end moved by 0.9 µm at −0.002° and 3 × 10⁻⁶ mm at −0.02°, and as
/// the endpoint rises through 10⁻¹⁰ km above a level or a step, where the
/// rule turns from the part below it to the part the end stands in, by
/// 0.02 µm against a straight line (all this crate's measurements).  No leg
/// of the ITU-R P.835-7 profiles ends so, since their n·r nowhere falls with
/// height between breakpoints.
///
/// **An endpoint just above a least n·r.**  A leg that passes a least n·r of
/// a trapping layer just below its end, or ends there, meets the peak of
/// 1/sin φ next to its end, and no height at which rays are checked may lie
/// between the two.  The least value is then a trough's all the same, found
/// from n·r at the end and at the last such height below it ([The
/// integral](#the-integral)), and the leg ends in its zone.  Against the
/// 40-digit evaluation, through the elevated duct: level links from
/// 10⁻⁸ km to 3 m above its least n·r, at −0.003° and −0.03°, agreed to
/// 1.2 µm at the far end, the rays among them that turn between the endpoint
/// and the least value included; dips to an endpoint 5 m higher, from 1 cm
/// above and 1 cm below the least value, to 0.4 µm; and a climb from the base
/// of the layer that arrives nearly level 1 mm above it, to 2.4 µm.  Level
/// links at −0.0003°, whose G at the least value is about 9 × 10⁻⁸ km, agreed
/// to 0.11 mm, as the rounding of G there allows (above).  On the plain panels,
/// without that trough, level links from 10⁻⁷ to 10⁻⁴ km above the least value
/// were 23 to 84 m off at −0.003° and 3.1 to 3.3 km off at −0.0003°, those
/// dips up to 1 km off and that climb 0.3 km off, and a search for the grazing
/// height that read only those heights found no path for the rays that turn
/// between the endpoint and the least value.  `between` finds such rays where
/// they are: level links 10⁻⁸ to 10⁻³ km above the least value, over 200 to
/// 240 km, end within 3.5 µm of the far endpoint by the 40-digit evaluation.
/// Over shorter ranges from just above the least value, the highest ray
/// turns just above it, where G can be as small as 10⁻¹⁵ km, and its far end
/// is known only to the rounding of G (above): 5 mm off at 0.1 m above the
/// least value over 50 km, 0.15 m at 1 cm over 50 km, 16 m at 1 mm over
/// 50 km, and 0.7 km at 10⁻⁸ km over 5 km.  As the endpoint rises through
/// the least value the far end moves smoothly, save where the rule for an end
/// where n·r falls gives way to the trough's zone, some 10⁻⁸ km above it,
/// where it moves by about 1.5 µm at −0.003° (0.1 mm at −0.0003°, where G is
/// as uncertain).  A brute force over 3 594 ranges of six such links (level
/// from 1 mm, 0.1 m and 1 m above the least value, dips from 1 cm either
/// side of it to 5 m higher, and the climb) found the ray `between` returns
/// to be the highest at every range but six: four at the edge of the 1 mm
/// tolerance, and two where the scan stepped over a pair of rays between the
/// pole of the least value and the first trial ray past it (181.6 and
/// 182.7 km for the climb; see [Several rays](#several-rays)).  All this
/// crate's measurements.
///
/// **The base of a layer metres thick.**  A ray that turns or ends next to a
/// sharp local maximum of n·r, as at the base of a trapping layer only
/// metres thick (1.99217 km in the elevated duct test profile, whose layer
/// is some 5 m wide), is less accurate, with or without the rule above: the
/// near forms of the anchor at its turning point take their curvature from
/// 2 m either side ([The integral](#the-integral)), over which the curvature
/// there changes by a large share, and the fixed panels about that turning
/// point span the metres over which the shape of the profile changes.  Level
/// links from 3 cm above that maximum were 6.6 mm off at −0.0032° and
/// 0.24 m from −3 × 10⁻⁵° down, and 1.6 mm at −0.1°; from 8 mm above it,
/// 0.17 m at −0.0003° and up to 1.5 m nearer level; with the curvature from
/// 2 cm either side, 15 mm or less (this crate's measurements).
///
/// # Cost
///
/// In a profile without a trough the integral runs the line sums 224 times from
/// the surface to a 100 km top at any elevation (the layer sum, 922 times), 8
/// times on a 500 m span (the layer sum, 6), and 8 times for a level path at
/// 2 km over 150 km, whose two legs are the same and are summed once (a layer
/// sum of the dips, on layers rebuilt by eqs. 16a–16d, which this crate does
/// not implement, would take 40).  A leg that crosses a trough's zone takes
/// more, from its panels in t: from the surface to the top, 344 to 384 times
/// through the surface duct of the tests, 408 to 440 through the elevated duct
/// and 392 to 432 through the layers of 2 and 3 g/m³, and from 1 to 3 km
/// through the elevated duct, 200 to 224 (a rule without the zone's panels
/// takes 16 there and is some 2 % off in the attenuation; this crate's counts
/// and measurement).  The heights graded about a bend add more to every leg
/// that crosses them, at any elevation: from the surface to the top, 336 times
/// through the test layers of 1 g/m³ over 20 m and 2 g/m³ over 30 m at 1 km and
/// of 0.5 and 1 g/m³ over 30 m at 3 km (a rule without them takes 224), 40 more
/// through the layers of 2 and 3 g/m³ and 48 more through the elevated duct,
/// whose troughs have zones of their own; from 950 to 1 200 m through the layer
/// of 1 g/m³, 72 times (without them, 8); and on a level link at 1 050 m above
/// it, 16 to 64 times, as the ray turns closer to the layer or below it.  In
/// time, at 22.235 GHz on one core as this crate measured it: through the layer
/// of 1 g/m³, a `slant_path` from 950 to 1 200 m takes 0.23 ms at 0.05° and at
/// 5° alike, some 8 times what the fixed panels alone would take, a nearly
/// level one at 1 050 m 0.13 ms (4.5 times), an `earth_space` 0.83 to 0.99 ms
/// (1.4 to 1.5 times) and a `between` over 90 km at 1 050 m 0.27 ms (2.3
/// times); through the layer of 1 g/m³ at 3 km, a `between` over 100 km at
/// 3.6 km takes about 8 % longer, and through the elevated duct, whose trough
/// already has panels of its own, an `earth_space` from the surface and a
/// `between` over 300 km at 2.1 km about 9 % longer.  A leg that ends where n·r
/// falls with height takes the heights graded toward its end, and toward each
/// listed breakpoint below it toward which G falls, some twenty panels more for
/// each on a nearly level ray: a level link at 2.02 km inside the elevated
/// duct's layer takes 0.56 ms against 0.14 ms on the fixed panels alone, and
/// `between` from inside the falling layers of the test profiles 1.6 to 2.8
/// times as long as on those panels (2.4 ms against 0.88 ms through the
/// elevated duct at 2.035 km, 3.0 ms against 1.9 ms through its table, 0.30 ms
/// against 0.17 ms from 0.81 km inside the sounding's inversion); calls with no
/// such end, as in the ITU-R P.835-7 profiles, cost the same as without the
/// rule within about 2 %, and warm calls of the caching model within about 3 %:
/// whether n·r rises at an end is read once for each call.  In the global
/// profile the search for bends costs a division and a few comparisons for each
/// boundary of eq. 15 the integral reads, and a few window tests per call: in
/// wall-clock time, one core, this crate measured `slant_path` and
/// `earth_space` calls from 12 and 20 km, and `between` over 50 to 450 km,
/// within about 1.5 % of the time without it, and up to 3 % (0.4 µs) on the
/// shortest `between`, a climb over 100 km at 0.5 GHz; in instructions, 0.5 %
/// to 1.5 % more for `slant_path` and `earth_space`, and 2 % to 7 % more for
/// `between`.
///
/// ## Traces per call of `between`
///
/// The cost of the solver of `between`, in traces per call, as this crate
/// measured it over 300 ranges spread evenly up to 1.25 times the 4/3-Earth
/// horizon on each path (one bracket alone in brackets):
///
/// - in the global reference atmosphere, with the lower endpoint below the
///   11.019 km breakpoint (level at 50 m, 2, 5 and 10 km; 1 to 5 km and 5 to
///   10 km): the one bracket's, a median of 5 to 7 in sight and 2 beyond the
///   radio horizon;
/// - in the same atmosphere from above the breakpoint (level at 11.5, 12,
///   15, 20 and 25 km; 12 to 14 km): a median of 7 to 22 (7) and a mean of
///   13 to 19 (7) in sight, and 21 to 27 (2) beyond the horizon;
/// - in the low-latitude seasonal profile and at 30° in winter (level at 50 m,
///   1, 2 and 5 km; 1 to 5 km): a median of 6 to 14 and a mean of 8 to 13 (5
///   to 7) in sight, and 18 or 19 (2) beyond the horizon; at 45° in summer, the
///   one bracket's;
/// - through this crate's duct and layer test profiles, in sight and beyond
///   the horizon together, over 599 ranges up to 1.25 times the 4/3-Earth
///   horizon on each of the 12 paths of the brute force above that have a
///   ray (level links in the surface duct, the elevated duct and the
///   gradient layers, and links rising 150 to 600 m): a median of 6 to 92
///   and a mean of 5.6 to 90 per path, the most from 1.9 to 2.5 km through
///   the elevated duct and from 950 to 1 200 m through the layer of
///   3 g/m³, and at most 140 at any range;
/// - through a table of levels ([`TabulatedProfile`](super::TabulatedProfile)),
///   which lists every level: the test that lets one bracket decide fails at
///   most levels, where the slope of n·r drops going up, unless the levels lie
///   much closer together than the heights it samples (a hundredth of the
///   height), and the scan tries the rays that level off beside each level
///   below the lower endpoint.  Level links over 40 ranges up to 1.25 times the
///   4/3-Earth horizon, through tables sampled from the global profile: a mean
///   of 29 to 89 traces (0.2 to 1.6 ms a call) through 100 levels, from 2 to
///   30 km; through 1 000 levels, 6 from 2 km, 318 from 5 km (22 ms), and 480
///   to 530 from 12 to 30 km (49 to 63 ms), where 11 to 16 of the 40 ranges
///   reach the cap of 1 000 traces; through 5 000 levels, 6 from 2 and 5 km,
///   and from 12 to 30 km more than half of the ranges reach the cap (0.16 to
///   0.23 s).  Through the table of 1 000 levels from 12 km, a brute force
///   found one ray at each of the 31 ranges in sight and none at the other 9,
///   and `between` returned that ray, or `None`, at every range, the 11 whose
///   scan reached the cap among them (see [Breakpoints: accuracy against
///   cost](crate::p676::TabulatedProfile#breakpoints-accuracy-against-cost)).
///
/// Next to the breakpoints of the P.835-7 profiles (the global one and nine
/// seasonal ones, from a lower endpoint on each breakpoint, 1 µm, 1 mm, 1 m
/// and 1 km above it and 1 µm, 1 mm and 100 m below it, level links and links
/// rising 2 km, 201 ranges each spread in logarithm from the height difference
/// up to 300 km: 263 712 calls): a median of 5, a mean of 8.1, a 95th
/// percentile of 23 and at most 393; from an endpoint on a breakpoint, a mean
/// of 6.0.  Where the scan looks for the first ray past a jump next to a step
/// down, it runs the search for the grazing height alone for some 60 rays,
/// which no trace counts: from 1 km above the 15 km step of the seasonal
/// profile at 45° in summer, over 300 km, that makes the call some 10 % slower
/// (this crate's measurement).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LayeredAtmosphere<P = ReferenceAtmosphere> {
    profile: P,
}

impl Default for LayeredAtmosphere<ReferenceAtmosphere> {
    /// The ITU-R P.835-7 Annex 1 reference atmosphere,
    /// [`ReferenceAtmosphere::global`]: the mean annual global reference
    /// atmosphere of P.676-13.
    fn default() -> Self {
        Self::new(ReferenceAtmosphere::global())
    }
}

impl<P> LayeredAtmosphere<P> {
    /// A layered atmosphere that takes its temperature, pressure and
    /// water-vapour density from `profile`.
    pub const fn new(profile: P) -> Self {
        Self { profile }
    }

    /// The profile this atmosphere reads.
    pub const fn profile(&self) -> &P {
        &self.profile
    }
}

impl<P: VerticalProfile> LayeredAtmosphere<P> {
    /// The path from `lower_alt_m` to `upper_alt_m` (m above mean sea level)
    /// of a ray that leaves the lower endpoint at `apparent_elevation_deg`,
    /// the apparent elevation angle there (degrees, −90 to 90, positive
    /// upward).
    ///
    /// - For an elevation of 0° or more (§ 2.2.1), the ray climbs from the
    ///   lower to the upper altitude, by the integral of eq. 11.
    /// - For a negative elevation (§ 2.2.2), it descends to the grazing
    ///   height of eq. 20 and climbs from there to the upper altitude.  The
    ///   result is the sum of the two legs from the grazing height, each
    ///   starting level, one to each endpoint, both by the integral.
    ///   P.676-13 states this sum for the attenuation of a path to the top
    ///   of the atmosphere; applying it with the upper endpoint inside the
    ///   atmosphere, and to the bending and the excess path length, is this
    ///   crate's reading.
    /// - Above the top of the profile nothing is absorbed and n = 1: with an
    ///   upper altitude above the top, the sums end at the top, and the
    ///   central angle adds the straight line from the top to the endpoint.
    ///   From a lower altitude at or above the top the ray is that straight
    ///   line throughout, also below the horizontal as long as it stays at
    ///   or above the top (see
    ///   [Above the profile](LayeredAtmosphere#above-the-profile)).
    /// - Equal altitudes give an empty path (all fields 0, the elevation
    ///   aside) for an elevation of 0° or more, and the dip and the climb
    ///   back for a negative one.
    ///
    /// The result is continuous in the elevation, across 0° too, except
    /// where the ray grazes a height at which the profile steps, or starts on
    /// one (see [Profiles that step](LayeredAtmosphere#profiles-that-step)).
    /// Where its turning point passes a breakpoint of the profile, the far end
    /// moves as the square root of the turning point's depth below it, which
    /// neighbouring `f64` elevations resolve only so far (see
    /// [The integral](LayeredAtmosphere#the-integral)).
    /// [`between`](Self::between) returns exactly this breakdown at the
    /// elevation it solves for.
    /// [`slant_path_layer_sum`](Self::slant_path_layer_sum) gives the printed
    /// layer sum of eq. 13 for the same path instead.
    /// Below 1 GHz the attenuation is 0 dB, this crate's floor; the other
    /// fields are still computed.
    ///
    /// Returns `None` when:
    /// - the frequency is NaN, infinite or above 1 000 GHz;
    /// - an altitude or the elevation is NaN or infinite, or the elevation's
    ///   magnitude is above 90°;
    /// - the profile's ground is not a height from 0 km up to below its top,
    ///   or its top lies above 1 000 km;
    /// - the lower altitude is above the upper one, after each is clamped to
    ///   the profile's ground ([`surface_km`](VerticalProfile::surface_km),
    ///   0 m in the ITU-R P.835-7 profiles) or above;
    /// - the elevation is negative and the lower endpoint is on the ground,
    ///   or at the top of the profile or above it with a straight line that
    ///   would dip into the profile, or the ray reaches the ground before it
    ///   levels off, or meets a step of n·r that it cannot level off at;
    /// - the ray is ducted: n·r falls to the ray's invariant above its
    ///   turning point;
    /// - the profile has no point at a height the method needs, a result is not
    ///   finite, or the attenuation is negative (a profile far outside the
    ///   conditions of Annex 1, see
    ///   [`attenuation`](LayeredPathBreakdown::attenuation)).
    ///
    /// With the lower endpoint just beside a height where the profile steps,
    /// the step and the duct cover a band of elevations near 0°: in the
    /// ITU-R P.835-7 profiles, which step at round heights such as 8.5, 10,
    /// 13, 15 and 17 km, up to about 0.05° below the horizontal from a metre
    /// above a step, and from −0.016° to +0.016° just below a step down, in
    /// this crate's sweeps.  An endpoint within 4 units in the last place of
    /// a listed breakpoint where the profile steps (about 7 × 10⁻¹² m at
    /// 10 km) is moved onto it, where this crate's rule reads the profile on
    /// both sides of the jump: just above it for a climb, and just below it
    /// for a dip and for a path that ends there (see
    /// [Profiles that step](LayeredAtmosphere#profiles-that-step)).  From a
    /// lower endpoint on a step, only the dips that come back up through a
    /// step down are ducted by it, `None` down to −0.016° from 15 km at
    /// mid-latitude in summer (see
    /// [An endpoint on or next to a step](LayeredAtmosphere#an-endpoint-on-or-next-to-a-step)).
    ///
    /// The [type docs](LayeredAtmosphere#two-methods) give both methods and
    /// the guards in full.
    pub fn slant_path(
        &self,
        frequency: Frequency,
        lower_alt_m: f64,
        upper_alt_m: f64,
        apparent_elevation_deg: f64,
    ) -> Option<LayeredPathBreakdown> {
        self.breakdown(
            frequency,
            lower_alt_m / 1_000.0,
            upper_alt_m / 1_000.0,
            apparent_elevation_deg,
            false,
            Method::Integral,
        )
    }

    /// The path from a station at `station_alt_m` (m above mean sea level)
    /// to the top of the profile, for a ray that leaves the station at
    /// `apparent_elevation_deg` (degrees, −90 to 90): the same as
    /// [`slant_path`](Self::slant_path) with the upper altitude at
    /// [`top_km`](VerticalProfile::top_km).
    ///
    /// Nothing is absorbed above the top, so the attenuation, the bending and
    /// the excess path length are those of the whole path to space.  That takes
    /// n = 1 above the top, as § 2.2.3 does above 100 km; a profile whose top
    /// lies much lower, as a table of levels can, ends in a step down of n·r
    /// there, and a ray that reaches it within about √(2(n − 1)) rad of level
    /// could not go on above it (`slant_path` to an endpoint above the top
    /// gives `None` for it), yet its path to the top is given here (see
    /// [`TabulatedProfile`](super::TabulatedProfile), *Above the top*).  A
    /// station at or above the top gives the empty path (0 dB, no bending, no
    /// excess path length, no central angle) for an elevation of 0° or more,
    /// and for a negative one as long as the lowest point of its straight line,
    /// at r_1 cos φ from the Earth's centre, is not below the top; `None` for a
    /// negative elevation whose line would dip into the profile, a ray that
    /// enters the atmosphere from above, which is not covered.
    ///
    /// It takes the integral of eq. 11, like `slant_path`: toward a satellite
    /// above the top, [`between`](Self::between) gives the same attenuation,
    /// bending and excess path length for the elevation it solves, and
    /// [`earth_space_layer_sum`](Self::earth_space_layer_sum) the printed
    /// layer sum.  A station within 4 units in the last place of a listed
    /// breakpoint where the profile steps counts as on it, as for
    /// `slant_path` (see
    /// [Profiles that step](LayeredAtmosphere#profiles-that-step)).
    pub fn earth_space(
        &self,
        frequency: Frequency,
        station_alt_m: f64,
        apparent_elevation_deg: f64,
    ) -> Option<LayeredPathBreakdown> {
        self.to_the_top(
            frequency,
            station_alt_m,
            apparent_elevation_deg,
            Method::Integral,
        )
    }

    /// The path of `earth_space` or `earth_space_layer_sum`, by `method`:
    /// from the station to the top of the profile, or to the station itself
    /// when it is above the top.
    fn to_the_top(
        &self,
        frequency: Frequency,
        station_alt_m: f64,
        apparent_elevation_deg: f64,
        method: Method,
    ) -> Option<LayeredPathBreakdown> {
        let (station_km, upper_km) = to_the_top_km(&self.profile, station_alt_m);
        self.breakdown(
            frequency,
            station_km,
            upper_km,
            apparent_elevation_deg,
            true,
            method,
        )
    }

    /// The path between two endpoints at `alt_a_m` and `alt_b_m` (m above
    /// mean sea level, in either order) whose straight-line distance is
    /// `range_m` (m): the straight-line distance between the two endpoints,
    /// not a length along the ray or over the ground.
    ///
    /// The P.676-13 method takes the apparent elevation angle at the lower
    /// endpoint as an input.  This method solves for it, which is this
    /// crate's own step: it places both endpoints on the sphere of eq. 12,
    /// R_E = 6 371 km, takes the angle at the Earth's centre between them
    /// from the range, and solves for the apparent elevation at the lower
    /// endpoint whose refracted ray reaches the upper endpoint at that angle,
    /// to within 1 mm along the sphere through the upper endpoint.  Both the
    /// search and the result take the integral of eq. 11 at every elevation,
    /// whose rays move smoothly with the elevation save next to the
    /// breakpoints of the profile, and the result is what
    /// [`slant_path`](Self::slant_path) gives for the elevation found, bit for
    /// bit, for two endpoints both at or above the top of the profile too
    /// (see below).
    /// The [type docs](LayeredAtmosphere#two-endpoints-and-a-range) describe
    /// the solver.
    ///
    /// **Several rays.**  Where a duct, a layer of strong gradient or a step
    /// of the profile lets more than one ray of the method join the two
    /// endpoints, `between` returns the ray that leaves the lower endpoint at
    /// the greatest apparent elevation, the only ray where n·r rises smoothly
    /// and ever more steeply.  It is chosen by geometry: which ray arrives
    /// with the most power would depend on how each spreads, which is not
    /// followed here.  A pair of rays that lie between two neighbouring trial
    /// elevations of its scan can go unseen, and where the profile does not
    /// show that one bracket suffices, the scan costs more traces; the
    /// [type docs](LayeredAtmosphere#several-rays) give the search, its
    /// resolution and its cost by case.
    ///
    /// **An endpoint on a step.**  An endpoint within 4 units in the last
    /// place of a listed breakpoint where the profile steps (about
    /// 7 × 10⁻¹² m at 10 km) is moved onto it, and the chord's central angle
    /// is taken between the endpoints as moved.  The solver applies this
    /// crate's rule for such an endpoint (see
    /// [Profiles that step](LayeredAtmosphere#profiles-that-step)) afresh at
    /// each elevation it tries: a trial climb reads the profile just above
    /// the step, a trial dip just below it, and every ray ends on the reading
    /// just below an upper endpoint on a step.
    ///
    /// **The radio horizon** is that of the profile's own refraction, not of an
    /// effective Earth radius: in the global reference atmosphere 3.7 % beyond
    /// the 4/3-Earth horizon for endpoints near the surface, 2.9 % for two at
    /// 1 km, and short of it for two endpoints above about 6.5 km (1.1 % for
    /// two at 10 km), in this crate's measurement.  A path inside an
    /// effective-Earth-radius horizon can still be `None` here: the method has
    /// no ray for it, which is not 0 dB.
    ///
    /// **Compared with the layer sum.**  For the same elevation,
    /// [`slant_path_layer_sum`](Self::slant_path_layer_sum) traces another
    /// ray than the integral, so passing the solved elevation to it does not
    /// give back this breakdown.  This crate measured, at 22.235 GHz and
    /// elevations from 1° to 56°, taking the range of each layer-sum ray and
    /// solving it here: from the surface to the top or to a geostationary
    /// height, the elevation came back within 5.5 × 10⁻⁶°, the attenuation
    /// within 8.3 × 10⁻⁶ and the bending within 1.1 × 10⁻⁵; on spans of 0.1
    /// to 5.5 km (0.5–0.6, 2.0–2.2, 10.0–10.5, 0–3 and 1.5–7 km), within
    /// 1.5 × 10⁻³° and 1.1 × 10⁻⁴, with a bending up to 20 % larger
    /// (10.0–10.5 km), since the layer sum bends the ray only between the
    /// mid-points of its first and last layer.  At the same elevation the two
    /// rays ended up to 65 m apart (1.5–7 km).
    ///
    /// The result is the same whichever endpoint comes first.  Its
    /// [`apparent_elevation_deg`](LayeredPathBreakdown::apparent_elevation_deg)
    /// is the solved elevation at the lower endpoint, negative when the ray
    /// dips below that endpoint's height first (§ 2.2.2), and its
    /// [`central_angle_rad`](LayeredPathBreakdown::central_angle_rad) is the
    /// traced ray's.  Below 1 GHz the attenuation is 0 dB, this crate's floor,
    /// but the geometry is still solved, so a path with no ray is `None` at
    /// every frequency.  Two endpoints both at or above the top of the
    /// profile give 0 dB, no bending and no excess length, with the straight
    /// line's elevation and its central angle, as long as the straight line
    /// between them stays at or above the top; its far end lies within 1 mm
    /// of the range wherever `f64` resolves 1 mm at the upper endpoint (up to
    /// heights of about 10⁸ km, see the
    /// [type docs](LayeredAtmosphere#two-endpoints-and-a-range)).  Two
    /// endpoints at one height below the top, less than 1 mm apart, give the
    /// empty path at 0°.
    ///
    /// Returns `None`, in this order, when:
    /// - the range is NaN, infinite, zero or negative;
    /// - the frequency is NaN, infinite or above 1 000 GHz;
    /// - an altitude is NaN or infinite;
    /// - the profile's ground is not a height from 0 km up to below its top, or
    ///   its top lies above 1 000 km (an altitude below the ground counts as
    ///   the ground: 0 m, mean sea level, in the ITU-R P.835-7 profiles, the
    ///   lowest level of a table; the range is then the chord between the
    ///   endpoints as placed, and the elevation returned is that at the
    ///   ground);
    /// - the range is shorter than the difference of the two heights by more
    ///   than 1 mm, or longer than the two radii together: no two points at
    ///   those heights are that close, or that far apart;
    /// - both endpoints are at or above the top of the profile and the
    ///   straight line between them dips below it;
    /// - no ray of the method joins the endpoints: the range is beyond the
    ///   radio horizon, longer by more than 1 mm than that of the farthest
    ///   ray (where n·r rises with height, the one that grazes the ground,
    ///   or, from the ground, leaves it at 0°), only a ducted ray would reach
    ///   it (n·r falling to the ray's invariant above its turning point), or
    ///   it lies in a jump of the central angle that no ray spans, next to a
    ///   height where n·r steps down with height (see [Profiles that
    ///   step](LayeredAtmosphere#profiles-that-step)).  With the lower
    ///   endpoint just above such a height these ranges are wider, and so are
    ///   those of the links that climb on past it from an endpoint on it.
    ///   The ITU-R P.835-7 seasonal profiles step down in n·r at 15 km (at
    ///   low latitude, and in summer) and at 10 km at high latitude in
    ///   winter; 1 mm above the 15 km step at mid-latitude in summer the
    ///   level links from about 230 m to 3.8 km have no ray, and 1 m above it
    ///   those from 7.3 to 9.7 km, while from the step itself every level
    ///   link has one.  The links rising 2 km from an endpoint on such a
    ///   step, or up to 100 m above it, have none over one band of ranges up
    ///   to 3.2 km wide, farther out the higher the endpoint: about 163.5 to
    ///   166.7 km from the 15 km step at mid-latitude in summer and 204.1 to
    ///   205.2 km from 100 m above it, and 166.4 to 168.7 km and 207.8 to
    ///   208.4 km for the 10 km step at high latitude in winter (see [An
    ///   endpoint on or next to a
    ///   step](LayeredAtmosphere#an-endpoint-on-or-next-to-a-step));
    /// - next to the ray whose invariant is the least n·r of a trough (a local
    ///   minimum of n·r, as in a trapping layer), a pole of the central angle,
    ///   no `f64` elevation reaches the range within 1 mm, although rays of
    ///   the method reach beyond it and short of it: over a band of range
    ///   there, `Some` and `None` alternate every few tens of metres (see
    ///   [Profiles with a duct](LayeredAtmosphere#profiles-with-a-duct));
    /// - the scan does not see a ray that joins the endpoints: a pair of rays
    ///   that lie between two of its neighbouring trial elevations (see the
    ///   [type docs](LayeredAtmosphere#several-rays));
    /// - the scan reaches its cap of 1 000 traces where the first bracket found
    ///   no ray, as it can through a table of many levels;
    /// - the solver does not converge or runs out of trial elevations, the
    ///   profile has no point where it is needed, a result is not finite, or
    ///   the attenuation is negative.
    ///
    /// ```
    /// use itu_rf::p676::LayeredAtmosphere;
    /// use itu_rf::units::{Frequency, gigahertz};
    ///
    /// let atmosphere = LayeredAtmosphere::default(); // ITU-R P.835-7 Annex 1
    /// let f = Frequency::new::<gigahertz>(30.0);
    ///
    /// // A station at 50 m and an aircraft at 9 km, 120 km apart.
    /// let up = atmosphere.between(f, 50.0, 9_000.0, 120_000.0).expect("above the horizon");
    /// assert!(up.apparent_elevation_deg > 0.0);
    /// // The same path from the aircraft's end.
    /// assert_eq!(atmosphere.between(f, 9_000.0, 50.0, 120_000.0), Some(up));
    ///
    /// // Two aircraft at 10 km, 250 km apart: the ray dips between them.
    /// let level = atmosphere.between(f, 10_000.0, 10_000.0, 250_000.0).expect("in sight");
    /// assert!(level.apparent_elevation_deg < 0.0);
    ///
    /// // Two stations at sea level: no ray of the method joins them.
    /// assert_eq!(atmosphere.between(f, 0.0, 0.0, 20_000.0), None);
    /// ```
    pub fn between(
        &self,
        frequency: Frequency,
        alt_a_m: f64,
        alt_b_m: f64,
        range_m: f64,
    ) -> Option<LayeredPathBreakdown> {
        two_endpoint_path(
            &self.profile,
            FromProfile,
            frequency,
            alt_a_m,
            alt_b_m,
            range_m,
            gamma_by_line_sums,
        )
    }

    /// The path of [`slant_path`](Self::slant_path), from `lower_alt_m` to
    /// `upper_alt_m` (m above mean sea level) at `apparent_elevation_deg`,
    /// by the layer sum of eq. 13 as § 2.2.1 prints it: the 922 layers of
    /// eqs. 14 and 15 from the surface to the top of a 100 km profile, and
    /// eqs. 16a–16d for every other span, with n and γ at the mid-point of
    /// each layer, the ray by eqs. 17, 19b and 19c, the bending by eq. 22b and
    /// the excess path length by eq. 23 (see
    /// [The layer sum](LayeredAtmosphere#the-layer-sum)).  The layers count
    /// from the profile's ground, as § 5 item 5 starts the sum at the height
    /// of the Earth's surface.
    ///
    /// Use [`slant_path`](Self::slant_path) unless the printed procedure
    /// itself is wanted, for instance to reproduce results computed with it:
    /// `slant_path` evaluates the integral of eq. 11, which eq. 13
    /// approximates, far more closely, and it is the method of
    /// [`between`](Self::between).  The two differ by the discretisation
    /// error of eq. 13 (this crate's measurements, detailed under [Accuracy of
    /// the layer sum](LayeredAtmosphere#accuracy-of-the-layer-sum)): in the
    /// global reference atmosphere at 1° and above, some 10⁻⁵ of the
    /// attenuation for a path that starts at the surface, but as much as 4 ×
    /// 10⁻³ from a raised lower endpoint; toward the horizontal, up to 4 × 10⁻²
    /// at 0° on a 0.2 km span; and next to a step of the profile, at any
    /// elevation, up to nearly all of the attenuation of a short span, since a
    /// layer that straddles the step takes the values of the side its mid-point
    /// lies on for all of it (at 183.31 GHz, 96 to 97 % too little from 14.95
    /// to 15.45 km at 45° in summer, and 60 % too much from 9.95 km to the top
    /// at 45° in winter, at 1°).  Its bending counts the refraction only
    /// between the mid-points of the first and the last layer, so on a span of
    /// k layers it misses roughly 1/k of it: 17 % from 10.0 to 10.5 km.
    ///
    /// It covers the apparent elevations of § 2.2.1, 0° and above, and has
    /// no form of the dipping path of § 2.2.2 (use `slant_path` for that).
    /// From a lower endpoint at or above the top, the result is
    /// `slant_path`'s loss-free straight line, below the horizontal too while
    /// the line stays at or above the top.  The guards, their order and the
    /// 0 dB below 1 GHz are those of `slant_path`.  An endpoint on a height
    /// where the profile steps keeps the height given: the layers take the
    /// profile at their mid-points, which lie on either side of the step
    /// already.
    ///
    /// Returns `None` when:
    /// - the frequency is NaN, infinite or above 1 000 GHz;
    /// - an altitude or the elevation is NaN or infinite, or the elevation's
    ///   magnitude is above 90°;
    /// - the profile's ground is not a height from 0 km up to below its top,
    ///   or its top lies above 1 000 km;
    /// - the lower altitude is above the upper one, after each is clamped to
    ///   the profile's ground or above;
    /// - the elevation is negative and the lower endpoint lies below the top
    ///   of the profile, or at the top or above it with a straight line that
    ///   would dip into the profile;
    /// - the ray is ducted: an arcsine argument of eq. 19b or 19c exceeds 1;
    /// - the profile has no point at a height the method needs, a result is
    ///   not finite, or the attenuation is negative.
    ///
    /// ```
    /// use itu_rf::p676::LayeredAtmosphere;
    /// use itu_rf::units::{Frequency, gigahertz};
    ///
    /// let atmosphere = LayeredAtmosphere::default(); // ITU-R P.835-7 Annex 1
    /// let f = Frequency::new::<gigahertz>(20.0);
    ///
    /// // From 2 km to 9 km at 25°: the printed layer sum and the integral
    /// // agree to the accuracy of the layer sum.
    /// let printed = atmosphere.slant_path_layer_sum(f, 2_000.0, 9_000.0, 25.0).unwrap();
    /// let integral = atmosphere.slant_path(f, 2_000.0, 9_000.0, 25.0).unwrap();
    /// let gap = printed.attenuation.value() / integral.attenuation.value() - 1.0;
    /// assert!(gap.abs() < 1e-4);
    ///
    /// // Below the horizontal, only `slant_path` has a path.
    /// assert!(atmosphere.slant_path_layer_sum(f, 9_000.0, 11_000.0, -0.5).is_none());
    /// assert!(atmosphere.slant_path(f, 9_000.0, 11_000.0, -0.5).is_some());
    /// ```
    pub fn slant_path_layer_sum(
        &self,
        frequency: Frequency,
        lower_alt_m: f64,
        upper_alt_m: f64,
        apparent_elevation_deg: f64,
    ) -> Option<LayeredPathBreakdown> {
        self.breakdown(
            frequency,
            lower_alt_m / 1_000.0,
            upper_alt_m / 1_000.0,
            apparent_elevation_deg,
            false,
            Method::LayerSum,
        )
    }

    /// The path of [`earth_space`](Self::earth_space), from a station at
    /// `station_alt_m` (m above mean sea level) to the top of the profile at
    /// `apparent_elevation_deg`, by the layer sum of eq. 13:
    /// [`slant_path_layer_sum`](Self::slant_path_layer_sum) with the upper
    /// altitude at [`top_km`](VerticalProfile::top_km).  From the ground of a
    /// profile that stands on mean sea level and ends at 100 km, as the
    /// ITU-R P.835-7 reference atmospheres do, that is the printed grid of
    /// 922 layers; from a ground above sea level, the layers of eq. 14 from
    /// there, rescaled by eq. 16c to end at the top.
    ///
    /// A station at or above the top gives the empty path, as `earth_space`
    /// does, below the horizontal too while the straight line stays at or
    /// above the top; a negative elevation from a station below the top gives
    /// `None` (`earth_space` is the method for it).
    pub fn earth_space_layer_sum(
        &self,
        frequency: Frequency,
        station_alt_m: f64,
        apparent_elevation_deg: f64,
    ) -> Option<LayeredPathBreakdown> {
        self.to_the_top(
            frequency,
            station_alt_m,
            apparent_elevation_deg,
            Method::LayerSum,
        )
    }

    /// The guards of the public methods that take an apparent elevation, in
    /// their documented order, then the path by `method`, with the line sums
    /// at every node or layer.  With the flag `to_space` set, the path of
    /// `earth_space` and `earth_space_layer_sum` (through `to_the_top`): from
    /// a station at or above the top below the horizontal, the empty path as
    /// long as the straight line does not dip below the top.
    fn breakdown(
        &self,
        frequency: Frequency,
        lower_km: f64,
        upper_km: f64,
        apparent_elevation_deg: f64,
        to_space: bool,
        method: Method,
    ) -> Option<LayeredPathBreakdown> {
        guarded_path(
            &self.profile,
            FromProfile,
            frequency,
            (lower_km, upper_km),
            apparent_elevation_deg,
            to_space,
            method,
            gamma_by_line_sums,
        )
    }
}

/// The endpoints (km) of the path of `earth_space` from a station at
/// `station_alt_m` (m) in `profile`: from the station to the top, or to the
/// station itself when it is above the top.  `f64::max` ignores a NaN station
/// altitude here; the guards still see it as the lower altitude and return
/// `None`.
fn to_the_top_km<P: VerticalProfile>(profile: &P, station_alt_m: f64) -> (f64, f64) {
    let station_km = station_alt_m / 1_000.0;
    (station_km, profile.top_km().max(station_km))
}

/// γ (dB/km) at a node from the Annex 1 § 1 line sums
/// (`layer_gamma_db_per_km`) at `f_ghz`: where [`LayeredAtmosphere`] takes γ
/// at every node and every layer.
fn gamma_by_line_sums(f_ghz: f64) -> impl FnMut(&LayerState) -> f64 {
    move |layer: &LayerState| layer_gamma_db_per_km(f_ghz, layer)
}

/// The guards of the entry points that take an apparent elevation, in their
/// documented order, then the path from `lower_km` to `upper_km` by `method`,
/// the column reading the profile through `readings` (the same geometry
/// either way, bit for bit, see `Column::with_readings`).  γ at 1 GHz and
/// above comes from the closure `gamma_for` gives for the frequency (GHz),
/// made only once the guards have passed and the path is not the straight
/// line from above the top; below 1 GHz it is 0, this crate's floor, and the
/// geometry is traced as at any frequency.  With the flag `to_space`, the
/// path of `earth_space` and `earth_space_layer_sum` (through
/// `to_the_top_km`): from a station at or above the top below the
/// horizontal, the empty path as long as the straight line does not dip
/// below the top.
#[allow(clippy::too_many_arguments)]
fn guarded_path<P, R, G>(
    profile: &P,
    readings: R,
    frequency: Frequency,
    (lower_km, upper_km): (f64, f64),
    apparent_elevation_deg: f64,
    to_space: bool,
    method: Method,
    gamma_for: impl FnOnce(f64) -> G,
) -> Option<LayeredPathBreakdown>
where
    P: VerticalProfile,
    R: Readings,
    G: FnMut(&LayerState) -> f64,
{
    let f_ghz = frequency.get::<gigahertz>();
    if !f_ghz.is_finite() || f_ghz > 1_000.0 {
        return None;
    }
    // `contains` is false for NaN and ±∞ as well.
    if !(lower_km.is_finite()
        && upper_km.is_finite()
        && (-90.0..=90.0).contains(&apparent_elevation_deg))
    {
        return None;
    }
    let (ground_km, top_km) = (profile.surface_km(), profile.top_km());
    // False for NaN as well: a ground outside the contract, or a top above
    // `MAX_TOP_KM`, gives no path.
    if !(ground_km >= 0.0 && ground_km < top_km && top_km <= MAX_TOP_KM) {
        return None;
    }
    let (lower_km, upper_km) = (lower_km.max(ground_km), upper_km.max(ground_km));
    if lower_km > upper_km {
        return None;
    }
    if to_space && lower_km >= top_km && apparent_elevation_deg < 0.0 {
        // The straight ray that leaves a station above the profile below
        // the horizontal goes on to space without entering it, or is not
        // covered.
        let (_, cos_phi) = sin_cos_deg(apparent_elevation_deg);
        let r_top = EARTH_RADIUS_KM + top_km;
        return stays_above_the_top(EARTH_RADIUS_KM + lower_km, cos_phi, r_top)
            .then(|| LayeredPathBreakdown::from_totals(PathTotals::ZERO, apparent_elevation_deg));
    }
    // Below 1 GHz: this crate's floor.  The line sums are not run, and
    // the geometry, which needs only n, is traced as at any frequency.
    let mut source = (f_ghz >= 1.0 && lower_km < top_km).then(|| gamma_for(f_ghz));
    let gamma = |layer: &LayerState| source.as_mut().map_or(0.0, |gamma| gamma(layer));
    let totals = match method {
        Method::Integral => integrated_path_with(
            profile,
            readings,
            gamma,
            lower_km,
            upper_km,
            apparent_elevation_deg,
        ),
        Method::LayerSum => layer_sum_path(
            profile,
            ground_km,
            gamma,
            lower_km,
            upper_km,
            apparent_elevation_deg,
        ),
    }?;
    Some(LayeredPathBreakdown::from_totals(
        totals,
        apparent_elevation_deg,
    ))
}

/// `between` from the endpoints at `alt_a_m` and `alt_b_m` (m) whose
/// straight-line distance is `range_m` (m): its guards in their documented
/// order, the solver of the apparent elevation, and the path there by the
/// integral, the column reading the profile through `readings` (the same
/// geometry either way, bit for bit, see `Column::with_readings`).  γ at
/// 1 GHz and above comes from the closure `gamma_for` gives for the frequency
/// (GHz), made only once a ray is found below the top; below 1 GHz it is 0,
/// after the geometry.
fn two_endpoint_path<P, R, G>(
    profile: &P,
    readings: R,
    frequency: Frequency,
    alt_a_m: f64,
    alt_b_m: f64,
    range_m: f64,
    gamma_for: impl FnOnce(f64) -> G,
) -> Option<LayeredPathBreakdown>
where
    P: VerticalProfile,
    R: Readings,
    G: FnMut(&LayerState) -> f64,
{
    if !range_m.is_finite() || range_m <= 0.0 {
        return None;
    }
    let f_ghz = frequency.get::<gigahertz>();
    if !f_ghz.is_finite() || f_ghz > 1_000.0 {
        return None;
    }
    // Unlike `ClearAirAtmosphere`, whose min/max clamp takes the other
    // endpoint's altitude in place of a NaN one.
    if !(alt_a_m.is_finite() && alt_b_m.is_finite()) {
        return None;
    }
    let (ground_km, top_km) = (profile.surface_km(), profile.top_km());
    // False for NaN as well: a ground outside the contract, or a top above
    // `MAX_TOP_KM`, gives no path.
    if !(ground_km >= 0.0 && ground_km < top_km && top_km <= MAX_TOP_KM) {
        return None;
    }
    let (a_km, b_km) = (
        (alt_a_m / 1_000.0).max(ground_km),
        (alt_b_m / 1_000.0).max(ground_km),
    );
    // Normalised here, so that swapping the endpoints cannot change a bit.
    let (lower_km, upper_km) = if a_km <= b_km {
        (a_km, b_km)
    } else {
        (b_km, a_km)
    };
    let psi = chord_central_angle(lower_km, upper_km, range_m / 1_000.0)?;
    if lower_km >= top_km {
        return above_the_profile(lower_km, upper_km, top_km, psi);
    }
    let pair = EndpointPair::with_readings(profile, readings, lower_km, upper_km)?;
    // An endpoint on a breakpoint where the profile steps is placed on
    // it, and the angle is that between the endpoints as placed.
    let psi = if (pair.lower_km, pair.upper_km) == (lower_km, upper_km) {
        psi
    } else {
        chord_central_angle(pair.lower_km, pair.upper_km, range_m / 1_000.0)?
    };
    let elevation_deg = pair.elevation_for(psi)?;
    // Below 1 GHz: this crate's floor, after the geometry.
    let mut source = (f_ghz >= 1.0).then(|| gamma_for(f_ghz));
    let totals = pair.totals(elevation_deg, |layer: &LayerState| {
        source.as_mut().map_or(0.0, |gamma| gamma(layer))
    })?;
    Some(LayeredPathBreakdown::from_totals(totals, elevation_deg))
}

/// How the entry points that take an apparent elevation evaluate the path.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Method {
    /// The integral of eq. 11 (`integrated_path`), at every elevation: the
    /// method of `slant_path` and `earth_space`.  `between` evaluates the
    /// same integral through `EndpointPair`, not through this enum.
    Integral,
    /// The layer sum of eq. 13 on the printed grid (`layer_sum_path`), for an
    /// elevation of 0° or more: the method of `slant_path_layer_sum` and
    /// `earth_space_layer_sum`.
    LayerSum,
}

/// The two-endpoint form as an atmospheric-loss provider:
/// [`one_way_loss`](RfAtmosphereProvider::one_way_loss) is the attenuation of
/// [`between`](LayeredAtmosphere::between), with `observer_alt_m` and
/// `target_alt_m` as the two altitudes (m above mean sea level) and
/// `slant_range_m` as the straight-line distance between them, and `None`
/// wherever `between` gives `None`.
///
/// The [`AtmosphericConditions`] are **not read**: the profile gives the
/// temperature, pressure and water vapour at every height, so the surface
/// values of the conditions have no part, and neither has the rain rate,
/// which [`RainAtmosphere`](crate::p838::RainAtmosphere) reads.  A NaN or
/// infinite field in the conditions therefore does not give `None` here,
/// as it does from [`ClearAirAtmosphere`](super::ClearAirAtmosphere).
///
/// [`RainAtmosphere`](crate::p838::RainAtmosphere) wraps it like any other
/// provider and adds the ITU-R P.838-3 rain term.  That term keeps its own
/// straight chord over a flat Earth, the elevation sin θ = Δh / range; it
/// does not take the refracted ray of this model.
impl<P: VerticalProfile> RfAtmosphereProvider for LayeredAtmosphere<P> {
    fn one_way_loss(
        &self,
        frequency: Frequency,
        observer_alt_m: f64,
        target_alt_m: f64,
        slant_range_m: f64,
        _conditions: &AtmosphericConditions,
    ) -> Option<Decibel> {
        self.between(frequency, observer_alt_m, target_alt_m, slant_range_m)
            .map(|path| path.attenuation)
    }
}

impl LayeredPathBreakdown {
    /// The breakdown of the totals of a path whose ray leaves the lower
    /// endpoint at `apparent_elevation_deg`.
    fn from_totals(totals: PathTotals, apparent_elevation_deg: f64) -> Self {
        Self {
            attenuation: Decibel(totals.attenuation_db),
            bending_rad: totals.bending_rad,
            excess_path_length_m: totals.excess_path_length_km * 1_000.0,
            apparent_elevation_deg,
            central_angle_rad: totals.central_angle_rad,
        }
    }
}

// ---------------------------------------------------------------------------
// The layer grid: eqs. 14–16d
// ---------------------------------------------------------------------------

/// The continuous layer index of height `h_km` (km): the argument of floor
/// and ceiling in eqs. 16a and 16b, 100·ln[10⁴·h·(e^{1/100} − 1) + 1] + 1,
/// with `exp_m1` and `ln_1p` for e^x − 1 and ln(1 + x).  It inverts eq. 15,
/// which gives i at a printed boundary h_i.
fn continuous_layer_index(h_km: f64) -> f64 {
    100.0 * (1e4 * h_km * 0.01_f64.exp_m1()).ln_1p() + 1.0
}

/// `eq16_indices_above` over a ground at 0 km, for the tests.
#[cfg(test)]
pub(crate) fn eq16_indices(h_lower_km: f64, h_upper_km: f64) -> (u32, u32, f64) {
    eq16_indices_above(0.0, h_lower_km, h_upper_km)
}

/// i_lower (eq. 16a), i_upper (eq. 16b) and m (eq. 16c) for the span from
/// `h_lower_km` up to `h_upper_km` over the ground at `ground_km`, from
/// which § 2.2.1 counts the heights of eqs. 16a and 16b, "relative to the
/// surface of the Earth", as eq. 15 counts its boundaries (§ 5, item 5, sums
/// eq. 13 from the height of that surface).
///
/// When the span starts on an eq. 15 boundary and is narrower than the
/// round-off of the continuous index there, both heights can give the same
/// integer index; i_upper is then raised to i_lower + 1, so that one layer
/// fills the span.  With the printed floor and ceiling the two would be
/// equal, and eq. 16c would divide by zero.
fn eq16_indices_above(ground_km: f64, h_lower_km: f64, h_upper_km: f64) -> (u32, u32, f64) {
    // The indices stay below about 1 150 for heights up to the highest top
    // the guards let through (`MAX_TOP_KM`), and a NaN gives 0.
    let i_lower = continuous_layer_index(h_lower_km - ground_km).floor() as u32;
    let i_upper = (continuous_layer_index(h_upper_km - ground_km).ceil() as u32).max(i_lower + 1);
    // Eq. 16c with e^{2/100} − e^{1/100} = e^{1/100}·(e^{1/100} − 1) and
    // e^{i_upper/100} − e^{i_lower/100} = e^{i_lower/100}·(e^{(i_upper −
    // i_lower)/100} − 1), so that `exp_m1` keeps the digits that the
    // differences of nearly equal exponentials would lose.
    let m = 0.01_f64.exp() * 0.01_f64.exp_m1()
        / ((f64::from(i_lower) / 100.0).exp() * (f64::from(i_upper - i_lower) / 100.0).exp_m1())
        * (h_upper_km - h_lower_km);
    (i_lower, i_upper, m)
}

/// `eq16_grid_above` over a ground at 0 km, for the tests.
#[cfg(test)]
pub(crate) fn eq16_grid(h_lower_km: f64, h_upper_km: f64) -> Vec<f64> {
    eq16_grid_above(0.0, h_lower_km, h_upper_km)
}

/// The layer boundaries (km) from `h_lower_km` up to `h_upper_km` over the
/// ground at `ground_km` by eqs. 16a–16d (see `eq16_indices_above`): h_i of
/// eq. 16d for i = i_lower to i_upper, which bound the layers i_lower to
/// i_upper − 1.  An empty span gives the one boundary `h_lower_km` and no
/// layer.
///
/// Eq. 16d's e^{(i−1)/100} − e^{(i_lower−1)/100} is evaluated as
/// e^{(i_lower−1)/100}·(e^{(i−i_lower)/100} − 1), and its e^{1/100} − 1, with
/// `exp_m1`.  The last boundary is `h_upper_km` itself, which eq. 16d gives
/// there in exact arithmetic.
fn eq16_grid_above(ground_km: f64, h_lower_km: f64, h_upper_km: f64) -> Vec<f64> {
    if h_upper_km <= h_lower_km {
        return vec![h_lower_km];
    }
    let (i_lower, i_upper, m) = eq16_indices_above(ground_km, h_lower_km, h_upper_km);
    let scale = m * (f64::from(i_lower - 1) / 100.0).exp() / 0.01_f64.exp_m1();
    (i_lower..=i_upper)
        .map(|i| {
            if i == i_upper {
                h_upper_km
            } else {
                h_lower_km + scale * (f64::from(i - i_lower) / 100.0).exp_m1()
            }
        })
        .collect()
}

/// The layer boundaries (km) of eqs. 14 and 15 from the surface:
/// h_i = 0.0001·(e^{(i−1)/100} − 1)/(e^{1/100} − 1), with `exp_m1`, so
/// h_1 = 0, for layers 1 to i_max, where i_max is the layer that holds
/// `top_km`, i_upper − 1 of eq. 16b at the top.  For a 100 km top that is
/// the printed i_max = 922.
pub(crate) fn surface_grid(top_km: f64) -> Vec<f64> {
    let i_max = continuous_layer_index(top_km).ceil() as u32 - 1;
    (1..=i_max + 1).map(eq15_boundary_km).collect()
}

/// The boundary h_i (km) of eq. 15, 0.0001·(e^{(i−1)/100} − 1)/(e^{1/100} − 1),
/// with `exp_m1`, for i ≥ 1: h_1 = 0.
fn eq15_boundary_km(i: u32) -> f64 {
    FIRST_LAYER_KM / 0.01_f64.exp_m1() * (f64::from(i - 1) / 100.0).exp_m1()
}

/// `printed_grid_above` over a ground at 0 km, for the tests.
#[cfg(test)]
pub(crate) fn printed_grid(h_lower_km: f64, h_upper_km: f64, top_km: f64) -> Vec<f64> {
    printed_grid_above(0.0, h_lower_km, h_upper_km, top_km)
}

/// The printed grid of a leg from `h_lower_km` up to `h_upper_km` in a
/// profile whose ground is `ground_km` and whose top is `top_km`
/// (h_upper ≤ top): the 922 layers of eqs. 14 and 15 for a leg from a ground
/// at 0 km to the top of a 100 km profile, the case § 2.2.1 prints, and
/// eqs. 16a–16d for every other leg.  The layers of eqs. 14 and 15 start at
/// the ground, since § 5, item 5, sums eq. 13 from the height of the Earth's
/// surface, so that eqs. 16a–16d count the heights of a leg from there;
/// over a ground above 0 km every leg takes eqs. 16a–16d, a leg from the
/// ground with the layers of eq. 14 from 10 cm, rescaled by eq. 16c to end
/// at its upper height.
fn printed_grid_above(ground_km: f64, h_lower_km: f64, h_upper_km: f64, top_km: f64) -> Vec<f64> {
    if ground_km == 0.0 && h_lower_km == 0.0 && h_upper_km == top_km && top_km == PRINTED_TOP_KM {
        surface_grid(top_km)
    } else {
        eq16_grid_above(ground_km, h_lower_km, h_upper_km)
    }
}

// ---------------------------------------------------------------------------
// Layer values: the profile, n and γ at a mid-point
// ---------------------------------------------------------------------------

/// The state at one height, as a layer's mid-point needs it for n_i and γ_i.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct LayerState {
    /// The height (km above mean sea level).
    pub(crate) height_km: f64,
    /// T (K).
    pub(crate) temperature_k: f64,
    /// The dry pressure P − e (hPa), Annex 1 § 5 item 2.
    pub(crate) dry_pressure_hpa: f64,
    /// e = ρT/216.7 (hPa), Annex 1 eq. 4.
    pub(crate) vapour_pressure_hpa: f64,
    /// N (N-units), ITU-R P.453-14 eq. 2.
    pub(crate) refractivity: f64,
    /// n = 1 + N·10⁻⁶, ITU-R P.453-14 eq. 1.
    pub(crate) refractive_index: f64,
}

/// The profile at `height_km`, with e, the dry pressure and n; `None` where
/// the profile has no point.
fn state_at<P: VerticalProfile>(profile: &P, height_km: f64) -> Option<LayerState> {
    let point = profile.at(height_km)?;
    let e = point.vapour_pressure_hpa();
    let dry = point.pressure_hpa - e;
    let refractivity = radio_refractivity(dry, e, point.temperature_k);
    Some(LayerState {
        height_km,
        temperature_k: point.temperature_k,
        dry_pressure_hpa: dry,
        vapour_pressure_hpa: e,
        refractivity,
        // Eq. 1 exactly as `p453::refractive_index` evaluates it.
        refractive_index: 1.0 + refractivity * 1e-6,
    })
}

/// γ_i = γ_o + γ_w (dB/km) of one layer: the Annex 1 § 1 line sums (eqs. 1–9)
/// at the layer's mid-point state with θ = 300/T, as `specific_attenuation`
/// runs them.  `LayeredAtmosphere` calls it for every layer of the layer sum
/// and at every node of the integral.
fn layer_gamma_db_per_km(f_ghz: f64, layer: &LayerState) -> f64 {
    let theta = 300.0 / layer.temperature_k;
    let (p, e) = (layer.dry_pressure_hpa, layer.vapour_pressure_hpa);
    specific_attenuation_o2(f_ghz, p, e, theta) + specific_attenuation_h2o(f_ghz, p, e, theta)
}

// ---------------------------------------------------------------------------
// The ray: eqs. 17, 19b, 19c, 22b and 23, from n alone
// ---------------------------------------------------------------------------

/// The ray in one layer, as `trace` hands it to its caller.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct LayerRay {
    /// a_i (km), eq. 17.
    pub(crate) path_length_km: f64,
    /// β_i (rad), the zenith angle at which the ray enters the layer at r_i:
    /// β_1 as given, eq. 19b above it.
    pub(crate) entry_zenith_rad: f64,
    /// α_i (rad), eq. 19c: the zenith angle at which it reaches r_{i+1}.
    pub(crate) exit_zenith_rad: f64,
}

/// What a ray adds up to through a stack of layers.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct RayTrace {
    /// Eq. 22b over the interfaces inside the stack (rad).
    pub(crate) bending_rad: f64,
    /// Eq. 23 (km).
    pub(crate) excess_path_length_km: f64,
    /// Σ (β_i − α_i) (rad).
    pub(crate) central_angle_rad: f64,
    /// n_1·r_1·sin β_1 (km), the invariant of eqs. 19b and 19c; r_1·sin β_1
    /// for a stack with no layer.
    pub(crate) invariant_km: f64,
    /// The radius (km) at the top of the last layer, where the ray leaves.
    pub(crate) exit_radius_km: f64,
}

/// The zenith angle (rad) whose sine is `s`, the arcsine argument of
/// eq. 19b or 19c, and its cosine: the cosine as √(1 − s²), written
/// √((1 − s)(1 + s)) so that it keeps its digits near grazing, and the angle
/// by `atan2` on the two.  `None` for s > 1, where the arcsine has no value.
fn zenith_angle(s: f64) -> Option<(f64, f64)> {
    if s > 1.0 {
        return None;
    }
    let cos = ((1.0 - s) * (1.0 + s)).sqrt();
    Some((s.atan2(cos), cos))
}

/// Traces a ray through the layers between `boundaries_km` (km, increasing,
/// one more than there are layers), layer k with the refractive index
/// `n[k]`, entering the lowest layer at the zenith angle β_1 given by its
/// sine and cosine.
///
/// `each_layer(k, ray)` receives every layer's path length and angles, from
/// which the caller sums the attenuation; the trace needs n alone.  `None`
/// when an arcsine argument exceeds 1: the ray is ducted.
pub(crate) fn trace(
    boundaries_km: &[f64],
    n: &[f64],
    sin_beta_1: f64,
    cos_beta_1: f64,
    mut each_layer: impl FnMut(usize, &LayerRay),
) -> Option<RayTrace> {
    debug_assert_eq!(boundaries_km.len(), n.len() + 1);
    let r_1 = EARTH_RADIUS_KM + boundaries_km[0];
    let Some(&n_1) = n.first() else {
        return Some(RayTrace {
            bending_rad: 0.0,
            excess_path_length_km: 0.0,
            central_angle_rad: 0.0,
            invariant_km: r_1 * sin_beta_1,
            exit_radius_km: r_1,
        });
    };
    let invariant = n_1 * r_1 * sin_beta_1;
    let (mut bending, mut excess, mut central) = (0.0, 0.0, 0.0);
    // α of the layer below: the bending at an interface is β above it minus
    // α below it.
    let mut alpha_below = 0.0;
    let mut r_exit = r_1;
    for (k, (&n_k, heights)) in n.iter().zip(boundaries_km.windows(2)).enumerate() {
        let r_k = EARTH_RADIUS_KM + heights[0];
        let r_next = EARTH_RADIUS_KM + heights[1];
        let delta = heights[1] - heights[0];
        let (beta, cos_beta) = if k == 0 {
            (sin_beta_1.atan2(cos_beta_1), cos_beta_1)
        } else {
            zenith_angle(invariant / (n_k * r_k))? // eq. 19b
        };
        if k > 0 {
            bending += beta - alpha_below; // eq. 22b
        }
        // Eq. 17, multiplied through by its conjugate.
        let r_cos = r_k * cos_beta;
        let a = delta * (2.0 * r_k + delta)
            / (r_cos + (r_cos * r_cos + 2.0 * r_k * delta + delta * delta).sqrt());
        let (alpha, _) = zenith_angle(invariant / (n_k * r_next))?; // eq. 19c
        central += beta - alpha;
        excess += a * (n_k - 1.0); // eq. 23
        each_layer(
            k,
            &LayerRay {
                path_length_km: a,
                entry_zenith_rad: beta,
                exit_zenith_rad: alpha,
            },
        );
        alpha_below = alpha;
        r_exit = r_next;
    }
    Some(RayTrace {
        bending_rad: bending,
        excess_path_length_km: excess,
        central_angle_rad: central,
        invariant_km: invariant,
        exit_radius_km: r_exit,
    })
}

// ---------------------------------------------------------------------------
// Legs and paths: § 2.2.1, § 2.2.2 and the part above the profile
// ---------------------------------------------------------------------------

/// The totals of a leg or a path.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct PathTotals {
    /// Eq. 13 (dB).
    pub(crate) attenuation_db: f64,
    /// Eq. 22b (rad).
    pub(crate) bending_rad: f64,
    /// Eq. 23 (km).
    pub(crate) excess_path_length_km: f64,
    /// The angle at the Earth's centre between the two ends (rad).
    pub(crate) central_angle_rad: f64,
}

impl PathTotals {
    const ZERO: Self = Self {
        attenuation_db: 0.0,
        bending_rad: 0.0,
        excess_path_length_km: 0.0,
        central_angle_rad: 0.0,
    };

    fn plus(self, other: Self) -> Self {
        Self {
            attenuation_db: self.attenuation_db + other.attenuation_db,
            bending_rad: self.bending_rad + other.bending_rad,
            excess_path_length_km: self.excess_path_length_km + other.excess_path_length_km,
            central_angle_rad: self.central_angle_rad + other.central_angle_rad,
        }
    }
}

/// The layers of one leg before any ray: their boundaries, the profile at
/// their mid-points and n from it, which do not depend on the elevation.
struct LegLayers {
    /// The boundaries (km), one more than there are layers.
    boundaries_km: Vec<f64>,
    /// The state at each layer's mid-point.
    states: Vec<LayerState>,
    /// n of each layer, from its state.
    n: Vec<f64>,
}

impl LegLayers {
    /// The layers between `boundaries_km`; `None` where the profile has no
    /// point.
    fn new<P: VerticalProfile>(profile: &P, boundaries_km: Vec<f64>) -> Option<Self> {
        let states = boundaries_km
            .windows(2)
            .map(|h| state_at(profile, h[0] + (h[1] - h[0]) / 2.0))
            .collect::<Option<Vec<_>>>()?;
        let n = states.iter().map(|s| s.refractive_index).collect();
        Some(Self {
            boundaries_km,
            states,
            n,
        })
    }

    /// The ray through the layers from the zenith angle β_1 given by its sine
    /// and cosine; `None` when it is ducted.
    fn trace(&self, sin_beta_1: f64, cos_beta_1: f64) -> Option<TracedLeg<'_>> {
        let mut path_lengths_km = Vec::with_capacity(self.states.len());
        let ray = trace(
            &self.boundaries_km,
            &self.n,
            sin_beta_1,
            cos_beta_1,
            |_, layer| path_lengths_km.push(layer.path_length_km),
        )?;
        Some(TracedLeg {
            layers: self,
            path_lengths_km,
            ray,
        })
    }
}

/// One leg, traced: its layers and the ray through them.  No γ is evaluated
/// until `totals`, so a leg whose ray fails costs no line sums.
struct TracedLeg<'a> {
    /// The layers, whose states `totals` reads.
    layers: &'a LegLayers,
    /// a_i (km) of each layer, eq. 17.
    path_lengths_km: Vec<f64>,
    /// The trace, whose invariant and exit radius the part above the profile
    /// needs.
    ray: RayTrace,
}

impl TracedLeg<'_> {
    /// The leg's totals, with the attenuation Σ a_i γ_i (eq. 13) and γ_i from
    /// `gamma`, evaluated here, once per layer.
    fn totals<G: FnMut(&LayerState) -> f64>(&self, gamma: &mut G) -> PathTotals {
        let mut attenuation = 0.0;
        for (a, state) in self.path_lengths_km.iter().zip(&self.layers.states) {
            attenuation += a * gamma(state); // eq. 13
        }
        PathTotals {
            attenuation_db: attenuation,
            bending_rad: self.ray.bending_rad,
            excess_path_length_km: self.ray.excess_path_length_km,
            central_angle_rad: self.ray.central_angle_rad,
        }
    }
}

/// How a straight ray runs between the two radii of
/// `straight_central_angle`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum StraightRun {
    /// Up all the way from the first radius, which gives a negative angle
    /// for a second radius below the first (the ray taken back along its
    /// line).
    Rising,
    /// Down from the first radius through the line's lowest point, then up
    /// to the second.
    ThroughLowest,
}

/// The central angle (rad) that a straight ray (n = 1) covers from radius
/// `r_from_km` to radius `r_to_km`, along the line whose lowest point lies
/// `r_lowest_km` from the Earth's centre (the invariant r·sin β of a ray on
/// it, β the zenith angle), as `run` says it runs.  The caller gives the
/// two lengths near the line in forms that keep their digits:
/// `from_above_lowest_km`, the height r_from − p of the first radius above
/// the lowest point, and `radius_change_km`, r_to − r_from, which it takes
/// from the two heights where it has them (R_E + h rounds away a difference
/// of heights below a unit in the last place of the radius).  `None` when
/// the line does not reach one of the radii.
///
/// With s = √((r − p)(r + p)), the distance along the line from its lowest
/// point p to radius r, the angle is atan2(p·(s_to − s_from),
/// p² + s_from·s_to) for a rising ray, and atan2(p·(s_from + s_to),
/// p² − s_from·s_to) through the lowest point, where s_to − s_from is
/// (r_to − r_from)(r_to + r_from) / (s_from + s_to).  No two nearly equal
/// numbers are subtracted there.  The difference of the zenith angles at
/// the two radii, the same angle, loses it between nearby radii of a nearly
/// level line: for two points 1 m apart at 120 km it kept only two or three
/// digits, and for two 1 mm apart none (this crate's measurement).
fn straight_central_angle(
    r_lowest_km: f64,
    r_from_km: f64,
    from_above_lowest_km: f64,
    r_to_km: f64,
    radius_change_km: f64,
    run: StraightRun,
) -> Option<f64> {
    let to_above_lowest_km = radius_change_km + from_above_lowest_km;
    // `>=` is false for NaN as well.
    if !(from_above_lowest_km >= 0.0 && to_above_lowest_km >= 0.0) {
        return None;
    }
    let p = r_lowest_km;
    let s_from = (from_above_lowest_km * (r_from_km + p)).sqrt();
    let s_to = (to_above_lowest_km * (r_to_km + p)).sqrt();
    Some(match run {
        StraightRun::ThroughLowest => (p * (s_from + s_to)).atan2(p * p - s_from * s_to),
        StraightRun::Rising => {
            // 0 where the radii are equal, also where both lie at the lowest
            // point and s_from + s_to is 0.
            let rise = if radius_change_km == 0.0 {
                0.0
            } else {
                radius_change_km * (r_to_km + r_from_km) / (s_from + s_to)
            };
            (p * rise).atan2(p * p + s_from * s_to)
        }
    })
}

/// A leg's central angle (rad) to the upper endpoint at radius
/// `r_upper_km`: the trace's, plus the straight part (n = 1) between the top
/// of its last layer and the endpoint, up to an endpoint above the profile,
/// or back down to one below the end of the printed surface grid's last
/// layer.  The straight part runs along the line of the trace's invariant,
/// whose lowest point lies that invariant from the Earth's centre; the exit
/// radius's height above that point, and the change of radius to the
/// endpoint, are plain differences of the radii, whose rounding the layer
/// sum's own error far exceeds.
fn to_the_endpoint(ray: &RayTrace, r_upper_km: f64) -> Option<f64> {
    if ray.exit_radius_km == r_upper_km {
        return Some(ray.central_angle_rad);
    }
    let straight = straight_central_angle(
        ray.invariant_km,
        ray.exit_radius_km,
        ray.exit_radius_km - ray.invariant_km,
        r_upper_km,
        r_upper_km - ray.exit_radius_km,
        StraightRun::Rising,
    )?;
    Some(ray.central_angle_rad + straight)
}

/// (sin φ, cos φ) of an angle φ in degrees, −90…90, from the angle's
/// distance to the nearer of 0° and ±90°: sin is exactly 0 at 0° and cos
/// exactly 0 at ±90°, and neither loses the digits of a small angle.
fn sin_cos_deg(phi_deg: f64) -> (f64, f64) {
    let magnitude = phi_deg.abs();
    let (sin, cos) = if magnitude <= 45.0 {
        magnitude.to_radians().sin_cos()
    } else {
        let (cos, sin) = (90.0 - magnitude).to_radians().sin_cos();
        (sin, cos)
    };
    (if phi_deg < 0.0 { -sin } else { sin }, cos)
}

/// The layer sum of the path from `lower_km` to `upper_km` (0 ≤ lower ≤
/// upper, both finite) at the apparent elevation `elevation_deg` (0°…90°) at
/// the lower end: § 2.2.1 through the layers that `grid(h_lower, h_upper,
/// top)` gives (h_upper ≤ top), with each layer's specific attenuation
/// (dB/km) from `gamma`, and a straight, loss-free ray above the top of the
/// profile.
///
/// `None` for a negative elevation: the dipping ray of § 2.2.2 is
/// `integrated_path`'s alone, and the straight ray from the top or above is
/// `straight_from_above_the_top`'s.
/// Also `None` for ducting, where the profile has no point, and for a total
/// that is not finite.
pub(crate) fn path<P, R, G>(
    profile: &P,
    grid: &R,
    mut gamma: G,
    lower_km: f64,
    upper_km: f64,
    elevation_deg: f64,
) -> Option<PathTotals>
where
    P: VerticalProfile,
    R: Fn(f64, f64, f64) -> Vec<f64>,
    G: FnMut(&LayerState) -> f64,
{
    if elevation_deg < 0.0 {
        return None;
    }
    let top_km = profile.top_km();
    let (sin_phi, cos_phi) = sin_cos_deg(elevation_deg);
    let r_upper = EARTH_RADIUS_KM + upper_km;
    let totals = if lower_km >= top_km {
        straight_path(lower_km, upper_km, sin_phi, cos_phi, StraightRun::Rising)?
    } else {
        let layers = LegLayers::new(profile, grid(lower_km, upper_km.min(top_km), top_km))?;
        climb(&layers, sin_phi, cos_phi, r_upper, &mut gamma)?
    };
    finite(totals)
}

/// Whether the straight ray (n = 1) that leaves radius `r_lower_km` at an
/// elevation whose cosine is `cos_phi` stays at or above radius `r_top_km`,
/// the top of the profile: its lowest point, r_lower·cos φ for a ray that
/// leaves below the horizontal, is not below it.  `above_the_profile` makes
/// the same test for two endpoints above the top.
fn stays_above_the_top(r_lower_km: f64, cos_phi: f64, r_top_km: f64) -> bool {
    r_lower_km * cos_phi >= r_top_km
}

/// A path whose lower end, at height `lower_km`, is at or above the top of
/// the profile, at `top_km`, for the negative elevation whose sine and cosine
/// are `sin_phi` and `cos_phi`: the straight ray, n = 1, with no loss, down
/// to its lowest point, r_lower·cos φ from the Earth's centre, and up to
/// the height `upper_km` (`straight_path` through the lowest point).  `None`
/// when the lowest point is below the top: the line dips into the profile
/// from above, which is not covered.
fn dip_above_the_top(
    lower_km: f64,
    upper_km: f64,
    top_km: f64,
    sin_phi: f64,
    cos_phi: f64,
) -> Option<PathTotals> {
    let r_lower = EARTH_RADIUS_KM + lower_km;
    if !stays_above_the_top(r_lower, cos_phi, EARTH_RADIUS_KM + top_km) {
        return None;
    }
    straight_path(
        lower_km,
        upper_km,
        sin_phi,
        cos_phi,
        StraightRun::ThroughLowest,
    )
}

/// The loss-free straight ray (n = 1) that leaves the height `lower_km` at
/// the elevation whose sine and cosine are `sin_phi` and `cos_phi`, to the
/// height `upper_km`, as `run` says it runs: its only nonzero total is the
/// central angle.  The line's lowest point lies r_lower·cos φ from the
/// Earth's centre, and the lower end r_lower·(1 − cos φ) above it, written
/// r_lower·sin²φ / (1 + cos φ) (`integral::k_of`), which keeps its digits
/// near 0°; the change of radius is the difference of the two heights.
fn straight_path(
    lower_km: f64,
    upper_km: f64,
    sin_phi: f64,
    cos_phi: f64,
    run: StraightRun,
) -> Option<PathTotals> {
    let (r_lower, r_upper) = (EARTH_RADIUS_KM + lower_km, EARTH_RADIUS_KM + upper_km);
    Some(PathTotals {
        central_angle_rad: straight_central_angle(
            r_lower * cos_phi,
            r_lower,
            integral::k_of(r_lower, sin_phi, cos_phi),
            r_upper,
            upper_km - lower_km,
            run,
        )?,
        ..PathTotals::ZERO
    })
}

/// The whole path from `lower_km` to `upper_km` (0 ≤ lower ≤ upper, both
/// finite) at the apparent elevation `elevation_deg` (−90°…90°) at the lower
/// end, by the integral of eq. 11: the climb of § 2.2.1 for φ ≥ 0, the two
/// legs of § 2.2.2 for φ < 0, and a straight, loss-free ray above the top of
/// the profile, as [`LayeredAtmosphere`] documents them.  From the top of the
/// profile or above, the straight ray at any elevation, which for φ < 0 must
/// stay at or above the top (`dip_above_the_top`).
///
/// `None` for a negative elevation from 0 km, for one from the top or above
/// whose straight line dips into the profile, for a ray that reaches the
/// surface, for a ducted ray, where the profile has no point, and for a total
/// that is not finite.
#[cfg(test)]
pub(crate) fn integrated_path<P, G>(
    profile: &P,
    gamma: G,
    lower_km: f64,
    upper_km: f64,
    elevation_deg: f64,
) -> Option<PathTotals>
where
    P: VerticalProfile,
    G: FnMut(&LayerState) -> f64,
{
    integrated_path_with(
        profile,
        FromProfile,
        gamma,
        lower_km,
        upper_km,
        elevation_deg,
    )
}

/// `integrated_path` with the column reading the profile through `readings`:
/// the same geometry either way, bit for bit (see `Column::with_readings`).
fn integrated_path_with<P, R, G>(
    profile: &P,
    readings: R,
    mut gamma: G,
    lower_km: f64,
    upper_km: f64,
    elevation_deg: f64,
) -> Option<PathTotals>
where
    P: VerticalProfile,
    R: Readings,
    G: FnMut(&LayerState) -> f64,
{
    let top_km = profile.top_km();
    if lower_km >= top_km {
        return straight_from_above_the_top(top_km, lower_km, upper_km, elevation_deg);
    }
    Column::with_readings(profile, readings, Quadrature::STANDARD, lower_km, upper_km)?
        .totals(elevation_deg, &mut gamma)
}

/// The whole path from `lower_km` to `upper_km` (0 ≤ lower ≤ upper, both
/// finite) at the apparent elevation `elevation_deg` (−90°…90°) at the lower
/// end, by the layer sum of eq. 13 on the printed grid (`path` with
/// `printed_grid`) for φ ≥ 0.  From the top of the profile or above, the
/// straight ray at any elevation, as `integrated_path` gives it.
///
/// `None` for a negative elevation from below the top (`path` implements no
/// dipping ray), and wherever `path` or the straight ray above the top gives
/// it.
pub(crate) fn layer_sum_path<P, G>(
    profile: &P,
    ground_km: f64,
    gamma: G,
    lower_km: f64,
    upper_km: f64,
    elevation_deg: f64,
) -> Option<PathTotals>
where
    P: VerticalProfile,
    G: FnMut(&LayerState) -> f64,
{
    let top_km = profile.top_km();
    if lower_km >= top_km {
        return straight_from_above_the_top(top_km, lower_km, upper_km, elevation_deg);
    }
    path(
        profile,
        &|lower_km, upper_km, top_km| printed_grid_above(ground_km, lower_km, upper_km, top_km),
        gamma,
        lower_km,
        upper_km,
        elevation_deg,
    )
}

/// The path from a lower end at `lower_km`, at or above `top_km`, the top
/// of the profile, to `upper_km` at the apparent elevation `elevation_deg`:
/// the straight ray, n = 1, with no loss (`straight_path`), which for φ < 0
/// must stay at or above the top (`dip_above_the_top`).  `None` for a total
/// that is not finite.
fn straight_from_above_the_top(
    top_km: f64,
    lower_km: f64,
    upper_km: f64,
    elevation_deg: f64,
) -> Option<PathTotals> {
    let (sin_phi, cos_phi) = sin_cos_deg(elevation_deg);
    let totals = if elevation_deg < 0.0 {
        dip_above_the_top(lower_km, upper_km, top_km, sin_phi, cos_phi)
    } else {
        straight_path(lower_km, upper_km, sin_phi, cos_phi, StraightRun::Rising)
    };
    finite(totals?)
}

/// § 2.2.1: the climb through `layers` from the lower endpoint at the
/// apparent elevation φ given by its sine and cosine, to the upper endpoint
/// at radius `r_upper_km`, with γ from `gamma`.  β_1 = 90° − φ, so
/// sin β_1 = cos φ and cos β_1 = sin φ.
fn climb<G: FnMut(&LayerState) -> f64>(
    layers: &LegLayers,
    sin_phi: f64,
    cos_phi: f64,
    r_upper_km: f64,
    gamma: &mut G,
) -> Option<PathTotals> {
    let leg = layers.trace(cos_phi, sin_phi)?;
    let central_angle_rad = to_the_endpoint(&leg.ray, r_upper_km)?;
    Some(PathTotals {
        central_angle_rad,
        ..leg.totals(gamma)
    })
}

/// `totals` if every one of them is finite and the attenuation is not
/// negative, `None` otherwise.  A negative attenuation comes only from a
/// profile far outside the conditions the line sums of Annex 1 describe (a
/// temperature of some tens of kelvin, say, where the interference terms of
/// the lines outweigh their shapes, or a water-vapour pressure above the
/// total pressure): the method does not apply there, and a negative loss
/// would count as a gain.
fn finite(totals: PathTotals) -> Option<PathTotals> {
    let finite = totals.attenuation_db.is_finite()
        && totals.bending_rad.is_finite()
        && totals.excess_path_length_km.is_finite()
        && totals.central_angle_rad.is_finite();
    (finite && totals.attenuation_db >= 0.0).then_some(totals)
}

// ---------------------------------------------------------------------------
// Two endpoints and a range: this crate's solver for the apparent elevation
// ---------------------------------------------------------------------------

/// The angle ψ (rad) at the Earth's centre between two endpoints at the
/// heights `lower_km` ≤ `upper_km` whose straight-line distance is
/// `range_km`, on the sphere of eq. 12 (r = R_E + h).
///
/// The law of cosines, d² = r_1² + r_2² − 2 r_1 r_2 cos ψ, in its half-angle
/// form sin²(ψ/2) = (d − Δh)(d + Δh) / (4 r_1 r_2) with Δh = r_2 − r_1, which
/// keeps its digits for a short or a near-vertical chord.  A range shorter
/// than Δh by at most [`VERTICAL_TOLERANCE_KM`] gives ψ = 0, the vertical
/// path; `None` for a range shorter still, for one longer than r_1 + r_2,
/// where sin²(ψ/2) would exceed 1, and where both products overflow.
fn chord_central_angle(lower_km: f64, upper_km: f64, range_km: f64) -> Option<f64> {
    let dh = upper_km - lower_km;
    if range_km < dh {
        return (range_km >= dh - VERTICAL_TOLERANCE_KM).then_some(0.0);
    }
    let r_1 = EARTH_RADIUS_KM + lower_km;
    let r_2 = EARTH_RADIUS_KM + upper_km;
    let half_sine_squared = (range_km - dh) * (range_km + dh) / (4.0 * r_1 * r_2);
    // `contains` is false for NaN as well: ∞/∞ where huge finite heights
    // and range overflow both products.
    if !(0.0..=1.0).contains(&half_sine_squared) {
        return None;
    }
    Some(2.0 * half_sine_squared.sqrt().asin())
}

/// The elevation (degrees) at radius r_1 of the straight line to a point at
/// radius `r_2_km`, `dh_km` = r_2 − r_1 higher, at the central angle
/// `psi_rad` from it: atan2(r_2 cos ψ − r_1, r_2 sin ψ), with
/// r_2 cos ψ − r_1 written Δh − 2 r_2 sin²(ψ/2).  90° for ψ = 0 and Δh > 0.
fn straight_elevation_deg(r_2_km: f64, dh_km: f64, psi_rad: f64) -> f64 {
    let half = (psi_rad / 2.0).sin();
    (dh_km - 2.0 * r_2_km * half * half)
        .atan2(r_2_km * psi_rad.sin())
        .to_degrees()
}

/// `between` for two endpoints both at or above the top of the profile,
/// `psi_rad` apart: the straight line, n = 1, with no loss, no bending and
/// no excess length, at the elevation at the lower endpoint of the straight
/// line to the upper one, as `slant_path` gives it at that elevation
/// (`straight_from_above_the_top`), bit for bit.  `None` when the line dips
/// below the top: its lowest point, r_1 cos φ for a negative elevation φ,
/// is below R_E + top.
///
/// The elevation comes from a closed form, not a search, so nothing here
/// checks where the traced line ends: rounding the elevation moves the far
/// end by a few units in the last place of the range and of r_2·ψ*, which
/// stays within [`POSITION_TOLERANCE_KM`] up to heights of about 10⁸ km (see
/// the `between` docs).
fn above_the_profile(
    lower_km: f64,
    upper_km: f64,
    top_km: f64,
    psi_rad: f64,
) -> Option<LayeredPathBreakdown> {
    let r_2 = EARTH_RADIUS_KM + upper_km;
    let elevation_deg = straight_elevation_deg(r_2, upper_km - lower_km, psi_rad);
    let totals = straight_from_above_the_top(top_km, lower_km, upper_km, elevation_deg)?;
    Some(LayeredPathBreakdown::from_totals(totals, elevation_deg))
}

/// Two endpoints as the solver of `between` sees them, the lower one below
/// the top of the profile, with the profile as the integral sees it from the
/// lower endpoint (its panel edges and the heights where a ray is checked
/// for a duct), which does not depend on the elevation.
struct EndpointPair<'a, P, R = FromProfile> {
    lower_km: f64,
    upper_km: f64,
    /// R_E + the upper height (km).
    r_upper_km: f64,
    /// The profile from the lower endpoint, with the heights below it when
    /// the lower endpoint is raised, so that rays may dip.
    column: Column<'a, P, R>,
    /// How many rays `central_angle` has traced, for the tests.
    #[cfg(test)]
    traces: std::cell::Cell<u32>,
}

impl<'a, P: VerticalProfile> EndpointPair<'a, P> {
    /// The pair from `lower_km` to `upper_km` (0 ≤ lower ≤ upper, lower
    /// below the top), each placed on a listed breakpoint where the profile
    /// steps when it lies within 4 units in the last place of it
    /// (`Column::with_readings`); `None` where the profile has no point.
    #[cfg(test)]
    fn new(profile: &'a P, lower_km: f64, upper_km: f64) -> Option<Self> {
        Self::with_readings(profile, FromProfile, lower_km, upper_km)
    }
}

impl<'a, P: VerticalProfile, R: Readings> EndpointPair<'a, P, R> {
    /// The pair, with the column reading the profile through `readings`: the
    /// same pair either way, bit for bit (see `Column::with_readings`).
    fn with_readings(profile: &'a P, readings: R, lower_km: f64, upper_km: f64) -> Option<Self> {
        let column =
            Column::with_readings(profile, readings, Quadrature::STANDARD, lower_km, upper_km)?;
        let (lower_km, upper_km) = column.endpoints_km();
        Some(Self {
            lower_km,
            upper_km,
            r_upper_km: EARTH_RADIUS_KM + upper_km,
            column,
            #[cfg(test)]
            traces: std::cell::Cell::new(0),
        })
    }

    /// ψ(φ): the central angle (rad) at which the ray that leaves the lower
    /// endpoint at the apparent elevation `elevation_deg` reaches the upper
    /// endpoint's height, from the integral with n alone, as `totals` gives
    /// it.  `None` where the integral has no ray.
    fn central_angle(&self, elevation_deg: f64) -> Option<f64> {
        #[cfg(test)]
        self.traces.set(self.traces.get() + 1);
        self.column
            .totals(elevation_deg, &mut |_| 0.0)
            .map(|totals| totals.central_angle_rad)
    }

    /// The totals of the path at `elevation_deg` with γ from `gamma`, by the
    /// integral: what `integrated_path` gives, bit for bit.
    fn totals<G: FnMut(&LayerState) -> f64>(
        &self,
        elevation_deg: f64,
        mut gamma: G,
    ) -> Option<PathTotals> {
        self.column.totals(elevation_deg, &mut gamma)
    }

    /// The lowest apparent elevation (degrees) of 0° or more whose ray
    /// climbs to the upper endpoint, with its central angle ψ (rad), the
    /// largest a climbing ray reaches: 0° unless that ray is ducted, and
    /// otherwise the lowest elevation with a ray, found by bisection between
    /// 0° and 90°.  The elevations with a climbing ray run from it up to 90°:
    /// G = M − c at a height rises as φ rises, and a ray is ducted where G
    /// falls to 0 or below.
    fn lowest_climb(&self) -> Option<(f64, f64)> {
        if let Some(psi) = self.central_angle(0.0) {
            return Some((0.0, psi));
        }
        // The zenith ray reaches the upper endpoint at a central angle of
        // exactly 0 (see `elevation_for`).
        let (mut none, mut some, mut psi_some) = (0.0, 90.0, 0.0);
        for _ in 0..MAX_SOLVER_ITERATIONS {
            let mid = none + (some - none) / 2.0;
            if mid <= none || mid >= some {
                break;
            }
            match self.central_angle(mid) {
                Some(psi) => (some, psi_some) = (mid, psi),
                None => none = mid,
            }
        }
        Some((some, psi_some))
    }

    /// The lowest negative apparent elevation (degrees) whose ray dips and
    /// reaches the upper endpoint, with its central angle ψ (rad), the
    /// largest a dipping ray reaches where n·r rises with height: the
    /// elevation whose grazing height is the profile's ground (eq. 20 with
    /// h_G at the ground), from 2 sin²(φ/2) = (M_1 − M_g) / M_1, M_g being M
    /// at the ground, with M_1 − M_g in its difference form.  Rounding can
    /// put its grazing height a hair below the ground, which the search for
    /// the grazing height takes as the ground itself.  If that ray is ducted,
    /// bisection between it and 0° finds the lowest elevation that has a ray.
    /// `None` from the ground, and when M_g is not below M_1, where no ray
    /// levels off above the ground.
    fn lowest_dip(&self) -> Option<(f64, f64)> {
        if self.lower_km <= self.column.ground_km() {
            return None;
        }
        let drop_km = -self.column.surface_rise_km();
        if !integral::above_zero(drop_km) {
            return None;
        }
        let half_sine = (drop_km / (2.0 * self.column.dip_anchor().nr_km)).sqrt();
        let candidate = -(2.0 * half_sine.asin()).to_degrees();
        if let Some(psi) = self.central_angle(candidate) {
            return Some((candidate, psi));
        }
        // Bisection between an elevation with no ray and 0°.
        let (mut none, mut some, mut psi_some) = (candidate, 0.0, None);
        for _ in 0..MAX_SOLVER_ITERATIONS {
            let mid = none + (some - none) / 2.0;
            if mid <= none || mid >= some {
                break;
            }
            match self.central_angle(mid) {
                Some(psi) => (some, psi_some) = (mid, Some(psi)),
                None => none = mid,
            }
        }
        Some((some, psi_some?))
    }

    /// The apparent elevation (degrees) at the lower endpoint of the highest
    /// ray that reaches the upper endpoint at the central angle `psi_rad`,
    /// to within [`POSITION_TOLERANCE_KM`] along the sphere through it.
    ///
    /// The climbing rays come first.  ψ(φ) falls as φ rises from the lowest
    /// of them (0° unless that ray is ducted) to 0 at the zenith, in any
    /// profile, since a steeper ray has a smaller cot φ at every height, and
    /// every elevation in between has a ray: no two climbing rays reach the
    /// same ψ, and each lies above every dipping ray.  In each bracket, the
    /// first guesses are the straight line over an Earth of
    /// radius (4/3)·R_E and over R_E itself, which usually bracket the root
    /// tightly from both sides; Brent's method finishes.
    ///
    /// A larger ψ* needs a ray that dips.  One bracket runs first
    /// (`first_dip`): where n·r rises with height, ψ(φ) falls from its value
    /// at the lowest dipping ray, the one that levels off at the surface, to
    /// its value at 0°, and a bracket between the two finds a ray.  Where
    /// `Column::dips_are_monotone` shows that ψ changes strictly with the
    /// elevation over the dipping rays above that ray (all of them when it
    /// found none), none of those rays can join the endpoints, and the
    /// bracket's answer stands, `None` included.  Otherwise `highest_dip`
    /// scans the dipping rays from 0° down for the highest one.
    ///
    /// `None` when no ray of the method reaches the endpoint within the
    /// tolerance as far as these searches see, and when Brent's method runs
    /// out of trial elevations.
    fn elevation_for(&self, psi_rad: f64) -> Option<f64> {
        if psi_rad == 0.0 {
            // The vertical chord; for two endpoints at one height, a chord
            // so short that ψ underflows, which is level.
            return Some(if self.lower_km == self.upper_km {
                0.0
            } else {
                90.0
            });
        }
        let tolerance = POSITION_TOLERANCE_KM / self.r_upper_km;
        let miss = |elevation: f64| Some(self.central_angle(elevation)? - psi_rad);
        let (low, psi_low) = self.lowest_climb()?;
        let miss_low = psi_low - psi_rad;
        if miss_low >= -tolerance {
            if miss_low <= tolerance {
                return Some(low);
            }
            // Next to the edge of the ducted climbs, down to the resolution
            // of `f64` (see `brent`).
            let resolution = if self.column.traps_climbs() {
                Resolution::Fine
            } else {
                Resolution::Standard
            };
            let climb = self.solve(
                &miss,
                psi_rad,
                (low, miss_low),
                // The zenith ray needs no trace: its invariant n·r·cos 90° is
                // exactly 0 (`sin_cos_deg` gives cos 90° = 0), so every term
                // of its central angle is 0.
                Some((90.0, -psi_rad)),
                tolerance,
                resolution,
            );
            // The climbs that pass the least n·r of a trapping layer above
            // the lower endpoint nearly level, next to the edge of the band
            // of ducted rays, reach ever farther, and neighbouring `f64`
            // elevations there can reach ranges more than the tolerance
            // apart: where no climbing ray ends within it, a dipping ray may
            // still do so.
            if climb.is_some() || low == 0.0 {
                return climb;
            }
        }
        if self.lower_km <= self.column.ground_km() {
            return None; // no ray dips below the ground
        }
        // The profile below the lower endpoint, which the test and the scan
        // below read in full anyway, read first: the dips need less of it.
        self.column.read_all_below();
        let (first, beyond) = self.first_dip_or_horizon(&miss, psi_rad, low, miss_low, tolerance);
        let first_k_km = first.map(|elevation| {
            let (sin_phi, cos_phi) = sin_cos_deg(elevation);
            integral::k_of(self.column.dip_anchor().nr_km, sin_phi, cos_phi)
        });
        if self.column.dips_are_monotone(first_k_km) {
            return first;
        }
        if (first.is_some() || beyond)
            && self.no_higher_group_reaches(psi_rad, first_k_km, tolerance)
        {
            return first;
        }
        let miss_zero = (low == 0.0).then_some(miss_low);
        self.highest_dip(psi_rad, first, miss_zero, tolerance, MAX_DIP_TRACES)
    }

    /// The first search for a dipping ray: one bracket from the lowest
    /// dipping ray, whose grazing height is the surface, to 0°.  Its answer
    /// stands wherever the profile shows that no dipping ray above it joins
    /// the endpoints (`Column::dips_are_monotone`), and wherever the scan
    /// finds none higher.  A ψ* beyond that ray's by more than the tolerance
    /// lies beyond the radio horizon where ψ(φ) is monotone.  When the ray at
    /// 0° is ducted, and the dipping rays next to it with it, only a first
    /// guess that falls short of the endpoint can close the bracket.  `None`
    /// when a trial ray has no path, and wherever the bracket gives no ray.
    #[cfg(test)]
    fn first_dip<G: Fn(f64) -> Option<f64>>(
        &self,
        miss: &G,
        psi_rad: f64,
        low: f64,
        miss_low: f64,
        tolerance: f64,
    ) -> Option<f64> {
        self.first_dip_or_horizon(miss, psi_rad, low, miss_low, tolerance)
            .0
    }

    /// [`first_dip`](Self::first_dip), and whether it gives `None` because
    /// ψ* lies beyond the reach of the lowest dipping ray by more than the
    /// tolerance: beyond the radio horizon where ψ(φ) is monotone.
    fn first_dip_or_horizon<G: Fn(f64) -> Option<f64>>(
        &self,
        miss: &G,
        psi_rad: f64,
        low: f64,
        miss_low: f64,
        tolerance: f64,
    ) -> (Option<f64>, bool) {
        let Some((lowest, psi_max)) = self.lowest_dip() else {
            return (None, false);
        };
        let miss_lowest = psi_max - psi_rad;
        if miss_lowest < -tolerance {
            return (None, true); // beyond the radio horizon
        }
        if miss_lowest <= tolerance {
            return (Some(lowest), false);
        }
        // The upper end of the bracket: 0°, whose ray falls short of the
        // endpoint, or, when that ray is ducted (and so are the dipping rays
        // next to it), only a first guess whose ray falls short.
        let high = (low == 0.0 && miss_low < -tolerance).then_some((0.0, miss_low));
        let first = self.solve(
            miss,
            psi_rad,
            (lowest, miss_lowest),
            high,
            tolerance,
            Resolution::Standard,
        );
        (first, false)
    }

    /// Whether no dipping ray above the first bracket's reaches ψ*, where the
    /// profile shows ψ monotone within each group of the dipping rays that
    /// the steps up of n·r below the lower endpoint make
    /// (`Column::dips_are_monotone_by_groups`), down to the first bracket's
    /// ray, whose K is `first_k_km`, or over all of them for `None`, where ψ*
    /// lies beyond the lowest dipping ray's reach.  The first bracket's ray
    /// lies in the group below every such step, where it is the only ray that
    /// reaches ψ*; a higher one would lie in a group above, whose ψ is
    /// largest at its deepest ray, the one that levels off on the step from
    /// the part of the profile above it, as the scan tries it.  So where each
    /// such ray falls short of ψ* by more than twice the tolerance (a margin
    /// for the rays next to the step that the scan does not try, which reach
    /// at most micrometres farther), none above the first bracket's reaches
    /// ψ*, and the scan would return the first bracket's answer, `None`
    /// included.  One trace for each step.  Where the test fails, where the
    /// first bracket's ray lies in or above a step gap, or where a deepest
    /// ray has no path or reaches ψ*, `false`: the scan decides.
    fn no_higher_group_reaches(
        &self,
        psi_rad: f64,
        first_k_km: Option<f64>,
        tolerance: f64,
    ) -> bool {
        let Some(steps_km) = self.column.dips_are_monotone_by_groups(first_k_km) else {
            return false;
        };
        let nr_km = self.column.dip_anchor().nr_km;
        steps_km.iter().all(|&b_km| {
            let Some((deepest_km, edge_km)) = self.column.step_up_gap_km(b_km) else {
                return false;
            };
            // Not below the step for NaN as well.
            let below = |k_km: f64| k_km.partial_cmp(&edge_km) == Some(std::cmp::Ordering::Greater);
            if first_k_km.is_some_and(|k_km| !below(k_km)) {
                return false; // the first bracket's ray is not below the step
            }
            // As `lowest_dip` takes the elevation of a drop.
            let half_sine = (deepest_km / (2.0 * nr_km)).sqrt();
            let elevation_deg = -(2.0 * half_sine.asin()).to_degrees();
            self.central_angle(elevation_deg)
                .is_some_and(|psi| psi < psi_rad - 2.0 * tolerance)
        })
    }

    /// The trial elevations of the scan for the highest dipping ray, from 0°
    /// down: 0° itself, with `miss_zero`, ψ − ψ* of its ray (`None` where
    /// that ray is ducted); the rays whose invariant drop K = M_1 − c is
    /// K_max·(j/[`DIP_SCAN_STEPS`])² for j = 1 to [`DIP_SCAN_STEPS`], which
    /// divide sin(φ/2) evenly down to the lowest ray; and the marks of
    /// `Column::dip_marks`, with the flags they carry there.  The trial
    /// elevations strictly inside a step gap, or inside the jump next to a
    /// step down, are left out, and the one at its upper edge is flagged so
    /// that the scan does not search across it.  With `first`, the ray
    /// `first_dip` found, only the trial elevations above it are kept, and it
    /// closes the list, as a ray within the tolerance.
    fn dip_probes(&self, first: Option<f64>, miss_zero: Option<f64>) -> Vec<Probe> {
        // Past a trough above the lower endpoint, the rays next to 0° pass
        // its least n·r nearly level and reach far, farther as they dip
        // deeper, until the dip itself costs more than that gains: ψ can
        // peak just below 0°, before the first even step.
        let mut probes = vec![Probe {
            suspect_below: self.column.traps_climbs(),
            ..Probe::traced(0.0, miss_zero, false)
        }];
        if let Some(marks) = self.column.dip_marks() {
            let nr_km = self.column.dip_anchor().nr_km;
            let in_gap = |k: f64| {
                marks
                    .gaps
                    .iter()
                    .any(|&(upper, lower)| k > upper && k < lower)
            };
            let mut drops: Vec<DipMark> = (1..=DIP_SCAN_STEPS)
                .map(|j| {
                    let share = f64::from(j) / f64::from(DIP_SCAN_STEPS);
                    DipMark::plain(marks.largest_km * share * share)
                })
                .chain(marks.marks.iter().copied())
                .chain(
                    marks
                        .gaps
                        .iter()
                        .flat_map(|&(upper, lower)| [DipMark::plain(upper), DipMark::plain(lower)]),
                )
                .chain(marks.poles.iter().map(|&k| DipMark::pole(k)))
                .filter(|mark| {
                    integral::above_zero(mark.k_km)
                        && mark.k_km <= marks.largest_km
                        && !in_gap(mark.k_km)
                })
                .collect();
            drops.sort_by(|a, b| a.k_km.total_cmp(&b.k_km));
            drops.dedup_by(|later, earlier| {
                let same = later.k_km == earlier.k_km;
                earlier.suspect_below |= same && later.suspect_below;
                earlier.pole |= same && later.pole;
                same
            });
            let gap_between = |upper_km: f64, next: Option<&DipMark>| {
                next.is_some_and(|next| {
                    marks
                        .gaps
                        .iter()
                        .any(|&(upper, lower)| upper == upper_km && lower == next.k_km)
                })
            };
            for (i, mark) in drops.iter().enumerate() {
                // As `lowest_dip` takes the elevation of a drop.
                let half_sine = (mark.k_km / (2.0 * nr_km)).sqrt();
                let elevation_deg: f64 = -(2.0 * half_sine.asin()).to_degrees();
                // A mark just above a pole: the scan closes in on the pole
                // from it (see `highest_dip`), and needs no search below it.
                let before_pole = drops.get(i + 1).is_some_and(|next| next.pole);
                let gap_below = gap_between(mark.k_km, drops.get(i + 1));
                let jump_below_km = marks
                    .jumps
                    .iter()
                    .find(|&&(from_km, _)| gap_below && from_km == mark.k_km)
                    .map(|&(_, b_km)| b_km);
                probes.push(Probe {
                    gap_below,
                    jump_below_km,
                    suspect_below: mark.suspect_below && !before_pole && !mark.pole,
                    pole: mark.pole,
                    trace: if mark.pole {
                        Trace::NoPath
                    } else {
                        Trace::Pending
                    },
                    ..Probe::untraced(elevation_deg)
                });
            }
            // The gap from 0° itself, where one starts at the lower
            // endpoint's own n·r.
            probes[0].gap_below = drops.first().is_some_and(|next| {
                marks
                    .gaps
                    .iter()
                    .any(|&(upper, lower)| upper <= 0.0 && lower == next.k_km)
            });
        }
        if let Some(found) = first {
            probes.retain(|probe| probe.elevation_deg > found);
            let in_gap_below_trial = probes.last().is_some_and(|last| last.gap_below);
            if let Some(last) = probes.last_mut() {
                last.gap_below = false;
            }
            probes.push(Probe {
                bracket_ray: true,
                in_gap_below_trial,
                ..Probe::traced(found, Some(0.0), true)
            });
        }
        probes
    }

    /// The highest dipping ray that the scan of `dip_probes` sees, from 0°
    /// down, and so the highest dipping ray to its resolution.
    ///
    /// Each trial elevation is traced once, in order.  One with no ray
    /// (ducted, with no grazing height, or with no path) joins nothing and
    /// is skipped, but the scan closes in on the edge of each run of them by
    /// bisection, down to the resolution of `f64`, from the ray above the run
    /// and from the ray below it, and takes the elevations it traces there as
    /// trial elevations too: a ray just beside such an edge can reach much
    /// farther than the trial elevations around it (next to a duct, the rays
    /// reach ever farther as they approach it).  It does not search across a
    /// step gap or across the jump next to a step down (`DipMarks::gaps`).
    /// Between two neighbouring trial
    /// elevations that both have a ray and no run without one between them,
    /// the first pair from the top where ψ − ψ* changes sign is solved by
    /// Brent's method, and a trial ray within the tolerance is taken as it
    /// is; a ray with no path met by Brent's method becomes a trial elevation
    /// of the scan, which goes on from there.  A pair across which ψ jumps
    /// over ψ* gives no ray, and the scan goes on below it.
    ///
    /// With `first`, a ray of `first_dip`, the scan stops there and returns
    /// it unless it finds a higher ray.  A trial ray within the tolerance
    /// above `first` counts as a higher ray only where some trial elevation
    /// between the two, the scan's own or one halfway between them, has no
    /// path or misses by more than the tolerance; otherwise the two are one
    /// ray, and the scan returns `first`, bit for bit.  (A root of Brent's
    /// method lies above a trial ray that misses by more than the tolerance,
    /// and so is always apart from it.)
    ///
    /// Its resolution is its spacing: a pair of rays that reach the endpoint
    /// between the same two neighbouring trial elevations can go unseen, and
    /// the scan then returns a lower ray it found, or `None`.  Once it has
    /// used up `max_traces` traces it returns `first`.
    fn highest_dip(
        &self,
        psi_rad: f64,
        first: Option<f64>,
        miss_zero: Option<f64>,
        tolerance: f64,
        max_traces: u32,
    ) -> Option<f64> {
        let mut probes = self.dip_probes(first, miss_zero);
        let traces_left = std::cell::Cell::new(max_traces);
        let miss = |elevation: f64| -> Option<f64> {
            let left = traces_left.get().checked_sub(1)?;
            traces_left.set(left);
            Some(self.central_angle(elevation)? - psi_rad)
        };
        // A trial ray within the tolerance above `first`, not yet shown to be
        // apart from it.
        let mut pending: Option<f64> = None;
        let mut i = 0;
        while i < probes.len() {
            if traces_left.get() == 0 {
                return first;
            }
            let this = probes[i];
            let this_miss = match this.trace {
                Trace::Pending => {
                    let traced = miss(this.elevation_deg);
                    probes[i].trace = Trace::of(traced);
                    traced
                }
                Trace::NoPath => None,
                Trace::Miss(miss) => Some(miss),
            };
            let this = probes[i];
            let above = i.checked_sub(1).map(|j| probes[j]);
            // A pole: ψ grows without bound toward it from both sides.  Where
            // the trial ray on either side falls short of ψ*, a ray between
            // the two reaches it, which the scan closes in on geometrically
            // (`toward_pole`), the side above the pole first.
            if this.pole {
                if pending.is_none() {
                    if let Some(above) = above.filter(|a| Self::falls_short_of(a, tolerance)) {
                        let traced =
                            toward_pole(&miss, this.elevation_deg, above.elevation_deg, tolerance);
                        if !traced.is_empty() {
                            insert_probes(&mut probes, traced);
                            continue;
                        }
                    }
                }
                i += 1;
                continue;
            }
            // Past the jump next to a step down, the rays reach the farther
            // the nearer they level off to the breakpoint: where the trial
            // ray past it falls short of ψ*, the first ray past the jump,
            // found by bisection on the search for the grazing height, joins
            // the scan, and the pair it forms with this one is searched.
            // Either way the pairs below the rays past the jump are solved
            // down to the resolution of `f64`.
            if let Some(b_km) = above.and_then(|a| a.jump_below_km) {
                probes[i - 1].jump_below_km = None;
                probes[i].past_jump = true;
                if pending.is_none() && this_miss.is_some_and(|m| m < -tolerance) {
                    let upper = above.map_or(0.0, |a| a.elevation_deg);
                    if let Some(edge) = self.first_past_jump(b_km, upper, this.elevation_deg) {
                        if traces_left.get() == 0 {
                            return first;
                        }
                        let traced = Probe {
                            past_jump: true,
                            ..Probe::traced(edge, miss(edge), false)
                        };
                        insert_probes(&mut probes, vec![traced]);
                        continue;
                    }
                }
            }
            if above.is_some_and(|a| a.pole)
                && pending.is_none()
                && Self::falls_short_of(&this, tolerance)
            {
                let pole_deg = above.map_or(0.0, |a| a.elevation_deg);
                let traced = toward_pole(&miss, pole_deg, this.elevation_deg, tolerance);
                if !traced.is_empty() {
                    insert_probes(&mut probes, traced);
                    continue;
                }
            }
            if let Some(candidate) = pending {
                let apart = if this.bracket_ray {
                    // The bracket's ray lies in a span the scan does not
                    // search, which starts at the trial ray: a ray that the
                    // search for the grazing height takes onto the breakpoint
                    // within its rounding, as a copy of the ray that levels
                    // off there, or one that levels off past the jump next to
                    // a step down; the trial ray is another.  Otherwise no
                    // trial elevation lies between the two: try halfway.
                    if this.in_gap_below_trial {
                        return Some(candidate);
                    }
                    let Some(mid) = split(this.elevation_deg, candidate) else {
                        return first;
                    };
                    if traces_left.get() == 0 {
                        return first;
                    }
                    miss(mid).is_none_or(|m| m.abs() > tolerance)
                } else {
                    above.is_some_and(|above| above.gap_below || above.pole)
                        || this_miss.is_none_or(|m| m.abs() > tolerance)
                };
                if apart {
                    return Some(candidate);
                }
                if this.bracket_ray {
                    return first;
                }
                i += 1;
                continue;
            }
            if let Some(above) = above {
                let above_miss = above.ray_miss();
                if above.gap_below || above.pole {
                    // A step gap or a jump: not searched (`DipMarks::gaps`);
                    // or a pole, closed in on above.
                } else if above_miss.is_some() != this_miss.is_some() {
                    // The edge of a run of rays with no path.
                    if let Some(mid) = split(this.elevation_deg, above.elevation_deg) {
                        probes.insert(i, Probe::untraced(mid));
                        continue;
                    }
                } else if let (Some(upper), Some(lower)) = (above_miss, this_miss) {
                    let apart = upper.abs() > tolerance
                        && lower.abs() > tolerance
                        && (upper > 0.0) != (lower > 0.0);
                    if apart {
                        // Next to a pole, or below a ray just past a jump, down
                        // to the resolution of `f64`.
                        let fine = above.toward_pole || this.toward_pole || above.past_jump;
                        let resolution = if fine {
                            Resolution::Fine
                        } else {
                            Resolution::Standard
                        };
                        match brent(
                            miss,
                            this.elevation_deg,
                            lower,
                            above.elevation_deg,
                            upper,
                            tolerance,
                            resolution,
                        ) {
                            Ok(root) => return Some(root),
                            Err(Unsolved::NoRay(at)) => {
                                probes.insert(i, Probe::traced(at, None, false));
                                continue;
                            }
                            Err(Unsolved::NoRoot) => {}
                        }
                    }
                }
            }
            // An extremum of ψ between the two trial elevations above this
            // one and this one, on the far side of ψ* from all three.
            if let Some(restart) = self.search_extremum(&mut probes, i, &miss, tolerance) {
                i = restart;
                continue;
            }
            if this_miss.is_some_and(|m| m.abs() <= tolerance) {
                if first.is_none() || this.bracket_ray {
                    return Some(this.elevation_deg);
                }
                pending = Some(this.elevation_deg);
            }
            i += 1;
        }
        first
    }

    /// The first elevation (degrees) below `upper_deg` whose ray levels off
    /// below the breakpoint at `b_km`, by bisection on `f64` elevations down
    /// to `lower_deg`, whose ray does: the first ray past the jump of ψ next
    /// to a step down there.  `None` where the ray at `lower_deg` does not.
    fn first_past_jump(&self, b_km: f64, upper_deg: f64, lower_deg: f64) -> Option<f64> {
        let nr_km = self.column.dip_anchor().nr_km;
        let past = |elevation: f64| {
            let (sin_phi, cos_phi) = sin_cos_deg(elevation);
            let k_km = integral::k_of(nr_km, sin_phi, cos_phi);
            self.column.levels_off_below(k_km, b_km) == Some(true)
        };
        if !past(lower_deg) {
            return None;
        }
        let (mut high, mut low) = (upper_deg, lower_deg);
        loop {
            let mid = low + (high - low) / 2.0;
            if mid <= low || mid >= high {
                return Some(low);
            }
            if past(mid) {
                low = mid;
            } else {
                high = mid;
            }
        }
    }

    /// Whether the trial ray `probe` falls short of ψ* by more than the
    /// tolerance, and has not been placed while closing in on a pole.
    fn falls_short_of(probe: &Probe, tolerance: f64) -> bool {
        !probe.pole && !probe.toward_pole && probe.ray_miss().is_some_and(|m| m < -tolerance)
    }

    /// For the trial elevations i − 2, i − 1 and i of the scan, with rays
    /// whose ψ − ψ* all lie on one side of 0 beyond the tolerance and no step
    /// gap between them, where the middle one is an extremum of ψ − ψ* toward
    /// 0 (a maximum below 0, or a minimum above it): a golden-section search
    /// between the outer two for that extremum.  ψ changes direction there,
    /// so two joining rays may lie close to it on either side, unseen by the
    /// trial elevations.  The same search runs between trial elevation i and
    /// the one above it, with no third trial elevation needed, when that one
    /// is flagged `suspect_below` (see `Column::dip_marks`), and when trial
    /// elevation i is the ray `first_dip` found and the one above it reaches
    /// beyond ψ*.
    ///
    /// When the search meets a ray on the other side of ψ*, within the
    /// tolerance, or with no path, it adds every elevation it traced to the
    /// scan and returns the index at which the scan resumes, just below the
    /// upper end of the search, so that the pairs they form are searched from
    /// the top.  Otherwise it returns `None`, and so does a trial elevation
    /// that does not qualify; the middle trial elevation is marked settled,
    /// or the flag of the one above cleared, either way.
    fn search_extremum<G: Fn(f64) -> Option<f64>>(
        &self,
        probes: &mut Vec<Probe>,
        i: usize,
        miss: &G,
        tolerance: f64,
    ) -> Option<usize> {
        let lower = probes[i];
        let m_lower = lower.ray_miss()?;
        let above = probes[i.checked_sub(1)?];
        // Just above the ray `first_dip` found, ψ falls short of ψ*: its
        // bracket closes on the root from a ray below that reaches beyond ψ*
        // and one above that falls short.  A trial ray above it that reaches
        // beyond ψ* therefore has a root of its own between the two.
        let toward_bracket = lower.bracket_ray && above.ray_miss().is_some_and(|m| m > tolerance);
        // A search from the trial elevation just above trial elevation i.
        if (above.suspect_below || toward_bracket) && !above.gap_below {
            probes[i - 1].suspect_below = false;
            let m_above = above.ray_miss()?;
            let sign = if m_above < 0.0 { 1.0 } else { -1.0 };
            // A lower end that is the ray `first_dip` found counts as on the
            // same side: the search stops at any trial ray that meets ψ*.
            let one_side =
                sign * m_above < -tolerance && (sign * m_lower < -tolerance || lower.bracket_ray);
            if one_side {
                let (traced, crossed) = golden_toward_zero(
                    miss,
                    sign,
                    lower.elevation_deg,
                    None,
                    above.elevation_deg,
                    tolerance,
                );
                if crossed {
                    insert_probes(probes, traced);
                    return Some(i);
                }
            }
            return None;
        }
        let top = i.checked_sub(2)?;
        let [upper, middle] = [probes[top], probes[top + 1]];
        if middle.settled || upper.gap_below || middle.gap_below {
            return None;
        }
        let (m_upper, m_middle) = (upper.ray_miss()?, middle.ray_miss()?);
        // f is ψ − ψ* turned so that the extremum is a maximum below 0.
        let sign = if m_middle < 0.0 { 1.0 } else { -1.0 };
        let f = |m: f64| sign * m;
        let one_side = [m_upper, m_middle, m_lower]
            .iter()
            .all(|&m| f(m) < -tolerance);
        if !(one_side && f(m_middle) > f(m_upper) && f(m_middle) > f(m_lower)) {
            return None;
        }
        probes[top + 1].settled = true;
        let (traced, crossed) = golden_toward_zero(
            miss,
            sign,
            lower.elevation_deg,
            Some((middle.elevation_deg, f(m_middle))),
            upper.elevation_deg,
            tolerance,
        );
        if !crossed {
            return None;
        }
        insert_probes(probes, traced);
        Some(top + 1)
    }

    /// Brent's method for the root of `miss`, the traced ψ minus `psi_rad`,
    /// between `low`, where the miss is positive, and `high`, where it is
    /// negative, after the first guesses have narrowed the bracket: the
    /// straight line to the upper endpoint over an Earth of radius (4/3)·R_E
    /// and over R_E itself, each where it falls inside the bracket and has a
    /// ray.  With no `high`, the bracket runs up to 0° and only a first guess
    /// whose miss is negative can close it; `None` if neither does.  Brent's
    /// method runs to `resolution`.
    fn solve<G: Fn(f64) -> Option<f64>>(
        &self,
        miss: &G,
        psi_rad: f64,
        (mut low, mut miss_low): (f64, f64),
        mut high: Option<(f64, f64)>,
        tolerance: f64,
        resolution: Resolution,
    ) -> Option<f64> {
        let dh_km = self.upper_km - self.lower_km;
        for factor in [FIRST_GUESS_RADIUS_FACTOR, 1.0] {
            let guess = straight_elevation_deg(
                factor * EARTH_RADIUS_KM + self.upper_km,
                dh_km,
                psi_rad / factor,
            );
            if !(guess > low && guess < high.map_or(0.0, |(end, _)| end)) {
                continue;
            }
            let Some(miss_guess) = miss(guess) else {
                continue; // ducted
            };
            if miss_guess.abs() <= tolerance {
                return Some(guess);
            }
            if miss_guess > 0.0 {
                (low, miss_low) = (guess, miss_guess);
            } else {
                high = Some((guess, miss_guess));
            }
        }
        let (high, miss_high) = high?;
        brent(miss, low, miss_low, high, miss_high, tolerance, resolution).ok()
    }
}

/// Why [`brent`] found no root.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Unsolved {
    /// `g` had no value at this trial point: a ray with no path.
    NoRay(f64),
    /// The bracket shrank to the resolution of `f64` (plus
    /// [`ELEVATION_RESOLUTION_DEG`], save with [`Resolution::Fine`], which
    /// then tries every `f64` in it) with no trial point within the
    /// tolerance, which happens at a jump of `g` across 0, or the trial
    /// points ran out.
    NoRoot,
}

/// One trial elevation of the scan for the highest dipping ray.
#[derive(Debug, Clone, Copy, PartialEq)]
struct Probe {
    /// The apparent elevation (degrees).
    elevation_deg: f64,
    /// What its trace gave.
    trace: Trace,
    /// Whether the elevations from this one down to the next trial elevation
    /// lie in a span the scan does not search: a step gap, or the jump next
    /// to a step down (see `DipMarks::gaps`).
    gap_below: bool,
    /// Whether the scan has searched the extremum of ψ that this trial
    /// elevation stood for already, or placed it there while doing so, so
    /// that it does not search it again.
    settled: bool,
    /// Whether ψ may have an extremum just below this trial elevation, which
    /// the scan searches for between it and the next one (see
    /// `Column::dip_marks`).
    suspect_below: bool,
    /// Whether this is the ray `first_dip` found, which closes the scan as
    /// a ray within the tolerance.
    bracket_ray: bool,
    /// For the ray `first_dip` found, whether it lies in a span the scan does
    /// not search that starts at the trial elevation above it (see
    /// `DipMarks::gaps`).
    in_gap_below_trial: bool,
    /// Whether this is the elevation at which a trough's least n·r is the
    /// ray's invariant (see `DipMarks::poles`): no ray of its own, but ψ
    /// grows without bound on both sides of it.  Never traced.
    pole: bool,
    /// Whether the scan placed this trial elevation while closing in on a
    /// pole, so that it does not close in again from here.
    toward_pole: bool,
    /// For the trial elevation at the upper side of the jump of ψ next to a
    /// step down (see `DipMarks::jumps`), the height (km) of the breakpoint,
    /// until the scan has looked for the first ray past the jump.
    jump_below_km: Option<f64>,
    /// Whether this is a ray just past such a jump, the scan's trial ray
    /// there or the first ray past the jump, which the scan pairs with the
    /// trial ray below it down to the resolution of `f64`: next to the jump
    /// the far end moves by up to some tenths of a millimetre from one `f64`
    /// elevation to the next.
    past_jump: bool,
}

/// What the trace of a trial elevation gave.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Trace {
    /// Not traced yet.
    Pending,
    /// A ray with no path: ducted, with no grazing height, or none at all.
    NoPath,
    /// A ray, with ψ − ψ* (rad).
    Miss(f64),
}

impl Trace {
    /// The trace of a ray whose ψ − ψ* is `miss`, `None` where it has no
    /// path.
    fn of(miss: Option<f64>) -> Self {
        miss.map_or(Self::NoPath, Self::Miss)
    }
}

impl Probe {
    /// A trial elevation not traced yet.
    fn untraced(elevation_deg: f64) -> Self {
        Self {
            elevation_deg,
            trace: Trace::Pending,
            gap_below: false,
            settled: false,
            suspect_below: false,
            bracket_ray: false,
            in_gap_below_trial: false,
            pole: false,
            toward_pole: false,
            jump_below_km: None,
            past_jump: false,
        }
    }

    /// A trial elevation traced already, with ψ − ψ* of its ray, `None`
    /// where it has no path.
    fn traced(elevation_deg: f64, miss: Option<f64>, settled: bool) -> Self {
        Self {
            trace: Trace::of(miss),
            settled,
            ..Self::untraced(elevation_deg)
        }
    }

    /// ψ − ψ* of the trial ray, where it is traced and has a path.
    fn ray_miss(&self) -> Option<f64> {
        match self.trace {
            Trace::Miss(miss) => Some(miss),
            Trace::Pending | Trace::NoPath => None,
        }
    }
}

/// The share of a bracket, (3 − √5)/2, at which the golden-section search
/// places its next trial point within the larger part.
const GOLDEN_SHARE: f64 = 0.381_966_011_250_105_1;

/// The most trial elevations one golden-section search of the scan for the
/// highest dipping ray takes: they shrink its bracket to 0.618⁴⁰, about
/// 4 × 10⁻⁹ of its width.
const MAX_GOLDEN_STEPS: u32 = 40;

/// The midpoint of two elevations (degrees), `None` once they lie within the
/// resolution that [`brent`] stops at.
fn split(low_deg: f64, high_deg: f64) -> Option<f64> {
    let mid = low_deg + (high_deg - low_deg) / 2.0;
    let resolution = 2.0 * f64::EPSILON * mid.abs() + ELEVATION_RESOLUTION_DEG / 2.0;
    ((high_deg - low_deg) / 2.0 > resolution && mid > low_deg && mid < high_deg).then_some(mid)
}

/// A golden-section search for the maximum of sign·(ψ − ψ*) between the
/// elevations `low` and `high` (degrees), from `best`, an elevation between
/// them with its value, or, with none, from the golden point nearer `high`.
/// It stops when a trial ray reaches sign·(ψ − ψ*) ≥ −`tolerance` (ψ* is
/// crossed, or met), when one has no path, when the bracket shrinks to the
/// resolution of [`split`], and after [`MAX_GOLDEN_STEPS`] trial rays.
/// Returns every trial elevation it traced, settled, and whether it
/// stopped on a ray that crossed or met ψ*, or had no path.
fn golden_toward_zero<G: Fn(f64) -> Option<f64>>(
    miss: &G,
    sign: f64,
    mut low: f64,
    best: Option<(f64, f64)>,
    mut high: f64,
    tolerance: f64,
) -> (Vec<Probe>, bool) {
    let mut traced = Vec::new();
    let (mut best, mut f_best) = match best {
        Some(point) => point,
        None => {
            let first = high - GOLDEN_SHARE * (high - low);
            let m_first = miss(first);
            traced.push(Probe::traced(first, m_first, true));
            match m_first {
                Some(m) if sign * m < -tolerance => (first, sign * m),
                _ => return (traced, true),
            }
        }
    };
    for _ in 0..MAX_GOLDEN_STEPS {
        let (next, in_upper) = if high - best > best - low {
            (best + GOLDEN_SHARE * (high - best), true)
        } else {
            (best - GOLDEN_SHARE * (best - low), false)
        };
        if split(low, high).is_none() || next <= low || next >= high || next == best {
            break;
        }
        let m_next = miss(next);
        traced.push(Probe::traced(next, m_next, true));
        let Some(m_next) = m_next else {
            return (traced, true); // no path: the scan closes in on it
        };
        if sign * m_next >= -tolerance {
            return (traced, true);
        }
        if sign * m_next > f_best {
            if in_upper {
                low = best;
            } else {
                high = best;
            }
            (best, f_best) = (next, sign * m_next);
        } else if in_upper {
            high = next;
        } else {
            low = next;
        }
    }
    (traced, false)
}

/// The most trial rays one approach to a pole of ψ takes (`toward_pole`):
/// each lies a quarter as far from the pole as the one before, so these
/// reach 4⁻⁴⁰, about 10⁻²⁴, of the first distance, below the resolution of
/// `f64` relative to any elevation the scan tries.
const MAX_POLE_STEPS: u32 = 40;

/// The trial rays that close in on the pole at `pole_deg` from `from_deg`,
/// whose ray falls short of ψ*: at a quarter, a sixteenth, … of the way
/// from the pole, until one reaches ψ* to within `tolerance` or beyond it,
/// has no path, or lies within the resolution of `f64` of the pole, or after
/// [`MAX_POLE_STEPS`]; each traced, and marked as placed there.  ψ grows
/// about as the logarithm of the ray's distance from the pole, so each step
/// adds about as much.
fn toward_pole<G: Fn(f64) -> Option<f64>>(
    miss: &G,
    pole_deg: f64,
    from_deg: f64,
    tolerance: f64,
) -> Vec<Probe> {
    let mut traced: Vec<Probe> = Vec::new();
    let mut share = 0.25;
    for _ in 0..MAX_POLE_STEPS {
        let elevation_deg = pole_deg + (from_deg - pole_deg) * share;
        let last = traced.last().map_or(from_deg, |p| p.elevation_deg);
        if !(elevation_deg != pole_deg && elevation_deg != last) {
            break;
        }
        let m = miss(elevation_deg);
        traced.push(Probe {
            toward_pole: true,
            ..Probe::traced(elevation_deg, m, true)
        });
        if m.is_none_or(|m| m >= -tolerance) {
            break;
        }
        share *= 0.25;
    }
    traced
}

/// Adds `traced` to `probes`, keeping them in order of falling elevation.
fn insert_probes(probes: &mut Vec<Probe>, traced: Vec<Probe>) {
    for probe in traced {
        let at = probes.partition_point(|p| p.elevation_deg > probe.elevation_deg);
        probes.insert(at, probe);
    }
}

/// How far [`brent`] shrinks its bracket before it gives up.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Resolution {
    /// To the resolution of `f64` plus [`ELEVATION_RESOLUTION_DEG`].
    Standard,
    /// To the resolution of `f64` alone, trying every `f64` in the last
    /// bracket (`each_between`): for a bracket next to a pole of ψ (see
    /// `toward_pole`), or below a ray just past the jump next to a step down,
    /// where neighbouring `f64` elevations can reach ranges millimetres to
    /// kilometres apart.
    Fine,
}

/// Brent's method (the zeroin algorithm) for a root of `g` in the bracket
/// from `a` to `b`, where g(a) and g(b) have opposite signs: inverse
/// quadratic and secant steps where they stay inside the bracket, bisection
/// where they do not.  Returns the first trial point with |g| at most
/// `tolerance`.
///
/// Fails with the trial point where `g` has no value, when the bracket
/// shrinks to `resolution` without such a point, which happens at a jump of
/// `g` across 0, and after [`MAX_SOLVER_ITERATIONS`] trial points.
fn brent<G: FnMut(f64) -> Option<f64>>(
    mut g: G,
    a: f64,
    g_a: f64,
    b: f64,
    g_b: f64,
    tolerance: f64,
    resolution: Resolution,
) -> Result<f64, Unsolved> {
    let fine = resolution == Resolution::Fine;
    let (mut a, mut fa, mut b, mut fb) = (a, g_a, b, g_b);
    let (mut c, mut fc) = (a, fa);
    let mut d = b - a;
    let mut e = d;
    for _ in 0..MAX_SOLVER_ITERATIONS {
        if (fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0) {
            (c, fc) = (a, fa);
            d = b - a;
            e = d;
        }
        if fc.abs() < fb.abs() {
            (a, fa) = (b, fb);
            (b, fb) = (c, fc);
            (c, fc) = (a, fa);
        }
        if fb.abs() <= tolerance {
            return Ok(b);
        }
        let floor = if fine {
            0.0
        } else {
            ELEVATION_RESOLUTION_DEG / 2.0
        };
        let resolution = 2.0 * f64::EPSILON * b.abs() + floor;
        let half_width = (c - b) / 2.0;
        if half_width.abs() <= resolution {
            return if fine {
                each_between(&mut g, b, c, tolerance)
            } else {
                Err(Unsolved::NoRoot)
            };
        }
        if e.abs() >= resolution && fa.abs() > fb.abs() {
            let s = fb / fa;
            let (mut p, mut q) = if a == c {
                (2.0 * half_width * s, 1.0 - s)
            } else {
                let q = fa / fc;
                let r = fb / fc;
                (
                    s * (2.0 * half_width * q * (q - r) - (b - a) * (r - 1.0)),
                    (q - 1.0) * (r - 1.0) * (s - 1.0),
                )
            };
            if p > 0.0 {
                q = -q;
            } else {
                p = -p;
            }
            if 2.0 * p < (3.0 * half_width * q - (resolution * q).abs()).min((e * q).abs()) {
                e = d;
                d = p / q;
            } else {
                d = half_width;
                e = d;
            }
        } else {
            d = half_width;
            e = d;
        }
        (a, fa) = (b, fb);
        b += if d.abs() > resolution {
            d
        } else {
            resolution.copysign(half_width)
        };
        fb = g(b).ok_or(Unsolved::NoRay(b))?;
    }
    Err(Unsolved::NoRoot)
}

/// The first `f64` strictly between `b` and `c`, walking from `b`, at which
/// |g| is at most `tolerance`: the last step of [`brent`] with
/// [`Resolution::Fine`], where
/// the bracket holds a few `f64` values only, and ψ can jump by about the
/// tolerance from one to the next.
fn each_between<G: FnMut(f64) -> Option<f64>>(
    g: &mut G,
    b: f64,
    c: f64,
    tolerance: f64,
) -> Result<f64, Unsolved> {
    // `f64::next_up` and `next_down` need Rust 1.86: this is the next value
    // toward `c`, for finite values of either sign.
    let toward = |x: f64| {
        let up = c > x;
        let bits = x.to_bits();
        if x == 0.0 {
            f64::from_bits(1).copysign(c - x)
        } else if (x > 0.0) == up {
            f64::from_bits(bits + 1)
        } else {
            f64::from_bits(bits - 1)
        }
    };
    let mut x = toward(b);
    for _ in 0..MAX_SOLVER_ITERATIONS {
        if x == c {
            break;
        }
        let g_x = g(x).ok_or(Unsolved::NoRay(x))?;
        if g_x.abs() <= tolerance {
            return Ok(x);
        }
        x = toward(x);
    }
    Err(Unsolved::NoRoot)
}

/// Calls on both sides of each guard of the two-endpoint form, in its
/// documented order, with the outcome every provider of it must give, as
/// `(frequency_ghz, alt_a_m, alt_b_m, range_m, outcome)` in the global
/// reference atmosphere.
///
/// The path is from 0 m to 1 km over 10 km, unless the call is about the
/// path.  The frequencies include 1 000 GHz and 1 GHz exactly and the
/// neighbouring `f64` on the other side of each, and 350 GHz, above the cap
/// of `ClearAirAtmosphere`; the ranges 0 and −1 m and the NaN and infinite
/// inputs are at 0.5 GHz, below the floor, where a guard placed after it
/// would give 0 dB; and so is a path below the radio horizon, which the
/// floor must not turn into 0 dB either.  The ranges 0, −0 and −0.5 mm also
/// join two endpoints at one height (1 km, and 200 km above the top), where
/// only the range guard stops them: the chord takes a range within 1 mm
/// below the height difference as the vertical path, which here is the
/// empty path of 0 dB.  Shared by the tests of `between` and of the
/// `RfAtmosphereProvider` impl, and, for its calls on the path from 0 m to
/// 1 km over 10 km, by those of the guards of the methods that take an
/// elevation.
#[cfg(test)]
pub(crate) fn layered_guard_test_calls() -> Vec<(f64, f64, f64, f64, super::GuardOutcome)> {
    use super::GuardOutcome::{Evaluated, Floor, NoModel};
    // `f64::next_up` and `next_down` need Rust 1.86; these are the same values.
    let above_1000 = f64::from_bits(1_000.0_f64.to_bits() + 1);
    let below_1 = f64::from_bits(1.0_f64.to_bits() - 1);
    let mut calls = vec![
        (0.5, 0.0, 1_000.0, 0.0, NoModel),
        (0.5, 0.0, 1_000.0, -1.0, NoModel),
        (10.0, 0.0, 1_000.0, -1.0, NoModel),
        // Endpoints at one height, where the chord alone would pass a range
        // within 1 mm below 0 as the vertical, empty path.
        (0.5, 1_000.0, 1_000.0, 0.0, NoModel),
        (10.0, 1_000.0, 1_000.0, 0.0, NoModel),
        (10.0, 1_000.0, 1_000.0, -0.0, NoModel),
        (10.0, 1_000.0, 1_000.0, -0.000_5, NoModel),
        (10.0, 200_000.0, 200_000.0, 0.0, NoModel),
        (0.5, 0.0, 1_000.0, 10_000.0, Floor),
        (below_1, 0.0, 1_000.0, 10_000.0, Floor),
        (0.0, 0.0, 1_000.0, 10_000.0, Floor),
        (-5.0, 0.0, 1_000.0, 10_000.0, Floor),
        (1.0, 0.0, 1_000.0, 10_000.0, Evaluated),
        (350.0, 0.0, 1_000.0, 10_000.0, Evaluated),
        (1_000.0, 0.0, 1_000.0, 10_000.0, Evaluated),
        (above_1000, 0.0, 1_000.0, 10_000.0, NoModel),
        // Below the radio horizon: two stations at sea level.
        (0.5, 0.0, 0.0, 10_000.0, NoModel),
        (10.0, 0.0, 0.0, 10_000.0, NoModel),
        // Negative altitudes count as 0 m.
        (10.0, -50.0, 1_000.0, 10_000.0, Evaluated),
    ];
    for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        calls.extend([
            (x, 0.0, 1_000.0, 10_000.0, NoModel),
            (0.5, x, 1_000.0, 10_000.0, NoModel),
            (0.5, 0.0, x, 10_000.0, NoModel),
            (0.5, 0.0, 1_000.0, x, NoModel),
            (10.0, x, 1_000.0, 10_000.0, NoModel),
        ]);
    }
    calls
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::integral::{GAUSS_LEGENDRE_8, GAUSS_LEGENDRE_16, LegStart};
    use super::*;
    use crate::atmosphere::ProfilePoint;
    use crate::p453::refractive_index;
    use approx::{assert_abs_diff_eq, assert_relative_eq};

    /// R_E (km) as eq. 12 prints it, written out so that the straight-line
    /// geometry of the tests does not follow `EARTH_RADIUS_KM`.
    const PRINTED_R_E_KM: f64 = 6_371.0;

    fn freq(ghz: f64) -> Frequency {
        Frequency::new::<gigahertz>(ghz)
    }

    fn global() -> ReferenceAtmosphere {
        ReferenceAtmosphere::global()
    }

    /// γ at `f_ghz` as `LayeredAtmosphere` computes it, for the core.
    fn line_sums(f_ghz: f64) -> impl FnMut(&LayerState) -> f64 {
        move |layer: &LayerState| layer_gamma_db_per_km(f_ghz, layer)
    }

    /// A profile with n = 1 at every height (no pressure and no water
    /// vapour, so P.453-14 eq. 2 gives N = 0), up to `top_km`.  Its line sums
    /// are not finite, so the tests that use it give the core a γ of their
    /// own.
    struct Vacuum {
        top_km: f64,
    }

    impl VerticalProfile for Vacuum {
        fn at(&self, height_km: f64) -> Option<ProfilePoint> {
            (0.0..=self.top_km)
                .contains(&height_km)
                .then_some(ProfilePoint {
                    temperature_k: 250.0,
                    pressure_hpa: 0.0,
                    water_vapour_density_g_m3: 0.0,
                })
        }
        fn top_km(&self) -> f64 {
            self.top_km
        }
    }

    /// A profile with a surface duct: the global reference atmosphere with
    /// 20 g/m³ of extra water vapour at the surface that falls off with a
    /// 20 m scale height, so that the refractivity falls by about
    /// 6 000 N-units/km at the ground, far below the −157 N-units/km of
    /// § 2.2.1.  It lists the global atmosphere's breakpoints.
    struct Duct;

    impl VerticalProfile for Duct {
        fn at(&self, height_km: f64) -> Option<ProfilePoint> {
            let base = global().at(height_km)?;
            Some(ProfilePoint {
                water_vapour_density_g_m3: base.water_vapour_density_g_m3
                    + 20.0 * (-height_km / 0.02).exp(),
                ..base
            })
        }
        fn top_km(&self) -> f64 {
            100.0
        }
        fn breakpoints_km(&self) -> Vec<f64> {
            global().breakpoints_km()
        }
    }

    /// A profile with an elevated duct: the global reference atmosphere with
    /// 10 g/m³ of extra water vapour below about 2.015 km, which falls off
    /// over some 20 m there, so that the refractivity drops by about
    /// 60 N-units across that layer, far steeper than the −157 N-units/km of
    /// § 2.2.1.  n·r has a local minimum just above 2 km, below its value at
    /// 1.9 km and above its value at the surface.  It lists the global
    /// atmosphere's breakpoints.
    struct ElevatedDuct;

    impl VerticalProfile for ElevatedDuct {
        fn at(&self, height_km: f64) -> Option<ProfilePoint> {
            let base = global().at(height_km)?;
            Some(ProfilePoint {
                water_vapour_density_g_m3: base.water_vapour_density_g_m3
                    + 10.0 / (1.0 + ((height_km - 2.015) / 0.005).exp()),
                ..base
            })
        }
        fn top_km(&self) -> f64 {
            100.0
        }
        fn breakpoints_km(&self) -> Vec<f64> {
            global().breakpoints_km()
        }
    }

    /// The straight chord (km) from radius `r_1` at elevation φ to radius
    /// `r_2`: −r_1 sin φ + √(r_1² sin² φ + r_2² − r_1²).  For φ < 0 it runs
    /// through the lowest point of the line.
    fn chord_km(r_1: f64, r_2: f64, phi_deg: f64) -> f64 {
        let s = phi_deg.to_radians().sin();
        -r_1 * s + (r_1 * r_1 * s * s + r_2 * r_2 - r_1 * r_1).sqrt()
    }

    /// The straight-line range (m) between endpoints at `lower_m` and
    /// `upper_m` (m) whose central angle is `psi_rad`, on the sphere of the
    /// printed R_E: d² = Δh² + 4 r_1 r_2 sin²(ψ/2), the law of cosines.
    fn chord_m(lower_m: f64, upper_m: f64, psi_rad: f64) -> f64 {
        let r_1 = PRINTED_R_E_KM + lower_m / 1_000.0;
        let r_2 = PRINTED_R_E_KM + upper_m / 1_000.0;
        let dh = (upper_m - lower_m) / 1_000.0;
        let half = (psi_rad / 2.0).sin();
        1_000.0 * (dh * dh + 4.0 * r_1 * r_2 * half * half).sqrt()
    }

    /// The solver's position tolerance, 1 mm, in km, written out here.
    const ONE_MM_KM: f64 = 1e-6;

    /// The grazing height (km) of eq. 20 for a ray that leaves `h1_km` at
    /// the apparent elevation `elevation_deg` (below 0°), as the integral
    /// finds it; `None` where the ray reaches the surface first.
    fn grazing_height_km<P: VerticalProfile>(
        profile: &P,
        h1_km: f64,
        elevation_deg: f64,
    ) -> Option<f64> {
        let column = Column::new(profile, Quadrature::STANDARD, h1_km, h1_km)?;
        let (sin_phi, cos_phi) = sin_cos_deg(elevation_deg);
        let k_km = column.lower.nr_km * sin_phi * sin_phi / (1.0 + cos_phi);
        Some(h1_km - column.grazing_depth_km(k_km)?)
    }

    /// The printed grid with every layer split into `k` equal sublayers, cut
    /// at the top: the printed surface grid's last layer reaches past it.
    fn refined(grid: &[f64], k: u32, top_km: f64) -> Vec<f64> {
        let mut out: Vec<f64> = grid
            .windows(2)
            .flat_map(|h| (0..k).map(move |j| h[0] + (h[1] - h[0]) * f64::from(j) / f64::from(k)))
            .filter(|&h| h < top_km)
            .collect();
        out.push(grid[grid.len() - 1].min(top_km));
        out
    }

    // --- The grid ---

    /// The surface grid of a 100 km profile has i_max = 922 layers, starts
    /// at h_1 = 0 with δ_1 = 0.0001 km, and its last layer is
    /// δ_922 = 0.999 66 km thick from h_922 = 99.457 km, to the printed
    /// digits (§ 2.2.1).  `printed_grid` gives it only for a leg from 0 km to
    /// the top of a 100 km profile; from 0 km to 99 km, from 5 km to the top
    /// of a 100 km profile, or from 0 km to the top of a 50 km profile, it
    /// gives the eq. 16 grid.
    ///
    /// **Why:** these are the numbers § 2.2.1 prints for the case.  An
    /// exponent of i/100 in place of (i − 1)/100 shifts every boundary one
    /// layer up, a scale other than 0.0001 changes δ_1, an i_max taken as the
    /// last layer that ends below 100 km (921) or the first that starts above
    /// it (923) changes the count, and eqs. 16a–16d used for this case
    /// rescale m so that the grid ends at 100 km exactly, which moves h_922
    /// to 99.00 km.  A grid rule that tests only the upper height would give
    /// a raised lower endpoint the surface grid, whose layers start at 0 km,
    /// below the endpoint.
    #[test]
    fn surface_grid_has_the_printed_922_layers() {
        let grid = printed_grid(0.0, 100.0, 100.0);
        assert_eq!(grid, surface_grid(100.0));
        assert_eq!(grid.len() - 1, 922);
        assert_eq!(grid[0], 0.0);
        assert_relative_eq!(grid[1], FIRST_LAYER_KM, max_relative = 1e-12);
        let h_922 = grid[921];
        let delta_922 = grid[922] - grid[921];
        assert_abs_diff_eq!(h_922, 99.457, epsilon = 5e-4);
        assert_abs_diff_eq!(delta_922, 0.999_66, epsilon = 5e-6);
        // The last mid-point is inside the profile, the next boundary above.
        assert!(h_922 + delta_922 / 2.0 < 100.0 && grid[922] > 100.0);

        assert_eq!(printed_grid(0.0, 99.0, 100.0), eq16_grid(0.0, 99.0));
        assert_eq!(printed_grid(5.0, 100.0, 100.0), eq16_grid(5.0, 100.0));
        assert_eq!(printed_grid(0.0, 50.0, 50.0), eq16_grid(0.0, 50.0));
        assert_eq!(*eq16_grid(0.0, 50.0).last().unwrap(), 50.0);
    }

    /// For spans from 0, 0.3, 2, 10 and 57.5 km up to heights from 0.35 to
    /// 100 km, i_lower is the largest i whose eq. 15 boundary h_i is at or
    /// below h_lower and i_upper the smallest whose h_i is at or above
    /// h_upper (eqs. 16a and 16b, computed here by scanning eq. 15); m
    /// equals eq. 16c as printed to 10⁻¹² of its value; the grid has
    /// i_upper − i_lower layers, starts at h_lower and ends at h_upper
    /// exactly, and its thicknesses are m·e^{(i−1)/100} (eq. 16c in eq. 14)
    /// to 10⁻¹⁰ of their value.  A span thinner than any layer is one layer,
    /// also one that starts on the eq. 15 boundary h_624 and ends at the next
    /// `f64`, where the printed floor and ceiling give the same index.
    ///
    /// **Why:** eqs. 16a and 16b invert eq. 15, so a scan of eq. 15 is an
    /// independent route to the same indices.  A ceiling for i_lower, a floor
    /// for i_upper, a ln without its + 1, or an index offset by one fails the
    /// scan; an m with the exponents of i_lower and i_upper swapped or
    /// without the (h_upper − h_lower) factor fails the comparison with
    /// eq. 16c and gives layers that do not add up to the span; and a sum to
    /// i_upper instead of i_upper − 1 adds a layer.  Without the raise of
    /// i_upper to i_lower + 1, the span on a boundary has no layer, and
    /// eq. 16c divides by zero.
    #[test]
    fn eq16_grid_follows_the_printed_indices_and_spans_the_path() {
        let h_eq15 = |i: u32| {
            FIRST_LAYER_KM * ((f64::from(i - 1) / 100.0).exp() - 1.0) / (0.01_f64.exp() - 1.0)
        };
        for (h_lower, h_upper) in [
            (0.0, 0.35),
            (0.3, 1.7),
            (2.0, 2.2),
            (10.0, 10.5),
            (2.0, 100.0),
            (57.5, 99.0),
            (0.3, 100.0),
        ] {
            let (i_lower, i_upper, m) = eq16_indices(h_lower, h_upper);
            let scan_lower = (1..2_000).rev().find(|&i| h_eq15(i) <= h_lower).unwrap();
            let scan_upper = (1..2_000).find(|&i| h_eq15(i) >= h_upper).unwrap();
            assert_eq!(
                (i_lower, i_upper),
                (scan_lower, scan_upper),
                "{h_lower}–{h_upper} km"
            );
            // Eq. 16c as printed.
            let e = |i: u32| (f64::from(i) / 100.0).exp();
            let printed_m =
                (0.02_f64.exp() - 0.01_f64.exp()) / (e(i_upper) - e(i_lower)) * (h_upper - h_lower);
            assert_relative_eq!(m, printed_m, max_relative = 1e-12);

            let grid = eq16_grid(h_lower, h_upper);
            assert_eq!(grid.len() - 1, (i_upper - i_lower) as usize);
            assert_eq!((grid[0], grid[grid.len() - 1]), (h_lower, h_upper));
            for (j, h) in grid.windows(2).enumerate() {
                let i = i_lower + j as u32;
                let delta = m * (f64::from(i - 1) / 100.0).exp();
                assert_relative_eq!(h[1] - h[0], delta, max_relative = 1e-10);
            }
        }
        let thin = eq16_grid(5.0, 5.0 + 1e-13);
        assert_eq!(thin.len(), 2);
        assert_abs_diff_eq!(thin[1], 5.0 + 1e-13, epsilon = 1e-15);
        assert_eq!(eq16_grid(5.0, 5.0), vec![5.0]);
        // On a printed boundary, the floor of eq. 16a and the ceiling of
        // eq. 16b of the next `f64` are the same integer.
        let on_boundary = surface_grid(100.0)[623];
        let next = f64::from_bits(on_boundary.to_bits() + 1);
        assert_eq!(
            continuous_layer_index(on_boundary).floor(),
            continuous_layer_index(next).ceil()
        );
        assert_eq!(eq16_grid(on_boundary, next), vec![on_boundary, next]);
    }

    // --- Layer values ---

    /// At 0, 1.5, 10 and 50 km in the global reference atmosphere, the state
    /// that a layer's mid-point takes has e = ρT/216.7 (eq. 4) and the dry
    /// pressure P − e (§ 5, item 2), both worked out here from the profile
    /// point, to 10⁻¹⁴ of their value; n is ITU-R P.453-14 eq. 1 of that dry
    /// pressure, e and T to 10⁻¹⁵; and γ at 22.235 and 60 GHz equals
    /// `specific_attenuation` of the same three values to 10⁻¹² of its value.
    ///
    /// **Why:** P.453-14 eq. 2 and the Annex 1 line sums both take the dry
    /// pressure, and the profile gives the total one.  The total pressure
    /// passed as the dry one, to n, to γ or to both, moves n by about
    /// 3 × 10⁻⁶ and γ by more than 10⁻³ of its value at the surface; the
    /// other tests take γ and n from this same state, so they would not see
    /// it.
    #[test]
    fn layer_state_takes_the_dry_pressure() {
        let profile = global();
        for h_km in [0.0, 1.5, 10.0, 50.0] {
            let point = profile.at(h_km).unwrap();
            let t = point.temperature_k;
            let e = point.water_vapour_density_g_m3 * t / 216.7;
            let p_dry = point.pressure_hpa - e;
            let state = state_at(&profile, h_km).unwrap();
            assert_eq!((state.height_km, state.temperature_k), (h_km, t));
            assert_relative_eq!(state.vapour_pressure_hpa, e, max_relative = 1e-14);
            assert_relative_eq!(state.dry_pressure_hpa, p_dry, max_relative = 1e-14);
            assert_abs_diff_eq!(
                state.refractive_index,
                refractive_index(p_dry, e, t),
                epsilon = 1e-15
            );
            for f_ghz in [22.235, 60.0] {
                let want = crate::p676::specific_attenuation(freq(f_ghz), p_dry, e, t)
                    .unwrap()
                    .total_db_per_km();
                assert_relative_eq!(
                    layer_gamma_db_per_km(f_ghz, &state),
                    want,
                    max_relative = 1e-12
                );
            }
        }
    }

    // --- The ray ---

    /// Every layer's path length, entry zenith angle β_i and exit angle α_i
    /// through the global reference atmosphere on the printed grid, with the
    /// grid and each layer's n.
    fn rays(
        lower_km: f64,
        upper_km: f64,
        elevation_deg: f64,
    ) -> (Vec<f64>, Vec<f64>, Vec<LayerRay>) {
        let profile = global();
        let grid = printed_grid(lower_km, upper_km, 100.0);
        let n: Vec<f64> = grid
            .windows(2)
            .map(|h| {
                state_at(&profile, h[0] + (h[1] - h[0]) / 2.0)
                    .unwrap()
                    .refractive_index
            })
            .collect();
        let (sin_phi, cos_phi) = sin_cos_deg(elevation_deg);
        let mut layers = Vec::new();
        trace(&grid, &n, cos_phi, sin_phi, |_, ray| layers.push(*ray)).unwrap();
        (grid, n, layers)
    }

    /// Along traces through the global reference atmosphere (from the
    /// surface to the top at 5° and at 0.5°, and from 2 to 30 km at 20°),
    /// n_i·r_i·sin β_i equals n_1·r_1·sin β_1 in every layer to 10⁻¹³ of its
    /// value (eq. 19b); α_i from eq. 19c equals eq. 18b,
    /// asin(r_i sin β_i / r_{i+1}), to 10⁻¹² rad; the bending and the
    /// central angle equal Σ (β_{i+1} − α_i) and Σ (β_i − α_i) of the angles
    /// handed out; and the excess length equals Σ a_i (n_i − 1) of the path
    /// lengths handed out (eq. 23) to 10⁻¹³ of its value.
    ///
    /// **Why:** Snell's law in polar coordinates is what the ray trace is.
    /// A β taken from α by eq. 19a with n_{i+1} and n_i swapped, n_{i+1} used
    /// in eq. 19c (which makes α_i equal β_{i+1} and the bending zero), or
    /// r_{i+1} in place of r_i in eq. 19b breaks the invariant or the
    /// agreement with eq. 18b; the sums catch an off-by-one layer in either
    /// total.  An eq. 23 with the thickness δ_i in place of a_i, a factor of
    /// 2, or the n of the layer below fails the excess length.
    #[test]
    fn snell_invariant_holds_along_the_trace() {
        for (lower, upper, elevation) in [(0.0, 100.0, 5.0), (0.0, 100.0, 0.5), (2.0, 30.0, 20.0)] {
            let (grid, n, layers) = rays(lower, upper, elevation);
            let r = |k: usize| EARTH_RADIUS_KM + grid[k];
            let invariant = n[0] * r(0) * layers[0].entry_zenith_rad.sin();
            let (mut bending, mut central, mut excess) = (0.0, 0.0, 0.0);
            for (k, layer) in layers.iter().enumerate() {
                assert_relative_eq!(
                    n[k] * r(k) * layer.entry_zenith_rad.sin(),
                    invariant,
                    max_relative = 1e-13
                );
                let eq18b = (r(k) * layer.entry_zenith_rad.sin() / r(k + 1)).asin();
                assert_abs_diff_eq!(layer.exit_zenith_rad, eq18b, epsilon = 1e-12);
                central += layer.entry_zenith_rad - layer.exit_zenith_rad;
                if k > 0 {
                    bending += layer.entry_zenith_rad - layers[k - 1].exit_zenith_rad;
                }
                excess += layer.path_length_km * (n[k] - 1.0);
            }
            let (sin_phi, cos_phi) = sin_cos_deg(elevation);
            let totals = trace(&grid, &n, cos_phi, sin_phi, |_, _| {}).unwrap();
            assert_eq!(totals.bending_rad, bending);
            assert_eq!(totals.central_angle_rad, central);
            assert_relative_eq!(totals.excess_path_length_km, excess, max_relative = 1e-13);
            assert!(bending > 0.0, "{lower}–{upper} km at {elevation}°");
        }
    }

    /// A zenith path from the surface to the top at 10 GHz and 60 GHz by the
    /// layer sum (`earth_space_layer_sum`): the bending and the central angle
    /// are exactly 0, every path length is its layer's thickness to 10⁻¹³ of
    /// it, the attenuation is Σ δ_i γ_i and the excess path length
    /// 1 000·Σ δ_i (n_i − 1) m, each to 10⁻¹² of its value.
    ///
    /// **Why:** at the zenith, β_i = α_i = 0 in every layer, so eq. 17
    /// reduces to a_i = δ_i, eq. 13 to Σ δ_i γ_i and eq. 23 to
    /// Σ δ_i (n_i − 1) km.  A cos β_1 taken as the sine of the elevation in
    /// radians of a degree value, a zenith angle measured from the
    /// horizontal, or a cos(90°) that is 6 × 10⁻¹⁷ rather than 0 leaves a
    /// bending, a central angle or a path length that is off; an excess
    /// length handed out in km, not m, is off by 1 000.
    #[test]
    fn zenith_path_is_straight_and_sums_thickness_times_gamma() {
        let (grid, n, layers) = rays(0.0, 100.0, 90.0);
        for (k, layer) in layers.iter().enumerate() {
            assert_relative_eq!(
                layer.path_length_km,
                grid[k + 1] - grid[k],
                max_relative = 1e-13
            );
        }
        for f_ghz in [10.0, 60.0] {
            let zenith = LayeredAtmosphere::default()
                .earth_space_layer_sum(freq(f_ghz), 0.0, 90.0)
                .unwrap();
            assert_eq!(zenith.bending_rad, 0.0);
            assert_eq!(zenith.central_angle_rad, 0.0);
            let profile = global();
            let expected: f64 = grid
                .windows(2)
                .map(|h| {
                    let state = state_at(&profile, h[0] + (h[1] - h[0]) / 2.0).unwrap();
                    (h[1] - h[0]) * layer_gamma_db_per_km(f_ghz, &state)
                })
                .sum();
            assert_relative_eq!(zenith.attenuation.value(), expected, max_relative = 1e-12);
            let excess_m: f64 = 1_000.0
                * grid
                    .windows(2)
                    .zip(&n)
                    .map(|(h, n_i)| (h[1] - h[0]) * (n_i - 1.0))
                    .sum::<f64>();
            assert_relative_eq!(zenith.excess_path_length_m, excess_m, max_relative = 1e-12);
        }
    }

    /// With n = 1 at every height (`Vacuum`) and a uniform γ of 1 dB/km, the
    /// attenuation is the length of the straight chord from r_1 at the
    /// elevation φ to r_2, −r_1 sin φ + √(r_1² sin² φ + r_2² − r_1²), to
    /// 10⁻¹¹ of it; the central angle is acos(r_1 cos φ / r_2) − φ, and for
    /// φ ≥ 0 also the law-of-sines form asin(d cos φ / r_2), to 10⁻¹² rad;
    /// the excess length is exactly 0, and so is the bending of the layer
    /// sum (that of the integral, the difference φ_1 − φ_end + ψ, to
    /// 10⁻¹³ rad).  Elevations from 0° to 90° through the layer sum, and the
    /// dipping ones (−0.5° to −3°) through the integral, from 0, 5 and 20 km,
    /// to 50 km (the top) and to 30 km; a dipping line whose lowest point
    /// r_1 cos φ is below the surface gives `None`.  On the printed
    /// 922-layer grid of a 100 km top (from the surface at 30°, 5° and 0°),
    /// whose last layer ends at 100.457 km, the attenuation is the chord to
    /// that height and the central angle is still the straight line's to the
    /// endpoint at 100 km.  The radii are built here from R_E = 6 371 km as
    /// eq. 12 prints it.
    ///
    /// **Why:** with n = 1 the layered ray must be the straight line through
    /// the shells, for either branch.  A wrong eq. 17 (a missing δ², or
    /// cos β in place of sin β), an elevation used as a zenith angle, a
    /// central angle summed as α_i − β_i or from the wrong layer's angles, or
    /// a negative-elevation branch that does not dip to the chord's lowest
    /// point r_1 cos φ changes the length or the angle; so does another
    /// Earth radius in the code, which radii built from `EARTH_RADIUS_KM`
    /// would follow.  A central angle that is not taken back from the end of
    /// the printed grid's last layer overshoots the endpoint by 0.457 km of
    /// height.
    #[test]
    fn with_n_equal_to_1_the_ray_is_the_straight_chord() {
        let vacuum = Vacuum { top_km: 50.0 };
        for (lower, upper) in [(0.0, 50.0), (5.0, 50.0), (5.0, 30.0), (20.0, 30.0)] {
            for elevation in [90.0, 45.0, 10.0, 1.0, 0.0, -0.5, -1.0, -3.0] {
                let got = if elevation >= 0.0 {
                    path(&vacuum, &printed_grid, |_| 1.0, lower, upper, elevation)
                } else {
                    integrated_path(&vacuum, |_| 1.0, lower, upper, elevation)
                };
                let (r_1, r_2) = (PRINTED_R_E_KM + lower, PRINTED_R_E_KM + upper);
                // A line whose lowest point is below the surface meets it.
                if elevation < 0.0
                    && (lower == 0.0 || r_1 * elevation.to_radians().cos() < PRINTED_R_E_KM)
                {
                    assert_eq!(got, None, "{lower}–{upper} km at {elevation}°");
                    continue;
                }
                let got = got.unwrap_or_else(|| panic!("{lower}–{upper} km at {elevation}°"));
                let chord = chord_km(r_1, r_2, elevation);
                let phi = elevation.to_radians();
                assert_relative_eq!(got.attenuation_db, chord, max_relative = 1e-11);
                let angle = (r_1 * phi.cos() / r_2).acos() - phi;
                assert_abs_diff_eq!(got.central_angle_rad, angle, epsilon = 1e-12);
                if elevation >= 0.0 {
                    let law_of_sines = (chord * phi.cos() / r_2).asin();
                    assert_abs_diff_eq!(got.central_angle_rad, law_of_sines, epsilon = 1e-12);
                    assert_eq!(got.bending_rad, 0.0);
                } else {
                    assert_abs_diff_eq!(got.bending_rad, 0.0, epsilon = 1e-13);
                }
                assert_eq!(got.excess_path_length_km, 0.0);
            }
        }

        let vacuum = Vacuum { top_km: 100.0 };
        let grid_end_km = surface_grid(100.0)[922];
        assert!(grid_end_km > 100.4);
        for elevation in [30.0, 5.0, 0.0] {
            let got = path(&vacuum, &printed_grid, |_| 1.0, 0.0, 100.0, elevation).unwrap();
            let r_1 = PRINTED_R_E_KM;
            let chord = chord_km(r_1, r_1 + grid_end_km, elevation);
            assert_relative_eq!(got.attenuation_db, chord, max_relative = 1e-11);
            let phi = elevation.to_radians();
            let angle = (r_1 * phi.cos() / (r_1 + 100.0)).acos() - phi;
            assert_abs_diff_eq!(got.central_angle_rad, angle, epsilon = 1e-12);
        }
    }

    /// With n = 1 and a uniform γ of 1 dB/km: an upper endpoint above the
    /// top of a 50 km profile (at 80 and 400 km) gives the attenuation of the
    /// path to the top, and the central angle of the whole straight line to
    /// the endpoint, acos(r_1 cos φ / r_2) − φ with r_2 at the endpoint, for
    /// the layer sum (30° and 2°) and for the integral of a dipping ray
    /// (−1°); a lower endpoint at or above the top gives 0 dB and the
    /// straight line's central angle for φ ≥ 0.  For φ = −1° from there, the
    /// integral gives the same straight line, 0 dB, from 60 km, whose lowest
    /// point r_1 cos φ stays about 9 km above the top, and `None` from the
    /// top itself, whose line dips back into the profile; the layer sum,
    /// `path`, gives `None` for φ < 0 either way.
    ///
    /// **Why:** above the top nothing is absorbed, but the ray still runs on
    /// to the endpoint, which a caller that places the endpoint needs.  A sum
    /// that runs past the top would call the profile outside its range and
    /// give `None`; a central angle that stops at the top is short by the
    /// part above.  A dip that stays above the top is the same straight
    /// line; one that would enter the profile from above is not covered.
    #[test]
    fn above_the_top_the_ray_is_straight_and_loss_free() {
        let vacuum = Vacuum { top_km: 50.0 };
        let either = |lower, upper, elevation: f64| {
            if elevation >= 0.0 {
                path(&vacuum, &printed_grid, |_| 1.0, lower, upper, elevation)
            } else {
                integrated_path(&vacuum, |_| 1.0, lower, upper, elevation)
            }
        };
        for (lower, elevation) in [(0.0, 30.0), (5.0, 2.0), (10.0, -1.0)] {
            let to_top = either(lower, 50.0, elevation).unwrap();
            for upper in [80.0, 400.0] {
                let got = either(lower, upper, elevation).unwrap();
                assert_eq!(got.attenuation_db, to_top.attenuation_db);
                let (r_1, r_2) = (PRINTED_R_E_KM + lower, PRINTED_R_E_KM + upper);
                let phi = elevation.to_radians();
                let angle = (r_1 * phi.cos() / r_2).acos() - phi;
                assert_abs_diff_eq!(got.central_angle_rad, angle, epsilon = 1e-12);
                assert!(got.central_angle_rad > to_top.central_angle_rad);
            }
        }
        for lower in [50.0, 60.0] {
            let got = path(&vacuum, &printed_grid, |_| 1.0, lower, 400.0, 10.0).unwrap();
            assert_eq!(got.attenuation_db, 0.0);
            let (r_1, r_2) = (PRINTED_R_E_KM + lower, PRINTED_R_E_KM + 400.0);
            let phi = 10.0_f64.to_radians();
            assert_abs_diff_eq!(
                got.central_angle_rad,
                (r_1 * phi.cos() / r_2).acos() - phi,
                epsilon = 1e-12
            );
            assert_eq!(
                path(&vacuum, &printed_grid, |_| 1.0, lower, 400.0, -1.0),
                None
            );
            let dip = integrated_path(&vacuum, |_| 1.0, lower, 400.0, -1.0);
            if lower == 50.0 {
                assert_eq!(dip, None);
            } else {
                let dip = dip.unwrap();
                assert_eq!(dip.attenuation_db, 0.0);
                let phi = (-1.0_f64).to_radians();
                assert_abs_diff_eq!(
                    dip.central_angle_rad,
                    (r_1 * phi.cos() / r_2).acos() - phi,
                    epsilon = 1e-12
                );
            }
        }
    }

    /// Through the global reference atmosphere, a negative elevation's result
    /// is the sum of the two legs from the grazing height at 0°, computed
    /// here one by one: attenuation, bending, excess length and central
    /// angle each to 10⁻¹³ of their value (at 30 GHz from 5 km at −1° to the
    /// top and to 7 km, from 12 km at −2° to 12 km, and from 20 km at −4° to
    /// 30 km).  The grazing height meets eq. 20 to 10⁻⁹ km, lies below the
    /// lower endpoint (below half its height on the dip from 20 km), and the
    /// ray through it bends toward the Earth.  Both the path and its legs
    /// are the integral: `slant_path` takes it for every negative elevation.
    ///
    /// **Why:** § 2.2.2 defines the path as the sum of Path 1 and Path 2,
    /// each at an apparent elevation of 0° from h_G.  A branch that traced
    /// only the climb, started the legs from the endpoint instead of h_G,
    /// counted one leg twice, or took h_G with n at a layer mid-point rather
    /// than at h itself fails here, and so does a root search whose bracket
    /// does not reach down to 0 km (such as [h_1/2, h_1]), which misses the
    /// deep dip's grazing height.
    #[test]
    fn negative_elevation_is_the_sum_of_two_legs_from_the_grazing_height() {
        let profile = global();
        for (lower, upper, elevation) in [
            (5.0, 100.0, -1.0),
            (5.0, 7.0, -1.0),
            (12.0, 12.0, -2.0),
            (20.0, 30.0, -4.0),
        ] {
            let whole =
                integrated_path(&profile, line_sums(30.0), lower, upper, elevation).unwrap();
            let (_, cos_phi) = sin_cos_deg(elevation);
            let h_g = grazing_height_km(&profile, lower, elevation).unwrap();
            assert!(h_g > 0.0 && h_g < lower);
            if lower == 20.0 {
                assert!(h_g < lower / 2.0, "{h_g} km");
            }
            let n_r =
                |h: f64| state_at(&profile, h).unwrap().refractive_index * (EARTH_RADIUS_KM + h);
            assert_abs_diff_eq!(n_r(h_g), n_r(lower) * cos_phi, epsilon = 1e-9);

            let down = integrated_path(&profile, line_sums(30.0), h_g, lower, 0.0).unwrap();
            let up = integrated_path(&profile, line_sums(30.0), h_g, upper, 0.0).unwrap();
            let sum = down.plus(up);
            assert_relative_eq!(
                whole.attenuation_db,
                sum.attenuation_db,
                max_relative = 1e-13
            );
            assert_relative_eq!(whole.bending_rad, sum.bending_rad, max_relative = 1e-13);
            assert_relative_eq!(
                whole.excess_path_length_km,
                sum.excess_path_length_km,
                max_relative = 1e-13
            );
            assert_relative_eq!(
                whole.central_angle_rad,
                sum.central_angle_rad,
                max_relative = 1e-13
            );
            assert!(whole.bending_rad > 0.0);
        }
    }

    /// From 5 km to the top and to 40 km, and from 30 km to 40 km, at
    /// 22.235 GHz: at apparent elevations of ±10⁻⁴° and ±10⁻³° the grazing
    /// height of the negative one is below the lower endpoint (by about
    /// 10 µm and 1 mm), and the central differences
    /// (X(−ε) − X(+ε))/(2ε) of the attenuation, the bending, the excess
    /// length and the central angle agree between the two ε to 1 %.
    /// Through `between`, ranges 10⁻⁴ shorter and longer than the one whose
    /// ray leaves at 0° (the chord of its central angle; 36 to 114 m here)
    /// solve to elevations of opposite sign, with attenuations within
    /// 1.2·|ΔA/Δφ|·|Δφ| of each other, the slope measured here at ±10⁻³°;
    /// so do ranges 1 cm, 1 m and 10 m from it, where the ray dips by far
    /// less than a micrometre; and each result is `slant_path` at its solved
    /// elevation, bit for bit.
    ///
    /// **Why:** a ray just below the horizontal dips by far less than a
    /// panel, so the two branches must meet at 0°.  A step J there adds
    /// J/(2ε) to the central difference, ten times more at 10⁻⁴° than at
    /// 10⁻³°, which the 1 % agreement rules out down to J of about 10⁻⁵ dB
    /// here; a negative branch that dropped the upward leg, counted it twice
    /// or started it at the surface opens such a step.  The `between` half
    /// shows that the solver crosses 0° without a step of its own, and that
    /// the ranges just beyond the 0° ray's, where a grazing height taken
    /// from cos φ alone cannot resolve the dip in `f64`, all have a ray; a
    /// final run on another method than the one `slant_path` takes fails the
    /// bit-for-bit comparison.
    #[test]
    fn zero_elevation_is_continuous_for_a_raised_endpoint() {
        let atmosphere = LayeredAtmosphere::default();
        let f = freq(22.235);
        for (lower_m, upper_m) in [
            (5_000.0, 100_000.0),
            (5_000.0, 40_000.0),
            (30_000.0, 40_000.0),
        ] {
            let what = format!("{lower_m}–{upper_m} m");
            let at = |elevation| {
                atmosphere
                    .slant_path(f, lower_m, upper_m, elevation)
                    .unwrap()
            };
            let slopes = |eps: f64| {
                let (above, below) = (at(eps), at(-eps));
                let slope =
                    |x: fn(&LayeredPathBreakdown) -> f64| (x(&below) - x(&above)) / (2.0 * eps);
                [
                    slope(|b| b.attenuation.value()),
                    slope(|b| b.bending_rad),
                    slope(|b| b.excess_path_length_m),
                    slope(|b| b.central_angle_rad),
                ]
            };
            let (coarse, fine) = (slopes(1e-3), slopes(1e-4));
            for (c, f) in coarse.iter().zip(&fine) {
                assert_relative_eq!(*f, *c, max_relative = 1e-2);
            }
            for eps in [1e-4, 1e-3] {
                let h_g = grazing_height_km(&global(), lower_m / 1_000.0, -eps).unwrap();
                assert!(h_g < lower_m / 1_000.0, "{what}, −{eps}°");
            }

            // Through `between`, across the range of the 0° ray.
            let level = at(0.0);
            let range_m = chord_m(lower_m, upper_m, level.central_angle_rad);
            let solve = |range_m| {
                atmosphere
                    .between(f, lower_m, upper_m, range_m)
                    .unwrap_or_else(|| panic!("{what}, {range_m} m"))
            };
            let (shorter, longer) = (solve(range_m * (1.0 - 1e-4)), solve(range_m * (1.0 + 1e-4)));
            assert!(shorter.apparent_elevation_deg > 0.0, "{what}");
            assert!(longer.apparent_elevation_deg < 0.0, "{what}");
            let step = shorter.apparent_elevation_deg - longer.apparent_elevation_deg;
            let bound = 1.2 * coarse[0].abs() * step;
            let gap = (shorter.attenuation.value() - longer.attenuation.value()).abs();
            assert!(gap <= bound, "{what}: {gap:e} dB over {step:e}°");
            let mut solved = vec![shorter, longer];
            for off_m in [0.01, 1.0, 10.0] {
                let (near_short, near_long) = (solve(range_m - off_m), solve(range_m + off_m));
                assert!(
                    near_short.apparent_elevation_deg > 0.0,
                    "{what}, −{off_m} m"
                );
                assert!(near_long.apparent_elevation_deg < 0.0, "{what}, +{off_m} m");
                solved.extend([near_short, near_long]);
            }
            for solved in solved {
                assert_eq!(
                    Some(solved),
                    atmosphere.slant_path(f, lower_m, upper_m, solved.apparent_elevation_deg),
                    "{what}"
                );
            }
        }
    }

    /// `None` for a negative elevation from 0 m (−10⁻⁹°, −1°, −90°), for one
    /// from 1 km steep enough that the ray reaches the surface (−2°, −90°),
    /// and for any elevation up to 0.1° from the surface of a profile with a
    /// surface duct (`Duct`); `Some` for −0.5° from 1 km, which levels off
    /// above the surface, and for 5° out of the duct.  The layer sum on its
    /// own, through `path`, gives `None` for the ducted ray at 0.5° from the
    /// surface to 10 km.
    ///
    /// **Why:** the model knows no terrain, so a ray that meets mean sea level
    /// has no loss to give, and § 2.2.1 says eqs. 19b and 19c have no
    /// solution (an arcsine argument above 1) for a ducted ray.  A grazing
    /// height clamped to 0 km instead of `None`, a duct check of the integral
    /// that let G ≤ 0 through, or a negative elevation let through from 0 m
    /// fails here.  The layer sum's own check, the one
    /// `slant_path_layer_sum` runs, is pinned through `path`: clamped with
    /// `min(1)`, it gives an angle of π/2 and a ray that runs on.
    #[test]
    fn rays_that_reach_the_surface_or_are_ducted_give_none() {
        let atmosphere = LayeredAtmosphere::default();
        let f = freq(20.0);
        for elevation in [-1e-9, -1.0, -90.0] {
            assert_eq!(atmosphere.slant_path(f, 0.0, 10_000.0, elevation), None);
        }
        for elevation in [-2.0, -90.0] {
            assert_eq!(atmosphere.slant_path(f, 1_000.0, 10_000.0, elevation), None);
        }
        assert!(atmosphere.slant_path(f, 1_000.0, 10_000.0, -0.5).is_some());

        let duct = LayeredAtmosphere::new(Duct);
        for elevation in [0.0, 0.05, 0.1] {
            assert_eq!(duct.earth_space(f, 0.0, elevation), None, "{elevation}°");
        }
        assert!(duct.earth_space(f, 0.0, 5.0).is_some());
        // The layer sum's own check, which `slant_path_layer_sum` runs.
        assert_eq!(path(&Duct, &printed_grid, |_| 1.0, 0.0, 10.0, 0.5), None);
        // The duct is a real one: the refractivity gradient at the ground.
        let n = |h: f64| state_at(&Duct, h).unwrap().refractive_index;
        assert!((n(0.01) - n(0.0)) / 0.01 * 1e6 < -157.0);
    }

    /// `earth_space` equals `slant_path` to the top of the profile (100 km),
    /// bit for bit, from 0 m, 1.5 km and 25 km at 30°, 2° and −0.3°; an
    /// upper endpoint above the top (150 km, 36 000 km) gives the same
    /// attenuation, bending and excess length as one at the top, and a
    /// larger central angle; a station at or above the top gives an empty
    /// path for an elevation of 0° or more, and at −0.3° `None` from 100 km
    /// and 100.001 km, whose straight line dips about 90 m into the
    /// profile, and the empty path from 400 km, whose line stays above it.
    ///
    /// **Why:** `earth_space` is `slant_path` to the top, and nothing is
    /// absorbed or bent above it (§ 2.2.3 takes n = 1 above 100 km).  A top
    /// passed in metres where kilometres are meant, a sum that ran on above
    /// the top, or an upper altitude clamped to the top before the central
    /// angle is taken fails here, and so does an `earth_space` that treats a
    /// station above the top as a lower altitude above the upper one.  A ray
    /// that leaves a station above the profile below the horizontal and
    /// never enters it has nothing between it and space; one that would enter
    /// it from above is not covered.
    #[test]
    fn earth_space_is_the_slant_path_to_the_top() {
        let atmosphere = LayeredAtmosphere::default();
        let f = freq(26.0);
        for (station_m, elevation) in [(0.0, 30.0), (1_500.0, 2.0), (25_000.0, -0.3)] {
            let up = atmosphere.earth_space(f, station_m, elevation).unwrap();
            assert_eq!(
                Some(up),
                atmosphere.slant_path(f, station_m, 100_000.0, elevation)
            );
            for beyond_m in [150_000.0, 36_000_000.0] {
                let far = atmosphere
                    .slant_path(f, station_m, beyond_m, elevation)
                    .unwrap();
                assert_eq!(far.attenuation, up.attenuation);
                assert_eq!(far.bending_rad, up.bending_rad);
                assert_eq!(far.excess_path_length_m, up.excess_path_length_m);
                assert!(far.central_angle_rad > up.central_angle_rad);
            }
        }
        for station_m in [100_000.0, 100_001.0, 400_000.0] {
            let empty = atmosphere.earth_space(f, station_m, 30.0).unwrap();
            assert_eq!(empty.attenuation, Decibel(0.0), "{station_m} m");
            assert_eq!(
                (
                    empty.bending_rad,
                    empty.excess_path_length_m,
                    empty.central_angle_rad
                ),
                (0.0, 0.0, 0.0),
                "{station_m} m"
            );
            let dip = atmosphere.earth_space(f, station_m, -0.3);
            if station_m < 400_000.0 {
                assert_eq!(dip, None, "{station_m} m");
            } else {
                assert_eq!(
                    dip.map(|d| (d.attenuation, d.bending_rad, d.central_angle_rad)),
                    Some((Decibel(0.0), 0.0, 0.0))
                );
            }
        }
        assert_eq!(atmosphere.earth_space(f, f64::NAN, 30.0), None);
    }

    /// The guards: `None` for a NaN, ±∞ or above-1 000 GHz frequency (the
    /// next `f64` above 1 000 GHz included), for a NaN or ±∞ altitude or
    /// elevation, for an elevation beyond ±90°, and for a lower altitude
    /// above the upper one.  `Some` at exactly 1 000 GHz and at ±90° where
    /// the path exists.  Below 1 GHz (0.5 GHz, the next `f64` below 1 GHz,
    /// 0 and −5 GHz) the attenuation is exactly 0 dB with the bending, the
    /// excess length and the central angle of a 10 GHz path, bit for bit; at
    /// 1 GHz it is above 0.  Altitudes below 0 m count as 0 m; equal
    /// altitudes give an empty path for an elevation of 0° or more and a dip
    /// for a negative one.
    ///
    /// **Why:** these are the documented guards and their order.  A range
    /// test that lets NaN through (`f > 1000` alone is false for NaN), an
    /// inclusive or exclusive bound on the wrong side of 1 000 GHz or 90°, a
    /// floor that skips the geometry or returns `None`, a floor at ≤ 1 GHz,
    /// or a lower-above-upper test made before the clamp (so that −10 m to
    /// −20 m gives `None`) fails here.
    #[test]
    fn guards_and_boundaries_are_exact() {
        let atmosphere = LayeredAtmosphere::default();
        let above_1000 = f64::from_bits(1_000.0_f64.to_bits() + 1);
        let below_1 = f64::from_bits(1.0_f64.to_bits() - 1);
        let slant = |f_ghz: f64, lower, upper, elevation| {
            atmosphere.slant_path(freq(f_ghz), lower, upper, elevation)
        };
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(slant(bad, 0.0, 5_000.0, 30.0), None);
            assert_eq!(slant(10.0, bad, 5_000.0, 30.0), None);
            assert_eq!(slant(10.0, 0.0, bad, 30.0), None);
            assert_eq!(slant(10.0, 0.0, 5_000.0, bad), None);
            assert_eq!(atmosphere.earth_space(freq(10.0), bad, 30.0), None);
        }
        assert_eq!(slant(above_1000, 0.0, 5_000.0, 30.0), None);
        assert!(slant(1_000.0, 0.0, 5_000.0, 30.0).is_some_and(|b| b.attenuation.value() > 0.0));
        for elevation in [90.000_001, -90.000_001, 180.0] {
            assert_eq!(slant(10.0, 1_000.0, 5_000.0, elevation), None);
        }
        assert!(slant(10.0, 0.0, 5_000.0, 90.0).is_some());
        // Straight down from 1 km meets the surface: `None`, not a guard.
        assert_eq!(slant(10.0, 1_000.0, 5_000.0, -90.0), None);
        assert_eq!(slant(10.0, 5_000.0, 1_000.0, 30.0), None);

        let at_10 = slant(10.0, 1_000.0, 20_000.0, 3.0).unwrap();
        assert!(
            slant(1.0, 1_000.0, 20_000.0, 3.0)
                .unwrap()
                .attenuation
                .value()
                > 0.0
        );
        for f_ghz in [below_1, 0.5, 0.0, -5.0] {
            let floor = slant(f_ghz, 1_000.0, 20_000.0, 3.0).unwrap();
            assert_eq!(floor.attenuation, Decibel(0.0), "{f_ghz:e} GHz");
            assert_eq!(floor.bending_rad, at_10.bending_rad);
            assert_eq!(floor.excess_path_length_m, at_10.excess_path_length_m);
            assert_eq!(floor.central_angle_rad, at_10.central_angle_rad);
        }

        assert_eq!(
            slant(10.0, -250.0, 5_000.0, 30.0),
            slant(10.0, 0.0, 5_000.0, 30.0)
        );
        let empty = slant(10.0, -10.0, -20.0, 30.0).unwrap();
        assert_eq!(empty.attenuation, Decibel(0.0));
        assert_eq!(
            (
                empty.bending_rad,
                empty.excess_path_length_m,
                empty.central_angle_rad
            ),
            (0.0, 0.0, 0.0)
        );
        assert_eq!(empty.apparent_elevation_deg, 30.0);
        let dip = slant(10.0, 3_000.0, 3_000.0, -0.5).unwrap();
        assert!(dip.attenuation.value() > 0.0 && dip.central_angle_rad > 0.0);
        assert_eq!(dip.apparent_elevation_deg, -0.5);
    }

    /// Eq. 13 on the printed grid against the same core on grids that split
    /// every layer into k = 8 and k = 16 equal sublayers, which converge on
    /// the integral of eq. 11: at 10, 22.235, 60, 118.75 and 183.31 GHz,
    /// from the surface to the top of the global reference atmosphere, the
    /// attenuation is within 2 × 10⁻⁵ of the k = 16 value at 1°, 5°, 30° and
    /// 90° (measured: at most 1.1 × 10⁻⁵), and k = 8 and k = 16 agree to
    /// 10⁻⁶; at 0°, within 2 × 10⁻³ (measured 1.4 × 10⁻³).  On the short
    /// spans 10.0–10.5 km and 2.0–2.2 km, fewer than 50 layers, within
    /// 5 × 10⁻⁵ at 30° and 90°, 2 × 10⁻⁴ at 5°, 2 × 10⁻³ at 1° and 5 × 10⁻²
    /// at 0°.  In every case the step from k = 8 to k = 16 is smaller than the
    /// one from the printed grid to k = 8.
    ///
    /// **Why:** P.676-13 presents eq. 13 as a good approximation of eq. 11,
    /// and warns that eqs. 16a–16d may lose accuracy below 50 layers.  These
    /// bounds are the measured gaps, held with margin; the docs of
    /// `LayeredAtmosphere` list them.  A γ taken at a layer's bottom rather
    /// than its mid-point moves the printed grid's result by far more than
    /// 10⁻⁵ against the refined grids, whose sublayers shrink that error.
    /// The refined grids split the printed layers and so inherit any error
    /// in them: this test is no check of the grid (a ceiling in place of the
    /// floor of eq. 16a trips no more than its convergence check), and the
    /// two grid tests above pin it.
    #[test]
    fn eq13_is_close_to_the_refined_grid() {
        let profile = global();
        for f_ghz in [10.0, 22.235, 60.0, 118.75, 183.31] {
            // γ depends on the height alone, so it is kept per height across
            // the elevations.
            let mut memo = std::collections::HashMap::new();
            let mut gamma = |layer: &LayerState| {
                *memo
                    .entry(layer.height_km.to_bits())
                    .or_insert_with(|| layer_gamma_db_per_km(f_ghz, layer))
            };
            for (lower, upper, tolerances) in [
                (0.0, 100.0, [2e-5, 2e-5, 2e-5, 2e-5, 2e-3]),
                (10.0, 10.5, [5e-5, 5e-5, 2e-4, 2e-3, 5e-2]),
                (2.0, 2.2, [5e-5, 5e-5, 2e-4, 2e-3, 5e-2]),
            ] {
                for (elevation, tolerance) in
                    [90.0, 30.0, 5.0, 1.0, 0.0].into_iter().zip(tolerances)
                {
                    let mut at = |k: u32| {
                        let grid = |lo, hi, top| refined(&printed_grid(lo, hi, top), k, top);
                        path(&profile, &grid, &mut gamma, lower, upper, elevation)
                            .unwrap()
                            .attenuation_db
                    };
                    let (k8, k16) = (at(8), at(16));
                    let printed =
                        path(&profile, &printed_grid, &mut gamma, lower, upper, elevation)
                            .unwrap()
                            .attenuation_db;
                    let what = format!("{f_ghz} GHz, {lower}–{upper} km, {elevation}°");
                    assert_relative_eq!(printed, k16, max_relative = tolerance);
                    if lower == 0.0 && elevation > 0.0 {
                        assert_relative_eq!(k8, k16, max_relative = 1e-6);
                    }
                    assert!((k16 - k8).abs() < (k8 - printed).abs(), "{what}");
                }
            }
        }
    }

    /// Zenith attenuation from the surface through the global reference
    /// atmosphere, against P.676-13 Fig. 4 ("Standard", 7.5 g/m³ at the
    /// surface) read by eye: about 0.035 dB at 1 GHz, 0.5 dB at 22.235 GHz,
    /// 0.23 dB at 30 GHz, 300 dB at the 60.306 GHz line, 0.8 dB at 90 GHz,
    /// 115 dB at 118.75 GHz and 82 dB at 183.31 GHz.  Held loosely: within a
    /// factor of 1.5 of each reading.
    ///
    /// **Why:** the figure is the Recommendation's own zenith attenuation for
    /// this atmosphere.  The readings are too coarse for anything but a
    /// sanity bound, but a profile read in the wrong unit (Pa for hPa, m for
    /// km), γ in dB/m, or a quadrature that scales each panel's rule on
    /// [−1, 1] by the panel's full width in place of half of it (twice the
    /// attenuation) is out by more than the factor.
    #[test]
    fn zenith_attenuation_is_near_fig_4() {
        let atmosphere = LayeredAtmosphere::default();
        for (f_ghz, reading_db) in [
            (1.0, 0.035),
            (22.235, 0.5),
            (30.0, 0.23),
            (60.306, 300.0),
            (90.0, 0.8),
            (118.75, 115.0),
            (183.31, 82.0),
        ] {
            let zenith = atmosphere.earth_space(freq(f_ghz), 0.0, 90.0).unwrap();
            let a = zenith.attenuation.value();
            assert!(
                (reading_db / 1.5..=reading_db * 1.5).contains(&a),
                "{f_ghz} GHz: {a} dB"
            );
        }
    }

    /// Through `Vacuum` (P = e = 0 at every height), where the line sums are
    /// NaN (eq. 9's width d is 0, and eq. 8 divides by 0 · ∞), every path at
    /// 1 GHz and above gives `None`: from the surface at 30° and at 0°, and
    /// from 10 km at −1°.  At 0.5 GHz, where the floor runs no line sums,
    /// the same paths give 0 dB and the central angle of the straight line
    /// to the profile's own 50 km top, acos(r_1 cos φ / (R_E + 50 km)) − φ,
    /// to 10⁻¹² rad.
    ///
    /// **Why:** a result that is not finite is `None`, never a number.
    /// Without the final check NaN comes out inside a `Some`, and a
    /// `.max(0.0)` on the attenuation in its place would give a plausible
    /// 0 dB.  The floor's `Some` shows that the `None` comes from the
    /// attenuation, not from the geometry.  An `earth_space` that ran to
    /// 100 km, the top of the P.835-7 profiles, rather than to the top the
    /// profile reports, gives a larger central angle.
    #[test]
    fn a_result_that_is_not_finite_gives_none() {
        let vacuum = LayeredAtmosphere::new(Vacuum { top_km: 50.0 });
        for (lower_m, elevation) in [(0.0, 30.0), (0.0, 0.0), (10_000.0, -1.0)] {
            for f_ghz in [1.0, 60.0] {
                assert_eq!(vacuum.earth_space(freq(f_ghz), lower_m, elevation), None);
            }
            let floor = vacuum.earth_space(freq(0.5), lower_m, elevation).unwrap();
            assert_eq!(floor.attenuation, Decibel(0.0));
            let r_1 = PRINTED_R_E_KM + lower_m / 1_000.0;
            let phi = f64::to_radians(elevation);
            let angle = (r_1 * phi.cos() / (PRINTED_R_E_KM + 50.0)).acos() - phi;
            assert_abs_diff_eq!(floor.central_angle_rad, angle, epsilon = 1e-12);
        }
    }

    /// Through `Vacuum` (P = e = 0 at every height), where the line sums are
    /// NaN, `between` gives `None` at 1 and 60 GHz for a climb from the
    /// surface to 30 km over 100 km and for a dip from 20 to 25 km over
    /// 600 km, and 0 dB at 0.5 GHz, where the floor runs no line sums.
    ///
    /// **Why:** a result that is not finite is `None`, never a number.
    /// `between` returns the integral's totals, whose own finiteness check
    /// turns the NaN of the line sums into `None`: without it both paths
    /// give `Some(NaN)`.  The floor's `Some` shows that the `None` comes from
    /// the attenuation, not from the geometry.
    #[test]
    fn between_gives_none_for_a_result_that_is_not_finite() {
        let vacuum = LayeredAtmosphere::new(Vacuum { top_km: 50.0 });
        for (lower_m, upper_m, range_m) in
            [(0.0, 30_000.0, 100_000.0), (20_000.0, 25_000.0, 600_000.0)]
        {
            for f_ghz in [1.0, 60.0] {
                assert_eq!(vacuum.between(freq(f_ghz), lower_m, upper_m, range_m), None);
            }
            let floor = vacuum
                .between(freq(0.5), lower_m, upper_m, range_m)
                .unwrap();
            assert_eq!(floor.attenuation, Decibel(0.0));
        }
    }

    // --- Two endpoints and a range ---

    /// Rays of the integral at 22.235 GHz (from the surface to 1 m, to 3 km,
    /// to the top and to a geostationary height; from 1.5 to 7 km, 5 to
    /// 10 km, 5 to 400 km, 12 to 30 km and 0.5 to 0.6 km; and level at
    /// 10 km), at elevations from −2° to 40°, the negative ones from raised
    /// endpoints: `between`, given the straight-line range of each ray's
    /// central angle (by the law of cosines) and the endpoints in reverse
    /// order, returns a ray whose central angle is within 1 mm of it along
    /// the sphere through the upper endpoint, an elevation within the angle
    /// that 2 mm subtends over the range, and the attenuation, bending and
    /// excess length to 10⁻⁶ of their value; its result is the integral at
    /// the solved elevation, bit for bit.  At every elevation that is
    /// `slant_path`, bit for bit, both ways: `slant_path` at the traced
    /// elevation is the traced ray, and at the solved one the result.  For
    /// the elevations of 0° and above, the range of the layer sum's ray
    /// (`slant_path_layer_sum`) solves to an elevation within 10⁻³° of the
    /// traced one and an attenuation within 10⁻⁴ of the layer sum's
    /// (measured: at most 4.2 × 10⁻⁴° and 1.0 × 10⁻⁵, from 1.5 to 7 km at
    /// 2°).
    ///
    /// **Why:** the solver must invert the trace.  A solver on the flat
    /// chord (sin θ = Δh / range) or on the straight line without
    /// refraction, a law of cosines with a sign slip, an Earth radius in the
    /// chord other than eq. 12's, a search confined to φ ≥ 0, or a tolerance
    /// looser than 1 mm misses the traced elevation or the central angle.
    /// So does the law of cosines in its printed form,
    /// acos((r_1² + r_2² − d²)/(2 r_1 r_2)), on the 1 m climb, whose 1.6 m
    /// range it resolves only to a few millimetres at the far end.  A final
    /// run on another method than the search's, or with another γ, fails the
    /// bit-for-bit comparison, and so does a `slant_path` that took the layer
    /// sum at any of these elevations.  The layer sum and the integral differ
    /// by the discretisation error of eq. 13, which a gross error in either
    /// would exceed.
    #[test]
    fn between_recovers_the_elevation_of_a_traced_ray() {
        let atmosphere = LayeredAtmosphere::default();
        let f = freq(22.235);
        for (lower_m, upper_m, elevation) in [
            (0.0, 1.0, 40.0),
            (0.0, 3_000.0, 0.5),
            (0.0, 3_000.0, 5.0),
            (0.0, 100_000.0, 1.0),
            (0.0, 100_000.0, 30.0),
            (0.0, 35_786_000.0, 10.0),
            (1_500.0, 7_000.0, -0.3),
            (1_500.0, 7_000.0, 2.0),
            (5_000.0, 10_000.0, -1.0),
            (5_000.0, 400_000.0, -0.3),
            (12_000.0, 30_000.0, -2.0),
            (500.0, 600.0, 30.0),
            (10_000.0, 10_000.0, -0.3),
            (10_000.0, 10_000.0, -1.0),
        ] {
            let what = format!("{lower_m}–{upper_m} m at {elevation}°");
            let (lower_km, upper_km) = (lower_m / 1_000.0, upper_m / 1_000.0);
            let integral = |elevation| {
                integrated_path(&global(), line_sums(22.235), lower_km, upper_km, elevation)
                    .map(|t| LayeredPathBreakdown::from_totals(t, elevation))
            };
            let traced = integral(elevation).unwrap();
            let range_m = chord_m(lower_m, upper_m, traced.central_angle_rad);
            let solved = atmosphere
                .between(f, upper_m, lower_m, range_m)
                .unwrap_or_else(|| panic!("{what}"));
            let r_upper = PRINTED_R_E_KM + upper_km;
            let miss_km = (solved.central_angle_rad - traced.central_angle_rad).abs() * r_upper;
            assert!(miss_km <= 1.001 * ONE_MM_KM, "{what}: {miss_km:e} km");
            let tolerance_deg = (2.0 * ONE_MM_KM / (range_m / 1_000.0)).to_degrees();
            assert_abs_diff_eq!(
                solved.apparent_elevation_deg,
                elevation,
                epsilon = tolerance_deg
            );
            assert_relative_eq!(
                solved.attenuation.value(),
                traced.attenuation.value(),
                max_relative = 1e-6
            );
            assert_relative_eq!(solved.bending_rad, traced.bending_rad, max_relative = 1e-6);
            assert_relative_eq!(
                solved.excess_path_length_m,
                traced.excess_path_length_m,
                max_relative = 1e-6
            );
            assert_eq!(
                Some(solved),
                integral(solved.apparent_elevation_deg),
                "{what}"
            );
            assert_eq!(
                atmosphere.slant_path(f, lower_m, upper_m, elevation),
                Some(traced),
                "{what}"
            );
            assert_eq!(
                Some(solved),
                atmosphere.slant_path(f, lower_m, upper_m, solved.apparent_elevation_deg),
                "{what}"
            );
            if elevation >= 0.0 {
                // The layer sum's ray: its range, solved by the integral.
                let printed = atmosphere
                    .slant_path_layer_sum(f, lower_m, upper_m, elevation)
                    .unwrap();
                let range_m = chord_m(lower_m, upper_m, printed.central_angle_rad);
                let solved = atmosphere.between(f, upper_m, lower_m, range_m).unwrap();
                assert_abs_diff_eq!(solved.apparent_elevation_deg, elevation, epsilon = 1e-3);
                assert_relative_eq!(
                    solved.attenuation.value(),
                    printed.attenuation.value(),
                    max_relative = 1e-4
                );
            }
        }
    }

    /// With n = 1 at every height (`Vacuum`, top 50 km) at 0.5 GHz, where
    /// the floor runs no line sums: for a path up from the surface, one from
    /// 5 km up past the top to 400 km, a level one at 20 km and one from 20
    /// to 25 km, both of which dip first, the solved elevation is the
    /// straight line's, sin φ = (r_2² − r_1² − d²)/(2 r_1 d) with radii from
    /// the printed R_E, to the angle that 2 mm subtends over the range; the
    /// level path's is −ψ/2; the excess length is exactly 0 and the bending
    /// is 0 to 10⁻¹³ rad.  With a uniform γ of 1 dB/km, a path inside the
    /// profile has the attenuation of the range itself, to 2 mm.  The largest
    /// range with a ray is the straight line that grazes the surface,
    /// √(r_1² − R_E²) + √(r_2² − R_E²), from 0 and from 5 km to 20 km:
    /// 10⁻⁷ of it shorter gives `Some`, 10⁻⁷ longer `None`.
    ///
    /// **Why:** with n = 1 the ray is the straight line between the
    /// endpoints, so the solver must reproduce plain geometry, for either
    /// branch.  A first guess returned as the result (the 4/3-Earth line)
    /// misses the elevation; a solved ray that did not end at the upper
    /// endpoint would have another length than the range; a lowest
    /// elevation of 0° from a raised endpoint (the negative branch never
    /// searched) fails the dipping paths; and a radio horizon taken as the
    /// lower endpoint's alone, or on a sphere of another radius, fails the
    /// horizon.
    #[test]
    fn with_n_equal_to_1_between_is_the_straight_line() {
        let vacuum = Vacuum { top_km: 50.0 };
        let atmosphere = LayeredAtmosphere::new(Vacuum { top_km: 50.0 });
        let f = freq(0.5);
        for (lower_m, upper_m, range_m) in [
            (0.0, 30_000.0, 100_000.0),
            (5_000.0, 400_000.0, 1_500_000.0),
            (20_000.0, 20_000.0, 500_000.0),
            (20_000.0, 25_000.0, 600_000.0),
        ] {
            let what = format!("{lower_m}–{upper_m} m over {range_m} m");
            let got = atmosphere
                .between(f, lower_m, upper_m, range_m)
                .unwrap_or_else(|| panic!("{what}"));
            let r_1 = PRINTED_R_E_KM + lower_m / 1_000.0;
            let r_2 = PRINTED_R_E_KM + upper_m / 1_000.0;
            let d = range_m / 1_000.0;
            let straight = ((r_2 * r_2 - r_1 * r_1 - d * d) / (2.0 * r_1 * d))
                .asin()
                .to_degrees();
            let tolerance_deg = (2.0 * ONE_MM_KM / d).to_degrees();
            assert_abs_diff_eq!(
                got.apparent_elevation_deg,
                straight,
                epsilon = tolerance_deg
            );
            assert_eq!(got.attenuation, Decibel(0.0));
            assert_abs_diff_eq!(got.bending_rad, 0.0, epsilon = 1e-13);
            assert_eq!(got.excess_path_length_m, 0.0);
            if lower_m == upper_m {
                let psi = 2.0 * (d / (2.0 * r_1)).asin();
                assert_abs_diff_eq!(
                    got.apparent_elevation_deg,
                    -(psi / 2.0).to_degrees(),
                    epsilon = tolerance_deg
                );
            }
            if upper_m <= 50_000.0 {
                let pair =
                    EndpointPair::new(&vacuum, lower_m / 1_000.0, upper_m / 1_000.0).unwrap();
                let unit = pair.totals(got.apparent_elevation_deg, |_| 1.0).unwrap();
                assert_abs_diff_eq!(unit.attenuation_db, d, epsilon = 2.0 * ONE_MM_KM);
            }
        }
        for lower_m in [0.0, 5_000.0] {
            let r_1 = PRINTED_R_E_KM + lower_m / 1_000.0;
            let r_2 = PRINTED_R_E_KM + 20.0;
            let grazing = |r: f64| (r * r - PRINTED_R_E_KM * PRINTED_R_E_KM).sqrt();
            let horizon_m = 1_000.0 * (grazing(r_1) + grazing(r_2));
            let at = |range_m| atmosphere.between(f, lower_m, 20_000.0, range_m);
            assert!(at(horizon_m * (1.0 - 1e-7)).is_some(), "from {lower_m} m");
            assert_eq!(at(horizon_m * (1.0 + 1e-7)), None, "from {lower_m} m");
        }
    }

    /// `between` and `one_way_loss` with the endpoints swapped give the same
    /// result, bit for bit: a climb from near the surface, a longer one from
    /// 2 km, a level path at 10 km, a vertical path, one from below sea
    /// level (−30 m, which counts as 0 m and so equals the path from 0 m),
    /// two endpoints above the top, and a geostationary satellite.
    ///
    /// **Why:** P.676-13 § 2.2.3 states that a descending path has the
    /// attenuation of the reciprocal ascending one; this crate makes that
    /// exact by always tracing from the lower endpoint.  A solver that traced
    /// from the first argument returns `None` (a lower altitude above the
    /// upper one) or a different ray; a clamp that took the magnitude of
    /// −30 m, in place of 0 m, breaks the last equality.
    #[test]
    fn swapping_the_endpoints_gives_the_same_result() {
        let atmosphere = LayeredAtmosphere::default();
        let f = freq(40.0);
        let conditions = AtmosphericConditions::default();
        for (a_m, b_m, range_m) in [
            (50.0, 9_000.0, 120_000.0),
            (2_000.0, 11_000.0, 300_000.0),
            (10_000.0, 10_000.0, 250_000.0),
            (0.0, 10_000.0, 10_000.0),
            (-30.0, 3_000.0, 40_000.0),
            (150_000.0, 400_000.0, 600_000.0),
            (5_000.0, 35_786_000.0, 36_000_000.0),
        ] {
            let forward = atmosphere.between(f, a_m, b_m, range_m);
            assert!(forward.is_some(), "{a_m}–{b_m} m over {range_m} m");
            assert_eq!(forward, atmosphere.between(f, b_m, a_m, range_m));
            assert_eq!(
                atmosphere.one_way_loss(f, a_m, b_m, range_m, &conditions),
                atmosphere.one_way_loss(f, b_m, a_m, range_m, &conditions)
            );
        }
        assert_eq!(
            atmosphere.between(f, -30.0, 3_000.0, 40_000.0),
            atmosphere.between(f, 0.0, 3_000.0, 40_000.0)
        );
    }

    /// A range equal to the height difference (0 to 10 km, 2 to 400 km, 0 m
    /// to a geostationary height, and 150 to 400 km above the top) gives the
    /// zenith path: an elevation of exactly 90°, no bending, no central
    /// angle, and the integral at 90° bit for bit, which is `slant_path` at
    /// 90°, and whose attenuation and excess length are within 2 × 10⁻⁵ of
    /// the layer sum's at 90°, `slant_path_layer_sum` (measured: at most
    /// 8.2 × 10⁻⁶).  0.5 mm shorter it is the same path; 2 mm shorter it is
    /// `None`; 0.5 mm and 1 m longer it leans, by less than 1°, with a central
    /// angle above 0.
    ///
    /// **Why:** the vertical chord gives ψ* = 0, whose ray is the zenith
    /// one: the result must be the integral at 90° exactly, with no bending
    /// and no central angle (a zenith angle whose cosine is not exactly 0
    /// leaves both), and a final run on another method fails the
    /// comparison.  A caller's positions can put the range a hair below the
    /// height difference, which the 1 mm tolerance absorbs; without it that
    /// path is `None`, and without a bound on it an impossible chord would
    /// pass as vertical.  A range above the height difference is a steep
    /// path, not the vertical one: a tolerance applied on that side too
    /// would give exactly 90° and no central angle 0.5 mm above it, where
    /// the far end is about 3 m off the zenith line on the 10 km path and
    /// about 490 m at a geostationary height.
    #[test]
    fn a_vertical_range_gives_the_zenith_path() {
        let atmosphere = LayeredAtmosphere::default();
        let f = freq(60.0);
        for (lower_m, upper_m) in [
            (0.0, 10_000.0),
            (2_000.0, 400_000.0),
            (0.0, 35_786_000.0),
            (150_000.0, 400_000.0),
        ] {
            let what = format!("{lower_m}–{upper_m} m");
            let dh = upper_m - lower_m;
            let zenith = atmosphere.between(f, lower_m, upper_m, dh).unwrap();
            assert_eq!(zenith.apparent_elevation_deg, 90.0, "{what}");
            assert_eq!((zenith.bending_rad, zenith.central_angle_rad), (0.0, 0.0));
            let (lower_km, upper_km) = (lower_m / 1_000.0, upper_m / 1_000.0);
            let integral = integrated_path(&global(), line_sums(60.0), lower_km, upper_km, 90.0)
                .map(|t| LayeredPathBreakdown::from_totals(t, 90.0));
            assert_eq!(Some(zenith), integral, "{what}");
            assert_eq!(
                atmosphere.slant_path(f, lower_m, upper_m, 90.0),
                integral,
                "{what}"
            );
            let layered = atmosphere
                .slant_path_layer_sum(f, lower_m, upper_m, 90.0)
                .unwrap();
            assert_relative_eq!(
                zenith.attenuation.value(),
                layered.attenuation.value(),
                max_relative = 2e-5,
                epsilon = 1e-300
            );
            assert_relative_eq!(
                zenith.excess_path_length_m,
                layered.excess_path_length_m,
                max_relative = 2e-5,
                epsilon = 1e-300
            );
            assert_eq!(
                atmosphere.between(f, lower_m, upper_m, dh - 0.000_5),
                Some(zenith)
            );
            assert_eq!(atmosphere.between(f, lower_m, upper_m, dh - 0.002), None);
            for longer_m in [0.000_5, 1.0] {
                let leaning = atmosphere
                    .between(f, lower_m, upper_m, dh + longer_m)
                    .unwrap();
                assert!(
                    (89.0..90.0).contains(&leaning.apparent_elevation_deg),
                    "{what}, {longer_m} m longer"
                );
                assert!(
                    leaning.central_angle_rad > 0.0,
                    "{what}, {longer_m} m longer"
                );
            }
        }
    }

    /// Two endpoints at the same height, 10 km and 250 km apart and 2 km and
    /// 150 km apart, at 30 GHz: the solved elevation is negative, and the
    /// result is twice the leg from the grazing height at 0° up to that
    /// height, in attenuation, bending, excess length and central angle, to
    /// 10⁻¹³ of their value.
    ///
    /// **Why:** a level path is § 2.2.2 with Path 1 and Path 2 the same leg,
    /// the case two aircraft at one flight level give.  A solver that stayed
    /// at 0° or above would find no ray, since a climb to the same height is
    /// empty (the flat chord of `ClearAirAtmosphere` would call the path
    /// horizontal), and one that traced a single leg would give half of each
    /// total.
    #[test]
    fn a_level_path_dips_symmetrically() {
        let atmosphere = LayeredAtmosphere::default();
        let profile = global();
        for (height_m, range_m) in [(10_000.0, 250_000.0), (2_000.0, 150_000.0)] {
            let level = atmosphere
                .between(freq(30.0), height_m, height_m, range_m)
                .unwrap();
            assert!(level.apparent_elevation_deg < 0.0);
            let h_km = height_m / 1_000.0;
            let h_g = grazing_height_km(&profile, h_km, level.apparent_elevation_deg).unwrap();
            let leg = integrated_path(&profile, line_sums(30.0), h_g, h_km, 0.0).unwrap();
            let twice = leg.plus(leg);
            assert_relative_eq!(
                level.attenuation.value(),
                twice.attenuation_db,
                max_relative = 1e-13
            );
            assert_relative_eq!(level.bending_rad, twice.bending_rad, max_relative = 1e-13);
            assert_relative_eq!(
                level.excess_path_length_m,
                twice.excess_path_length_km * 1_000.0,
                max_relative = 1e-13
            );
            assert_relative_eq!(
                level.central_angle_rad,
                twice.central_angle_rad,
                max_relative = 1e-13
            );
        }
    }

    /// The radio horizon.  From the surface to 100 m at 10 GHz, the largest
    /// range with a ray is that of the ray that leaves at 0°: 10⁻⁶ of it
    /// shorter gives `Some`, 10⁻⁶ longer `None`, also at 0.5 GHz below the
    /// floor.  Between two endpoints at 1 km it is that of the lowest ray,
    /// whose grazing height is the surface (within 1 mm).  Both horizons
    /// lie within 5 % of the straight-line horizon over an Earth of radius
    /// (4/3)·R_E, √(2kR_E h_1) + √(2kR_E h_2) (measured: 3.7 % and 2.9 %
    /// beyond it; a sanity bound, not a figure of P.676-13).  Two endpoints
    /// at sea level have no ray at any range, and a range longer than the
    /// two radii together is `None`.  From the surface to a geostationary
    /// height, the horizon is taken to the solver's 1 mm at the far end: a
    /// range whose central angle is 0.5 mm (along the sphere through the
    /// satellite) beyond that of the ray at 0° gives that ray, and one 3 mm
    /// beyond gives `None`.
    ///
    /// **Why:** beyond the horizon no ray joins the endpoints, which this
    /// crate treats as `None` (never 0 dB, never a flat-chord value).  A
    /// search that stopped at 0° from a raised endpoint finds no ray at all
    /// between two endpoints at the same height; a lowest elevation that
    /// did not reach down to the surface puts the horizon short; a floor
    /// that returned 0 dB before the geometry turns the path beyond
    /// the horizon into 0 dB at 0.5 GHz; and a horizon on the straight
    /// line without refraction would sit about 13 % short of the 4/3-Earth
    /// value.  A tolerance measured at the lower endpoint's radius instead
    /// of the upper one is 6.6 times looser at a geostationary height, and
    /// takes the range 3 mm beyond the horizon as reached.
    #[test]
    fn the_radio_horizon_bounds_the_range() {
        let atmosphere = LayeredAtmosphere::default();
        let f = freq(10.0);
        let four_thirds_m = |h1_m: f64, h2_m: f64| {
            let k_r = 4.0 / 3.0 * PRINTED_R_E_KM * 1_000.0;
            (2.0 * k_r * h1_m).sqrt() + (2.0 * k_r * h2_m).sqrt()
        };

        let level_ray = atmosphere.slant_path(f, 0.0, 100.0, 0.0).unwrap();
        let horizon_m = chord_m(0.0, 100.0, level_ray.central_angle_rad);
        assert_relative_eq!(horizon_m, four_thirds_m(0.0, 100.0), max_relative = 0.05);
        assert!(
            atmosphere
                .between(f, 0.0, 100.0, horizon_m * (1.0 - 1e-6))
                .is_some()
        );
        for f_ghz in [10.0, 0.5] {
            let beyond = atmosphere.between(freq(f_ghz), 0.0, 100.0, horizon_m * (1.0 + 1e-6));
            assert_eq!(beyond, None, "{f_ghz} GHz");
        }

        let profile = global();
        let pair = EndpointPair::new(&profile, 1.0, 1.0).unwrap();
        let (lowest, psi_max) = pair.lowest_dip().unwrap();
        let h_g = grazing_height_km(&profile, 1.0, lowest).unwrap();
        assert!(lowest < 0.0 && h_g < ONE_MM_KM, "{lowest}°, {h_g} km");
        let horizon_m = chord_m(1_000.0, 1_000.0, psi_max);
        assert_relative_eq!(
            horizon_m,
            four_thirds_m(1_000.0, 1_000.0),
            max_relative = 0.05
        );
        let at = |range_m| atmosphere.between(f, 1_000.0, 1_000.0, range_m);
        assert!(at(horizon_m * (1.0 - 1e-6)).is_some());
        assert_eq!(at(horizon_m * (1.0 + 1e-6)), None);

        for range_m in [1.0, 1_000.0, 20_000.0] {
            assert_eq!(atmosphere.between(f, 0.0, 0.0, range_m), None);
        }

        let geo_m = 35_786_000.0;
        let level_ray = atmosphere.slant_path(f, 0.0, geo_m, 0.0).unwrap();
        let r_geo_km = PRINTED_R_E_KM + geo_m / 1_000.0;
        let beyond = |far_end_mm: f64| {
            let psi = level_ray.central_angle_rad + far_end_mm * 1e-6 / r_geo_km;
            atmosphere.between(f, 0.0, geo_m, chord_m(0.0, geo_m, psi))
        };
        assert_eq!(beyond(0.5).map(|b| b.apparent_elevation_deg), Some(0.0));
        assert_eq!(beyond(3.0), None);
        assert_eq!(atmosphere.between(f, 0.0, 0.0, 13_000_000.0), None);
        assert_eq!(
            atmosphere.between(f, 2e7, 2e7, 2.0 * (PRINTED_R_E_KM * 1_000.0 + 2e7) + 1.0),
            None
        );
    }

    /// From 5 km to 10 km at 22.235 GHz, where the grazing height of the
    /// dipping ray crosses the eq. 15 boundary h_623 (4.992 km), found here
    /// by bisection on the elevation to the resolution of `f64`: the central
    /// angles on the two sides of the crossing differ by less than 1 µm at
    /// the far end, and the attenuations by less than 10⁻¹² of their value;
    /// and the ranges of the rays at 21 elevations spread over 10⁻³° either
    /// side of the crossing all give a ray within 1 mm of the endpoint.
    ///
    /// **Why:** a layer sum of § 2.2.2, rebuilt from h_G by eqs. 16a–16d,
    /// steps here: its far end moves by more than 10 m where h_G crosses a
    /// boundary, and the ranges inside the step have no ray.  The integral's
    /// panel edges are fixed heights, among which the eq. 15 boundaries are
    /// not, so nothing changes at the crossing; panels that followed the
    /// grazing height's layer index would step like the layer sum.
    #[test]
    fn the_dipping_branch_has_no_step_where_the_grazing_height_crosses_a_boundary() {
        let profile = global();
        let atmosphere = LayeredAtmosphere::default();
        let f = freq(22.235);
        let (lower_km, upper_km) = (5.0, 10.0);
        let pair = EndpointPair::new(&profile, lower_km, upper_km).unwrap();
        let index = |elevation: f64| {
            continuous_layer_index(grazing_height_km(&profile, lower_km, elevation).unwrap())
                .floor()
        };
        let (mut above, mut below) = (-0.01, -0.2);
        assert_eq!((index(above), index(below)), (623.0, 622.0));
        loop {
            let mid = above + (below - above) / 2.0;
            if mid == above || mid == below {
                break;
            }
            if index(mid) == 623.0 {
                above = mid;
            } else {
                below = mid;
            }
        }
        let gamma = line_sums(22.235);
        let (at_above, at_below) = (
            pair.totals(above, gamma).unwrap(),
            pair.totals(below, line_sums(22.235)).unwrap(),
        );
        let far_end_km = (at_below.central_angle_rad - at_above.central_angle_rad).abs()
            * (PRINTED_R_E_KM + upper_km);
        assert!(far_end_km < 1e-9, "{far_end_km:e} km");
        assert_relative_eq!(
            at_above.attenuation_db,
            at_below.attenuation_db,
            max_relative = 1e-12
        );
        for k in -10..=10 {
            let elevation = above + 1e-4 * f64::from(k);
            let psi = pair.central_angle(elevation).unwrap();
            let range_m = chord_m(5_000.0, 10_000.0, psi);
            let solved = atmosphere
                .between(f, 5_000.0, 10_000.0, range_m)
                .unwrap_or_else(|| panic!("{elevation}°, {range_m} m"));
            let miss_km = (solved.central_angle_rad - psi).abs() * (PRINTED_R_E_KM + upper_km);
            assert!(miss_km <= 1.001 * ONE_MM_KM, "{elevation}°: {miss_km:e} km");
        }
    }

    /// Through `Duct`, a profile with a surface duct, from the surface to
    /// 10 km at 20 GHz: the lowest elevation that has a ray (found by the
    /// solver's bisection, since 0° is ducted) is between 0.1° and 5°, and
    /// an elevation 10⁻³ of it lower has none; the ray of the integral at 3°
    /// round-trips through `between` to 10⁻⁶°.  Toward that edge the rays
    /// pass the duct's least n·r ever closer to level and reach ever
    /// farther: from 2¹⁰ to 2³⁹ units in the last place above the lowest
    /// elevation, each doubling of the distance takes 8 to 11 km off the
    /// range (9.3 km in this crate's measurement), and the lowest ray
    /// reaches beyond 800 km.  The range that the ray 2³⁹ units above the
    /// edge reaches round-trips through `between` to 1 mm; next to the edge,
    /// where neighbouring `f64` elevations reach ranges kilometres apart, a
    /// range between the reach of the rays 1 and 2 units above the edge
    /// gives `None`, and so does a range 10⁻⁶ beyond the lowest ray's.
    ///
    /// **Why:** § 2.2.1 says a ducted ray has no solution of eqs. 19b and
    /// 19c; in the integral G = n·r − c falls to 0 above the start, and a
    /// path that only a ducted ray would join is `None`, this crate's
    /// choice.  A lowest elevation fixed at 0° from the surface would fail
    /// the whole search in the duct instead of the paths that need a ducted
    /// ray; a duct check that let G ≤ 0 through would join the endpoints
    /// with a ray that does not exist.  A fixed quadrature rule on the panel
    /// through the least n·r does not resolve the rays that pass it nearly
    /// level: 8 points on panels of 6 km bound their reach near 520 km, with
    /// ranges that grow by some 14 km over the last 2³⁹ units, and join
    /// endpoints the method's rays do not reach; a solver that took the
    /// nearest `f64` ray next to the edge would return a ray kilometres off.
    #[test]
    fn a_ducted_profile_limits_the_rays() {
        let f = freq(20.0);
        let duct = LayeredAtmosphere::new(Duct);
        let pair = EndpointPair::new(&Duct, 0.0, 10.0).unwrap();
        let (lowest, psi_max) = pair.lowest_climb().unwrap();
        assert!((0.1..5.0).contains(&lowest), "{lowest}°");
        assert_eq!(pair.central_angle(lowest * 0.999), None);

        let traced = integrated_path(&Duct, line_sums(20.0), 0.0, 10.0, 3.0).unwrap();
        let solved = duct
            .between(
                f,
                0.0,
                10_000.0,
                chord_m(0.0, 10_000.0, traced.central_angle_rad),
            )
            .unwrap();
        assert_abs_diff_eq!(solved.apparent_elevation_deg, 3.0, epsilon = 1e-6);

        // `f64::next_up` needs Rust 1.86: the elevation `units` above.
        let above = |units: u64| f64::from_bits(lowest.to_bits() + units);
        let reach_m =
            |elevation: f64| chord_m(0.0, 10_000.0, pair.central_angle(elevation).unwrap());
        let reach_of_lowest_m = chord_m(0.0, 10_000.0, psi_max);
        assert!(reach_of_lowest_m > 800e3, "{reach_of_lowest_m} m");
        for j in 10..39 {
            let shorter_km = (reach_m(above(1 << j)) - reach_m(above(1 << (j + 1)))) / 1e3;
            assert!((8.0..11.0).contains(&shorter_km), "2^{j}: {shorter_km} km");
        }
        let far_m = reach_m(above(1 << 39));
        let found = duct.between(f, 0.0, 10_000.0, far_m).unwrap();
        assert_abs_diff_eq!(
            chord_m(0.0, 10_000.0, found.central_angle_rad),
            far_m,
            epsilon = 1e-3
        );
        let between_m = 0.5 * (reach_m(above(1)) + reach_m(above(2)));
        assert_eq!(duct.between(f, 0.0, 10_000.0, between_m), None);
        assert_eq!(
            duct.between(f, 0.0, 10_000.0, reach_of_lowest_m * (1.0 + 1e-6)),
            None
        );
    }

    /// From 3 km at −0.8° to 5 km through `ElevatedDuct`: eq. 20 has three
    /// roots below 3 km, where n·r minus its right-hand side changes sign
    /// between 1.5 and 1.9 km, between 1.9 km and the duct's minimum near
    /// 2.04 km, and between that minimum and 2.5 km.  The grazing height is
    /// the highest root, above the duct (between 2.1 and 2.5 km), where
    /// eq. 20 holds to 10⁻⁹ km, and `slant_path` at 20 GHz is the sum of the
    /// two legs from there at 0°, to 10⁻¹³.  In the global reference
    /// atmosphere, where n·r rises with height, the grazing height from 5, 12
    /// and 20 km at −0.3°, −1° and −4° agrees with a plain bisection of
    /// eq. 20 on [0, h_1], as printed, to 10⁻⁹ km, and is `None` where
    /// n(0)·R_E is above the right-hand side (from 5 km at −4°).
    ///
    /// **Why:** in § 2.2.2 the height decreases from the station to the
    /// grazing height, so the ray turns at the first root going down.  A
    /// bisection over the whole of [0, h_1] converges on whichever sign
    /// change its trial heights land in, here the lowest root, below the
    /// duct, from which both legs are ducted, so that the path is `None`.
    /// Where eq. 20 has one root, the search in the difference form must
    /// find the same root as eq. 20 as printed; a sign slip in the
    /// difference form, or a depth measured from the wrong endpoint, would
    /// move it by far more.
    #[test]
    fn grazing_height_is_the_first_root_below_the_endpoint() {
        let (h1_km, elevation) = (3.0, -0.8);
        let (_, cos_phi) = sin_cos_deg(elevation);
        let n_r = |p: &dyn VerticalProfile, h: f64| {
            let point = p.at(h).unwrap();
            let e = point.vapour_pressure_hpa();
            refractive_index(point.pressure_hpa - e, e, point.temperature_k) * (EARTH_RADIUS_KM + h)
        };
        let invariant = n_r(&ElevatedDuct, h1_km) * cos_phi;
        let excess = |h: f64| n_r(&ElevatedDuct, h) - invariant;
        let duct_minimum = (2_000..2_100)
            .map(|m| f64::from(m) / 1_000.0)
            .min_by(|a, b| excess(*a).total_cmp(&excess(*b)))
            .unwrap();
        assert!(excess(1.5) < 0.0 && excess(1.9) > 0.0, "the lowest root");
        assert!(
            excess(duct_minimum) < 0.0 && excess(2.5) > 0.0,
            "{duct_minimum} km"
        );
        let h_g = grazing_height_km(&ElevatedDuct, h1_km, elevation).unwrap();
        assert!((2.1..2.5).contains(&h_g), "{h_g} km");
        assert_abs_diff_eq!(excess(h_g), 0.0, epsilon = 1e-9);

        let f_ghz = 20.0;
        let whole = LayeredAtmosphere::new(ElevatedDuct)
            .slant_path(freq(f_ghz), 3_000.0, 5_000.0, elevation)
            .expect("the ray turns above the duct");
        let leg =
            |upper| integrated_path(&ElevatedDuct, line_sums(f_ghz), h_g, upper, 0.0).unwrap();
        let sum = leg(h1_km).plus(leg(5.0));
        assert_relative_eq!(
            whole.attenuation.value(),
            sum.attenuation_db,
            max_relative = 1e-13
        );
        assert_relative_eq!(
            whole.central_angle_rad,
            sum.central_angle_rad,
            max_relative = 1e-13
        );

        let profile = global();
        for h1_km in [5.0, 12.0, 20.0] {
            for elevation in [-0.3, -1.0, -4.0] {
                let (_, cos_phi) = sin_cos_deg(elevation);
                let invariant = n_r(&profile, h1_km) * cos_phi;
                // `None` where the ray reaches the surface first.
                let plain = (n_r(&profile, 0.0) < invariant).then(|| {
                    let (mut below, mut above) = (0.0, h1_km);
                    while above - below > 1e-12 {
                        let mid = below + (above - below) / 2.0;
                        if mid <= below || mid >= above {
                            break;
                        }
                        if n_r(&profile, mid) > invariant {
                            above = mid;
                        } else {
                            below = mid;
                        }
                    }
                    above
                });
                let what = format!("{h1_km} km at {elevation}°");
                match (grazing_height_km(&profile, h1_km, elevation), plain) {
                    (Some(got), Some(plain)) => {
                        assert_abs_diff_eq!(got, plain, epsilon = 1e-9);
                    }
                    (got, plain) => assert_eq!(got, plain, "{what}"),
                }
            }
        }
    }

    /// From 1.9 km, just below the duct of `ElevatedDuct`, to 5 km at
    /// 20 GHz: the rays at 0° and ±0.3° are ducted.  Each climbing ray of
    /// the integral (0.55°, 0.6°, 1°, 2°) round-trips through `between`: its
    /// range gives back its elevation, to the angle that 2 mm subtends over
    /// the range, and the integral there bit for bit.  For the dipping rays
    /// (−0.6° to −1.2°) from there, and for rays from 3 km, above the duct,
    /// to 5 km (1° to −1.2°), `between` returns `None` or a ray whose central
    /// angle is within 1 mm of the range's along the sphere through the upper
    /// endpoint, with the integral at its own elevation bit for bit; from
    /// 3 km, the rays from 0.3° down to −0.8°, which level off above the
    /// duct, all give `Some`.
    ///
    /// **Why:** the climbing rays of any profile form one run of elevations
    /// up to 90°, over which ψ falls: every range they reach must be solved.
    /// A search that stopped at its first ducted trial ray, as one that
    /// began at the first guess over a 4/3 Earth (about 0.24° for the 0.6°
    /// ray's range), returns `None` there.  With a duct, ψ of the dipping
    /// rays can rise with the elevation and more than one ray can reach the
    /// far endpoint; this crate does not search them all, but a `Some` must
    /// still be a ray of the method that reaches the endpoint: a solver that
    /// returned its last trial, or the nearest ray, fails the 1 mm.
    #[test]
    fn a_duct_above_the_lower_endpoint_leaves_the_climbing_rays_solvable() {
        let atmosphere = LayeredAtmosphere::new(ElevatedDuct);
        let f = freq(20.0);
        for elevation in [0.0, 0.3, -0.3] {
            assert_eq!(atmosphere.slant_path(f, 1_900.0, 5_000.0, elevation), None);
        }
        let integral = |lower_m: f64, elevation: f64| {
            integrated_path(
                &ElevatedDuct,
                line_sums(20.0),
                lower_m / 1_000.0,
                5.0,
                elevation,
            )
            .map(|t| LayeredPathBreakdown::from_totals(t, elevation))
        };
        let traced = |lower_m: f64, elevation: f64| {
            let traced = integral(lower_m, elevation)
                .unwrap_or_else(|| panic!("{lower_m} m at {elevation}°"));
            let range_m = chord_m(lower_m, 5_000.0, traced.central_angle_rad);
            (
                traced,
                range_m,
                atmosphere.between(f, lower_m, 5_000.0, range_m),
            )
        };
        for elevation in [0.55, 0.6, 1.0, 2.0] {
            let (_, range_m, solved) = traced(1_900.0, elevation);
            let solved = solved.unwrap_or_else(|| panic!("{elevation}°"));
            let tolerance_deg = (2.0 * ONE_MM_KM / (range_m / 1_000.0)).to_degrees();
            assert_abs_diff_eq!(
                solved.apparent_elevation_deg,
                elevation,
                epsilon = tolerance_deg
            );
            assert_eq!(
                Some(solved),
                integral(1_900.0, solved.apparent_elevation_deg)
            );
        }
        let cases = [-0.6, -0.8, -1.0, -1.2]
            .map(|e| (1_900.0, e))
            .into_iter()
            .chain([1.0, 0.3, 0.0, -0.2, -0.4, -0.6, -0.8, -1.0, -1.2].map(|e| (3_000.0, e)));
        for (lower_m, elevation) in cases {
            let what = format!("{lower_m} m at {elevation}°");
            let (traced, _, solved) = traced(lower_m, elevation);
            if lower_m == 3_000.0 && (-0.8..=0.3).contains(&elevation) {
                assert!(solved.is_some(), "{what}");
            }
            let Some(solved) = solved else { continue };
            let miss_km = (solved.central_angle_rad - traced.central_angle_rad).abs()
                * (PRINTED_R_E_KM + 5.0);
            assert!(miss_km <= 1.001 * ONE_MM_KM, "{what}: {miss_km:e} km");
            assert_eq!(
                Some(solved),
                integral(lower_m, solved.apparent_elevation_deg),
                "{what}"
            );
        }
    }

    /// Solving for the elevation of rays traced by `slant_path` at
    /// 22.235 GHz (from the surface at 0.5° to 3 km, at 30° to the top and
    /// at 10° to a geostationary height; from 1.5 to 7 km at −0.3° and 2°,
    /// from 5 to 10 km at −1°, and level at 10 km at −1°) takes at most 12
    /// traces of ψ, the first guesses and the ends of the brackets included
    /// (measured: 5 to 8).
    ///
    /// **Why:** once the first guesses bracket the root, Brent's method
    /// converges within a few more traces, which the docs quote.  A solver
    /// reduced to bisection needs 22 to 34 traces on these paths (this
    /// crate's measurement), and each trace integrates every panel of the
    /// ray.
    #[test]
    fn the_solver_needs_few_traces() {
        let atmosphere = LayeredAtmosphere::default();
        let profile = global();
        let f = freq(22.235);
        for (lower_m, upper_m, elevation) in [
            (0.0, 3_000.0, 0.5),
            (0.0, 100_000.0, 30.0),
            (0.0, 35_786_000.0, 10.0),
            (1_500.0, 7_000.0, -0.3),
            (1_500.0, 7_000.0, 2.0),
            (5_000.0, 10_000.0, -1.0),
            (10_000.0, 10_000.0, -1.0),
        ] {
            let what = format!("{lower_m}–{upper_m} m at {elevation}°");
            let traced = atmosphere
                .slant_path(f, lower_m, upper_m, elevation)
                .unwrap();
            let (lower_km, upper_km) = (lower_m / 1_000.0, upper_m / 1_000.0);
            let range_km = chord_m(lower_m, upper_m, traced.central_angle_rad) / 1_000.0;
            let psi = chord_central_angle(lower_km, upper_km, range_km).unwrap();
            let pair = EndpointPair::new(&profile, lower_km, upper_km).unwrap();
            assert!(pair.elevation_for(psi).is_some(), "{what}");
            let traces = pair.traces.get();
            assert!((1..=12).contains(&traces), "{what}: {traces} traces");
        }
    }

    /// Two endpoints at or above the top of the profile (200 to 300 km over
    /// 150 km, level at 500 km over 1 000 km, 100 to 400 km over 1 000 km,
    /// the lower one at the top, and 200 to 400 km over 2 000 km): 0 dB, no
    /// bending, no excess length, the straight line's elevation,
    /// sin φ = (r_2² − r_1² − d²)/(2 r_1 d), to 10⁻⁹°, and its central angle
    /// to 10⁻¹² rad.  The level line at 500 km dips (−ψ/2), and
    /// `slant_path` at that elevation is the same line, 0 dB with the same
    /// central angle to 10⁻¹² rad; the one from 200 to 400 km dips too, and
    /// its lowest point, r_1 cos φ, is about 190 km up.  A line that dips
    /// below the top gives `None`: at 150 km over 3 000 km, at the top itself
    /// over 100 km, and from 110 to 400 km over 3 000 km, whose lowest point
    /// is about 50 km up.  Two endpoints at
    /// 10²⁰⁰ m, 10¹⁹⁹ m apart, give `None` too: both products of the law of
    /// cosines overflow, to ∞/∞.
    ///
    /// **Why:** above the top n = 1 and nothing is absorbed, so the path is
    /// the straight line, but it must not cut through the atmosphere.  A
    /// `slant_path` that refused every dip from above the top would not give
    /// back the level pair's line; a `between` that ignored the dip would
    /// give 0 dB for a line that crosses the atmosphere, and one that tested
    /// the endpoints only would take the pair at the top as clear.  The lowest point of the
    /// line lies r_1 cos φ from the centre: one taken at the upper radius,
    /// r_2 cos φ, is about 290 km higher from 110 km and passes that line.
    /// A bound on sin²(ψ/2) written as `> 1` lets the NaN of the overflowed
    /// quotient through, as 0 dB with a NaN elevation and central angle.
    #[test]
    fn endpoints_above_the_top_are_joined_by_a_straight_line() {
        let atmosphere = LayeredAtmosphere::default();
        let f = freq(60.0);
        for (lower_m, upper_m, range_m) in [
            (200_000.0, 300_000.0, 150_000.0),
            (500_000.0, 500_000.0, 1_000_000.0),
            (100_000.0, 400_000.0, 1_000_000.0),
            (200_000.0, 400_000.0, 2_000_000.0),
        ] {
            let what = format!("{lower_m}–{upper_m} m over {range_m} m");
            let got = atmosphere.between(f, lower_m, upper_m, range_m).unwrap();
            assert_eq!(got.attenuation, Decibel(0.0), "{what}");
            assert_eq!((got.bending_rad, got.excess_path_length_m), (0.0, 0.0));
            let r_1 = PRINTED_R_E_KM + lower_m / 1_000.0;
            let r_2 = PRINTED_R_E_KM + upper_m / 1_000.0;
            let d = range_m / 1_000.0;
            let straight = ((r_2 * r_2 - r_1 * r_1 - d * d) / (2.0 * r_1 * d))
                .asin()
                .to_degrees();
            assert_abs_diff_eq!(got.apparent_elevation_deg, straight, epsilon = 1e-9);
            let psi = ((r_1 * r_1 + r_2 * r_2 - d * d) / (2.0 * r_1 * r_2)).acos();
            assert_abs_diff_eq!(got.central_angle_rad, psi, epsilon = 1e-12);
            if lower_m == upper_m {
                assert_abs_diff_eq!(
                    got.apparent_elevation_deg,
                    -(psi / 2.0).to_degrees(),
                    epsilon = 1e-9
                );
                // `slant_path` at that elevation is the same straight line.
                let traced = atmosphere
                    .slant_path(f, lower_m, upper_m, got.apparent_elevation_deg)
                    .unwrap();
                assert_eq!(traced.attenuation, Decibel(0.0));
                assert_abs_diff_eq!(traced.central_angle_rad, psi, epsilon = 1e-12);
            }
            if lower_m == 200_000.0 && upper_m == 400_000.0 {
                let lowest_km = r_1 * got.apparent_elevation_deg.to_radians().cos();
                assert!(got.apparent_elevation_deg < 0.0, "{what}");
                assert!(lowest_km > PRINTED_R_E_KM + 180.0, "{what}: {lowest_km} km");
            }
        }
        assert_eq!(
            atmosphere.between(f, 150_000.0, 150_000.0, 3_000_000.0),
            None
        );
        assert_eq!(
            atmosphere.between(f, 110_000.0, 400_000.0, 3_000_000.0),
            None
        );
        assert_eq!(atmosphere.between(f, 100_000.0, 100_000.0, 100_000.0), None);
        assert_eq!(atmosphere.between(f, 1e200, 1e200, 1e199), None);
    }

    /// A station at sea level and a geostationary satellite (35 786 km) at
    /// free-space elevations of 1°, 5°, 10° and 30°, the range from the
    /// straight line: the solved apparent elevation exceeds the free-space
    /// one by an angle between 0.99 and 1 times the ray's bending, and of a
    /// plausible size (0.2°–0.6° at 1°, 0.1°–0.25° at 5°, 0.05°–0.15° at 10°
    /// and 0.01°–0.05° at 30°: sanity bounds, not ITU figures).
    ///
    /// **Why:** the ray bends toward the Earth, so it must leave above the
    /// straight line to the satellite.  For an endpoint this far the angle
    /// between the ray's first direction and the straight line is the bending
    /// seen from beyond the atmosphere, (1/d)∫b ds, just under the total
    /// bending B.  A solver that returned the free-space elevation, a bending
    /// of the wrong sign, or one taken from the flat chord fails the relation
    /// or the bounds.
    #[test]
    fn a_geostationary_satellite_appears_above_its_free_space_elevation() {
        let atmosphere = LayeredAtmosphere::default();
        let f = freq(20.0);
        let (r_1, r_2) = (PRINTED_R_E_KM, PRINTED_R_E_KM + 35_786.0);
        for (free_space_deg, low, high) in [
            (1.0, 0.2, 0.6),
            (5.0, 0.1, 0.25),
            (10.0, 0.05, 0.15),
            (30.0, 0.01, 0.05),
        ] {
            let range_m = 1_000.0 * chord_km(r_1, r_2, free_space_deg);
            let solved = atmosphere.between(f, 0.0, 35_786_000.0, range_m).unwrap();
            let refraction_deg = solved.apparent_elevation_deg - free_space_deg;
            let bending_deg = solved.bending_rad.to_degrees();
            let what = format!("{free_space_deg}°: {refraction_deg}°, bending {bending_deg}°");
            assert!(
                refraction_deg > 0.99 * bending_deg && refraction_deg <= bending_deg * (1.0 + 1e-9),
                "{what}"
            );
            assert!((low..high).contains(&refraction_deg), "{what}");
        }
    }

    /// `one_way_loss` equals the attenuation of `between`, `None` included,
    /// on a climb, a level path, a satellite path and one below the horizon,
    /// whatever the conditions: the default, and each field in turn NaN, +∞,
    /// −∞, −300, 0 and 5 000; also through `&dyn RfAtmosphereProvider`.
    ///
    /// **Why:** the profile replaces the conditions' temperature, pressure
    /// and humidity, and the rain rate is for `RainAtmosphere`.  A provider
    /// that scaled the profile by the surface pressure, or copied the guard
    /// of `ClearAirAtmosphere` that returns `None` for a non-finite field,
    /// would differ from `between`.
    #[test]
    fn one_way_loss_is_the_attenuation_of_between_and_reads_no_conditions() {
        let atmosphere = LayeredAtmosphere::default();
        let provider: &dyn RfAtmosphereProvider = &atmosphere;
        let default = AtmosphericConditions::default();
        let mut conditions = vec![default];
        for x in [
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            -300.0,
            0.0,
            5_000.0,
        ] {
            conditions.extend([
                AtmosphericConditions {
                    pressure_hpa: x,
                    ..default
                },
                AtmosphericConditions {
                    temperature_c: x,
                    ..default
                },
                AtmosphericConditions {
                    relative_humidity: x,
                    ..default
                },
                AtmosphericConditions {
                    rain_rate_mm_hr: x,
                    ..default
                },
            ]);
        }
        for (f_ghz, a_m, b_m, range_m) in [
            (22.235, 0.0, 3_000.0, 30_000.0),
            (60.0, 10_000.0, 10_000.0, 250_000.0),
            (28.0, 100.0, 35_786_000.0, 38_000_000.0),
            (10.0, 0.0, 0.0, 20_000.0),
        ] {
            let expected = atmosphere
                .between(freq(f_ghz), a_m, b_m, range_m)
                .map(|path| path.attenuation);
            assert_eq!(expected.is_some(), range_m != 20_000.0);
            for c in &conditions {
                assert_eq!(
                    provider.one_way_loss(freq(f_ghz), a_m, b_m, range_m, c),
                    expected,
                    "{c:?}"
                );
            }
        }
    }

    /// Each guard of `between` gives its outcome on both sides of its
    /// boundary (the calls are listed on `layered_guard_test_calls`), and
    /// `one_way_loss` gives the same.  Below 1 GHz the bending, the excess
    /// length, the elevation and the central angle are those of the 10 GHz
    /// path, bit for bit.
    ///
    /// **Why:** these are the documented guards and their order.  Without
    /// the range guard, or with `< 0` in place of `<= 0`, a range of 0 or −0
    /// between two endpoints at one height passes the chord as the vertical
    /// path and gives 0 dB, as does −0.5 mm, inside the chord's 1 mm; a
    /// range guard placed after the floor returns 0 dB for a zero range at
    /// 0.5 GHz.  An altitude that is NaN let through to the clamp becomes
    /// 0 m (`f64::max` ignores NaN) and gives a loss; a floor that returned
    /// 0 dB before the geometry gives 0 dB for a path below the horizon;
    /// `>= 1000` or `<= 1` in place of `> 1000` and `< 1` fails the exact
    /// boundaries; and a floor that skipped the solver changes the geometry.
    #[test]
    fn guards_of_between_are_exact() {
        use super::super::GuardOutcome;
        let atmosphere = LayeredAtmosphere::default();
        let conditions = AtmosphericConditions::default();
        for (f_ghz, a_m, b_m, range_m, outcome) in layered_guard_test_calls() {
            let got = atmosphere
                .between(freq(f_ghz), a_m, b_m, range_m)
                .map(|path| path.attenuation);
            let what = format!("{f_ghz:e} GHz, {a_m}–{b_m} m over {range_m} m: {outcome:?}");
            assert_eq!(
                atmosphere.one_way_loss(freq(f_ghz), a_m, b_m, range_m, &conditions),
                got,
                "{what}"
            );
            let expected = match outcome {
                GuardOutcome::NoModel => got.is_none(),
                GuardOutcome::Floor => got == Some(Decibel(0.0)),
                GuardOutcome::Evaluated => got.is_some_and(|loss| loss.0 > 0.0),
            };
            assert!(expected, "{what}, got {got:?}");
        }
        let at_10 = atmosphere
            .between(freq(10.0), 0.0, 1_000.0, 10_000.0)
            .unwrap();
        let floor = atmosphere
            .between(freq(0.5), 0.0, 1_000.0, 10_000.0)
            .unwrap();
        assert_eq!(
            (
                floor.bending_rad,
                floor.excess_path_length_m,
                floor.apparent_elevation_deg,
                floor.central_angle_rad
            ),
            (
                at_10.bending_rad,
                at_10.excess_path_length_m,
                at_10.apparent_elevation_deg,
                at_10.central_angle_rad
            )
        );
    }

    /// `RainAtmosphere` over `LayeredAtmosphere`, rain height 5 km,
    /// circular polarisation, 20 GHz: from 0 m to 3 km over 30 km in
    /// 25 mm/h, the loss is the layered attenuation plus the rain term that
    /// the same wrapper gives over `TransparentAtmosphere`, to 10⁻¹²; without
    /// rain it is the layered attenuation exactly, and so it is with rain
    /// for a path above the rain layer (6 to 8 km over 50 km); a path below
    /// the horizon is `None`, with rain falling.
    ///
    /// **Why:** the layered model is an `RfAtmosphereProvider` like any
    /// other, and the rain term must neither be lost, nor counted twice, nor
    /// turn the inner `None` into a loss.  The rain term keeps its own
    /// straight chord, which the comparison over `TransparentAtmosphere`
    /// pins: a wrapper that took the layered ray's geometry instead would
    /// differ.
    #[test]
    fn rain_wraps_the_layered_model() {
        use crate::atmosphere::TransparentAtmosphere;
        use crate::p838::RainAtmosphere;
        use crate::polarisation::Polarisation;

        fn rain_over<A>(inner: A) -> RainAtmosphere<A> {
            RainAtmosphere {
                inner,
                rain_height_km: 5.0,
                polarisation: Polarisation::RightCircular,
            }
        }
        let layered = LayeredAtmosphere::default();
        let wet = rain_over(layered);
        let rain_only = rain_over(TransparentAtmosphere);
        let f = freq(20.0);
        let dry = AtmosphericConditions::default();
        let rain = AtmosphericConditions {
            rain_rate_mm_hr: 25.0,
            ..dry
        };
        let gas = layered
            .one_way_loss(f, 0.0, 3_000.0, 30_000.0, &dry)
            .unwrap();
        let rain_db = rain_only
            .one_way_loss(f, 0.0, 3_000.0, 30_000.0, &rain)
            .unwrap();
        assert!(gas.value() > 0.0 && rain_db.value() > 1.0);
        assert_relative_eq!(
            wet.one_way_loss(f, 0.0, 3_000.0, 30_000.0, &rain)
                .unwrap()
                .value(),
            gas.value() + rain_db.value(),
            max_relative = 1e-12
        );
        assert_eq!(wet.one_way_loss(f, 0.0, 3_000.0, 30_000.0, &dry), Some(gas));
        assert_eq!(
            wet.one_way_loss(f, 6_000.0, 8_000.0, 50_000.0, &rain),
            layered.one_way_loss(f, 6_000.0, 8_000.0, 50_000.0, &rain)
        );
        assert_eq!(wet.one_way_loss(f, 0.0, 0.0, 20_000.0, &rain), None);
    }

    /// `Default` reads the global reference atmosphere, `new` the profile it
    /// is given, and `new` and `profile` are `const fn`.
    ///
    /// **Why:** P.676-13 § 2.2.1 allows any of six reference standard
    /// atmospheres when no local profile is at hand, and ITU-R P.835-7
    /// recommends 1 names its Annex 1 profile for when a single global
    /// profile is needed, which is why it is the default: a seasonal one
    /// would need a latitude and a season that `Default` does not have.  A
    /// `Default` that read a seasonal profile, or a `new` that dropped its
    /// argument, fails here.  `const` lets a caller keep the model in a
    /// constant; this stops compiling if `new` or `profile` loses it.
    #[test]
    fn default_reads_the_global_reference_atmosphere() {
        const GLOBAL: LayeredAtmosphere = LayeredAtmosphere::new(ReferenceAtmosphere::global());
        const PROFILE: &ReferenceAtmosphere = GLOBAL.profile();
        assert_eq!(*LayeredAtmosphere::default().profile(), global());
        assert_eq!(*PROFILE, global());
        let seasonal = ReferenceAtmosphere::seasonal(45.0, crate::p835::Season::Winter).unwrap();
        assert_eq!(*LayeredAtmosphere::new(seasonal).profile(), seasonal);
        let f = freq(22.235);
        assert_ne!(
            LayeredAtmosphere::new(seasonal).earth_space(f, 0.0, 30.0),
            GLOBAL.earth_space(f, 0.0, 30.0)
        );
    }

    // --- The integral of eq. 11 ---

    /// The composite rule with every panel four times as fine and the
    /// 16-point Gauss–Legendre rule: the reference that the standard rule is
    /// measured against.
    const REFERENCE: Quadrature = Quadrature {
        panel_km: 1.5,
        half_rule: &GAUSS_LEGENDRE_16,
        breakpoints: true,
    };

    /// The totals of `profile` from `lower_km` to `upper_km` at
    /// `elevation_deg` under the rule `quadrature`, with γ at `f_ghz`.
    fn integral_with(
        profile: &impl VerticalProfile,
        quadrature: Quadrature,
        f_ghz: f64,
        lower_km: f64,
        upper_km: f64,
        elevation_deg: f64,
    ) -> Option<PathTotals> {
        Column::new(profile, quadrature, lower_km, upper_km)?
            .totals(elevation_deg, &mut line_sums(f_ghz))
    }

    /// Both Gauss–Legendre tables integrate x^k over [−1, 1] exactly for
    /// every even k up to 2p − 2 (the odd powers vanish by the symmetry of
    /// the ±x nodes), to 10⁻¹⁵; their weights add up to 2; and each node is
    /// a root of the Legendre polynomial P_p, by its three-term recurrence,
    /// to 10⁻¹⁴.
    ///
    /// **Why:** the digits are typed in, and a rule is only as accurate as
    /// its nodes and weights.  A digit dropped or swapped in any node or
    /// weight breaks the exactness at the higher powers (for x^14, a node
    /// off by 10⁻⁹ moves the sum by about 10⁻⁸), a weight that belongs to
    /// another node breaks it at x², and a rule of another order is not
    /// exact to degree 2p − 1.
    #[test]
    fn gauss_legendre_rules_integrate_polynomials_exactly() {
        let legendre = |p: u32, x: f64| {
            let (mut before, mut now) = (1.0, x);
            for k in 2..=p {
                let k = f64::from(k);
                (before, now) = (now, ((2.0 * k - 1.0) * x * now - (k - 1.0) * before) / k);
            }
            now
        };
        for (rule, p) in [(&GAUSS_LEGENDRE_8[..], 8), (&GAUSS_LEGENDRE_16[..], 16)] {
            assert_eq!(rule.len() * 2, p as usize);
            for k in (0..2 * p - 1).step_by(2) {
                let sum: f64 = rule.iter().map(|&(x, w)| 2.0 * w * x.powi(k as i32)).sum();
                assert_abs_diff_eq!(sum, 2.0 / f64::from(k + 1), epsilon = 1e-15);
            }
            for &(x, _) in rule {
                assert_abs_diff_eq!(legendre(p, x), 0.0, epsilon = 1e-14);
            }
        }
    }

    /// With n = 1 at every height (`Vacuum`, top 50 km) and γ = 1 dB/km, the
    /// integral is the straight line: climbs at 0°, 0.3°, 5°, 45° and 90°
    /// from 0 km to 30 and to 50 km, from 5 km to 30 km and from 20 km to
    /// 50 km give the chord length as the
    /// attenuation to 10⁻¹² of it and the straight line's central angle,
    /// acos(r_1 cos φ / r_2) − φ, to 10⁻¹³ rad; the dips of level lines
    /// between two endpoints at 20 km that are 1 mm, 1 m, 10 m, 100 m and
    /// 100 km apart, at φ = −ψ/2 with sin(ψ/2) = d / (2r), give the distance
    /// d and ψ to the same accuracy, relative to their size; and `between`
    /// finds each of those level paths at −ψ/2, to the angle that 2 mm
    /// subtends over the range.
    ///
    /// **Why:** with n = 1 the integrand is pure geometry, which the
    /// substitution h = h_p + u² makes smooth, so the rule has no excuse.  A
    /// missing Jacobian 2u, a virtual turning point that is not the
    /// perigee r_1 cos φ of the straight line, a panel that shifts where a
    /// leg starts, or an M − c formed as a difference of two radii (which
    /// loses the 1 mm dip, a height difference of 2 × 10⁻¹⁷ km, entirely)
    /// misses the length or the angle.
    #[test]
    fn with_n_equal_to_1_the_integral_is_the_straight_chord() {
        let vacuum = Vacuum { top_km: 50.0 };
        for (lower, upper) in [(0.0, 30.0), (0.0, 50.0), (5.0, 30.0), (20.0, 50.0)] {
            for elevation in [0.0, 0.3, 5.0, 45.0, 90.0] {
                let what = format!("{lower}–{upper} km at {elevation}°");
                let got = integrated_path(&vacuum, |_| 1.0, lower, upper, elevation)
                    .unwrap_or_else(|| panic!("{what}"));
                let (r_1, r_2) = (PRINTED_R_E_KM + lower, PRINTED_R_E_KM + upper);
                let chord = chord_km(r_1, r_2, elevation);
                assert_relative_eq!(got.attenuation_db, chord, max_relative = 1e-12);
                let phi = elevation.to_radians();
                let angle = (r_1 * phi.cos() / r_2).acos() - phi;
                assert_abs_diff_eq!(got.central_angle_rad, angle, epsilon = 1e-13);
            }
        }
        let atmosphere = LayeredAtmosphere::new(Vacuum { top_km: 50.0 });
        let r = PRINTED_R_E_KM + 20.0;
        for apart_km in [1e-6, 1e-3, 1e-2, 0.1, 100.0] {
            let psi = 2.0 * (apart_km / (2.0 * r)).asin();
            let elevation = -(psi / 2.0).to_degrees();
            let got = integrated_path(&vacuum, |_| 1.0, 20.0, 20.0, elevation).unwrap();
            assert_relative_eq!(got.attenuation_db, apart_km, max_relative = 1e-12);
            assert_relative_eq!(got.central_angle_rad, psi, max_relative = 1e-12);
            let solved = atmosphere
                .between(freq(0.5), 20_000.0, 20_000.0, apart_km * 1_000.0)
                .unwrap_or_else(|| panic!("{apart_km} km apart"));
            let tolerance_deg = (2.0 * ONE_MM_KM / apart_km).to_degrees();
            assert_abs_diff_eq!(
                solved.apparent_elevation_deg,
                elevation,
                epsilon = tolerance_deg
            );
        }
    }

    /// Legs from a turning point in the global reference atmosphere, at
    /// 22.235, 60 and 118.75 GHz: climbs at 0° from the surface to 3 km and
    /// to the top, from 2 km and from 20 km to the top, and the two legs of
    /// dips from 10 km at −0.5° and −2°.  Against the reference rule, with
    /// every panel four times as fine and 16 nodes, the standard rule gives
    /// the attenuation and the excess length to 10⁻⁹ of their value and the
    /// central angle to 10⁻¹³ rad (measured over a wider sweep: 8.5 × 10⁻¹¹
    /// and 5.8 × 10⁻¹⁴ rad).  The same climbs with the virtual turning point
    /// put 1 m below the true one, an exact change of variable that leaves
    /// the integrand singular just below each first panel, miss the
    /// reference by more than 10⁻⁵ in the attenuation.
    ///
    /// **Why:** 1/sin φ grows as (h − h_p)^(−1/2) at a turning point, which
    /// no Gauss–Legendre rule in h integrates well; the substitution
    /// h = h_p + u² removes it only with h_p at the turning point itself.
    /// The 10⁻⁹ bound is tight enough to catch that: a turning point off by
    /// a metre misses by 10⁴ times more, and a missing Jacobian 2u leaves an
    /// integrand like 1/u, whose integral the rule cannot come near.
    #[test]
    fn a_leg_from_a_turning_point_converges() {
        let profile = global();
        for f_ghz in [22.235, 60.0, 118.75] {
            let mut cases = vec![(0.0, 3.0, 0.0), (0.0, 100.0, 0.0), (2.0, 100.0, 0.0)];
            cases.extend([(20.0, 100.0, 0.0), (10.0, 10.0, -0.5), (10.0, 100.0, -2.0)]);
            for (lower, upper, elevation) in cases {
                let what = format!("{f_ghz} GHz, {lower}–{upper} km at {elevation}°");
                let at = |quadrature| {
                    integral_with(&profile, quadrature, f_ghz, lower, upper, elevation).unwrap()
                };
                let (standard, reference) = (at(Quadrature::STANDARD), at(REFERENCE));
                assert_relative_eq!(
                    standard.attenuation_db,
                    reference.attenuation_db,
                    max_relative = 1e-9
                );
                assert_relative_eq!(
                    standard.excess_path_length_km,
                    reference.excess_path_length_km,
                    max_relative = 1e-9
                );
                assert_abs_diff_eq!(
                    standard.central_angle_rad,
                    reference.central_angle_rad,
                    epsilon = 1e-13
                );
                if elevation == 0.0 {
                    let column = Column::new(&profile, Quadrature::STANDARD, lower, upper).unwrap();
                    let start = LegStart::climb(column.lower, 0.0, 1e-3);
                    let off = column
                        .leg(
                            &start,
                            upper.min(100.0) - lower,
                            upper.min(100.0),
                            &mut line_sums(f_ghz),
                        )
                        .unwrap();
                    let miss = (off.attenuation_db / reference.attenuation_db - 1.0).abs();
                    assert!(miss > 1e-5, "{what}: {miss:e}");
                }
            }
        }
    }

    /// At apparent elevations of ±10⁻¹²° and 0°, `slant_path` from 5 to
    /// 100 km, from 2 to 2.5 km and from 20 to 20.5 km (just below the
    /// 20.063 km breakpoint of the global reference atmosphere) at
    /// 22.235 GHz gives the attenuation, the excess length and the bending
    /// to 10⁻¹⁰ of their value and the central angle to 10⁻¹² rad of each
    /// other.  Between two endpoints at 10 km, where 0° is the empty path,
    /// the central angle of the dip at −10⁻¹²° is shorter than 1 mm at the
    /// far end and 10⁻⁶ of the one at −10⁻⁶° to 10⁻⁶ of that ratio, and the
    /// one at −10⁻⁶° is 2|φ|·n_1/M′, the dip of a ray that turns where n·r
    /// rises at the rate M′ (measured here over the metre below 10 km), to
    /// 10⁻⁴.
    ///
    /// **Why:** the dipping and the climbing branch must meet at 0°, down
    /// to dips of 10⁻²⁴ km that no height in `f64` can resolve, and the dip
    /// must shrink with the elevation.  A grazing height taken from 1 − cos φ,
    /// which rounds to 0 below about 10⁻⁶°, puts the grazing height at the
    /// endpoint itself for −10⁻¹²°, so that the dip there vanishes; one found
    /// from n·r and c subtracted directly, two numbers near 6 381 km that
    /// agree to far more digits than `f64` keeps, loses it to rounding.
    #[test]
    fn slant_path_is_continuous_across_0_deg() {
        let atmosphere = LayeredAtmosphere::default();
        let f = freq(22.235);
        for (lower_m, upper_m) in [
            (5_000.0, 100_000.0),
            (2_000.0, 2_500.0),
            (20_000.0, 20_500.0),
        ] {
            let at = |elevation| {
                atmosphere
                    .slant_path(f, lower_m, upper_m, elevation)
                    .unwrap()
            };
            let zero = at(0.0);
            for elevation in [1e-12, -1e-12] {
                let near = at(elevation);
                assert_relative_eq!(
                    near.attenuation.value(),
                    zero.attenuation.value(),
                    max_relative = 1e-10
                );
                assert_relative_eq!(
                    near.excess_path_length_m,
                    zero.excess_path_length_m,
                    max_relative = 1e-10
                );
                assert_relative_eq!(near.bending_rad, zero.bending_rad, max_relative = 1e-10);
                assert_abs_diff_eq!(
                    near.central_angle_rad,
                    zero.central_angle_rad,
                    epsilon = 1e-12
                );
            }
        }
        let dip = |elevation| {
            atmosphere
                .slant_path(f, 10_000.0, 10_000.0, elevation)
                .unwrap()
                .central_angle_rad
        };
        let (tiny, small) = (dip(-1e-12), dip(-1e-6));
        assert!(tiny * (PRINTED_R_E_KM + 10.0) < ONE_MM_KM);
        assert_relative_eq!(tiny / small, 1e-6, max_relative = 1e-6);
        // The level path's dip, 2|φ|·n_1/M′ with M′ = d(n·r)/dh at 10 km.
        let n_r = |h: f64| {
            let state = state_at(&global(), h).unwrap();
            state.refractive_index * (EARTH_RADIUS_KM + h)
        };
        let slope = (n_r(10.0) - n_r(9.999)) / 1e-3;
        let n_1 = state_at(&global(), 10.0).unwrap().refractive_index;
        let expected = 2.0 * 1e-6_f64.to_radians() * n_1 / slope;
        assert_relative_eq!(small, expected, max_relative = 1e-4);
    }

    /// From 2 km to 2 km at 22.235 GHz, over 4 000 elevations from the
    /// lowest dipping ray (whose grazing height is the surface) to 0°, across
    /// which the grazing height passes about 490 boundaries of eq. 15: the
    /// central angle falls strictly with the elevation at every step, and
    /// the attenuation changes smoothly, each step's change within 0.5 % of
    /// the mean of its neighbours' (measured: 0.08 %).  From 2 km to 30 km,
    /// over 2 000 elevations from 0° to 90°, the central angle falls strictly
    /// too, across the elevation (1.25°) where the climb's turning point
    /// passes below the surface.
    ///
    /// **Why:** a layer sum of § 2.2.2 rebuilt from the grazing height steps
    /// here at every boundary (by up to 670 m at the far end and 3.8 % of the
    /// attenuation), which leaves ranges with no ray.  A strictly falling,
    /// continuous ψ(φ) is what lets the solver find every range; a method whose
    /// panels moved with the grazing height's layer index, or a quadrature that
    /// changed its panels as the elevation changed, would break the smoothness
    /// at such a crossing.
    #[test]
    fn psi_falls_strictly_where_the_grazing_height_crosses_many_boundaries() {
        let profile = global();
        let pair = EndpointPair::new(&profile, 2.0, 2.0).unwrap();
        let (lowest, _) = pair.lowest_dip().unwrap();
        let steps = 4_000;
        let totals: Vec<PathTotals> = (0..=steps)
            .map(|k| {
                let elevation = lowest * (1.0 - f64::from(k) / f64::from(steps));
                pair.totals(elevation, line_sums(22.235)).unwrap()
            })
            .collect();
        let mut worst = 0.0_f64;
        for w in totals.windows(3) {
            assert!(w[1].central_angle_rad < w[0].central_angle_rad);
            assert!(w[2].central_angle_rad < w[1].central_angle_rad);
            let (d0, d1) = (
                w[1].attenuation_db - w[0].attenuation_db,
                w[2].attenuation_db - w[1].attenuation_db,
            );
            worst = worst.max((d1 - d0).abs() / (0.5 * (d0 + d1)).abs());
        }
        assert!(worst < 5e-3, "{worst:e}");
        let climb = EndpointPair::new(&profile, 2.0, 30.0).unwrap();
        let mut before = f64::INFINITY;
        for k in 0..=2_000 {
            let psi = climb.central_angle(90.0 * f64::from(k) / 2_000.0).unwrap();
            assert!(psi < before, "{k}");
            before = psi;
        }
        let crossings = continuous_layer_index(2.0).floor()
            - continuous_layer_index(grazing_height_km(&profile, 2.0, lowest * 0.999).unwrap())
                .floor();
        assert!(crossings > 400.0, "{crossings}");
    }

    /// `slant_path_layer_sum` and `earth_space_layer_sum` are the layer sum
    /// on the printed grid, bit for bit, at every elevation of 0° and above:
    /// `path` with `printed_grid`, at 0°, 0.5°, 1°, 5° and 30° from the
    /// surface to the top (the 922 layers, through both methods) and from
    /// 10 to 10.5 km, at 22.235 GHz.  At 1° `slant_path_layer_sum` differs
    /// from `slant_path`, the integral, by as much as the layer sum is off
    /// there: at most 2 × 10⁻⁵ of the attenuation from the surface and
    /// 2 × 10⁻³ on the short span (measured: 1.1 × 10⁻⁵ and 1.35 × 10⁻³).  A
    /// lower endpoint 3 units in the last place above the 10 km step at 45°
    /// in winter keeps its height: the layer sum from there to 12 km at 5° is
    /// `path` from that height, bit for bit, not from 10 km, from which it
    /// differs in its last bits.  They give `None` for a negative elevation
    /// from below the top (−0.5° from 1 km and −10⁻⁹° from 9 km, where
    /// `slant_path` has a path, and −0.3° from 5 km to the top) and for the
    /// ray that the surface duct of `Duct` traps at 0.5°.  From 150 km, above
    /// the top, `slant_path_layer_sum` is `slant_path`'s straight line to
    /// 300 km at 10° and at −5°, bit for bit, and `earth_space_layer_sum` the
    /// empty path at −5°; at −10°, where the line would dip into the profile,
    /// both are `None`.
    ///
    /// **Why:** these methods are the printed procedure of § 2.2.1, which
    /// must stay as printed at every elevation it covers: one that ran the
    /// integral at some elevation, took eqs. 16a–16d from the surface to the
    /// top, or moved an endpoint onto a step as the integral does fails a
    /// bit-for-bit comparison.  The layer-sum methods implement no dipping
    /// path of § 2.2.2, so one that handed a dip to the integral would give
    /// a path where it must give `None`.  The size of the gap between the two
    /// methods at 1° shows that both compute the same quantity.
    #[test]
    fn the_layer_sum_methods_follow_the_printed_grid() {
        let atmosphere = LayeredAtmosphere::default();
        let f = freq(22.235);
        let printed = |lower_km: f64, upper_km: f64, elevation: f64| {
            path(
                &global(),
                &printed_grid,
                line_sums(22.235),
                lower_km,
                upper_km,
                elevation,
            )
            .map(|t| LayeredPathBreakdown::from_totals(t, elevation))
        };
        for (lower_km, upper_km, step) in [(0.0, 100.0, 2e-5), (10.0, 10.5, 2e-3)] {
            let (lower_m, upper_m) = (lower_km * 1_000.0, upper_km * 1_000.0);
            for elevation in [0.0, 0.5, 1.0, 5.0, 30.0] {
                let layer_sum = printed(lower_km, upper_km, elevation);
                assert!(layer_sum.is_some(), "{lower_km} km at {elevation}°");
                assert_eq!(
                    atmosphere.slant_path_layer_sum(f, lower_m, upper_m, elevation),
                    layer_sum,
                    "{lower_km} km at {elevation}°"
                );
                if upper_km == 100.0 {
                    assert_eq!(
                        atmosphere.earth_space_layer_sum(f, lower_m, elevation),
                        layer_sum,
                        "{elevation}°"
                    );
                }
            }
            let (a, b) = (
                atmosphere
                    .slant_path_layer_sum(f, lower_m, upper_m, 1.0)
                    .unwrap(),
                atmosphere.slant_path(f, lower_m, upper_m, 1.0).unwrap(),
            );
            let gap = (a.attenuation.value() / b.attenuation.value() - 1.0).abs();
            assert!(gap < step, "{gap:e}");
        }
        assert_eq!(surface_grid(100.0).len() - 1, 922);

        let winter = ReferenceAtmosphere::seasonal(45.0, crate::p835::Season::Winter).unwrap();
        let beside_km = super::integral::nudged(10.0, 3);
        let at = |lower_km: f64| {
            path(
                &winter,
                &printed_grid,
                line_sums(22.235),
                lower_km,
                12.0,
                5.0,
            )
            .map(|t| LayeredPathBreakdown::from_totals(t, 5.0))
        };
        let beside = LayeredAtmosphere::new(winter).slant_path_layer_sum(
            f,
            metres_of(beside_km),
            12_000.0,
            5.0,
        );
        assert_eq!(beside, at(beside_km));
        assert_ne!(beside, at(10.0));

        for (lower_m, elevation) in [(1_000.0, -0.5), (9_000.0, -1e-9)] {
            assert_eq!(
                atmosphere.slant_path_layer_sum(f, lower_m, 11_000.0, elevation),
                None
            );
            assert!(
                atmosphere
                    .slant_path(f, lower_m, 11_000.0, elevation)
                    .is_some()
            );
        }
        assert_eq!(atmosphere.earth_space_layer_sum(f, 5_000.0, -0.3), None);
        assert!(atmosphere.earth_space(f, 5_000.0, -0.3).is_some());
        let duct = LayeredAtmosphere::new(Duct);
        assert_eq!(duct.slant_path_layer_sum(f, 0.0, 10_000.0, 0.5), None);
        assert!(duct.slant_path_layer_sum(f, 0.0, 10_000.0, 5.0).is_some());

        for elevation in [10.0, -5.0] {
            let straight = atmosphere.slant_path(f, 150_000.0, 300_000.0, elevation);
            assert!(straight.is_some(), "{elevation}°");
            assert_eq!(
                atmosphere.slant_path_layer_sum(f, 150_000.0, 300_000.0, elevation),
                straight,
                "{elevation}°"
            );
        }
        assert_eq!(
            atmosphere.earth_space_layer_sum(f, 150_000.0, -5.0),
            atmosphere.earth_space(f, 150_000.0, -5.0)
        );
        let empty = atmosphere
            .earth_space_layer_sum(f, 150_000.0, -5.0)
            .unwrap();
        assert_eq!(
            (
                empty.attenuation,
                empty.bending_rad,
                empty.excess_path_length_m,
                empty.central_angle_rad
            ),
            (Decibel(0.0), 0.0, 0.0, 0.0)
        );
        assert_eq!(
            atmosphere.slant_path_layer_sum(f, 150_000.0, 300_000.0, -10.0),
            None
        );
        assert_eq!(atmosphere.earth_space_layer_sum(f, 150_000.0, -10.0), None);
    }

    /// The guards of `slant_path_layer_sum` and `earth_space_layer_sum` are
    /// those of `slant_path` and `earth_space`.  The calls of
    /// `layered_guard_test_calls` on its path from 0 m to 1 km over 10 km,
    /// taken at 5° (every frequency guard, 1 000 GHz and 1 GHz and the `f64`
    /// beside each, 350 GHz, 0 and −5 GHz, NaN and ±∞; a NaN or infinite
    /// altitude; an altitude below 0 m), give the listed outcome through
    /// both layer-sum methods (`earth_space_layer_sum` from the first
    /// altitude, where the second is finite) and through `slant_path`.  So
    /// do NaN, ±∞ and magnitudes above 90° as the elevation (`None`), a
    /// lower altitude above the upper one (`None`), 90° (a path), altitudes
    /// below 0 m (those of 0 m, bit for bit) and two at one height at 30° (the
    /// empty path).  Below 1 GHz the bending, the excess length and the
    /// central angle are those of the 10 GHz path, bit for bit.  Through
    /// `Vacuum` (P = e = 0, top 50 km), whose line sums are NaN, both methods
    /// from the surface at 30° and 0° (`slant_path_layer_sum` to 50 km) give
    /// `None` at 1 and 60 GHz, and at 0.5 GHz 0 dB with the central angle of
    /// the straight line to the 50 km top, acos(R_E cos φ / (R_E + 50 km))
    /// − φ, to 10⁻¹² rad.
    ///
    /// **Why:** the two methods share the guards of the entry points that
    /// take an elevation, in their order, and differ only in the method that
    /// runs after them.  A guard missing from the layer sum's route, or one
    /// that it runs after the 1 GHz floor, gives a path or 0 dB where
    /// `slant_path` gives `None`; a floor that skipped the geometry, or ran
    /// the line sums, changes the geometry or the attenuation.  Without the
    /// final check of its totals, the layer sum returns NaN inside a `Some`
    /// through `Vacuum`; an `earth_space_layer_sum` that ran to 100 km, the
    /// top of the printed grid, rather than to the top the profile reports,
    /// gives a larger central angle.
    #[test]
    fn the_layer_sum_methods_have_the_guards_of_slant_path() {
        use super::super::GuardOutcome;
        let atmosphere = LayeredAtmosphere::default();
        let calls = layered_guard_test_calls()
            .into_iter()
            .filter(|&(_, a_m, b_m, range_m, _)| {
                range_m == 10_000.0 && !(a_m == 0.0 && b_m == 0.0)
            });
        let mut checked = 0;
        for (f_ghz, a_m, b_m, _, outcome) in calls {
            let what = format!("{f_ghz:e} GHz, {a_m}–{b_m} m: {outcome:?}");
            let f = freq(f_ghz);
            let mut results = vec![
                atmosphere.slant_path_layer_sum(f, a_m, b_m, 5.0),
                atmosphere.slant_path(f, a_m, b_m, 5.0),
            ];
            if b_m.is_finite() {
                results.push(atmosphere.earth_space_layer_sum(f, a_m, 5.0));
            }
            for got in results {
                let got = got.map(|path| path.attenuation);
                let expected = match outcome {
                    GuardOutcome::NoModel => got.is_none(),
                    GuardOutcome::Floor => got == Some(Decibel(0.0)),
                    GuardOutcome::Evaluated => got.is_some_and(|loss| loss.0 > 0.0),
                };
                assert!(expected, "{what}, got {got:?}");
                checked += 1;
            }
        }
        assert!(checked > 40, "{checked}");

        let f = freq(10.0);
        for bad in [
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            90.000_001,
            -90.000_001,
            180.0,
        ] {
            assert_eq!(atmosphere.slant_path_layer_sum(f, 0.0, 5_000.0, bad), None);
            assert_eq!(atmosphere.earth_space_layer_sum(f, 0.0, bad), None);
        }
        assert!(
            atmosphere
                .slant_path_layer_sum(f, 0.0, 5_000.0, 90.0)
                .is_some()
        );
        assert_eq!(
            atmosphere.slant_path_layer_sum(f, 5_000.0, 1_000.0, 30.0),
            None
        );
        assert_eq!(
            atmosphere.slant_path_layer_sum(f, -250.0, 5_000.0, 30.0),
            atmosphere.slant_path_layer_sum(f, 0.0, 5_000.0, 30.0)
        );
        let empty = atmosphere
            .slant_path_layer_sum(f, 3_000.0, 3_000.0, 30.0)
            .unwrap();
        assert_eq!(
            (
                empty.attenuation,
                empty.bending_rad,
                empty.excess_path_length_m,
                empty.central_angle_rad
            ),
            (Decibel(0.0), 0.0, 0.0, 0.0)
        );
        let at_10 = atmosphere
            .slant_path_layer_sum(f, 1_000.0, 20_000.0, 3.0)
            .unwrap();
        let floor = atmosphere
            .slant_path_layer_sum(freq(0.5), 1_000.0, 20_000.0, 3.0)
            .unwrap();
        assert_eq!(floor.attenuation, Decibel(0.0));
        assert_eq!(
            (
                floor.bending_rad,
                floor.excess_path_length_m,
                floor.central_angle_rad
            ),
            (
                at_10.bending_rad,
                at_10.excess_path_length_m,
                at_10.central_angle_rad
            )
        );

        // A total that is not finite, and the profile's own top.
        let vacuum = LayeredAtmosphere::new(Vacuum { top_km: 50.0 });
        for elevation in [30.0, 0.0] {
            for to_the_top in [true, false] {
                let run = |f| {
                    if to_the_top {
                        vacuum.earth_space_layer_sum(f, 0.0, elevation)
                    } else {
                        vacuum.slant_path_layer_sum(f, 0.0, 50_000.0, elevation)
                    }
                };
                for f_ghz in [1.0, 60.0] {
                    assert_eq!(run(freq(f_ghz)), None, "{f_ghz} GHz at {elevation}°");
                }
                let floor = run(freq(0.5)).unwrap();
                assert_eq!(floor.attenuation, Decibel(0.0));
                let phi = f64::to_radians(elevation);
                let angle = (PRINTED_R_E_KM * phi.cos() / (PRINTED_R_E_KM + 50.0)).acos() - phi;
                assert_abs_diff_eq!(floor.central_angle_rad, angle, epsilon = 1e-12);
            }
        }
    }

    /// `slant_path` and `earth_space` at 1° and above are the integral of
    /// eq. 11, to a finer rule of the same integral, at 22.235 GHz, at 1°,
    /// 5°, 30° and 90°: from the surface to the top of the global reference
    /// atmosphere (`earth_space`, against `REFERENCE`); on spans of 1 m,
    /// 10 m and 100 m from 2 km and of 0.5 km from 10 km; and from exactly
    /// the 11.019 km breakpoint to 13 km and, at 45° in winter, from exactly
    /// 10 km, where n·r steps by about 2 m, to 12 km (against `FINE` from the
    /// same endpoints, placed alike).  The attenuation and the excess path
    /// length agree to 10⁻¹⁰ of their value, and the bending and the central
    /// angle to 10⁻¹³ rad (measured over a wider sweep, of spans from 1 m to
    /// the top from lower endpoints up to 99 km and from beside every
    /// breakpoint of the global and the seasonal ITU-R P.835-7 profiles at 1°
    /// to 90°: at most 1.5 × 10⁻¹¹ and 2 × 10⁻¹⁵ rad).  On each of these
    /// paths the layer sum is off by more than 10⁻⁹ of the attenuation, ten
    /// times that tolerance (the least, 6 × 10⁻⁹, on the 1 m span at 90°).
    ///
    /// **Why:** the integral is converged far below the discretisation error of
    /// eq. 13, so a `slant_path` or an `earth_space` that ran the layer sum at
    /// any of these elevations fails here, as does a rule coarser than the
    /// integral's, such as one whose panels run across the profile's
    /// breakpoints (off by more than 10⁻⁶ of the attenuation from the surface
    /// at each of these elevations, this crate's measurement).
    #[test]
    fn slant_path_at_1_deg_and_above_matches_a_finer_rule() {
        let global = global();
        let winter = ReferenceAtmosphere::seasonal(45.0, crate::p835::Season::Winter).unwrap();
        let b_km = 11.019_067_832_000_108;
        assert!(global.breakpoints_km().contains(&b_km));
        assert!(winter.breakpoints_km().contains(&10.0));
        let cases: [(&ReferenceAtmosphere, f64, f64, Quadrature); 7] = [
            (&global, 0.0, 100.0, REFERENCE),
            (&global, 2.0, 2.001, FINE),
            (&global, 2.0, 2.01, FINE),
            (&global, 2.0, 2.1, FINE),
            (&global, 10.0, 10.5, FINE),
            (&global, b_km, 13.0, FINE),
            (&winter, 10.0, 12.0, FINE),
        ];
        for (profile, lower_km, upper_km, finer) in cases {
            let atmosphere = LayeredAtmosphere::new(*profile);
            let (lower_m, upper_m) = (metres_of(lower_km), upper_km * 1_000.0);
            for elevation in [1.0, 5.0, 30.0, 90.0] {
                let what = format!("{lower_km}–{upper_km} km at {elevation}°");
                let got = if upper_km == 100.0 {
                    atmosphere.earth_space(freq(22.235), lower_m, elevation)
                } else {
                    atmosphere.slant_path(freq(22.235), lower_m, upper_m, elevation)
                }
                .unwrap_or_else(|| panic!("{what}"));
                let fine =
                    integral_with(profile, finer, 22.235, lower_km, upper_km, elevation).unwrap();
                assert_relative_eq!(
                    got.attenuation.value(),
                    fine.attenuation_db,
                    max_relative = 1e-10
                );
                assert_relative_eq!(
                    got.excess_path_length_m / 1_000.0,
                    fine.excess_path_length_km,
                    max_relative = 1e-10
                );
                assert_abs_diff_eq!(got.bending_rad, fine.bending_rad, epsilon = 1e-13);
                assert_abs_diff_eq!(
                    got.central_angle_rad,
                    fine.central_angle_rad,
                    epsilon = 1e-13
                );
                let layer_sum = atmosphere
                    .slant_path_layer_sum(freq(22.235), lower_m, upper_m, elevation)
                    .unwrap();
                let off = (layer_sum.attenuation.value() / fine.attenuation_db - 1.0).abs();
                assert!(off > 1e-9, "{what}: the layer sum is off by {off:e}");
            }
        }
    }

    /// `slant_path` and `earth_space` are continuous across 1°: at
    /// 22.235 GHz, from the surface to the top and on the spans 10.0–10.5 km,
    /// 2.0–2.2 km and 1 000–1 001 m, the attenuation, the bending, the excess
    /// length and the central angle at the `f64` next below and next above
    /// 1° differ from those at 1° by less than 10⁻¹² of their value
    /// (measured: a few units in the last place, at most 1.2 × 10⁻¹⁴ of the
    /// bending), and each value at 1° lies within 10⁻¹¹ of the mean of its
    /// values at 1° ± 10⁻⁶° (measured: 10⁻¹², the curvature in the
    /// elevation).
    ///
    /// **Why:** the integral follows the elevation smoothly at every angle.
    /// A `slant_path` that changed to the layer sum at 1° would step every
    /// output there by the discretisation error of eq. 13: 1.1 × 10⁻⁵ of the
    /// attenuation from the surface, 1.35 × 10⁻³ of it and about a sixth
    /// (17 %) of the bending from 10.0 to 10.5 km, and all of the bending on
    /// the 1 m span, which the layer sum's one layer does not bend.  A change
    /// of method a few units in the last place off 1°, as by `>` in place of
    /// `>=` or by a comparison in radians, is caught by the ±10⁻⁶° mean.
    #[test]
    fn slant_path_is_continuous_across_1_deg() {
        let atmosphere = LayeredAtmosphere::default();
        let f = freq(22.235);
        let (below, above) = (
            f64::from_bits(1.0_f64.to_bits() - 1),
            f64::from_bits(1.0_f64.to_bits() + 1),
        );
        for (lower_m, upper_m) in [
            (0.0, None),
            (10_000.0, Some(10_500.0)),
            (2_000.0, Some(2_200.0)),
            (1_000.0, Some(1_001.0)),
        ] {
            let at = |elevation: f64| {
                let path = match upper_m {
                    Some(upper_m) => atmosphere.slant_path(f, lower_m, upper_m, elevation),
                    None => atmosphere.earth_space(f, lower_m, elevation),
                };
                let path = path.unwrap();
                [
                    path.attenuation.value(),
                    path.bending_rad,
                    path.excess_path_length_m,
                    path.central_angle_rad,
                ]
            };
            let one = at(1.0);
            let (lo, hi) = (at(1.0 - 1e-6), at(1.0 + 1e-6));
            for neighbour in [at(below), at(above)] {
                for (x, y) in neighbour.iter().zip(&one) {
                    assert_relative_eq!(*x, *y, max_relative = 1e-12);
                }
            }
            for k in 0..4 {
                let mean = 0.5 * (lo[k] + hi[k]);
                assert_relative_eq!(one[k], mean, max_relative = 1e-11);
            }
        }
    }

    /// `between` is `slant_path` at the elevation it solves for, bit for
    /// bit, at elevations above 1° too: at 22.235 GHz, from 0 m to 3 km over
    /// 10 km (about 17°), from 500 m to 600 m over 150 m (about 42°), from
    /// 1.5 km to 7 km over 100 km (about 2.8°), from 0 m to 10 km over 10 km
    /// (90°) and from 0 m to a geostationary height at a free-space elevation
    /// of 10°, with the endpoints in either order.  Toward the geostationary
    /// height, `earth_space` at the solved elevation gives the same
    /// attenuation, bending and excess length, bit for bit, and a smaller
    /// central angle, which leaves out the straight line above the top.
    ///
    /// **Why:** one method serves every elevation.  A `slant_path` or an
    /// `earth_space` that ran another method than the solver's final run at
    /// any of these elevations, such as the layer sum at 1° and above, or a
    /// `between` whose final run differed from `slant_path`'s, fails the
    /// bit-for-bit comparison.
    #[test]
    fn between_is_slant_path_at_the_elevation_it_solves() {
        let atmosphere = LayeredAtmosphere::default();
        let f = freq(22.235);
        let geo_m = 35_786_000.0;
        let geo_range_m =
            1_000.0 * chord_km(PRINTED_R_E_KM, PRINTED_R_E_KM + geo_m / 1_000.0, 10.0);
        for (lower_m, upper_m, range_m) in [
            (0.0, 3_000.0, 10_000.0),
            (500.0, 600.0, 150.0),
            (1_500.0, 7_000.0, 100_000.0),
            (0.0, 10_000.0, 10_000.0),
            (0.0, geo_m, geo_range_m),
        ] {
            let what = format!("{lower_m}–{upper_m} m over {range_m} m");
            let solved = atmosphere
                .between(f, lower_m, upper_m, range_m)
                .unwrap_or_else(|| panic!("{what}"));
            let elevation = solved.apparent_elevation_deg;
            assert!(elevation > 1.0, "{what}: {elevation}°");
            assert_eq!(
                atmosphere.slant_path(f, lower_m, upper_m, elevation),
                Some(solved),
                "{what}"
            );
            assert_eq!(
                atmosphere.between(f, upper_m, lower_m, range_m),
                Some(solved),
                "{what}"
            );
            if upper_m == geo_m {
                let to_space = atmosphere.earth_space(f, lower_m, elevation).unwrap();
                assert_eq!(to_space.attenuation, solved.attenuation);
                assert_eq!(to_space.bending_rad, solved.bending_rad);
                assert_eq!(to_space.excess_path_length_m, solved.excess_path_length_m);
                assert!(to_space.central_angle_rad < solved.central_angle_rad);
            }
        }
    }

    /// Level links at 50 m, 2 km, 10 km and 20 km, and rising links from 50 m
    /// to 3 km, 1 to 5 km and 5 to 10 km, at 0.5 GHz, below the floor, where
    /// only the geometry runs: every range from 1 mm above the height
    /// difference to just inside the radio horizon (40 spread over the
    /// range on a log scale), and those within 50 m of the range of the ray
    /// at 0° (at 1 m steps, 20 on each side), gives a ray whose central angle
    /// is within 1 mm of the range's along the sphere through the upper
    /// endpoint, the same whichever endpoint comes first.  None of these
    /// ranges lies next to that of a ray grazing one of the profile's small
    /// steps, where a few ranges have no ray
    /// (`between_gives_a_ray_or_none_next_to_a_step`).
    ///
    /// **Why:** these are the ranges where a search on layer-sum rays would
    /// leave gaps: in the steps of a § 2.2.2 grid rebuilt from the grazing
    /// height (1.6 % to 7.4 % of the dipping ranges) and past the range of
    /// the ray at 0° (to 13 m beyond it, and to 50 m between two endpoints
    /// at one height).  A solver on a ψ(φ) that stepped at the
    /// boundaries of eq. 15, or that could not resolve a dip of a
    /// micrometre, gives `None` for some of them; one that returned its last
    /// trial in place of `None` fails the 1 mm.
    #[test]
    fn between_finds_a_ray_for_every_range_in_sight() {
        let profile = global();
        let atmosphere = LayeredAtmosphere::default();
        let f = freq(0.5);
        for (a_m, b_m) in [
            (50.0, 50.0),
            (2_000.0, 2_000.0),
            (10_000.0, 10_000.0),
            (20_000.0, 20_000.0),
            (50.0, 3_000.0),
            (1_000.0, 5_000.0),
            (5_000.0, 10_000.0),
        ] {
            let (lower_km, upper_km) = (a_m / 1_000.0, b_m / 1_000.0);
            let pair = EndpointPair::new(&profile, lower_km, upper_km).unwrap();
            let range_0 = chord_m(a_m, b_m, pair.central_angle(0.0).unwrap());
            let horizon = chord_m(a_m, b_m, pair.lowest_dip().unwrap().1);
            let dh = b_m - a_m;
            let (from, to) = ((dh + 1e-3).ln(), (horizon * (1.0 - 1e-9)).ln());
            let mut ranges: Vec<f64> = (0..40)
                .map(|k| (from + (to - from) * f64::from(k) / 39.0).exp())
                .collect();
            ranges.extend((1..=20).flat_map(|k| [range_0 - f64::from(k), range_0 + f64::from(k)]));
            ranges.retain(|&r| r > dh && r < horizon);
            for range_m in ranges {
                let what = format!("{a_m}–{b_m} m over {range_m} m");
                let solved = atmosphere
                    .between(f, a_m, b_m, range_m)
                    .unwrap_or_else(|| panic!("{what}"));
                let psi = chord_central_angle(lower_km, upper_km, range_m / 1_000.0).unwrap();
                let miss_km = (solved.central_angle_rad - psi).abs() * (PRINTED_R_E_KM + upper_km);
                assert!(miss_km <= 1.001 * ONE_MM_KM, "{what}: {miss_km:e} km");
                assert_eq!(
                    Some(solved),
                    atmosphere.between(f, b_m, a_m, range_m),
                    "{what}"
                );
            }
        }
    }

    /// Along traces through the global reference atmosphere (from the
    /// surface to the top at 5° and at 0.5°, and from 2 to 30 km at 20°),
    /// the bending of eq. 22b equals the central angle of the layers plus
    /// φ_1 − φ_exit, where φ_1 = 90° − β_1 and φ_exit = 90° − α of the last
    /// layer, to 10⁻¹⁵ rad.
    ///
    /// **Why:** the sum of β_{i+1} − α_i over the interfaces and the sum of
    /// β_i − α_i over the layers differ by β_1 − α_last alone, so the
    /// bending is the change of the ray's direction, its central angle less
    /// the change of its elevation.  The integral takes its bending from
    /// this identity (φ_1 − φ_end + ψ); a layer sum whose bending did not
    /// satisfy it (an interface counted twice, or β and α of different
    /// layers paired) would make the two methods disagree by more than
    /// their accuracy.
    #[test]
    fn the_layer_sum_bending_is_the_change_of_direction() {
        for (lower, upper, elevation) in [(0.0, 100.0, 5.0), (0.0, 100.0, 0.5), (2.0, 30.0, 20.0)] {
            let (grid, n, layers) = rays(lower, upper, elevation);
            let (sin_phi, cos_phi) = sin_cos_deg(elevation);
            let ray = trace(&grid, &n, cos_phi, sin_phi, |_, _| {}).unwrap();
            let entry = layers[0].entry_zenith_rad;
            let exit = layers[layers.len() - 1].exit_zenith_rad;
            let change = ray.central_angle_rad - entry + exit;
            assert_abs_diff_eq!(ray.bending_rad, change, epsilon = 1e-15);
        }
    }

    /// The integral against the layer sum on grids that split every printed
    /// layer into k = 16 and k = 32 sublayers, at 10, 60 and 183.31 GHz,
    /// from the surface to the top at 1°, 5°, 30° and 90° and from 10.0 to
    /// 10.5 km at 5° and 30°.  The attenuation and the excess path length of
    /// the integral lie within 1.1 times the gap between k = 16 and k = 32 of
    /// the k = 32 result, and from the surface within 2 × 10⁻⁷ of it
    /// (measured: at most 1.3 × 10⁻⁷ and 9.4 × 10⁻⁸, at 1°, where k = 16 and
    /// k = 32 differ by 1.5 × 10⁻⁷ and 1.1 × 10⁻⁷).  The bending, below 90°:
    /// the layer sum leaves out the half of the first and the last layer, so
    /// its refined sums close on the integral as 1/k, and the integral lies
    /// within a tenth of the k = 16 to k = 32 gap of their extrapolation,
    /// 2·B_32 − B_16 (the gap: 5.7 × 10⁻⁷ of the bending from the surface
    /// at 1°, 5.2 × 10⁻³ on the short span).
    ///
    /// **Why:** eq. 13 and eq. 23 are sums that converge on the integrals of
    /// eq. 11 and of (n − 1)/sin φ as the layers get thinner, and eq. 22b on
    /// the change of the ray's direction, so the integral must agree with
    /// the refined sums to their own convergence.  A γ, an n or a path
    /// element taken at the wrong height in either method, a panel edge that
    /// dropped part of the path, an excess length or a bending off by a
    /// part in a thousand anywhere along the ray (or by 2 % near the
    /// horizontal), would open a gap far beyond it.
    #[test]
    fn the_integral_agrees_with_the_refined_layer_sums() {
        let profile = global();
        for f_ghz in [10.0, 60.0, 183.31] {
            let mut memo = std::collections::HashMap::new();
            let mut gamma = |layer: &LayerState| {
                *memo
                    .entry(layer.height_km.to_bits())
                    .or_insert_with(|| layer_gamma_db_per_km(f_ghz, layer))
            };
            for (lower, upper, elevation) in [
                (0.0, 100.0, 1.0),
                (0.0, 100.0, 5.0),
                (0.0, 100.0, 30.0),
                (0.0, 100.0, 90.0),
                (10.0, 10.5, 5.0),
                (10.0, 10.5, 30.0),
            ] {
                let mut at = |k: u32| {
                    let grid = |lo, hi, top| refined(&printed_grid(lo, hi, top), k, top);
                    path(&profile, &grid, &mut gamma, lower, upper, elevation).unwrap()
                };
                let (k16, k32) = (at(16), at(32));
                let integral =
                    integrated_path(&profile, line_sums(f_ghz), lower, upper, elevation).unwrap();
                let what = format!("{f_ghz} GHz, {lower}–{upper} km at {elevation}°");
                let quantities: [fn(&PathTotals) -> f64; 2] =
                    [|t| t.attenuation_db, |t| t.excess_path_length_km];
                for x in quantities {
                    let (integral, k16, k32) = (x(&integral), x(&k16), x(&k32));
                    assert!(
                        (integral - k32).abs() <= 1.1 * (k16 - k32).abs(),
                        "{what}: {integral} {k16} {k32}"
                    );
                    if lower == 0.0 {
                        assert_relative_eq!(integral, k32, max_relative = 2e-7);
                    }
                }
                if elevation < 90.0 {
                    let (b16, b32) = (k16.bending_rad, k32.bending_rad);
                    let extrapolated = 2.0 * b32 - b16;
                    assert!(
                        (integral.bending_rad - extrapolated).abs() <= 0.1 * (b32 - b16).abs(),
                        "{what}: bending {} {b16} {b32}",
                        integral.bending_rad
                    );
                }
            }
        }
    }

    /// The global reference atmosphere with its breakpoints left out, at
    /// 752.03 GHz from 20 km to the top at 0.3°: the attenuation moves by
    /// more than 10⁻⁵ of its value, and by less than 10⁻³ (measured: up to
    /// 5.1 × 10⁻⁴ over the sweep of the docs, here and nearby), against the
    /// same profile with them.
    ///
    /// **Why:** the P.835-7 profile changes formula at nine heights, where
    /// its pressure steps (the printed base pressures do not meet) and the
    /// slopes of its temperature and water vapour break; a Gauss–Legendre
    /// panel across one loses its order.  This pins both that the
    /// breakpoints are passed to the rule (without them the loss is two
    /// orders above the rule's accuracy) and the size of what a caller's
    /// profile that lists none gives up, which the trait docs state.
    #[test]
    fn integrating_without_the_breakpoints_is_less_accurate() {
        struct Unlisted;
        impl VerticalProfile for Unlisted {
            fn at(&self, height_km: f64) -> Option<ProfilePoint> {
                global().at(height_km)
            }
            fn top_km(&self) -> f64 {
                100.0
            }
        }
        let listed = integrated_path(&global(), line_sums(752.03), 20.0, 100.0, 0.3).unwrap();
        let unlisted = integrated_path(&Unlisted, line_sums(752.03), 20.0, 100.0, 0.3).unwrap();
        let moved = (unlisted.attenuation_db / listed.attenuation_db - 1.0).abs();
        assert!(moved > 1e-5 && moved < 1e-3, "{moved:e}");
    }

    /// The line sums the integral runs: 224 from the surface to the top at
    /// 0°, 1°, 30° and 90° (the layer sum runs 922), 8 from 10.0 to 10.5 km
    /// at 0° (the layer sum, 6), 8 between two endpoints at 2 km 150 km
    /// apart and 8 between two at 10 km 300 km apart (the layer sum of
    /// § 2.2.2, 40 and 38), where both legs of the level path are the same
    /// leg and are summed once.
    ///
    /// **Why:** these counts are the cost the docs quote, and a later cache
    /// is sized on them.  An edge added by mistake (a fixed edge kept beside
    /// a breakpoint, a halving past the surface), a panel merged with its
    /// neighbour, or a level path whose second leg ran its line sums again
    /// changes a count.
    #[test]
    fn the_integral_runs_the_documented_line_sums() {
        let profile = global();
        let count = |lower: f64, upper: f64, elevation: f64| {
            let mut calls = 0;
            integrated_path(
                &profile,
                |_: &LayerState| {
                    calls += 1;
                    1.0
                },
                lower,
                upper,
                elevation,
            )
            .unwrap();
            calls
        };
        for elevation in [0.0, 1.0, 30.0, 90.0] {
            assert_eq!(count(0.0, 100.0, elevation), 224, "{elevation}°");
        }
        assert_eq!(count(10.0, 10.5, 0.0), 8);
        let atmosphere = LayeredAtmosphere::default();
        for (height_m, range_m) in [(2_000.0, 150_000.0), (10_000.0, 300_000.0)] {
            let level = atmosphere
                .between(freq(10.0), height_m, height_m, range_m)
                .unwrap();
            let h_km = height_m / 1_000.0;
            assert_eq!(count(h_km, h_km, level.apparent_elevation_deg), 8);
        }
    }

    // --- Profiles that step ---

    /// Within 1 mm of an anchor the integral takes n(h) − n_a from a
    /// parabola with the profile's slope and curvature, farther away from
    /// the difference of the refractivities.  In the global reference
    /// atmosphere, for anchors at 0.5 m, 2 km, 10 km, 50 km and 1 µm below
    /// the 100 km top, and at 3 m and 0.5 mm below and above the 11.019 km
    /// breakpoint, M − M_a from the near form equals the difference form,
    /// (N(h) − N_a)·10⁻⁶·r + n_a·(h − h_a) worked out here, to 2 × 10⁻¹⁵ km at
    /// a quarter, a half and nine tenths of the way to 1 mm, above and below
    /// the anchor (short of the surface, the top and the breakpoint); and it
    /// meets the difference form at 1 mm to the same.
    ///
    /// **Why:** so close to the anchor the difference of the refractivities
    /// still resolves n to about 10⁻¹⁹, and the parabola must follow it, with
    /// its curvature: without the curvature term, with its sign or its size
    /// wrong, or with a slope taken across the breakpoint, the near form
    /// misses by 10⁻¹³ km or more.  The quadrature tests cannot see this for
    /// the part below a lower endpoint, which only the search for the
    /// grazing height of a dip of less than a millimetre reads.
    #[test]
    fn the_near_forms_meet_the_profile() {
        let profile = global();
        let b_km = 11.019_067_832_000_108;
        let span_km = 1e-6;
        for anchor_km in [
            0.000_5,
            2.0,
            10.0,
            50.0,
            100.0 - 1e-6,
            b_km - 3e-3,
            b_km - 5e-7,
            b_km + 5e-7,
            b_km + 3e-3,
        ] {
            let anchor = Column::new(&profile, Quadrature::STANDARD, anchor_km, 100.0)
                .unwrap()
                .lower;
            let base = state_at(&profile, anchor_km).unwrap();
            let r_a = EARTH_RADIUS_KM + anchor_km;
            let difference = |at: &LayerState| {
                let y = at.height_km - anchor_km;
                (at.refractivity - base.refractivity) * 1e-6 * (r_a + y) + base.refractive_index * y
            };
            for share in [-1.0, -0.9, -0.5, -0.25, 0.25, 0.5, 0.9, 1.0] {
                let h = anchor_km + share * span_km;
                let beyond_breakpoint = (anchor_km < b_km) != (h < b_km);
                if !(0.0..=100.0).contains(&h) || beyond_breakpoint {
                    continue;
                }
                let at = state_at(&profile, h).unwrap();
                let near = anchor.m_rise(h - anchor_km, &at);
                assert_abs_diff_eq!(near, difference(&at), epsilon = 2e-15);
            }
        }
    }

    /// A finer composite rule than `REFERENCE`: panels of 93.75 m, a 64th of
    /// the standard 6 km, with the 16-point rule, so that its nodes resolve a
    /// turning point that lies a few metres from a panel.
    const FINE: Quadrature = Quadrature {
        panel_km: 0.093_75,
        half_rule: &GAUSS_LEGENDRE_16,
        breakpoints: true,
    };

    /// n·r (km) of a state.
    fn nr_km(state: &LayerState) -> f64 {
        state.refractive_index * (EARTH_RADIUS_KM + state.height_km)
    }

    /// The step of n·r (km) at the breakpoint `b_km` of `profile`, from the
    /// states 4 units in the last place below and above it.
    fn nr_step_km<P: VerticalProfile>(profile: &P, b_km: f64) -> f64 {
        let side = |ulps| state_at(profile, super::integral::nudged(b_km, ulps)).unwrap();
        nr_km(&side(4)) - nr_km(&side(-4))
    }

    /// The elevation (degrees, negative) from `h1_km` of the ray whose
    /// invariant n_1·r_1·cos φ is `invariant_km`: cos φ = c / M_1, with
    /// 1 − cos φ = (M_1 − c)/M_1 taken as a difference of the two.
    fn dip_elevation_deg<P: VerticalProfile>(profile: &P, h1_km: f64, invariant_km: f64) -> f64 {
        let m_1 = nr_km(&state_at(profile, h1_km).unwrap());
        -(2.0 * ((m_1 - invariant_km) / (2.0 * m_1)).sqrt().asin()).to_degrees()
    }

    /// The elevation (degrees) at which the ray of a level path reaches its
    /// far end: the bending of the two legs of § 2.2.2 from the grazing
    /// height is ψ − |φ_1| − |φ_end|, so |φ_end| = ψ − bending − |φ_1|.
    fn far_end_elevation_deg(path: &LayeredPathBreakdown) -> f64 {
        (path.central_angle_rad - path.bending_rad).to_degrees() - path.apparent_elevation_deg.abs()
    }

    /// Where n·r steps up with height, a descending ray whose invariant lies
    /// between its values on the two sides of the step cannot level off: no
    /// height solves eq. 20 for it.  In the global reference atmosphere n·r
    /// steps up by 4.6 mm at the 11.019 km breakpoint (the printed base
    /// pressure of ITU-R P.835-7 eq. 3b), and in the seasonal one at 45° in
    /// winter by about 2 m at 10 km (its eq. 15b starts 0.917 K below where
    /// its eq. 15a ends); both steps are measured here from the profile,
    /// 4 units in the last place either side of the breakpoint.  Level paths
    /// at 22.235 GHz from 12 km to 12 km, at elevations 10 %, 50 % and 90 % of
    /// the way across the band
    /// of invariants between the two sides (worked out here from them) are
    /// `None`; at elevations just outside the band on either side, a ray
    /// whose far end climbs at the elevation it started at, as Snell's law
    /// gives two endpoints at one height, to 10⁻¹² of it.
    ///
    /// **Why:** a root search that closes on the step and starts both legs
    /// level just above it traces the ray whose invariant is n·r there,
    /// which belongs to another elevation, and returns it under the caller's:
    /// every elevation in the band then gave the same ray, whose far end
    /// climbed at the band's upper edge (0.965 607 78° in the global profile)
    /// instead of at the caller's elevation.
    #[test]
    fn a_step_up_of_n_r_leaves_rays_with_no_grazing_height() {
        let f = freq(22.235);
        let winter = ReferenceAtmosphere::seasonal(45.0, crate::p835::Season::Winter).unwrap();
        for (profile, b_km, step_mm, outside) in [
            (
                global(),
                11.019_067_832_000_108,
                4.0..5.0,
                [-0.965_607_7, -0.965_610_3],
            ),
            (winter, 10.0, 1_900.0..2_000.0, [-1.3794, -1.3804]),
        ] {
            let what = format!("{profile:?} at {b_km} km");
            assert!(profile.breakpoints_km().contains(&b_km), "{what}");
            let step_km = nr_step_km(&profile, b_km);
            assert!(step_mm.contains(&(step_km * 1e6)), "{what}: {step_km:e} km");
            let side =
                |ulps| nr_km(&state_at(&profile, super::integral::nudged(b_km, ulps)).unwrap());
            let (upper, lower) = (
                dip_elevation_deg(&profile, 12.0, side(4)),
                dip_elevation_deg(&profile, 12.0, side(-4)),
            );
            assert!(
                outside[0] > upper && outside[1] < lower,
                "{what}: {upper}° to {lower}°"
            );
            let atmosphere = LayeredAtmosphere::new(profile);
            for share in [0.1, 0.5, 0.9] {
                let elevation = upper + share * (lower - upper);
                assert_eq!(
                    atmosphere.slant_path(f, 12_000.0, 12_000.0, elevation),
                    None,
                    "{what}, {elevation}°"
                );
            }
            for elevation in outside {
                let path = atmosphere
                    .slant_path(f, 12_000.0, 12_000.0, elevation)
                    .unwrap_or_else(|| panic!("{what}, {elevation}°"));
                assert_relative_eq!(
                    far_end_elevation_deg(&path),
                    elevation.abs(),
                    max_relative = 1e-12
                );
            }
        }
    }

    /// Where n·r steps down with height, the height just above the step is
    /// checked as well as the breakpoint itself, which the profile gives the
    /// value below the step.  In the seasonal reference atmosphere at 45° in
    /// summer the water vapour ends above 15 km (ITU-R P.835-7 eq. 14b), and
    /// n·r falls there by about 0.24 m (measured here): a climb at 0° from
    /// 14 999.9 m or 14 999.99 m to 20 km at 22.235 GHz, whose n·r just above
    /// 15 km is below its invariant, is ducted, `None`; one from 15 000.01 m,
    /// above the step, is a path, and so is one from 15 000 m, on the
    /// breakpoint, whose climbs start from the reading above it
    /// (`climbs_from_a_step_read_the_side_above_and_dips_the_side_below`).  At
    /// 75° in winter, where the water vapour ends above 10 km (P.835-7
    /// eq. 23b), the rays from 11 km at −0.974 983 2° and at −0.975° level
    /// off just above 10 km (between 10 and 10.001 km), the first height
    /// below 11 km at which n·r falls to their invariant: eq. 20 holds there
    /// to 10⁻¹¹ km,
    /// n·r stays above the invariant at every metre from 1 mm above it up to
    /// 11 km, and `slant_path` from 11 km to 11 km is a path.
    ///
    /// **Why:** read at the breakpoint itself, the profile gives the water
    /// vapour of the part below, where n·r is higher, so a check there alone
    /// lets a climbing ray from below the step through, and a descending one
    /// on down, although n·r just above the step is below the ray's
    /// invariant.  The descending
    /// ray then levelled off below the step, and its upward leg crossed a
    /// sliver of height in which n·r is below its invariant, which no node or
    /// eq. 15 boundary resolved: a ray that the method's own rule calls
    /// ducted, 3.4 km from the one that levels off above the step at the far
    /// end, and `None` for rays that level off above it.
    #[test]
    fn a_step_down_of_n_r_is_checked_from_above() {
        use crate::p835::Season;
        let f = freq(22.235);
        let summer = ReferenceAtmosphere::seasonal(45.0, Season::Summer).unwrap();
        let step_km = nr_step_km(&summer, 15.0);
        assert!((-0.25e-3..-0.23e-3).contains(&step_km), "{step_km:e} km");
        let atmosphere = LayeredAtmosphere::new(summer);
        for lower_m in [14_999.9, 14_999.99] {
            assert_eq!(
                atmosphere.slant_path(f, lower_m, 20_000.0, 0.0),
                None,
                "from {lower_m} m"
            );
        }
        for lower_m in [15_000.0, 15_000.01] {
            assert!(
                atmosphere.slant_path(f, lower_m, 20_000.0, 0.0).is_some(),
                "from {lower_m} m"
            );
        }

        let winter = ReferenceAtmosphere::seasonal(75.0, Season::Winter).unwrap();
        assert!(nr_step_km(&winter, 10.0) < -0.1e-3);
        let atmosphere = LayeredAtmosphere::new(winter);
        let n_r = |h: f64| nr_km(&state_at(&winter, h).unwrap());
        for elevation in [-0.974_983_2, -0.975] {
            let h_g = grazing_height_km(&winter, 11.0, elevation).unwrap();
            assert!(h_g > 10.0 && h_g < 10.001, "{elevation}°: {h_g} km");
            let invariant = n_r(11.0) * sin_cos_deg(elevation).1;
            assert_abs_diff_eq!(n_r(h_g), invariant, epsilon = 1e-11);
            let mut h = h_g + 1e-6;
            while h < 11.0 {
                assert!(n_r(h) > invariant, "{elevation}°: at {h} km");
                h += 1e-3;
            }
            assert!(
                atmosphere
                    .slant_path(f, 11_000.0, 11_000.0, elevation)
                    .is_some()
            );
        }
    }

    /// Next to a breakpoint, an anchor's near forms keep to its own side.
    /// From 11 021.843 832 m to 100 km at 22.235 GHz, the grazing height
    /// passes 2 m below the 11.019 km breakpoint of the global reference
    /// atmosphere between −0.067 430 497 440 856 12° and the next `f64` below
    /// it: the central angles there agree to 10⁻¹³ rad (measured:
    /// 1.7 × 10⁻¹⁴ rad, as the grazing height moves by one `f64`).  Against
    /// `FINE`, the standard rule gives the central angle to 10⁻¹³ rad and the
    /// attenuation and the excess length to 10⁻¹¹ of their value, there, for
    /// climbs at 0°, 10⁻⁶°, 0.05° and 0.3° from 4 m, 1 m and 1 mm below and
    /// above the breakpoint to 30 km, and for dips from 12 km and 20 km to the
    /// top whose grazing height lies from 4 m below the breakpoint to 4 m
    /// above it (measured: at most 4.6 × 10⁻¹⁴ rad and 1.1 × 10⁻¹²).
    ///
    /// **Why:** an anchor within 4 m below a breakpoint took the curvature of
    /// n from points 2 m and 4 m above it, across the breakpoint and the step
    /// of the pressure there, and one within 1 mm of it its slope: the
    /// central angle jumped by 1.1 × 10⁻¹¹ rad between the two elevations
    /// above, 0.07 mm at the far end, and missed the finer rule by up to
    /// 2 × 10⁻¹¹ rad on these paths.
    #[test]
    fn an_anchor_next_to_a_breakpoint_reads_its_own_side() {
        let profile = global();
        let b_km = 11.019_067_832_000_108;
        assert!(profile.breakpoints_km().contains(&b_km));
        let totals = |quadrature, lower, upper, elevation| {
            integral_with(&profile, quadrature, 22.235, lower, upper, elevation)
                .unwrap_or_else(|| panic!("{lower}–{upper} km at {elevation}°"))
        };
        let elevation = -0.067_430_497_440_856_12_f64;
        let next = f64::from_bits(elevation.to_bits() + 1);
        let lower_km = 11.021_843_832;
        let column = Column::new(&profile, Quadrature::STANDARD, lower_km, 100.0).unwrap();
        let grazing = |elevation| {
            let (sin_phi, cos_phi) = sin_cos_deg(elevation);
            let k_km = column.lower.nr_km * sin_phi * sin_phi / (1.0 + cos_phi);
            lower_km - column.grazing_depth_km(k_km).unwrap()
        };
        assert!(grazing(elevation) > b_km - 2e-3 && grazing(next) <= b_km - 2e-3);
        let (here, there) = (
            totals(Quadrature::STANDARD, lower_km, 100.0, elevation),
            totals(Quadrature::STANDARD, lower_km, 100.0, next),
        );
        assert_abs_diff_eq!(
            here.central_angle_rad,
            there.central_angle_rad,
            epsilon = 1e-13
        );

        let agree = |lower: f64, upper: f64, elevation: f64| {
            let what = format!("{lower}–{upper} km at {elevation}°");
            let (standard, fine) = (
                totals(Quadrature::STANDARD, lower, upper, elevation),
                totals(FINE, lower, upper, elevation),
            );
            assert_abs_diff_eq!(
                standard.central_angle_rad,
                fine.central_angle_rad,
                epsilon = 1e-13
            );
            assert_relative_eq!(
                standard.attenuation_db,
                fine.attenuation_db,
                max_relative = 1e-11
            );
            assert_relative_eq!(
                standard.excess_path_length_km,
                fine.excess_path_length_km,
                max_relative = 1e-11
            );
            what
        };
        agree(lower_km, 100.0, elevation);
        for off_m in [-4.0, -1.0, -1e-3, 1e-3, 1.0, 4.0] {
            for elevation in [0.0, 1e-6, 0.05, 0.3] {
                agree(b_km + off_m * 1e-3, 30.0, elevation);
            }
        }
        for h1_km in [12.0, 20.0] {
            let column = Column::new(&profile, Quadrature::STANDARD, h1_km, 100.0).unwrap();
            for off_m in [-4.0, -2.0, -1.0, -0.4, 0.4, 1.0, 4.0] {
                let grazing = state_at(&profile, b_km + off_m * 1e-3).unwrap();
                let rise = column.lower.m_rise(grazing.height_km - h1_km, &grazing);
                let elevation = dip_elevation_deg(&profile, h1_km, column.lower.nr_km + rise);
                agree(h1_km, 100.0, elevation);
            }
        }
    }

    /// An anchor fewer than 4 units in the last place from a breakpoint
    /// takes the slope of n on each side from the millimetre of its own
    /// regime beside it.  At 1, 2 and 3 units from the 11.019 km breakpoint
    /// of the global reference atmosphere (where n·r steps, so that an
    /// endpoint this close counts as on the breakpoint, and its climbs start
    /// from the reading above it, on the breakpoint itself) and from the
    /// 23.3065 km one (where only the slope of the water-vapour density
    /// changes, and the anchor stays where the endpoint is):
    ///
    /// - below the breakpoint, level paths at 0.5 GHz whose rays dip 0.81 to
    ///   1.21 mm (1 001 elevations within 10 % of the one whose grazing
    ///   height lies 1 mm down) all have a ray, their central angles grow as
    ///   the elevation falls, with second differences below 10⁻¹² rad
    ///   (measured: 7 × 10⁻¹⁴ rad, against steps of 7.1 to
    ///   7.3 × 10⁻⁹ rad), and `between` finds a ray within 1 mm for each of
    ///   101 ranges spread over those rays;
    /// - above it, climbs through 0.2, 0.5 and 0.9 mm of height at 0°,
    ///   10⁻³° and 0.1° at 22.235 GHz agree with the same climbs from 8 units
    ///   above it, the central angle to 10⁻¹⁴ rad and the attenuation to
    ///   10⁻⁹ of its value (measured: 2.3 × 10⁻¹⁵ rad and 1.4 × 10⁻¹⁰); above
    ///   11.019 km, the climb from 1 to 3 units above is the climb from the
    ///   breakpoint to the same upper endpoint, bit for bit, and it is the
    ///   climb from the breakpoint that agrees with those from 8 units above
    ///   (measured: 8.7 × 10⁻¹⁶ rad and 4.9 × 10⁻¹¹).
    ///
    /// **Why:** such an anchor lies past the last height at which its
    /// regime is read on that side, 4 units short of the breakpoint, and the
    /// fallback took the secant at the far end of the regime instead: the
    /// slope at the surface for an anchor just below 11.019 km, and the one
    /// just below 20.063 km for an anchor just above it.  The parabola below
    /// the anchor then met the refractivities' own difference 1 mm down with
    /// a step, which the search for the grazing height took for one of the
    /// profile's: 456 of the 1 001 elevations had no ray below 11.019 km,
    /// and `between` gave `None` for 38 of the 101 ranges; below the
    /// 23.3065 km kink, where the profile has no step, 5 elevations had no
    /// ray and the central angle bent by 2 × 10⁻⁹ rad in a second
    /// difference.  Above the breakpoint, the climbs' central angles were
    /// off by up to 5.7 × 10⁻⁷ rad, 3.6 m at the far end, and their
    /// attenuation by 3 %.  The anchor of a side of the 11.019 km breakpoint
    /// takes its slope through the same branch, from the height where its
    /// side is read.
    #[test]
    fn an_anchor_units_from_a_breakpoint_takes_the_slope_beside_it() {
        let profile = global();
        let atmosphere = LayeredAtmosphere::default();
        for b_km in [11.019_067_832_000_108, 23.306_509_755_784_646] {
            assert!(profile.breakpoints_km().contains(&b_km));
            for ulps in 1..=3 {
                let lower_km = super::integral::nudged(b_km, -ulps);
                let what = format!("{ulps} units below {b_km} km");
                let pair = EndpointPair::new(&profile, lower_km, lower_km).unwrap();
                let one_mm_down = state_at(&profile, lower_km - ONE_MM_KM).unwrap();
                let elevation_1_mm = dip_elevation_deg(&profile, lower_km, nr_km(&one_mm_down));
                let psi: Vec<f64> = (0..=1_000)
                    .map(|k| {
                        let elevation = elevation_1_mm * (0.9 + 0.2 * f64::from(k) / 1_000.0);
                        pair.central_angle(elevation)
                            .unwrap_or_else(|| panic!("{what} at {elevation}°"))
                    })
                    .collect();
                for three in psi.windows(3) {
                    assert!(three[0] < three[1] && three[1] < three[2], "{what}");
                    let second = three[2] - 2.0 * three[1] + three[0];
                    assert!(second.abs() < 1e-12, "{what}: {second:e} rad");
                }
                // The metres whose kilometres are `lower_km` exactly.
                let lower_m = (-8..=8)
                    .map(|k| super::integral::nudged(lower_km * 1_000.0, k))
                    .find(|m| m / 1_000.0 == lower_km)
                    .unwrap();
                for k in 0..=100 {
                    let psi_star = psi[0] + (psi[1_000] - psi[0]) * f64::from(k) / 100.0;
                    let range_m = chord_m(lower_m, lower_m, psi_star);
                    let what = format!("{what} over {range_m} m");
                    let solved = atmosphere
                        .between(freq(0.5), lower_m, lower_m, range_m)
                        .unwrap_or_else(|| panic!("{what}"));
                    let target =
                        chord_central_angle(lower_km, lower_km, range_m / 1_000.0).unwrap();
                    let miss_km =
                        (solved.central_angle_rad - target).abs() * (PRINTED_R_E_KM + lower_km);
                    assert!(miss_km <= 1.001 * ONE_MM_KM, "{what}: {miss_km:e} km");
                }

                let climb = |ulps: i64, span_km: f64, elevation: f64| {
                    let lower_km = super::integral::nudged(b_km, ulps);
                    let upper_km = lower_km + span_km;
                    integral_with(
                        &profile,
                        Quadrature::STANDARD,
                        22.235,
                        lower_km,
                        upper_km,
                        elevation,
                    )
                    .unwrap()
                };
                // Where n·r steps, an endpoint this close is on the
                // breakpoint.
                let on_breakpoint = nr_step_km(&profile, b_km).abs() > 1e-9;
                for span_km in [2e-7, 5e-7, 9e-7] {
                    for elevation in [0.0, 1e-3, 0.1] {
                        let near = if on_breakpoint {
                            let upper_km = super::integral::nudged(b_km, ulps) + span_km;
                            let from_it = integral_with(
                                &profile,
                                Quadrature::STANDARD,
                                22.235,
                                b_km,
                                upper_km,
                                elevation,
                            );
                            assert_eq!(Some(climb(ulps, span_km, elevation)), from_it);
                            climb(0, span_km, elevation)
                        } else {
                            climb(ulps, span_km, elevation)
                        };
                        let clear = climb(8, span_km, elevation);
                        assert_abs_diff_eq!(
                            near.central_angle_rad,
                            clear.central_angle_rad,
                            epsilon = 1e-14
                        );
                        assert_relative_eq!(
                            near.attenuation_db,
                            clear.attenuation_db,
                            max_relative = 1e-9
                        );
                    }
                }
            }
        }
    }

    /// A leg that starts exactly on a listed breakpoint takes as its
    /// turning point that of the part of the profile above the breakpoint,
    /// where the leg runs.  From exactly the 11.019 km breakpoint of the
    /// global reference atmosphere, whose own value is that of the part
    /// below, 4.6 mm of n·r under the part above, and from exactly the 52 km
    /// breakpoint of the low-latitude profile, where only the slope of the
    /// temperature changes, to 2 km higher at 22.235 GHz: the climbs at 0°
    /// and 10⁻⁹° end within 0.3 mm of one another along the sphere through
    /// the upper endpoint (measured: 0.12 mm apart, what the elevation moves
    /// them), and so does the dip at −10⁻⁹° from 52 km; from 11.019 km,
    /// where the climbing rays read the part above and the dipping rays the
    /// part below, the dips at −10⁻⁹° and −10⁻¹²°, whose leg up from the
    /// breakpoint crosses the step, end within 0.3 mm of one another and
    /// 200 to 400 m short of the climb at 0° (measured: 264 m, the jump of
    /// the central angle at 0° that the step makes); and at 0° and 10⁻⁹° the
    /// standard rule gives the central angle to 10⁻¹⁴ rad and the
    /// attenuation to 10⁻¹² of its value of `FINE`'s (measured:
    /// 5.3 × 10⁻¹⁵ rad and 2.5 × 10⁻¹³).  From exactly 52 km,
    /// the dips at −10⁻⁷° and −10⁻⁶° move the far end from where the 0° ray
    /// ends by what they move it from 1 nm above and below 52 km, on
    /// average, to 0.01 mm (measured: 0.002 mm).  From exactly 20.063 km,
    /// whose own value lies 1.0 mm of n·r under the part above, to 2 km
    /// higher, `between` finds a ray within 1 mm for 21 ranges over 200 m
    /// around the one the 0° ray reaches.
    ///
    /// **Why:** a leg up from such a breakpoint that took the breakpoint
    /// itself as its turning point, as a ray that leaves level does
    /// elsewhere, although n·r of the part above lies above the ray's
    /// invariant there, left the rule an integrand that changes over a few
    /// millimetres of height at the start of a panel kilometres long: a climb
    /// at 0° from 11.019 km that read the breakpoint's own value, the part
    /// below, and turned on the breakpoint ended 221 m beyond the ray at
    /// 10⁻⁹°, and the same leg is that of the dips too shallow to leave the
    /// breakpoint; from 20.063 km `between` gave `None` for the 111 m of
    /// ranges between where the 0° ray ended and where it should have.  A
    /// turning point taken from a fit to the points above the breakpoint
    /// alone, which gives G there to about 10⁻¹⁴ km, put the ray at 10⁻⁹°
    /// from 52 km 16.5 mm short of the one at 0°, and, in a leg that crosses
    /// the breakpoint just above its turning point, the dips at −10⁻⁷° and
    /// −10⁻⁶° from there 9.6 mm and 1.2 mm off.
    /// A climb from 11.019 km that read the part below, the breakpoint's own
    /// value, would end with the dips, not 264 m beyond them; a dip that read
    /// the part above would find no grazing height below it.
    #[test]
    fn a_leg_that_starts_on_a_breakpoint_turns_where_the_part_above_would() {
        use crate::p835::Season;
        let low_latitude = ReferenceAtmosphere::seasonal(0.0, Season::Summer).unwrap();
        for (profile, b_km) in [(global(), 11.019_067_832_000_108), (low_latitude, 52.0)] {
            let what = format!("{profile:?} from {b_km} km");
            assert!(profile.breakpoints_km().contains(&b_km), "{what}");
            let upper_km = b_km + 2.0;
            let totals = |quadrature, elevation| {
                integral_with(&profile, quadrature, 22.235, b_km, upper_km, elevation)
                    .unwrap_or_else(|| panic!("{what} at {elevation}°"))
            };
            let far_end_m = |elevation| {
                let psi = totals(Quadrature::STANDARD, elevation).central_angle_rad;
                psi * (PRINTED_R_E_KM + upper_km) * 1e3
            };
            let at_0 = far_end_m(0.0);
            let apart_m = (far_end_m(1e-9) - at_0).abs();
            assert!(apart_m < 3e-4, "{what} at 10⁻⁹°: {apart_m} m");
            let dip_m = far_end_m(-1e-9);
            if nr_step_km(&profile, b_km).abs() > 1e-9 {
                // The dips read the side below, the climbs the side above.
                let apart_m = (dip_m - far_end_m(-1e-12)).abs();
                assert!(apart_m < 3e-4, "{what} at −10⁻⁹°: {apart_m} m");
                let short_m = at_0 - dip_m;
                assert!((200.0..400.0).contains(&short_m), "{what}: {short_m} m");
            } else {
                let apart_m = (dip_m - at_0).abs();
                assert!(apart_m < 3e-4, "{what} at −10⁻⁹°: {apart_m} m");
            }
            for elevation in [0.0, 1e-9] {
                let (standard, fine) = (
                    totals(Quadrature::STANDARD, elevation),
                    totals(FINE, elevation),
                );
                assert_abs_diff_eq!(
                    standard.central_angle_rad,
                    fine.central_angle_rad,
                    epsilon = 1e-14
                );
                assert_relative_eq!(
                    standard.attenuation_db,
                    fine.attenuation_db,
                    max_relative = 1e-12
                );
            }
        }

        let atmosphere = LayeredAtmosphere::new(low_latitude);
        let far_end_m = |lower_m: f64, elevation: f64| {
            let path = atmosphere
                .slant_path(freq(0.5), lower_m, 54_000.0, elevation)
                .unwrap_or_else(|| panic!("from {lower_m} m at {elevation}°"));
            path.central_angle_rad * (PRINTED_R_E_KM + 54.0) * 1e3
        };
        let moved_m =
            |lower_m: f64, elevation: f64| far_end_m(lower_m, elevation) - far_end_m(lower_m, 0.0);
        for elevation in [-1e-7, -1e-6] {
            let beside_m =
                0.5 * (moved_m(52_000.0 - 1e-6, elevation) + moved_m(52_000.0 + 1e-6, elevation));
            let off_m = (moved_m(52_000.0, elevation) - beside_m).abs();
            assert!(off_m < 1e-5, "at {elevation}°: {off_m} m");
        }

        let profile = global();
        let b_km = 20.063_123_681_701_36;
        assert!(profile.breakpoints_km().contains(&b_km));
        let b_m = b_km * 1e3;
        assert_eq!(b_m / 1e3, b_km);
        let atmosphere = LayeredAtmosphere::default();
        let level = atmosphere
            .slant_path(freq(0.5), b_m, b_m + 2_000.0, 0.0)
            .unwrap();
        let at_0_m = chord_m(b_m, b_m + 2_000.0, level.central_angle_rad);
        for k in -10..=10 {
            let range_m = at_0_m + 10.0 * f64::from(k);
            let solved = atmosphere
                .between(freq(0.5), b_m, b_m + 2_000.0, range_m)
                .unwrap_or_else(|| panic!("over {range_m} m"));
            let psi = chord_central_angle(b_km, b_km + 2.0, range_m / 1e3).unwrap();
            let miss_km = (solved.central_angle_rad - psi).abs() * (PRINTED_R_E_KM + b_km + 2.0);
            assert!(miss_km <= 1.001 * ONE_MM_KM, "{range_m} m: {miss_km:e} km");
        }
    }

    /// An endpoint just beside a round height where the profile steps, as
    /// the [Profiles that step](LayeredAtmosphere#profiles-that-step) docs
    /// give it.  In the seasonal reference atmosphere at 45° in winter, 10 km
    /// takes T from ITU-R P.835-7 eq. 15b, the range above, and ρ from its
    /// eq. 17a, the range below, so that n·r there lies above both sides of
    /// the breakpoint, 4 units in the last place away: by 2.3 to 2.6 m above
    /// the side below and 0.4 to 0.6 m above the side above (measured:
    /// 2.47 m and 0.50 m).  At 22.235 GHz, to 2 km higher:
    ///
    /// - from 10 000.001 m, 1 mm above the step, the climbs at 0° and 10⁻⁶°
    ///   and the dip at −10⁻⁶° are paths, the dips at −0.02° and −0.03° are
    ///   `None`, and the level links over 1 cm, 1 m, 10 m and 100 m, whose
    ///   rays stay above the step, and over 1, 2, 5 and 9 km, whose rays dip
    ///   through it, are paths;
    /// - from 9 999.999 m, 1 mm below it, every one of the elevations from
    ///   −0.06° to 0.03° that the breakpoint's own value would leave without a ray,
    ///   and every one of those ranges, is a path.
    ///
    /// **Why:** these are the bands the docs state for an endpoint just
    /// above a step, which a caller meets a millimetre off a round height:
    /// of elevations, where the rays that leave nearly level meet the step at
    /// once, but not of ranges, which the rays that dip through the step
    /// reach.  A search for the grazing height that took the jump for a root
    /// gives the dips from 10 000.001 m the ray that runs level just above
    /// the step, whose invariant is not theirs; a rule that refused every ray
    /// crossing a step would refuse those from 9 999.999 m, which only climb
    /// into higher n·r; and a solver that stopped at the rays with no grazing
    /// height, as the first bracket does, leaves the level links without a
    /// ray.  The rule by which an endpoint on the breakpoint reads each side
    /// (`an_endpoint_on_a_step_has_a_ray_at_every_elevation_and_range`)
    /// reaches 4 units in the last place and no farther: one that reached a
    /// millimetre would move these bands.
    #[test]
    fn an_endpoint_beside_a_step_has_a_band_of_elevations_but_not_of_ranges() {
        let f = freq(22.235);
        let winter = ReferenceAtmosphere::seasonal(45.0, crate::p835::Season::Winter).unwrap();
        let b_km = 10.0;
        assert!(winter.breakpoints_km().contains(&b_km));
        let side = |ulps| nr_km(&state_at(&winter, super::integral::nudged(b_km, ulps)).unwrap());
        let at = nr_km(&state_at(&winter, b_km).unwrap());
        let (over_below_m, over_above_m) = ((at - side(-4)) * 1e3, (at - side(4)) * 1e3);
        assert!((2.3..2.6).contains(&over_below_m), "{over_below_m} m");
        assert!((0.4..0.6).contains(&over_above_m), "{over_above_m} m");

        let atmosphere = LayeredAtmosphere::new(winter);
        let slant = |lower_m: f64, elevation: f64| {
            atmosphere
                .slant_path(f, lower_m, lower_m + 2_000.0, elevation)
                .is_some()
        };
        let level = |height_m: f64, range_m: f64| {
            atmosphere.between(f, height_m, height_m, range_m).is_some()
        };
        let just_above = 10_000.001;
        for elevation in [-1e-6, 0.0, 1e-6] {
            assert!(slant(just_above, elevation), "at {elevation}°");
        }
        for elevation in [-0.02, -0.03] {
            assert!(!slant(just_above, elevation), "at {elevation}°");
        }
        for range_m in [0.01, 1.0, 10.0, 100.0, 1_000.0, 2_000.0, 5_000.0, 9_000.0] {
            assert!(level(just_above, range_m), "over {range_m} m");
        }

        let just_below = 9_999.999;
        for elevation in [-0.06, -0.049, -0.03, -0.02, -1e-6, 0.0, 1e-6, 0.02, 0.03] {
            assert!(slant(just_below, elevation), "at {elevation}°");
        }
        for range_m in [
            0.01, 1.0, 10.0, 100.0, 1_000.0, 2_000.0, 5_000.0, 9_000.0, 12_000.0,
        ] {
            assert!(level(just_below, range_m), "over {range_m} m");
        }
    }

    /// The metres whose kilometres are `height_km` exactly, among the
    /// `f64` next to `height_km` × 1 000.
    fn metres_of(height_km: f64) -> f64 {
        (-8..=8)
            .map(|k| super::integral::nudged(height_km * 1_000.0, k))
            .find(|m| m / 1_000.0 == height_km)
            .unwrap()
    }

    /// An endpoint exactly on a step: in the seasonal reference atmosphere
    /// at 45° in winter, from exactly 10 000 m, where the breakpoint's own
    /// value lies above both sides of the step
    /// (`an_endpoint_beside_a_step_has_a_band_of_elevations_but_not_of_ranges`),
    /// at 22.235 GHz:
    ///
    /// - `slant_path` to 12 000 m is a path at −0.049°, −0.03°, −10⁻⁶°, 0°,
    ///   10⁻⁶° and 0.02°, inside the band from −0.0504° to 0.0228° that the
    ///   breakpoint's own value would leave without a ray, and at each its far end
    ///   lies within 1 mm of that of the ray at the same elevation from
    ///   5 units in the last place beside 10 km, on the side of the reading
    ///   it starts from: above for the climbs, below for the dips (measured:
    ///   0.51 mm at −10⁻⁶°, what the 5 units of height move a ray that dips
    ///   10⁻¹² km, and at most 0.004 mm at the others); and at −10⁻⁹° and
    ///   −10⁻¹²°, dips too shallow for `f64` heights to leave the breakpoint,
    ///   it is a path, the two ending within 0.3 mm of one another (measured:
    ///   0.11 mm);
    /// - `between` two endpoints at 10 000 m is a ray within 1 mm over each of
    ///   41 ranges spread evenly in logarithm from 1 cm to 11 km, and over
    ///   12 km and 50 km; over 10 m, 1 km and 11 km it leaves at the highest
    ///   elevation that a brute force (`joining_rays`, with trial rays about
    ///   those that level off at each side of the breakpoints) finds between
    ///   two endpoints 5 units below 10 km, to 10⁻⁷° (measured: at most
    ///   4 × 10⁻⁹°, what the 5 units of height move it).
    ///
    /// **Why:** rays given n·r of the breakpoint's own value, which lies
    /// above both sides here, met the step as soon as they left: no ray
    /// within about 0.05° of the horizontal had a path, and the level links
    /// were joined only by rays that dip through the step, 0.05° or more
    /// below the horizontal, where over 1 km the ray found here leaves at
    /// −0.004°.  A tolerance scaled to the range, as 2 mm over 10 m, would
    /// accept a climb for the shortest of these links.  Dips given the part
    /// above find no grazing height below the step, and climbs given the
    /// part below enter the part above at the step's 2 m of n·r and end
    /// kilometres short.  A dip whose grazing height rounds to the
    /// endpoint's own, but whose turning point took the value the profile
    /// itself gives at that height, carried an invariant 2.5 m of n·r above
    /// the side below and was ducted in the part above.
    #[test]
    fn an_endpoint_on_a_step_has_a_ray_at_every_elevation_and_range() {
        let f = freq(22.235);
        let winter = ReferenceAtmosphere::seasonal(45.0, crate::p835::Season::Winter).unwrap();
        let b_km = 10.0;
        assert!(winter.breakpoints_km().contains(&b_km));
        let atmosphere = LayeredAtmosphere::new(winter);
        for elevation in [-0.049, -0.03, -1e-6, 0.0, 1e-6, 0.02] {
            let on = atmosphere
                .slant_path(f, 10_000.0, 12_000.0, elevation)
                .unwrap_or_else(|| panic!("at {elevation}°"));
            let beside_km = super::integral::nudged(b_km, if elevation >= 0.0 { 5 } else { -5 });
            let beside = atmosphere
                .slant_path(f, metres_of(beside_km), 12_000.0, elevation)
                .unwrap();
            let apart_km =
                (on.central_angle_rad - beside.central_angle_rad).abs() * (PRINTED_R_E_KM + 12.0);
            assert!(apart_km < ONE_MM_KM, "at {elevation}°: {apart_km:e} km");
        }
        let shallow = [-1e-9, -1e-12].map(|elevation| {
            atmosphere
                .slant_path(f, 10_000.0, 12_000.0, elevation)
                .unwrap_or_else(|| panic!("at {elevation}°"))
                .central_angle_rad
        });
        let apart_km = (shallow[0] - shallow[1]).abs() * (PRINTED_R_E_KM + 12.0);
        assert!(apart_km < 3e-7, "{apart_km:e} km");
        let ranges_m = (0..=40)
            .map(|k| 0.01 * (1.1e6_f64).powf(f64::from(k) / 40.0))
            .chain([12_000.0, 50_000.0]);
        for range_m in ranges_m {
            let what = format!("at 10 000 m over {range_m} m");
            let path = atmosphere
                .between(f, 10_000.0, 10_000.0, range_m)
                .unwrap_or_else(|| panic!("{what}"));
            let psi = chord_central_angle(b_km, b_km, range_m / 1e3).unwrap();
            let miss_km = (path.central_angle_rad - psi).abs() * (PRINTED_R_E_KM + b_km);
            assert!(miss_km <= 1.001 * ONE_MM_KM, "{what}: {miss_km:e} km");
        }
        let below_km = super::integral::nudged(b_km, -5);
        for range_km in [0.01, 1.0, 11.0] {
            let got = atmosphere
                .between(f, 10_000.0, 10_000.0, range_km * 1e3)
                .unwrap()
                .apparent_elevation_deg;
            let psi = chord_central_angle(below_km, below_km, range_km).unwrap();
            let pair = EndpointPair::new(&winter, below_km, below_km).unwrap();
            let rays = joining_rays(&pair, &winter, psi, 3_000, &side_anchors(&winter, below_km));
            assert_abs_diff_eq!(got, rays[0], epsilon = 1e-7);
        }
    }

    /// Which reading of the profile each ray starts from at an endpoint on a
    /// breakpoint where the profile steps.  At 45° in winter from exactly
    /// 10 km, where n·r steps up with height by about 2 m, and at 45° in
    /// summer from exactly 15 km, where the end of the water vapour steps it
    /// down by 0.24 m, at 22.235 GHz:
    ///
    /// - the climbs at 0°, 10⁻³° and 0.02° to 2 km higher equal the climbs
    ///   from 5 units in the last place above the breakpoint to the same
    ///   height, the dips at −0.02° and −0.05° those from 5 units below it,
    ///   and the level paths at −10⁻³° and −0.02° those between two
    ///   endpoints 5 units below it: the central angle and the bending to
    ///   10⁻¹³ rad, the attenuation and the excess length to 10⁻⁹ of their
    ///   value (measured: 4.9 × 10⁻¹⁵ rad and 1.3 × 10⁻¹⁰);
    /// - from 15 km, the dips at −10⁻³°, −10⁻⁸° and −10⁻⁹° to 2 km higher are
    ///   `None`, as they are from 5 units below: each leg back up meets the
    ///   part above with n·r 0.24 m under its invariant, a duct of no
    ///   thickness.
    ///
    /// **Why:** a climb from such an endpoint runs through the part above
    /// and a dip first through the part below, so the invariant of eq. 12,
    /// the anchor of G and the turning point of each must come from that
    /// side.  Each wrong choice fails here: climbs given the part below take
    /// another ray in winter and are ducted in summer at 0° and 10⁻³°; dips
    /// given the part above find no grazing height in winter and dip some
    /// 0.3 m deeper in summer; and the breakpoint's own value, which lies
    /// above both sides in winter and is the side below in summer, fails
    /// both ways in winter and for the climbs in summer.  The dips at
    /// −10⁻⁸° and −10⁻⁹° level off closer to the endpoint than `f64` heights
    /// resolve, so their leg back up starts on the breakpoint and only the
    /// duct check at the check heights above the endpoint sees the step: one
    /// that measured from the reading the climbs start from gave them a
    /// path.
    #[test]
    fn climbs_from_a_step_read_the_side_above_and_dips_the_side_below() {
        use crate::p835::Season;
        let nudged = super::integral::nudged;
        let winter = ReferenceAtmosphere::seasonal(45.0, Season::Winter).unwrap();
        let summer = ReferenceAtmosphere::seasonal(45.0, Season::Summer).unwrap();
        for (profile, b_km) in [(winter, 10.0), (summer, 15.0)] {
            assert!(profile.breakpoints_km().contains(&b_km));
            assert!(nr_step_km(&profile, b_km).abs() > 1e-4);
            let path = |lower_km, upper_km, elevation| {
                integrated_path(&profile, line_sums(22.235), lower_km, upper_km, elevation)
            };
            let (above, below) = (nudged(b_km, 5), nudged(b_km, -5));
            let cases = [
                (0.0, (b_km, b_km + 2.0), (above, b_km + 2.0)),
                (1e-3, (b_km, b_km + 2.0), (above, b_km + 2.0)),
                (0.02, (b_km, b_km + 2.0), (above, b_km + 2.0)),
                (-0.02, (b_km, b_km + 2.0), (below, b_km + 2.0)),
                (-0.05, (b_km, b_km + 2.0), (below, b_km + 2.0)),
                (-1e-3, (b_km, b_km), (below, below)),
                (-0.02, (b_km, b_km), (below, below)),
            ];
            for (elevation, (lower, upper), (lower_ref, upper_ref)) in cases {
                let what = format!("{profile:?} from {lower} to {upper} km at {elevation}°");
                let on = path(lower, upper, elevation).unwrap_or_else(|| panic!("{what}"));
                let side = path(lower_ref, upper_ref, elevation).unwrap();
                assert_abs_diff_eq!(
                    on.central_angle_rad,
                    side.central_angle_rad,
                    epsilon = 1e-13
                );
                assert_abs_diff_eq!(on.bending_rad, side.bending_rad, epsilon = 1e-13);
                assert_relative_eq!(on.attenuation_db, side.attenuation_db, max_relative = 1e-9);
                assert_relative_eq!(
                    on.excess_path_length_km,
                    side.excess_path_length_km,
                    max_relative = 1e-9
                );
            }
            if b_km == 15.0 {
                for elevation in [-1e-3, -1e-8, -1e-9] {
                    assert_eq!(path(b_km, b_km + 2.0, elevation), None, "{elevation}°");
                    assert_eq!(path(below, b_km + 2.0, elevation), None, "{elevation}°");
                }
            }
        }
    }

    /// A path that ends on a breakpoint where the profile steps ends on the
    /// reading of the part below it, through which it climbs to the
    /// endpoint.  At 45° in winter from 8 km to exactly 10 km at 22.235 GHz,
    /// for the climbs at 0° and 0.3° and the dip at −0.3°: the bending,
    /// φ_1 − φ_end + ψ, equals that of the same ray to 5 units in the last
    /// place below 10 km to 10⁻¹³ rad, and so does the central angle
    /// (measured: 1 × 10⁻¹⁷ and 6 × 10⁻¹⁷ rad); it
    /// lies more than 10⁻⁶ rad from the bending of the ray to 5 units above
    /// 10 km, which crosses the step and ends in the side above (measured:
    /// 1.24 × 10⁻⁵ rad); and the path to 3 units above 10 km, which counts as
    /// on the breakpoint, is the path to 10 km, bit for bit.
    ///
    /// **Why:** the ray's final elevation follows from n·r where it ends, and
    /// the breakpoint's own value, 2.47 m of n·r above the side below here,
    /// or the side above would put it off by more than 10⁻⁵ rad, as much of
    /// the ray's bending as the last kilometres give.  An endpoint a few units
    /// above the breakpoint that kept its height would cross the step on its
    /// last units of height and end in the side above.
    #[test]
    fn a_path_that_ends_on_a_step_ends_on_the_reading_below() {
        let nudged = super::integral::nudged;
        let winter = ReferenceAtmosphere::seasonal(45.0, crate::p835::Season::Winter).unwrap();
        let b_km = 10.0;
        let path = |upper_km, elevation| {
            integrated_path(&winter, line_sums(22.235), 8.0, upper_km, elevation).unwrap()
        };
        for elevation in [0.0, 0.3, -0.3] {
            let on = path(b_km, elevation);
            let below = path(nudged(b_km, -5), elevation);
            let above = path(nudged(b_km, 5), elevation);
            assert_abs_diff_eq!(on.bending_rad, below.bending_rad, epsilon = 1e-13);
            assert_abs_diff_eq!(
                on.central_angle_rad,
                below.central_angle_rad,
                epsilon = 1e-13
            );
            let off = (on.bending_rad - above.bending_rad).abs();
            assert!(off > 1e-6, "at {elevation}°: {off:e} rad");
            assert_eq!(path(nudged(b_km, 3), elevation), on, "at {elevation}°");
        }
    }

    /// `between` and `one_way_loss` are symmetric in their two endpoints, bit
    /// for bit, when one of them sits on a breakpoint where the profile
    /// steps, at 22.235 GHz: at 45° in winter from exactly
    /// 10 km to 12 km and from 8 km to exactly 10 km, and level at 10 km;
    /// at 45° in summer from exactly 15 km to 17 km and from 13 km to
    /// exactly 15 km; over ranges from 1 km to 400 km, among them 165 km
    /// from 15 km to 17 km, which lies in the band of links rising 2 km from
    /// that step that no ray reaches, `None` both ways.
    ///
    /// **Why:** the reading a ray takes depends on the endpoint's role: at
    /// the lower endpoint it follows the sign of the ray's elevation, and at
    /// the upper one it is always the reading below.  A rule applied to the
    /// first endpoint of the call rather than to the lower one, or one that
    /// chose the upper endpoint's side from the ray's direction at the call's
    /// first endpoint, would change the ray, or give `None`, with the
    /// endpoints swapped.
    #[test]
    fn swapping_the_endpoints_on_a_step_gives_the_same_result() {
        use crate::p835::Season;
        let f = freq(22.235);
        let conditions = AtmosphericConditions::default();
        let winter =
            LayeredAtmosphere::new(ReferenceAtmosphere::seasonal(45.0, Season::Winter).unwrap());
        let summer =
            LayeredAtmosphere::new(ReferenceAtmosphere::seasonal(45.0, Season::Summer).unwrap());
        let cases: [(&LayeredAtmosphere<ReferenceAtmosphere>, f64, f64, &[f64]); 5] = [
            (
                &winter,
                10_000.0,
                12_000.0,
                &[5.0, 50.0, 150.0, 170.0, 250.0],
            ),
            (&winter, 8_000.0, 10_000.0, &[5.0, 50.0, 150.0, 300.0]),
            (&winter, 10_000.0, 10_000.0, &[1.0, 100.0, 400.0]),
            (
                &summer,
                15_000.0,
                17_000.0,
                &[5.0, 100.0, 165.0, 170.0, 250.0],
            ),
            (&summer, 13_000.0, 15_000.0, &[5.0, 100.0, 300.0]),
        ];
        for (atmosphere, a_m, b_m, ranges_km) in cases {
            for &range_km in ranges_km {
                let what = format!("{a_m}–{b_m} m over {range_km} km");
                let range_m = range_km * 1e3;
                let forward = atmosphere.between(f, a_m, b_m, range_m);
                assert_eq!(forward.is_none(), range_km == 165.0, "{what}");
                assert_eq!(forward, atmosphere.between(f, b_m, a_m, range_m), "{what}");
                assert_eq!(
                    atmosphere.one_way_loss(f, a_m, b_m, range_m, &conditions),
                    atmosphere.one_way_loss(f, b_m, a_m, range_m, &conditions),
                    "{what}"
                );
            }
        }
    }

    /// Which endpoints count as on a breakpoint: those whose height lies
    /// within 4 units in the last place of a listed breakpoint where the
    /// profile steps, the heights at which the model reads the two sides.
    /// At 45° in winter at 22.235 GHz, from each height 1 to 4 units below
    /// and above 10 km, the climb at 0° and the dip at −10⁻³° to 12 km, the
    /// level link over 1 km and the links to 12 km over 40 ranges spread
    /// evenly in logarithm from 2.1 to 300 km are those from exactly 10 km,
    /// bit for bit.  From 5 units below, the climb at 0° reads n·r of that
    /// height as the profile gives it, the side below, and ends more than
    /// 1 km short of the one from 10 km; from 5 units above, the dip at
    /// −10⁻³° reads the side above and finds no grazing height, `None`.  As
    /// the integral places them, a lower endpoint 2 units above 10 km and an
    /// upper one 3 units below it lie on 10 km; in the global reference
    /// atmosphere, a lower endpoint 2 units above and an upper one 2 units
    /// below its 23.3065 km breakpoint, where only the slope of the water
    /// vapour changes, and its 91 km one, where only the curvature of the
    /// temperature changes, keep their heights.
    ///
    /// **Why:** a height given in metres can come out a unit or two off the
    /// breakpoint in kilometres.  A criterion of exact equality leaves such
    /// an endpoint on one side, where its climbs from below the step, or its
    /// dips from above it, meet the step at once, as from the breakpoint's
    /// own value; one that reached further than the side readings would move
    /// endpoints that already lie on the side their rays read; and one that
    /// moved an endpoint beside a breakpoint where nothing steps would change
    /// a path that needs no change: at 91 km the rounding of the profile's
    /// own pressure passes the round-off bound of the rises, and a test of a
    /// step that took the rises as they are moved endpoints there.  The
    /// angle of the chord is taken between the endpoints as placed: from the
    /// caller's heights it moved the ray of about a third of those links in
    /// its last bits.
    #[test]
    fn an_endpoint_within_4_units_of_a_step_is_on_it() {
        let nudged = super::integral::nudged;
        let f = freq(22.235);
        let winter = LayeredAtmosphere::new(
            ReferenceAtmosphere::seasonal(45.0, crate::p835::Season::Winter).unwrap(),
        );
        let slant =
            |lower_m: f64, elevation: f64| winter.slant_path(f, lower_m, 12_000.0, elevation);
        let level = |height_m: f64| winter.between(f, height_m, height_m, 1_000.0);
        let rising = |lower_m: f64| {
            (0..40)
                .map(|k| 2_100.0 * (300_000.0_f64 / 2_100.0).powf(f64::from(k) / 39.0))
                .map(|range_m| winter.between(f, lower_m, 12_000.0, range_m))
                .collect::<Vec<_>>()
        };
        let on_m = 10_000.0;
        for ulps in [-4, -3, -2, -1, 1, 2, 3, 4] {
            let lower_m = metres_of(nudged(10.0, ulps));
            for elevation in [0.0, -1e-3] {
                assert_eq!(
                    slant(lower_m, elevation),
                    slant(on_m, elevation),
                    "{ulps}, {elevation}°"
                );
            }
            assert_eq!(level(lower_m), level(on_m), "{ulps}");
            assert_eq!(rising(lower_m), rising(on_m), "{ulps}");
        }
        let far_end_km =
            |path: LayeredPathBreakdown| path.central_angle_rad * (PRINTED_R_E_KM + 12.0);
        let short_km = far_end_km(slant(on_m, 0.0).unwrap())
            - far_end_km(slant(metres_of(nudged(10.0, -5)), 0.0).unwrap());
        assert!(short_km > 1.0, "{short_km} km");
        assert_eq!(slant(metres_of(nudged(10.0, 5)), -1e-3), None);

        let placed = |profile: &ReferenceAtmosphere, lower_km: f64, upper_km: f64| {
            Column::new(profile, Quadrature::STANDARD, lower_km, upper_km)
                .unwrap()
                .endpoints_km()
        };
        let seasonal = winter.profile();
        assert_eq!(placed(seasonal, nudged(10.0, 2), 12.0), (10.0, 12.0));
        assert_eq!(placed(seasonal, 8.0, nudged(10.0, -3)), (8.0, 10.0));
        let global = ReferenceAtmosphere::global();
        for b_km in [23.306_509_755_784_646, 91.0] {
            assert!(global.breakpoints_km().contains(&b_km), "{b_km} km");
            let (above, below) = (nudged(b_km, 2), nudged(b_km, -2));
            assert_eq!(placed(&global, above, b_km + 2.0), (above, b_km + 2.0));
            assert_eq!(placed(&global, b_km - 2.0, below), (b_km - 2.0, below));
        }
    }

    /// An endpoint on a step down of less than 4 mm whose own value is the
    /// side above: at 45° in summer, where n·r falls by 3.6 mm going up
    /// through 47 km and 47 km takes the value of the side above (both
    /// measured here, 4 units in the last place away), the level links
    /// between two endpoints at exactly 47 000 m, over 201 ranges spread
    /// evenly in logarithm from 1 mm to 500 m, each have a ray within 1 mm,
    /// at 0.5 GHz.
    ///
    /// **Why:** the dipping rays read the side below, whose n·r lies 3.6 mm
    /// above the breakpoint's own value.  An endpoint that gave them its own
    /// value dipped through the step and left the links up to about 430 m
    /// without a ray.  A leg thinner than a few hundred units in the last
    /// place, as those of the shortest links are, has nodes that round to
    /// the endpoint's height; one whose nodes took the value the profile
    /// itself gives there met n·r of the side above, below the ray's
    /// invariant, and was ducted: 44 of the 201 links got `None`.  A level
    /// link ends where it starts, so these links pin the state kept at both
    /// endpoint heights together, not the one for the lower endpoint alone.
    #[test]
    fn a_level_link_on_a_small_step_down_has_a_ray() {
        let summer = ReferenceAtmosphere::seasonal(45.0, crate::p835::Season::Summer).unwrap();
        let b_km = 47.0;
        assert!(summer.breakpoints_km().contains(&b_km));
        let step_km = nr_step_km(&summer, b_km);
        assert!((-4e-6..-3e-6).contains(&step_km), "{step_km:e} km");
        let side = |ulps| nr_km(&state_at(&summer, super::integral::nudged(b_km, ulps)).unwrap());
        assert_eq!(nr_km(&state_at(&summer, b_km).unwrap()), side(4));
        let atmosphere = LayeredAtmosphere::new(summer);
        for k in 0..=200 {
            let range_m = 1e-3 * (5e5_f64).powf(f64::from(k) / 200.0);
            let what = format!("over {range_m} m");
            let path = atmosphere
                .between(freq(0.5), 47_000.0, 47_000.0, range_m)
                .unwrap_or_else(|| panic!("{what}"));
            let psi = chord_central_angle(b_km, b_km, range_m / 1e3).unwrap();
            let miss_km = (path.central_angle_rad - psi).abs() * (PRINTED_R_E_KM + b_km);
            assert!(miss_km <= 1.001 * ONE_MM_KM, "{what}: {miss_km:e} km");
        }
    }

    /// `between` from an endpoint on a step, on links that rise past it, at
    /// 22.235 GHz: at 45° in winter from exactly 10 000 m to 12 000 m over
    /// 150, 160, 163, 165, 168 and 170 km, and at 45° in summer from exactly
    /// 15 000 m to 17 000 m over 150, 160, 163, 168 and 170 km, ranges on
    /// both sides of the one the 0° ray reaches (166.8 km and 163.47 km),
    /// every solved elevation below 1°, and from 10 000 m in winter to the
    /// 100 km top over 300 km, at 16.2°: the result is the integral at its
    /// elevation and `slant_path` there, bit for bit.  At that elevation the
    /// ray from 5 units in the last place above the step, for a climb, or
    /// below it, for a dip, ends within 2 mm of the range's central angle
    /// along the sphere through the upper endpoint: the solver's 1 mm and
    /// what the 5 units of height move the ray (measured: at most 0.29 mm).
    ///
    /// **Why:** the solver must take the reading of the step by the sign of
    /// each elevation it tries, as `slant_path` does for the elevation it is
    /// given.  One that gave all its trial rays one reading, chosen by the
    /// sign of the chord's own elevation or by whether the link rises,
    /// returns an elevation whose ray `slant_path` does not trace, and one
    /// that skipped the rule for a path that ends at the top moves that ray
    /// by about 25 cm at the far end.
    #[test]
    fn between_from_a_step_is_slant_path_at_its_elevation() {
        use crate::p835::Season;
        let nudged = super::integral::nudged;
        let f = freq(22.235);
        let winter = ReferenceAtmosphere::seasonal(45.0, Season::Winter).unwrap();
        let summer = ReferenceAtmosphere::seasonal(45.0, Season::Summer).unwrap();
        let cases: [(ReferenceAtmosphere, f64, f64, &[f64]); 3] = [
            (
                winter,
                10.0,
                12.0,
                &[150.0, 160.0, 163.0, 165.0, 168.0, 170.0],
            ),
            (summer, 15.0, 17.0, &[150.0, 160.0, 163.0, 168.0, 170.0]),
            (winter, 10.0, 100.0, &[300.0]),
        ];
        for (profile, b_km, upper_km, ranges_km) in cases {
            let atmosphere = LayeredAtmosphere::new(profile);
            let (b_m, upper_m) = (b_km * 1e3, upper_km * 1e3);
            for &range_km in ranges_km {
                let what = format!("{profile:?} from {b_km} to {upper_km} km over {range_km} km");
                let got = atmosphere
                    .between(f, b_m, upper_m, range_km * 1e3)
                    .unwrap_or_else(|| panic!("{what}"));
                let elevation = got.apparent_elevation_deg;
                let traced =
                    integrated_path(&profile, line_sums(22.235), b_km, upper_km, elevation);
                let traced = LayeredPathBreakdown::from_totals(traced.unwrap(), elevation);
                assert_eq!(got, traced, "{what}");
                assert_eq!(
                    atmosphere.slant_path(f, b_m, upper_m, elevation),
                    Some(got),
                    "{what}"
                );
                let beside_km = nudged(b_km, if elevation >= 0.0 { 5 } else { -5 });
                let beside = integrated_path(&profile, |_| 0.0, beside_km, upper_km, elevation);
                let psi = chord_central_angle(b_km, upper_km, range_km).unwrap();
                let miss_km =
                    (beside.unwrap().central_angle_rad - psi).abs() * (PRINTED_R_E_KM + upper_km);
                assert!(miss_km < 2.0 * ONE_MM_KM, "{what}: {miss_km:e} km");
            }
        }
    }

    /// `earth_space` and the lowest dipping ray from an endpoint on a step:
    /// at 45° in winter from exactly 10 000 m, at 22.235 GHz,
    ///
    /// - `earth_space` at −0.03°, 0° and 0.02° is a path whose bending and
    ///   central angle agree to 10⁻¹³ rad, and whose attenuation and excess
    ///   length to 10⁻⁹ of their value, with `earth_space` from 5 units in
    ///   the last place above 10 km for the climbs and below it for the dip
    ///   (measured: 6.9 × 10⁻¹⁵ rad and 3.2 × 10⁻¹³);
    /// - `slant_path` to 12 000 m is `None` at −2.975°, whose ray reaches the
    ///   surface before it levels off, and a path at −2.9747°, from 10 000 m
    ///   and from 5 units below it alike.
    ///
    /// **Why:** a path to the top of the profile ends where its legs end, and
    /// a rule for the lower endpoint that was skipped for such a path leaves
    /// `earth_space` from a round height to the breakpoint's own value, with
    /// no path near the horizontal here.  The ray that grazes the surface,
    /// the lowest a dip can go, has its invariant from the reading below the
    /// step; taken from the breakpoint's own value, 2.5 m of n·r above that
    /// reading, the surface's rounding allowance took rays that reach the
    /// ground, down to −2.9752°, for ones that graze it.
    #[test]
    fn earth_space_and_the_lowest_dip_from_a_step_follow_the_rule() {
        let nudged = super::integral::nudged;
        let f = freq(22.235);
        let winter = ReferenceAtmosphere::seasonal(45.0, crate::p835::Season::Winter).unwrap();
        let atmosphere = LayeredAtmosphere::new(winter);
        for elevation in [-0.03, 0.0, 0.02] {
            let what = format!("earth_space at {elevation}°");
            let on = atmosphere
                .earth_space(f, 10_000.0, elevation)
                .unwrap_or_else(|| panic!("{what}"));
            let beside_km = nudged(10.0, if elevation >= 0.0 { 5 } else { -5 });
            let side = atmosphere
                .earth_space(f, metres_of(beside_km), elevation)
                .unwrap();
            assert_abs_diff_eq!(on.bending_rad, side.bending_rad, epsilon = 1e-13);
            assert_abs_diff_eq!(
                on.central_angle_rad,
                side.central_angle_rad,
                epsilon = 1e-13
            );
            assert_relative_eq!(
                on.attenuation.value(),
                side.attenuation.value(),
                max_relative = 1e-9
            );
            assert_relative_eq!(
                on.excess_path_length_m,
                side.excess_path_length_m,
                max_relative = 1e-9
            );
        }
        for lower_m in [10_000.0, metres_of(nudged(10.0, -5))] {
            let slant = |elevation| atmosphere.slant_path(f, lower_m, 12_000.0, elevation);
            assert_eq!(slant(-2.975), None, "from {lower_m} m");
            assert!(slant(-2.9747).is_some(), "from {lower_m} m");
        }
    }

    /// An upper endpoint above the top of a profile that lists a step
    /// exactly 4 units in the last place below its top (`TopStep`, the global
    /// reference atmosphere with 50 K more above that breakpoint, so that
    /// n·r steps down there by about 0.17 mm): at 22.235 GHz, `slant_path`
    /// from 1 km to 200 km at 0.5° and `between` from 1 km to 35 786 km over
    /// 38 000 km agree with the same calls through the profile whose step
    /// lies 5 units below its top, which no endpoint near the top is on: the
    /// central angle and the bending to 10⁻¹² rad, the attenuation to 10⁻⁹
    /// of its value.  `earth_space` from 1 km at 0.5°, whose upper endpoint
    /// is the top itself and so lies on the step 4 units below it, is
    /// `slant_path` to that step, bit for bit.
    ///
    /// **Why:** the legs of a path to an endpoint above the top end at the
    /// top, and a check for an upper endpoint on a step made at that height
    /// rather than at the endpoint's own moved the endpoint, 100 km higher,
    /// onto the breakpoint: `slant_path` then left out the straight part of
    /// the ray above the top, 0.07 rad of central angle, and `between` found
    /// no ray to the geostationary height.
    #[test]
    fn an_endpoint_above_the_top_stays_off_a_step_below_it() {
        /// The global reference atmosphere, 50 K warmer above a breakpoint
        /// that it lists this many units in the last place below its top.
        #[derive(Debug, Clone, Copy)]
        struct TopStep(i64);
        impl TopStep {
            fn step_km(self) -> f64 {
                super::integral::nudged(100.0, -self.0)
            }
        }
        impl VerticalProfile for TopStep {
            fn at(&self, height_km: f64) -> Option<ProfilePoint> {
                let point = global().at(height_km)?;
                Some(if height_km > self.step_km() {
                    ProfilePoint {
                        temperature_k: point.temperature_k + 50.0,
                        ..point
                    }
                } else {
                    point
                })
            }
            fn top_km(&self) -> f64 {
                100.0
            }
            fn breakpoints_km(&self) -> Vec<f64> {
                let mut breaks = global().breakpoints_km();
                breaks.push(self.step_km());
                breaks
            }
        }
        let f = freq(22.235);
        let step_km = nr_step_km(&TopStep(5), TopStep(5).step_km());
        assert!((-3e-7..-1e-7).contains(&step_km), "{step_km:e} km");
        let calls = |profile: TopStep| {
            let atmosphere = LayeredAtmosphere::new(profile);
            [
                atmosphere.slant_path(f, 1_000.0, 200_000.0, 0.5),
                atmosphere.between(f, 1_000.0, 35_786_000.0, 38_000_000.0),
            ]
        };
        for (near, clear) in calls(TopStep(4)).into_iter().zip(calls(TopStep(5))) {
            let (near, clear) = (near.unwrap(), clear.unwrap());
            assert_abs_diff_eq!(
                near.central_angle_rad,
                clear.central_angle_rad,
                epsilon = 1e-12
            );
            assert_abs_diff_eq!(near.bending_rad, clear.bending_rad, epsilon = 1e-12);
            assert_relative_eq!(
                near.attenuation.value(),
                clear.attenuation.value(),
                max_relative = 1e-9
            );
        }
        let atmosphere = LayeredAtmosphere::new(TopStep(4));
        assert_eq!(
            atmosphere.earth_space(f, 1_000.0, 0.5),
            atmosphere.slant_path(f, 1_000.0, metres_of(TopStep(4).step_km()), 0.5)
        );
    }

    /// The drop K = M_1 − c (km) from the lower endpoint of `column` of the
    /// ray whose grazing height lies `units` units in the last place of
    /// height above the breakpoint `b_km`, closer to it than the check height
    /// 4 units up: that check height's drop plus the rise of n·r over the
    /// units between them, at the slope of n·r over the metre above the
    /// check height.
    fn drop_km_units_above<P: VerticalProfile>(
        column: &Column<'_, P>,
        profile: &P,
        b_km: f64,
        units: f64,
    ) -> f64 {
        let lower_km = column.lower.height_km();
        let rise = |h_km: f64| {
            let at = state_at(profile, h_km).unwrap();
            column.lower.m_rise(h_km - lower_km, &at)
        };
        let side_km = super::integral::nudged(b_km, 4);
        let slope = (rise(side_km + 1e-3) - rise(side_km)) / 1e-3;
        let ulp_km = side_km - super::integral::nudged(b_km, 3);
        -rise(side_km) + (4.0 - units) * ulp_km * slope
    }

    /// The drop K = M_1 − c (km) from the lower endpoint of `column` of the
    /// ray whose grazing height lies `units` (negative) units in the last
    /// place of height below the breakpoint `b_km`, in the part of the
    /// profile below it: the drop of the check height 4 units below the
    /// breakpoint, moved by the change of n·r over the units between them, at
    /// the slope of n·r over the metre below that check height.
    fn drop_km_units_below<P: VerticalProfile>(
        column: &Column<'_, P>,
        profile: &P,
        b_km: f64,
        units: f64,
    ) -> f64 {
        let lower_km = column.lower.height_km();
        let rise = |h_km: f64| {
            let at = state_at(profile, h_km).unwrap();
            column.lower.m_rise(h_km - lower_km, &at)
        };
        let side_km = super::integral::nudged(b_km, -4);
        let slope = (rise(side_km) - rise(side_km - 1e-3)) / 1e-3;
        let ulp_km = super::integral::nudged(b_km, -3) - side_km;
        -rise(side_km) - (units + 4.0) * ulp_km * slope
    }

    /// The elevation (degrees, 0° and above) of the climb from the lower
    /// endpoint of `column` whose drop K is `k_km`: 2 sin²(φ/2) = K / M_1.
    fn elevation_deg_of_k<P>(column: &Column<'_, P>, k_km: f64) -> f64 {
        (2.0 * (k_km / (2.0 * column.lower.nr_km)).sqrt().asin()).to_degrees()
    }

    /// A climb from a few units in the last place above a breakpoint whose
    /// own value lies above the part of the profile above it takes its
    /// virtual turning point from that part.  At 45° in summer 15 km takes
    /// the water vapour of the part below, 0.24 m of n·r above the part
    /// above, and at 60° in winter 10 km does (0.12 m).  From 5 to 16 units
    /// above each, to 2 km higher at 22.235 GHz, the climbs at 5 × 10⁻⁸° to
    /// 1.5 × 10⁻⁷°, whose turning points lie a few units below the endpoint
    /// (for some of them between the breakpoint and the check height 4 units
    /// above it), agree with the climbs from 1 000 units above at the same
    /// elevations: the far end to 0.2 mm, the attenuation to 2 × 10⁻⁹ of its
    /// value and the bending to 5 × 10⁻¹¹ rad (measured: 0.079 mm,
    /// 5.7 × 10⁻¹⁰ and 1.2 × 10⁻¹¹ rad, where the turning point lies just
    /// below the breakpoint and G is continued there).  From 1 m above the
    /// 15 km step, at the elevation whose turning point lies 2 units above
    /// 15 km, the dip at the opposite elevation levels off above 15 km and no
    /// higher than the check height, and the climb agrees with `FINE` to
    /// 10⁻³ mm at the far end (measured: 10⁻⁷ mm).
    ///
    /// **Why:** a search for that turning point that reads the breakpoint's
    /// own value, where n·r lies above the ray's invariant, takes a root of
    /// the part below, a quarter of a metre under the step: the climbs from 6
    /// to 8 units above 15 km at 10⁻⁷° then end 1.09 km short, with 0.8 %
    /// less attenuation, and those from 1 m above miss `FINE` by 37 m.  Taking
    /// the breakpoint itself as the turning point, the other exact choice,
    /// leaves up to 5 mm on the first set, and taking the depth K over the
    /// anchor's slope of n·r, which leaves out the curvature, 0.54 mm from
    /// 1 m above.
    #[test]
    fn a_climb_just_above_a_step_down_turns_above_it() {
        use crate::p835::Season;
        let nudged = super::integral::nudged;
        let summer = ReferenceAtmosphere::seasonal(45.0, Season::Summer).unwrap();
        let winter = ReferenceAtmosphere::seasonal(60.0, Season::Winter).unwrap();
        for (profile, b_km) in [(summer, 15.0), (winter, 10.0)] {
            assert!(profile.breakpoints_km().contains(&b_km));
            assert!(nr_step_km(&profile, b_km) < -0.1e-3);
            let upper_km = b_km + 2.0;
            let climb = |lower_km: f64, elevation: f64| {
                integral_with(
                    &profile,
                    Quadrature::STANDARD,
                    22.235,
                    lower_km,
                    upper_km,
                    elevation,
                )
                .unwrap_or_else(|| panic!("{profile:?} from {lower_km} km at {elevation}°"))
            };
            for elevation in [5e-8, 7.5e-8, 1e-7, 1.25e-7, 1.5e-7] {
                let clear = climb(nudged(b_km, 1_000), elevation);
                for ulps in 5..=16 {
                    let what = format!("{profile:?}, {ulps} units above {b_km} km at {elevation}°");
                    let near = climb(nudged(b_km, ulps), elevation);
                    let apart_km = (near.central_angle_rad - clear.central_angle_rad).abs()
                        * (PRINTED_R_E_KM + upper_km);
                    assert!(apart_km < 2e-7, "{what}: {apart_km:e} km");
                    assert_relative_eq!(
                        near.attenuation_db,
                        clear.attenuation_db,
                        max_relative = 2e-9
                    );
                    assert_abs_diff_eq!(near.bending_rad, clear.bending_rad, epsilon = 5e-11);
                }
            }
        }

        let lower_km = 15.001;
        let column = Column::new(&summer, Quadrature::STANDARD, lower_km, 17.0).unwrap();
        let elevation =
            elevation_deg_of_k(&column, drop_km_units_above(&column, &summer, 15.0, 2.0));
        let grazing_km = grazing_height_km(&summer, lower_km, -elevation).unwrap();
        assert!(
            grazing_km > 15.0 && grazing_km <= nudged(15.0, 4),
            "{grazing_km} km"
        );
        let totals = |quadrature| {
            integral_with(&summer, quadrature, 22.235, lower_km, 17.0, elevation).unwrap()
        };
        let apart_km =
            (totals(Quadrature::STANDARD).central_angle_rad - totals(FINE).central_angle_rad).abs()
                * (PRINTED_R_E_KM + 17.0);
        assert!(apart_km < 1e-9, "{apart_km:e} km");
    }

    /// `between` from a few units in the last place above the 15 km step at
    /// 45° in summer to 17 km, at 0.5 GHz: from 5 and from 32 units above,
    /// over the ranges from 30 mm short of the one the ray at 0° reaches to
    /// 0.5 mm beyond it, every 0.5 mm, a ray within 1 mm each.
    ///
    /// **Why:** climbs at up to about 10⁻⁶° reach these ranges, and their
    /// turning points lie within a few units of the endpoint.  A solver whose
    /// trial climbs take their turning point from below the step ends some of
    /// them a kilometre off, and gives `None` over bands of ranges up to
    /// 4.4 mm wide, from 6 to 28 mm short of the 0° ray's range, although
    /// from an endpoint on 15 km itself every one of those ranges has a ray.
    #[test]
    fn between_just_above_a_step_down_joins_the_ranges_of_its_lowest_climbs() {
        let nudged = super::integral::nudged;
        let summer = ReferenceAtmosphere::seasonal(45.0, crate::p835::Season::Summer).unwrap();
        let atmosphere = LayeredAtmosphere::new(summer);
        let f = freq(0.5);
        for ulps in [5, 32] {
            let lower_km = nudged(15.0, ulps);
            let lower_m = metres_of(lower_km);
            let zero = atmosphere.slant_path(f, lower_m, 17_000.0, 0.0).unwrap();
            let at_0_m = chord_m(lower_m, 17_000.0, zero.central_angle_rad);
            for k in -60..=1 {
                let range_m = at_0_m + 5e-4 * f64::from(k);
                let what = format!("{ulps} units above 15 km over {range_m} m");
                let solved = atmosphere
                    .between(f, lower_m, 17_000.0, range_m)
                    .unwrap_or_else(|| panic!("{what}"));
                let psi = chord_central_angle(lower_km, 17.0, range_m / 1e3).unwrap();
                let miss_km = (solved.central_angle_rad - psi).abs() * (PRINTED_R_E_KM + 17.0);
                assert!(miss_km <= 1.001 * ONE_MM_KM, "{what}: {miss_km:e} km");
            }
        }
    }

    /// A dip that levels off in the part of the profile above a breakpoint
    /// whose own value lies above that part, closer to the breakpoint than
    /// the check height 4 units in the last place above it, turns there.  At
    /// 45° in summer from 16 km, where the ray at −0.99° levels off near
    /// 15 km, and at 45° in winter from 10 001 m, where 10 km's own value
    /// lies above both sides of its step up, level links at 0.5 GHz: at the
    /// elevations whose grazing heights lie 0.5, 1.5, 2.5 and 3.5 units above
    /// the breakpoint, by the drop of the invariant, the grazing height lies
    /// no lower than the breakpoint (on it where the root lies closer to it
    /// than `f64` heights resolve, and then the ray starts from the reading
    /// of the part above) and no higher than the check height, and the
    /// central angle equals that of the ray whose grazing height lies 5 units
    /// above the breakpoint, 1 unit above the check height, to 10⁻¹² rad
    /// (measured: 1.6 × 10⁻¹⁵ rad).
    ///
    /// **Why:** a search for the grazing height that reads the breakpoint's
    /// own value, where n·r lies above the ray's invariant, and goes on down
    /// takes a root of the part below in summer, a quarter of a metre under
    /// the step, and traces a ray that dips through the step and ends 3.7 km
    /// from the one that levels off above it; in winter it closes on the jump
    /// to the part below, a step and no root, and gives `None`.
    #[test]
    fn a_dip_that_levels_off_just_above_a_step_turns_there() {
        use crate::p835::Season;
        let nudged = super::integral::nudged;
        let summer = ReferenceAtmosphere::seasonal(45.0, Season::Summer).unwrap();
        let winter = ReferenceAtmosphere::seasonal(45.0, Season::Winter).unwrap();
        for (profile, b_km, h1_km) in [(summer, 15.0, 16.0), (winter, 10.0, 10.001)] {
            assert!(profile.breakpoints_km().contains(&b_km));
            let column = Column::new(&profile, Quadrature::STANDARD, h1_km, h1_km).unwrap();
            let atmosphere = LayeredAtmosphere::new(profile);
            let h1_m = h1_km * 1e3;
            let dip = |units: f64| {
                let elevation = -elevation_deg_of_k(
                    &column,
                    drop_km_units_above(&column, &profile, b_km, units),
                );
                (
                    elevation,
                    atmosphere.slant_path(freq(0.5), h1_m, h1_m, elevation),
                )
            };
            let (_, beside) = dip(5.0);
            let beside = beside.unwrap().central_angle_rad;
            for units in [0.5, 1.5, 2.5, 3.5] {
                let (elevation, path) = dip(units);
                let what = format!("{profile:?} from {h1_km} km at {elevation}°");
                let grazing_km = grazing_height_km(&profile, h1_km, elevation).unwrap();
                assert!(
                    grazing_km >= b_km && grazing_km <= nudged(b_km, 4),
                    "{what}: {grazing_km} km"
                );
                let psi = path.unwrap_or_else(|| panic!("{what}")).central_angle_rad;
                assert_abs_diff_eq!(psi, beside, epsilon = 1e-12);
            }
        }
    }

    /// The search for the highest dipping ray tries the ray just past the
    /// jump of ψ next to a step down where the part of the profile above
    /// meets the breakpoint below its own value, beyond the rays that level
    /// off just above the breakpoint.  In the seasonal profiles at 0° and 30°
    /// in summer, whose 15 km takes the water vapour of the part below, at
    /// 0.5 GHz: the level links from 15 001 m over 7.42 and 7.63 km and from
    /// 15 000.001 m over 2.8 km, and the link from 15 001 m to 17 001 m over
    /// 166.66 km, are each joined by two dipping rays, and `between` returns
    /// the higher, the first that a brute force finds (with trial rays about
    /// those that level off at each side of the breakpoints).
    ///
    /// **Why:** just past the jump the rays dip through the step and reach
    /// far, then less far as they dip deeper, so the highest joining ray lies
    /// just past the jump, where the scan searches below its trial ray.  A
    /// scan that takes that trial ray just past n·r at the check height above
    /// the breakpoint tries one of the rays that level off above it, and
    /// returns the lower ray at 0° from 15 001 m; one that takes it 4 units
    /// in the last place of K past n·r of the part above, carried down, is
    /// put back among them by the rounding of the terms of that drop, and
    /// returns the lower ray at 30° from 15 000.001 m.
    #[test]
    fn the_scan_tries_the_ray_just_past_the_jump_beside_a_step_down() {
        use crate::p835::Season;
        let low = ReferenceAtmosphere::seasonal(0.0, Season::Summer).unwrap();
        let thirty = ReferenceAtmosphere::seasonal(30.0, Season::Summer).unwrap();
        let cases = [
            (low, 15.001, 15.001, 7.42),
            (low, 15.001, 15.001, 7.63),
            (low, 15.001, 17.001, 166.66),
            (thirty, 15.000_001, 15.000_001, 2.8),
        ];
        for (profile, lower_km, upper_km, range_km) in cases {
            let what = format!("{profile:?}, {lower_km}–{upper_km} km over {range_km} km");
            let psi = chord_central_angle(lower_km, upper_km, range_km).unwrap();
            let pair = EndpointPair::new(&profile, lower_km, upper_km).unwrap();
            let got = pair.elevation_for(psi).unwrap_or_else(|| panic!("{what}"));
            let rays = joining_rays(
                &pair,
                &profile,
                psi,
                3_000,
                &side_anchors(&profile, lower_km),
            );
            assert_eq!(rays.len(), 2, "{what}: {rays:?}");
            let tolerance_deg = (2.0 * ONE_MM_KM / range_km).to_degrees();
            assert_abs_diff_eq!(got, rays[0], epsilon = tolerance_deg);
        }
    }

    /// The search for the highest dipping ray tries the ray just past the
    /// jump of ψ, beyond the rays that level off just above the breakpoint,
    /// also next to a step down whose breakpoint takes the value of the part
    /// of the profile above it: at 47 km in the seasonal profiles, where
    /// n·r steps down by 3.6 mm going up at 45° in summer, and at 80 km, where
    /// it steps down by 0.8 µm there.  Level links at 0.5 GHz, at 45° in
    /// summer from 47 001 m over 7.46 km and from 80 100 m over 71.842 km, at
    /// 0° in summer from 47 100 m over 71.70 km and at 45° in winter from
    /// 47 010 m over 22.67 km, are each joined by at least two dipping rays in
    /// a brute force, and `between` returns the highest.
    ///
    /// **Why:** the rays whose invariant lies between n·r of the breakpoint's
    /// own value and n·r at the check height 4 units in the last place above
    /// it level off within those units, and only the rays past them dip
    /// through the step.  A scan that takes its trial ray past the jump
    /// 4 units in the last place of K beyond n·r at the check height tries
    /// one of the rays that level off above the breakpoint, and returns the
    /// lower ray in every case (0.001° lower from 47 001 m).
    #[test]
    fn the_scan_passes_the_rays_that_level_off_above_a_step_down() {
        use crate::p835::Season;
        let summer = ReferenceAtmosphere::seasonal(45.0, Season::Summer).unwrap();
        let low = ReferenceAtmosphere::seasonal(0.0, Season::Summer).unwrap();
        let winter = ReferenceAtmosphere::seasonal(45.0, Season::Winter).unwrap();
        let cases = [
            (summer, 47.0, 47.001, 7.46),
            (summer, 80.0, 80.1, 71.842),
            (low, 47.0, 47.1, 71.70),
            (winter, 47.0, 47.01, 22.67),
        ];
        let f = freq(0.5);
        for (profile, b_km, lower_km, range_km) in cases {
            let what = format!("{profile:?}, level at {lower_km} km over {range_km} km");
            assert!(profile.breakpoints_km().contains(&b_km), "{what}");
            assert!(nr_step_km(&profile, b_km) < -1e-10, "{what}");
            let lower_m = lower_km * 1e3;
            let got = LayeredAtmosphere::new(profile)
                .between(f, lower_m, lower_m, range_km * 1e3)
                .unwrap_or_else(|| panic!("{what}"))
                .apparent_elevation_deg;
            let psi = chord_central_angle(lower_km, lower_km, range_km).unwrap();
            let pair = EndpointPair::new(&profile, lower_km, lower_km).unwrap();
            let rays = joining_rays(
                &pair,
                &profile,
                psi,
                3_000,
                &side_anchors(&profile, lower_km),
            );
            let tolerance_deg = (2.0 * ONE_MM_KM / range_km).to_degrees();
            assert!(rays.len() >= 2, "{what}: {rays:?}");
            assert!(rays[0] - rays[1] > 5.0 * tolerance_deg, "{what}: {rays:?}");
            assert_abs_diff_eq!(got, rays[0], epsilon = tolerance_deg);
        }
    }

    /// `between` from a lower endpoint a few units in the last place above a
    /// step down whose breakpoint takes the value of the part of the profile
    /// above it: 47 km in the seasonal profiles at 0° and 45° in summer,
    /// where n·r steps down by 0.08 mm and 3.6 mm going up, from 5, 16, 32
    /// and 200 units above it, level and to 2 km higher, at 0.5 GHz.  Of the
    /// rays that level off 0.5, 0.1 and 0.01 units above 47 km, the farthest
    /// reaches a range d; at every range from d + 0.1 mm to d + 0.9 mm,
    /// 0.2 mm apart, `between` gives a ray within 1 mm.
    ///
    /// **Why:** from such an endpoint the rays that level off between the
    /// breakpoint and the check height 4 units above it are most of the dips
    /// that turn above the step, and those next to the breakpoint reach
    /// farthest: the rays just past them have no path, and those past these
    /// dip through the step and reach far beyond.  A scan that skips the rays
    /// next to the breakpoint along with the jump of ψ past the step gives
    /// `None` at 49 of these 80 ranges, although a ray ends within 1 mm of
    /// each.
    #[test]
    fn between_just_above_a_step_down_reaches_the_rays_that_turn_above_it() {
        use crate::p835::Season;
        let nudged = super::integral::nudged;
        let f = freq(0.5);
        let b_km = 47.0;
        for latitude in [0.0, 45.0] {
            let profile = ReferenceAtmosphere::seasonal(latitude, Season::Summer).unwrap();
            assert!(profile.breakpoints_km().contains(&b_km));
            assert!(nr_step_km(&profile, b_km) < -1e-10);
            let atmosphere = LayeredAtmosphere::new(profile);
            for ulps in [5, 16, 32, 200] {
                let lower_km = nudged(b_km, ulps);
                let lower_m = metres_of(lower_km);
                for rise_m in [0.0, 2_000.0] {
                    let upper_m = lower_m + rise_m;
                    let upper_km = upper_m / 1e3;
                    let what = format!("{latitude}° from {ulps} units above 47 km, {rise_m} m up");
                    let column =
                        Column::new(&profile, Quadrature::STANDARD, lower_km, upper_km).unwrap();
                    // The farthest of the rays that level off 0.5, 0.1 and
                    // 0.01 units above the breakpoint.
                    let d_m = [0.5, 0.1, 0.01]
                        .into_iter()
                        .filter_map(|units| {
                            let k_km = drop_km_units_above(&column, &profile, b_km, units);
                            let elevation = -elevation_deg_of_k(&column, k_km);
                            let path = atmosphere.slant_path(f, lower_m, upper_m, elevation)?;
                            Some(chord_m(lower_m, upper_m, path.central_angle_rad))
                        })
                        .reduce(f64::max)
                        .unwrap_or_else(|| panic!("{what}: no ray above the step"));
                    for j in 0..5 {
                        let range_m = d_m + 1e-4 + 2e-4 * f64::from(j);
                        let solved = atmosphere
                            .between(f, lower_m, upper_m, range_m)
                            .unwrap_or_else(|| panic!("{what} over {range_m} m"));
                        let psi = chord_central_angle(lower_km, upper_km, range_m / 1e3).unwrap();
                        let miss_km =
                            (solved.central_angle_rad - psi).abs() * (PRINTED_R_E_KM + upper_km);
                        assert!(
                            miss_km <= 1.001 * ONE_MM_KM,
                            "{what} over {range_m} m: {miss_km:e} km"
                        );
                    }
                }
            }
        }
    }

    /// The listed breakpoints of the global reference atmosphere where n·r
    /// steps up and the breakpoint takes the value of the part below: the
    /// six geopotential boundaries.  (It also steps up at 86 km, where the
    /// breakpoint takes the value of the part above.)
    const GLOBAL_STEPS_UP_KM: [f64; 6] = [
        11.019_067_832_000_108,
        20.063_123_681_701_36,
        32.161_903_222_980_9,
        47.350_092_222_120_44,
        51.412_479_625_790_11,
        71.801_970_674_695_82,
    ];

    /// `between` in the global reference atmosphere, level links from 5 units
    /// in the last place above the 11.019 km breakpoint, where n·r steps up by
    /// 4.6 mm, at 0.5 GHz, over ranges from 2.00 to 2.20 cm every 0.1 mm: a
    /// ray within 1 mm of every range, one that levels off above the
    /// breakpoint or on it (a grazing height on it is traced from the part of
    /// the profile above it), and within 10⁻⁶° of the highest joining ray that
    /// a brute force finds (`joining_rays`, with trial rays about the ones that
    /// level off at each side of the breakpoints and between the breakpoint
    /// and the check height 4 units above it), which levels off there too.  The
    /// rays that level off between the breakpoint and the check height span
    /// some 5 × 10⁻⁸° here, and the next rays that join these endpoints dip
    /// through the step, near −0.0022°.
    ///
    /// **Why:** from so close above the step, the rays that level off
    /// between the breakpoint and the check height above it are most of the
    /// dips that turn above the step, and the deepest of them reach farthest.
    /// A scan that skips them together with the step gap, with the rays whose
    /// grazing height lands on the breakpoint traced from its own value, the
    /// part below, returns the ray at −0.0021754° that dips through the step
    /// at 2.00 to 2.13 cm and at 2.18 to 2.20 cm, and `None` from 2.14 to
    /// 2.17 cm.  (Where those rays start from the part above, the scan that
    /// skips them still finds a ray within 1 mm here, since the search for
    /// the grazing height puts the invariants of the gap next to the
    /// breakpoint on it: one of those, up to 7 × 10⁻⁹° below the ray the
    /// scan tries at the gap's upper side, by this crate's measurement.)
    #[test]
    fn between_just_above_a_step_up_returns_the_ray_that_turns_above_it() {
        let nudged = super::integral::nudged;
        let profile = global();
        let b_km = GLOBAL_STEPS_UP_KM[0];
        assert!(profile.breakpoints_km().contains(&b_km));
        assert!(nr_step_km(&profile, b_km) > 4e-6);
        let lower_km = nudged(b_km, 5);
        let lower_m = metres_of(lower_km);
        let atmosphere = LayeredAtmosphere::new(profile);
        let f = freq(0.5);
        for k in 0..=20 {
            let range_m = 0.02 + 1e-4 * f64::from(k);
            let what = format!("over {range_m} m");
            let psi = chord_central_angle(lower_km, lower_km, range_m / 1e3).unwrap();
            let solved = atmosphere
                .between(f, lower_m, lower_m, range_m)
                .unwrap_or_else(|| panic!("{what}"));
            let miss_km = (solved.central_angle_rad - psi).abs() * (PRINTED_R_E_KM + lower_km);
            assert!(miss_km <= 1.001 * ONE_MM_KM, "{what}: {miss_km:e} km");
            let pair = EndpointPair::new(&profile, lower_km, lower_km).unwrap();
            let grazing_km = |elevation: f64| {
                let (sin_phi, cos_phi) = sin_cos_deg(elevation);
                let k_km = integral::k_of(pair.column.lower.nr_km, sin_phi, cos_phi);
                lower_km - pair.column.grazing_depth_km(k_km).unwrap()
            };
            let got = solved.apparent_elevation_deg;
            assert!(grazing_km(got) >= b_km, "{what}: {got}°");
            let mut anchors = side_anchors(&profile, lower_km);
            anchors.extend(
                [0.01, 0.1, 0.5, 0.51, 1.0, 2.0, 3.0, 4.0]
                    .map(|units| drop_km_units_above(&pair.column, &profile, b_km, units)),
            );
            let rays = joining_rays(&pair, &profile, psi, 600, &anchors);
            assert!(grazing_km(rays[0]) >= b_km, "{what}: {rays:?}");
            assert_abs_diff_eq!(got, rays[0], epsilon = 1e-6);
        }
    }

    /// `between` from 5 units in the last place above the steps up of n·r of
    /// the global reference atmosphere whose breakpoints take the value of
    /// the part below (11.019, 20.063, 32.162, 47.350, 51.412 and
    /// 71.802 km, steps of 4.6 mm down to 1.5 µm) and above 10 km at 45° in
    /// winter (a step of about 2 m, whose breakpoint's value lies above both
    /// sides), level links at 0.5 GHz.  Of the rays that level off 0.51,
    /// 0.5, 0.1 and 0.01 units above the breakpoint, the farthest reaches a
    /// range d; at every range from d + 0.1 mm to d + 0.9 mm, 0.02 mm apart,
    /// `between` gives a ray within 1 mm.  (The rays that level off within
    /// half a unit above the breakpoint have their grazing height on it and
    /// start from the part of the profile above it; in the global profile
    /// the one at 0.01 units reaches farthest.)
    ///
    /// **Why:** from such an endpoint the rays that level off between the
    /// breakpoint and the check height 4 units above it are most of the dips
    /// that turn above the step, and those next to the breakpoint reach
    /// farthest; past them the rays have no grazing height, and those past
    /// the step gap dip through the step and reach far less.  A scan that
    /// skips them together with the step gap gives `None` at the 3 ranges
    /// from d + 0.54 mm to d + 0.58 mm above 10 km at 45° in winter, where
    /// the breakpoint's own value is above either part; with the rays whose
    /// grazing height lands on the breakpoint traced from its own value, as
    /// well, at 215 of these 287 ranges: at 19 to all 41 of them above each
    /// of the six global steps.
    #[test]
    fn between_just_above_a_step_up_reaches_the_rays_that_turn_above_it() {
        let nudged = super::integral::nudged;
        let f = freq(0.5);
        let winter = ReferenceAtmosphere::seasonal(45.0, crate::p835::Season::Winter).unwrap();
        let cases = GLOBAL_STEPS_UP_KM
            .map(|b_km| (global(), b_km))
            .into_iter()
            .chain([(winter, 10.0)]);
        for (profile, b_km) in cases {
            let what = format!("{profile:?} from 5 units above {b_km} km");
            assert!(profile.breakpoints_km().contains(&b_km), "{what}");
            assert!(nr_step_km(&profile, b_km) > 1e-9, "{what}");
            let atmosphere = LayeredAtmosphere::new(profile);
            let lower_km = nudged(b_km, 5);
            let lower_m = metres_of(lower_km);
            let column = Column::new(&profile, Quadrature::STANDARD, lower_km, lower_km).unwrap();
            let d_m = [0.51, 0.5, 0.1, 0.01]
                .into_iter()
                .filter_map(|units| {
                    let k_km = drop_km_units_above(&column, &profile, b_km, units);
                    let elevation = -elevation_deg_of_k(&column, k_km);
                    let path = atmosphere.slant_path(f, lower_m, lower_m, elevation)?;
                    Some(chord_m(lower_m, lower_m, path.central_angle_rad))
                })
                .reduce(f64::max)
                .unwrap_or_else(|| panic!("{what}: no ray above the step"));
            for j in 0..=40 {
                let range_m = d_m + 1e-4 + 2e-5 * f64::from(j);
                let solved = atmosphere
                    .between(f, lower_m, lower_m, range_m)
                    .unwrap_or_else(|| panic!("{what} over {range_m} m"));
                let psi = chord_central_angle(lower_km, lower_km, range_m / 1e3).unwrap();
                let miss_km = (solved.central_angle_rad - psi).abs() * (PRINTED_R_E_KM + lower_km);
                assert!(
                    miss_km <= 1.001 * ONE_MM_KM,
                    "{what} over {range_m} m: {miss_km:e} km"
                );
            }
        }
    }

    /// The last ray the search for the highest dipping ray tries above a step
    /// up of n·r below the lower endpoint, at the upper side of its step gap,
    /// in the three cases of the breakpoint's own value: the part below (the
    /// global reference atmosphere's steps up from 11.019 to 71.802 km), the
    /// part above (17 km at low latitude and 10 km at 60°, in summer) and
    /// above both parts (10 km at 45° in winter).  From 5, 64 and 1 000 units
    /// in the last place above the breakpoint, level and to 2 km higher:
    ///
    /// - the farthest of the marks from the ray at the check height 4 units
    ///   above the breakpoint to the step gap reaches at least as far, to
    ///   1 nm, as the farthest of the rays that level off 0.51, 0.5, 0.1 and
    ///   0.01 units above the breakpoint and 0.1 and 0.49 units below it that
    ///   have a path;
    /// - the ray at the gap's upper side has a path, and so has the ray 4
    ///   units of round-off deeper (of its drop where the breakpoint's own
    ///   value lies above both parts, with the size of n·r of that value
    ///   less M_1 and of the step to the part above, and of the drop alone
    ///   elsewhere), which reaches no less far, to 1 nm.
    ///
    /// **Why:** that ray is the deepest that the integral traces from the part
    /// of the profile above the step, where the rays that reach farthest lie.
    /// A gap that starts at the ray at the check height leaves it out.  A last
    /// ray on the breakpoint traced from its own value, the part below in the
    /// global profile, reaches millimetres short (from 5 units above
    /// 11.019 km, 3.8 mm on a level link against 21 mm); a last ray past n·r of
    /// the part above carried down, where the breakpoint's value lies above
    /// both parts, has no grazing height; and one with no margin sits where a
    /// unit of round-off moves it to the other side.  Where the breakpoint's
    /// own value is the part above, the search puts on it the rays that level
    /// off down to half a unit in the last place below it, which reach
    /// farther than the one whose invariant is n·r of the part above carried
    /// down: a last ray there reaches 0.65 mm short (31.60 mm against
    /// 32.25 mm from 5 units above 17 km at low latitude).
    #[test]
    fn the_scan_tries_the_deepest_rays_traced_from_above_a_step_up() {
        use crate::p835::Season;
        let nudged = super::integral::nudged;
        let low = ReferenceAtmosphere::seasonal(0.0, Season::Summer).unwrap();
        let summer = ReferenceAtmosphere::seasonal(60.0, Season::Summer).unwrap();
        let winter = ReferenceAtmosphere::seasonal(45.0, Season::Winter).unwrap();
        let cases = GLOBAL_STEPS_UP_KM
            .map(|b_km| (global(), b_km))
            .into_iter()
            .chain([(low, 17.0), (summer, 10.0), (winter, 10.0)]);
        for (profile, b_km) in cases {
            assert!(profile.breakpoints_km().contains(&b_km));
            assert!(nr_step_km(&profile, b_km) > 1e-9);
            let own = state_at(&profile, b_km).unwrap();
            let above = state_at(&profile, nudged(b_km, 4)).unwrap();
            let own_above_both = nr_km(&own) > nr_km(&above);
            for ulps in [5, 64, 1_000] {
                for rise_km in [0.0, 2.0] {
                    let lower_km = nudged(b_km, ulps);
                    let upper_km = lower_km + rise_km;
                    let what =
                        format!("{profile:?}, {ulps} units above {b_km} km, {rise_km} km up");
                    let pair = EndpointPair::new(&profile, lower_km, upper_km).unwrap();
                    let column = &pair.column;
                    let reach_m = |k_km: f64| {
                        let psi = pair.central_angle(elevation_of_drop(&pair, k_km))?;
                        Some(chord_m(lower_km * 1e3, upper_km * 1e3, psi))
                    };
                    let marks = column.dip_marks().unwrap();
                    let &(from_km, _) = marks
                        .gaps
                        .iter()
                        .min_by(|a, b| a.0.total_cmp(&b.0))
                        .unwrap();
                    let k_check_km = drop_km_units_above(column, &profile, b_km, 4.0);
                    let tried_m = marks
                        .marks
                        .iter()
                        .filter(|mark| mark.k_km > k_check_km && mark.k_km <= from_km)
                        .filter_map(|mark| reach_m(mark.k_km))
                        .fold(f64::NEG_INFINITY, f64::max);
                    let farthest_m = [0.51, 0.5, 0.1, 0.01, -0.1, -0.49]
                        .into_iter()
                        .filter_map(|units| {
                            reach_m(drop_km_units_above(column, &profile, b_km, units))
                        })
                        .fold(f64::NEG_INFINITY, f64::max);
                    assert!(
                        tried_m >= farthest_m - 1e-9,
                        "{what}: {tried_m} m against {farthest_m} m"
                    );
                    let terms_km = if own_above_both {
                        let own_rise_km = column.lower.m_rise(b_km - lower_km, &own);
                        own_rise_km.abs() + (nr_km(&own) - nr_km(&above)) + from_km
                    } else {
                        from_km
                    };
                    let from_m = reach_m(from_km).unwrap_or_else(|| panic!("{what}"));
                    let deeper_m = reach_m(from_km + 4.0 * f64::EPSILON * terms_km)
                        .unwrap_or_else(|| panic!("{what}: 4 units deeper"));
                    assert!(
                        deeper_m >= from_m - 1e-9,
                        "{what}: {deeper_m} m, {from_m} m"
                    );
                }
            }
        }
    }

    /// `between` in the global reference atmosphere, level links at 0.5 GHz
    /// from 5 × 10⁻⁹ km above the 11.019 km breakpoint and 10⁻⁷ km above the
    /// 32.162 km one, where the estimate of how much farther than the ray at
    /// the check height 4 units above the breakpoint the rays that level off
    /// between the two can reach is 15 µm and 13 µm, just above the 10 µm
    /// from which the scan tries them.  Of those rays, the farthest reach a
    /// few micrometres beyond the ray at the check height (checked: at least
    /// 5 µm).  At ranges a quarter, a half and three quarters of the way
    /// across the band that only they reach within 1 mm, from 1 mm beyond
    /// the ray at the check height to 1 mm beyond the farthest of them,
    /// `between` gives a ray within 1 mm that levels off above the
    /// breakpoint or on it, where it is traced from the part of the profile
    /// above it.
    ///
    /// **Why:** within 1 mm, those ranges have no other ray above the step,
    /// and a scan that leaves those rays out returns one that dips through
    /// the step, 0.0021° and 0.0003° lower.  Both lower endpoints lie within
    /// 1 mm of the step, where the scan tries those rays whatever the
    /// estimate, so this catches a scan that tries them neither by the
    /// estimate nor by that rule (with the rule kept to breakpoints that take
    /// the value of the part above and the threshold raised tenfold, it fails
    /// above 32.162 km).  A threshold raised tenfold, or an estimate that
    /// takes the gain of one leg for that of both (half of it), is caught from
    /// farther above, where only the estimate calls for them:
    /// `the_scan_tries_the_rays_next_to_a_step_up_far_below_that_can_reach_farther`.
    #[test]
    fn the_scan_tries_the_rays_next_to_a_step_up_where_they_can_reach_farther() {
        let profile = global();
        let atmosphere = LayeredAtmosphere::new(profile);
        let f = freq(0.5);
        for (b_km, above_km) in [(GLOBAL_STEPS_UP_KM[0], 5e-9), (GLOBAL_STEPS_UP_KM[2], 1e-7)] {
            let what = format!("{above_km} km above {b_km} km");
            let lower_m = (b_km + above_km) * 1e3;
            let lower_km = lower_m / 1e3;
            let pair = EndpointPair::new(&profile, lower_km, lower_km).unwrap();
            let reach_m = |units: f64| {
                let k_km = drop_km_units_above(&pair.column, &profile, b_km, units);
                let psi = pair.central_angle(elevation_of_drop(&pair, k_km)).unwrap();
                chord_m(lower_m, lower_m, psi)
            };
            let check_m = reach_m(4.0);
            let farthest_m = [0.51, 0.6, 1.0, 2.0, 3.0]
                .map(reach_m)
                .into_iter()
                .fold(f64::NEG_INFINITY, f64::max);
            let gain_m = farthest_m - check_m;
            assert!(gain_m > 5e-6, "{what}: {gain_m} m");
            for share in [0.25, 0.5, 0.75] {
                let range_m = check_m + 1e-3 + share * gain_m;
                let solved = atmosphere
                    .between(f, lower_m, lower_m, range_m)
                    .unwrap_or_else(|| panic!("{what} over {range_m} m"));
                let psi = chord_central_angle(lower_km, lower_km, range_m / 1e3).unwrap();
                let miss_km = (solved.central_angle_rad - psi).abs() * (PRINTED_R_E_KM + lower_km);
                assert!(
                    miss_km <= 1.001 * ONE_MM_KM,
                    "{what} over {range_m} m: {miss_km:e} km"
                );
                let grazing_km =
                    grazing_height_km(&profile, lower_km, solved.apparent_elevation_deg).unwrap();
                assert!(
                    grazing_km >= b_km,
                    "{what} over {range_m} m: {grazing_km} km"
                );
            }
        }
    }

    /// From farther above the global reference atmosphere's steps up (level
    /// at 2 mm and 1 m above the 11.019 km breakpoint, at 11.5, 12, 15 and
    /// 20 km, and from 12 to 14 km), the step gap of each step up below the
    /// lower endpoint starts at the ray at the check height 4 units in the
    /// last place above the breakpoint, short of the drop K of the ray that
    /// levels off there: the scan adds no trial ray between that ray and the
    /// breakpoint, whose rays by the estimate reach no more than 10 µm beyond
    /// it (0.74 µm from 2 mm above 11.019 km, 33 nm from 1 m above it, 1.5 nm
    /// from 11.5 km).  (Within 1 mm above a step up the scan tries the
    /// deepest of them whatever the estimate:
    /// `the_scan_tries_the_ray_on_any_step_up_within_a_millimetre_of_it`.)
    ///
    /// **Why:** a trial ray there costs a trace wherever the scan passes the
    /// step, and changes no ray it finds.  Catches trial rays added next to
    /// every step up whatever the estimate, an estimate inflated tenfold or
    /// more, and one that grows with the lower endpoint's height above the
    /// step rather than shrinking.
    #[test]
    fn the_scan_leaves_out_the_rays_next_to_a_step_up_far_below_the_endpoint() {
        let profile = global();
        let step_km = GLOBAL_STEPS_UP_KM[0];
        for (lower_km, upper_km) in [
            (step_km + 2e-6, step_km + 2e-6),
            (step_km + 1e-3, step_km + 1e-3),
            (11.5, 11.5),
            (12.0, 12.0),
            (15.0, 15.0),
            (20.0, 20.0),
            (12.0, 14.0),
        ] {
            let column = Column::new(&profile, Quadrature::STANDARD, lower_km, upper_km).unwrap();
            let marks = column.dip_marks().unwrap();
            for &b_km in GLOBAL_STEPS_UP_KM.iter().filter(|&&b| b < lower_km) {
                let what = format!("from {lower_km} km to {upper_km} km, {b_km} km");
                let k_check_km = drop_km_units_above(&column, &profile, b_km, 4.0);
                let own = state_at(&profile, b_km).unwrap();
                let k_own_km = -column.lower.m_rise(b_km - lower_km, &own);
                let &(from_km, _) = marks
                    .gaps
                    .iter()
                    .min_by(|a, b| (a.1 - k_own_km).abs().total_cmp(&(b.1 - k_own_km).abs()))
                    .unwrap();
                assert!(
                    from_km < k_check_km,
                    "{what}: {from_km:e} against {k_check_km:e}"
                );
            }
        }
    }

    /// Traces per call of the solver of `between`
    /// (`EndpointPair::elevation_for`, the geometry alone) from 1 000 units in
    /// the last place above 17 km in the low-latitude summer profile and above
    /// 10 km at 52.5° in summer, steps up of n·r whose breakpoints take the
    /// value of the part above, and above the global profile's 11.019 km,
    /// where the scan tries the deepest ray on the breakpoint besides the ray
    /// at the check height; and from 2 × 10⁻⁸ km above 8.5 km at 60° in
    /// winter, where it tries that ray because the endpoint lies within 1 mm
    /// of the breakpoint.  Level links over 60 ranges spread evenly in
    /// logarithm from 1 mm to 300 km: a mean of at most 22 each (measured:
    /// 17.9, 18.0, 18.5 and 12.8).
    ///
    /// **Why:** ψ changes monotonically with the elevation across the rays
    /// that level off next to the step, which the step gap below them ends,
    /// so a search for an extremum of ψ there has nothing to find.  A scan
    /// that searched below those trial rays, as it does below the ray just
    /// past the jump next to a step down, spends a golden-section search of
    /// up to 40 traces for nothing: a mean of 40.5, 40.4, 40.9 and 23.5 per
    /// call on these paths.
    #[test]
    fn the_scan_searches_no_extremum_among_the_rays_next_to_a_step_up() {
        use crate::p835::Season;
        let nudged = super::integral::nudged;
        let low = ReferenceAtmosphere::seasonal(0.0, Season::Summer).unwrap();
        let summer = ReferenceAtmosphere::seasonal(52.5, Season::Summer).unwrap();
        let winter = ReferenceAtmosphere::seasonal(60.0, Season::Winter).unwrap();
        let step_km = GLOBAL_STEPS_UP_KM[0];
        let cases = [
            (low, nudged(17.0, 1_000)),
            (summer, nudged(10.0, 1_000)),
            (global(), nudged(step_km, 1_000)),
            (winter, 8.5 + 2e-8),
        ];
        for (profile, lower_km) in cases {
            let traces: Vec<u32> = (0..60)
                .map(|i| {
                    let range_km = 1e-6 * 3e8_f64.powf(f64::from(i) / 59.0);
                    let psi = chord_central_angle(lower_km, lower_km, range_km).unwrap();
                    let pair = EndpointPair::new(&profile, lower_km, lower_km).unwrap();
                    let _ = pair.elevation_for(psi);
                    pair.traces.get()
                })
                .collect();
            let mean = f64::from(traces.iter().sum::<u32>()) / 60.0;
            assert!(
                mean <= 22.0,
                "{profile:?} from {lower_km} km: {mean} ({traces:?})"
            );
        }
    }

    /// `between` in the seasonal profiles at 60° in winter, from 3 × 10⁻⁸ km
    /// and 10⁻⁷ km above 8.5 km, and at 52.5° in summer, from 2 × 10⁻⁸ km
    /// above 13 km: steps up of n·r whose breakpoints take the value of the
    /// part above, where by the estimate the rays that level off between the
    /// breakpoint and the check height above it reach less than 10 µm beyond
    /// the ray at the check height (6.1, 3.3 and 7.3 µm).  The ray that levels
    /// off on the breakpoint, traced from the part above, reaches a little
    /// farther still: beyond the farthest of the others (measured: 0.62, 0.34
    /// and 0.75 µm).  Level links at 0.5 GHz across the band that only it
    /// reaches within 1 mm, from 1 mm beyond the farthest of the others to
    /// 1 mm beyond it, at a quarter, a half and three quarters of the way:
    /// `between` gives a ray within 1 mm that levels off on the breakpoint
    /// or above it.
    ///
    /// **Why:** within 1 mm above such a breakpoint the scan tries the
    /// deepest ray on the breakpoint whatever the estimate says.  A scan
    /// that tries it only where the estimate calls for it returns a ray that
    /// dips through the step instead, 0.017°, 0.016° and 0.003° lower.
    #[test]
    fn the_scan_tries_the_ray_traced_from_a_breakpoint_within_a_millimetre_of_it() {
        use crate::p835::Season;
        let f = freq(0.5);
        let winter = ReferenceAtmosphere::seasonal(60.0, Season::Winter).unwrap();
        let summer = ReferenceAtmosphere::seasonal(52.5, Season::Summer).unwrap();
        let cases = [
            (winter, 8.5, 3e-8),
            (winter, 8.5, 1e-7),
            (summer, 13.0, 2e-8),
        ];
        for (profile, b_km, above_km) in cases {
            let atmosphere = LayeredAtmosphere::new(profile);
            let what = format!("{profile:?}, {above_km} km above {b_km} km");
            assert!(profile.breakpoints_km().contains(&b_km), "{what}");
            let lower_m = (b_km + above_km) * 1e3;
            let lower_km = lower_m / 1e3;
            let pair = EndpointPair::new(&profile, lower_km, lower_km).unwrap();
            let reach_m = |k_km: f64| {
                let psi = pair.central_angle(elevation_of_drop(&pair, k_km)).unwrap();
                chord_m(lower_m, lower_m, psi)
            };
            let own = state_at(&profile, b_km).unwrap();
            let on_m = reach_m(-pair.column.lower.m_rise(b_km - lower_km, &own));
            let others_m = [0.51, 0.6, 1.0, 2.0, 3.0, 4.0]
                .map(|units| reach_m(drop_km_units_above(&pair.column, &profile, b_km, units)))
                .into_iter()
                .fold(f64::NEG_INFINITY, f64::max);
            let gain_m = on_m - others_m;
            assert!(gain_m > 0.0, "{what}: {gain_m} m");
            for share in [0.25, 0.5, 0.75] {
                let range_m = others_m + 1e-3 + share * gain_m;
                let solved = atmosphere
                    .between(f, lower_m, lower_m, range_m)
                    .unwrap_or_else(|| panic!("{what} over {range_m} m"));
                let psi = chord_central_angle(lower_km, lower_km, range_m / 1e3).unwrap();
                let miss_km = (solved.central_angle_rad - psi).abs() * (PRINTED_R_E_KM + lower_km);
                assert!(
                    miss_km <= 1.001 * ONE_MM_KM,
                    "{what} over {range_m} m: {miss_km:e} km"
                );
                let grazing_km =
                    grazing_height_km(&profile, lower_km, solved.apparent_elevation_deg).unwrap();
                assert!(
                    grazing_km >= b_km,
                    "{what} over {range_m} m: {grazing_km} km"
                );
            }
        }
    }

    /// The largest jump (km) of the far end, `far_km` of the elevation,
    /// between two neighbouring `f64` elevations over the trial elevations
    /// `elevations_deg` (in order): the largest step between two of them,
    /// bisected, on the side of the larger half step each time, until the
    /// two are neighbours.  `None` where a ray on the way has no path.
    fn largest_neighbour_jump_km(
        far_km: impl Fn(f64) -> Option<f64>,
        elevations_deg: &[f64],
    ) -> Option<f64> {
        let far: Vec<f64> = elevations_deg
            .iter()
            .map(|&e| far_km(e))
            .collect::<Option<_>>()?;
        let i = (1..far.len()).max_by(|&i, &j| {
            (far[i] - far[i - 1])
                .abs()
                .total_cmp(&(far[j] - far[j - 1]).abs())
        })?;
        let (mut a, mut b) = (elevations_deg[i - 1], elevations_deg[i]);
        let (mut fa, mut fb) = (far[i - 1], far[i]);
        loop {
            let mid = a + (b - a) / 2.0;
            if mid == a || mid == b {
                return Some((fb - fa).abs());
            }
            let fm = far_km(mid)?;
            if (fm - fa).abs() >= (fb - fm).abs() {
                (b, fb) = (mid, fm);
            } else {
                (a, fa) = (mid, fm);
            }
        }
    }

    /// The rays that level off next to a step up of n·r whose breakpoint
    /// takes the value of the part of the profile below it: in the global
    /// reference atmosphere from 5 units in the last place above 11.019 km
    /// and above 71.802 km, level and to 2 km higher at 0.5 GHz, the rays
    /// that level off from 1 unit down to 0 units above the breakpoint (51,
    /// by their drop K; those within half a unit of it have their grazing
    /// height on it): every one has a path, the far end moves out strictly
    /// as the elevation falls, and between neighbouring `f64` elevations it
    /// moves by less than 1 µm (measured: at most 3 × 10⁻¹⁴ km, the rounding
    /// of the central angle).
    ///
    /// **Why:** these rays turn in the part above.  Started from the
    /// breakpoint's own value, which belongs to the part below, such a ray
    /// would take that value's n·r, the whole step off its own, as its
    /// invariant: from 5 units above 11.019 km its far end falls back by 13
    /// to 17 mm on the level link (to between 3.8 and 7.5 mm) and by 264 m on
    /// the rising one.  Started from the part above's reading without that
    /// part's slope and curvature, it loses the order or the continuity.
    #[test]
    fn the_rays_that_level_off_on_a_step_up_from_above_move_continuously() {
        let nudged = super::integral::nudged;
        let f = freq(0.5);
        let profile = global();
        let atmosphere = LayeredAtmosphere::new(profile);
        for b_km in [GLOBAL_STEPS_UP_KM[0], GLOBAL_STEPS_UP_KM[5]] {
            assert!(nr_step_km(&profile, b_km) > 1e-9, "{b_km} km");
            let lower_km = nudged(b_km, 5);
            let lower_m = metres_of(lower_km);
            for rise_m in [0.0, 2_000.0] {
                let what = format!("from 5 units above {b_km} km, {rise_m} m up");
                let upper_m = lower_m + rise_m;
                let upper_km = upper_m / 1e3;
                let column =
                    Column::new(&profile, Quadrature::STANDARD, lower_km, upper_km).unwrap();
                let elevations: Vec<f64> = (0..=50)
                    .map(|i| {
                        let units = 1.0 - 0.02 * f64::from(i);
                        let k_km = drop_km_units_above(&column, &profile, b_km, units);
                        -elevation_deg_of_k(&column, k_km)
                    })
                    .collect();
                let on_breakpoint = elevations
                    .iter()
                    .filter(|&&e| grazing_height_km(&profile, lower_km, e) == Some(b_km))
                    .count();
                assert!(on_breakpoint > 0, "{what}");
                let far_km = |elevation: f64| {
                    let path = atmosphere.slant_path(f, lower_m, upper_m, elevation)?;
                    Some(path.central_angle_rad * (PRINTED_R_E_KM + upper_km))
                };
                let far: Vec<f64> = elevations
                    .iter()
                    .map(|&e| far_km(e).unwrap_or_else(|| panic!("{what} at {e}°")))
                    .collect();
                for pair in far.windows(2) {
                    assert!(pair[1] > pair[0], "{what}: {far:?}");
                }
                let jump_km = largest_neighbour_jump_km(far_km, &elevations).unwrap();
                assert!(jump_km < 1e-9, "{what}: {jump_km:e} km");
            }
        }
    }

    /// The rays that level off next to a step up of n·r whose breakpoint
    /// takes the value of the part of the profile above it: 8.5 km in the
    /// seasonal profile at 60° in winter, 17 km in the low-latitude one and
    /// 86 km in the global one, from 5 and 1 000 units in the last place
    /// above the breakpoint, level and to 2 km higher at 0.5 GHz, the rays
    /// that level off from 1 unit above the breakpoint down to 0.4 units
    /// below it (71, by their drop K; the search puts those within half a
    /// unit of it on the breakpoint): every one has a path, the far end moves
    /// out strictly as the elevation falls, and between neighbouring `f64`
    /// elevations it moves by less than 1 µm (measured: at most 3 × 10⁻¹⁴ km,
    /// the rounding of the central angle), at the ray whose grazing height
    /// moves from the next `f64` up onto the breakpoint too.
    ///
    /// **Why:** an anchor on such a breakpoint with no near forms takes the
    /// turning point from raw differences of the refractivities, and puts its
    /// far end 0.1 to 0.85 mm from that of the neighbouring ray whose grazing
    /// height is the next `f64` up; a search for the grazing height that reads
    /// the breakpoint's own value by that difference, below the lower
    /// endpoint's near forms, moves the roots by a fifth of a unit in the last
    /// place, and the far end by up to 0.3 mm among the rays on the
    /// breakpoint.
    #[test]
    fn the_rays_that_level_off_on_a_step_up_reading_the_part_above_move_continuously() {
        use crate::p835::Season;
        let nudged = super::integral::nudged;
        let f = freq(0.5);
        let winter = ReferenceAtmosphere::seasonal(60.0, Season::Winter).unwrap();
        let low = ReferenceAtmosphere::seasonal(0.0, Season::Summer).unwrap();
        for (profile, b_km) in [(winter, 8.5), (low, 17.0), (global(), 86.0)] {
            assert!(profile.breakpoints_km().contains(&b_km));
            assert!(nr_step_km(&profile, b_km) > 1e-9, "{b_km} km");
            let own = nr_km(&state_at(&profile, b_km).unwrap());
            let above = nr_km(&state_at(&profile, nudged(b_km, 4)).unwrap());
            assert!((own - above).abs() < 1e-11, "{b_km} km");
            let atmosphere = LayeredAtmosphere::new(profile);
            for ulps in [5, 1_000] {
                let lower_km = nudged(b_km, ulps);
                let lower_m = metres_of(lower_km);
                for rise_m in [0.0, 2_000.0] {
                    let what =
                        format!("{profile:?} from {ulps} units above {b_km} km, {rise_m} m up");
                    let upper_m = lower_m + rise_m;
                    let upper_km = upper_m / 1e3;
                    let column =
                        Column::new(&profile, Quadrature::STANDARD, lower_km, upper_km).unwrap();
                    let elevations: Vec<f64> = (0..=70)
                        .map(|i| {
                            let units = 1.0 - 0.02 * f64::from(i);
                            let k_km = drop_km_units_above(&column, &profile, b_km, units);
                            -elevation_deg_of_k(&column, k_km)
                        })
                        .collect();
                    let far_km = |elevation: f64| {
                        let path = atmosphere.slant_path(f, lower_m, upper_m, elevation)?;
                        Some(path.central_angle_rad * (PRINTED_R_E_KM + upper_km))
                    };
                    let far: Vec<f64> = elevations
                        .iter()
                        .map(|&e| far_km(e).unwrap_or_else(|| panic!("{what} at {e}°")))
                        .collect();
                    for pair in far.windows(2) {
                        assert!(pair[1] > pair[0], "{what}: {far:?}");
                    }
                    let jump_km = largest_neighbour_jump_km(far_km, &elevations).unwrap();
                    assert!(jump_km < 1e-9, "{what}: {jump_km:e} km");
                }
            }
        }
    }

    /// The rays that dip through a step up of n·r whose breakpoint takes the
    /// value of the part of the profile below it, and level off in that part
    /// closer to the breakpoint than half a unit in the last place, where the
    /// search for the grazing height in the frame of the lower endpoint puts
    /// them: in the global reference atmosphere from 5 and 1 000 units in the
    /// last place above 11.019 km and above 71.802 km, level and to 2 km
    /// higher at 0.5 GHz, the rays that level off 0.45, 0.3 and 0.15 units
    /// below the breakpoint (by their drop K, at the slope of n·r below it)
    /// each have their grazing height on the breakpoint in that search and a
    /// path, and end short of the ray that levels off one unit below the
    /// breakpoint and of the ray that levels off on it from above (0.01 units
    /// above it).
    ///
    /// **Why:** the invariant of such a ray lies about the whole step below
    /// n·r of the part above, carried down to the breakpoint: it is a ray of
    /// the part below, which crosses the step on its way up, and it is traced
    /// in that part from its turning point below the breakpoint, in the
    /// breakpoint's frame; of those rays, the ones that level off deeper below
    /// the step reach farther.  Within 1 mm above the step the frame takes
    /// every one of them, so this catches a wrong part for them only together
    /// with a search that leaves the frames of the breakpoints out: put on
    /// the breakpoint, as that search puts them, and given the part above's
    /// reading there, as the rays that level off on it from above are,
    /// whatever part they turn in (or with the part picked by the own value's
    /// n·r alone, without the ray's invariant), such a ray would reach 23 mm
    /// on a level link from 5 units above 11.019 km, against 11 mm for the ray
    /// one unit below the breakpoint traced from the `f64` height its grazing
    /// height rounds to, and 264 m farther on the link rising 2 km.  From more
    /// than 1 mm above, where the search still puts such rays on the
    /// breakpoint, `a_ray_of_the_part_below_put_on_a_step_up_from_farther_above_keeps_it`
    /// catches the part above's reading alone.
    #[test]
    fn a_ray_through_a_step_up_that_levels_off_on_it_keeps_the_part_below() {
        let nudged = super::integral::nudged;
        let f = freq(0.5);
        let profile = global();
        let atmosphere = LayeredAtmosphere::new(profile);
        for b_km in [GLOBAL_STEPS_UP_KM[0], GLOBAL_STEPS_UP_KM[5]] {
            assert!(nr_step_km(&profile, b_km) > 1e-9, "{b_km} km");
            for ulps in [5, 1_000] {
                let lower_km = nudged(b_km, ulps);
                let lower_m = metres_of(lower_km);
                for rise_m in [0.0, 2_000.0] {
                    let what = format!("from {ulps} units above {b_km} km, {rise_m} m up");
                    let upper_m = lower_m + rise_m;
                    let upper_km = upper_m / 1e3;
                    let column =
                        Column::new(&profile, Quadrature::STANDARD, lower_km, upper_km).unwrap();
                    let far_km = |k_km: f64| {
                        let elevation = -elevation_deg_of_k(&column, k_km);
                        let path = atmosphere
                            .slant_path(f, lower_m, upper_m, elevation)
                            .unwrap_or_else(|| panic!("{what} at {elevation}°"));
                        (
                            elevation,
                            path.central_angle_rad * (PRINTED_R_E_KM + upper_km),
                        )
                    };
                    let (_, one_below_km) =
                        far_km(drop_km_units_below(&column, &profile, b_km, -1.0));
                    let (_, from_above_km) =
                        far_km(drop_km_units_above(&column, &profile, b_km, 0.01));
                    for units in [-0.45, -0.3, -0.15] {
                        let k_km = drop_km_units_below(&column, &profile, b_km, units);
                        let (elevation, reach_km) = far_km(k_km);
                        assert_eq!(
                            grazing_height_km(&profile, lower_km, elevation),
                            Some(b_km),
                            "{what}, {units} units"
                        );
                        assert!(
                            reach_km < one_below_km && reach_km < from_above_km,
                            "{what}, {units} units: {reach_km} km against {one_below_km} and \
                             {from_above_km} km"
                        );
                    }
                }
            }
        }
    }

    /// The rays that level off next to a breakpoint where the profile only
    /// changes formula: 10 km in the seasonal profile at 45° in summer, where
    /// the slope of n·r with height changes by 1.7 % but n·r does not step,
    /// from 5 and 1 000 units in the last place above it, and 91 km in the
    /// global profile, where only the curvature of the temperature changes
    /// and the two sides differ by some 10⁻¹⁹ km of n·r, rounding of the
    /// profile's formulas, from 1 µm and 1 mm above it; level links at
    /// 0.5 GHz.  The rays that level off from 1 unit above the breakpoint
    /// down to 1 unit below it (101, by their drop K, at the slope of n·r on
    /// each side): every one has a path, the far end moves out strictly as
    /// the elevation falls on either side of the breakpoint, and between
    /// neighbouring `f64` elevations it moves by less than 1 µm, there and
    /// over the 41 elevations around the ray that levels off on the
    /// breakpoint (measured: at most 6 × 10⁻¹⁴ km).  (Across 10 km it need
    /// not move out: n·r rises 1.7 % faster just below it than just above
    /// it, and a ray that turns a depth δ below it gains less central angle
    /// above it, for the G it has gathered by then, than it adds below it, by
    /// a term that goes as −√δ; from 1 000 units above, the first ray below
    /// the breakpoint that the test traces ends 0.04 mm short of the ray that
    /// levels off on it.)
    ///
    /// **Why:** a ray whose grazing height lands on the breakpoint, traced
    /// from an anchor there with no near forms, would take its turning point
    /// from raw differences of the refractivities, and its far end would jump
    /// by up to 0.83 mm from its neighbours' here (up to 1.15 mm next to such
    /// breakpoints with the rays below them traced as below).  With the part
    /// above's reading and near forms but the rays below the breakpoint found
    /// by differences of the refractivities at `f64` heights and traced from
    /// the `f64` height their grazing height rounds to, the far end would
    /// still jump by up to 0.52 mm among the rays that turn below it.  Traced
    /// from the turning point itself, but without the near forms of the part
    /// above across the breakpoint, it would lose its order where the grazing
    /// height reaches the breakpoint (0.44 mm back); and so it would where the
    /// search for the grazing height, at the heights that round onto the
    /// breakpoint, took the difference of the refractivities instead of the
    /// lower endpoint's parabola (from 1 000 units above).  At 91 km, legs
    /// that took the readings of the two sides, 10⁻¹⁹ km apart, as a step
    /// would jump by 0.1 mm from 1 µm above; and a leg that took G just above
    /// the breakpoint from its own value moved by the rise of the side above,
    /// not as its near forms read it there, would take a turning point for
    /// the part above that is off by up to that rise, 3 µm at the far end
    /// from 1 mm above.
    #[test]
    fn the_rays_that_level_off_next_to_a_kink_move_continuously() {
        use crate::p835::Season;
        let nudged = super::integral::nudged;
        let f = freq(0.5);
        let summer = ReferenceAtmosphere::seasonal(45.0, Season::Summer).unwrap();
        let cases = [
            (summer, 10.0, nudged(10.0, 5)),
            (summer, 10.0, nudged(10.0, 1_000)),
            (global(), 91.0, 91.0 + 1e-9),
            (global(), 91.0, 91.0 + 1e-6),
        ];
        for (profile, b_km, lower_km) in cases {
            let what = format!("{profile:?} from {lower_km} km, above {b_km} km");
            assert!(profile.breakpoints_km().contains(&b_km), "{what}");
            assert!(nr_step_km(&profile, b_km).abs() < 1e-12, "{what}");
            let atmosphere = LayeredAtmosphere::new(profile);
            let lower_m = metres_of(lower_km);
            let column = Column::new(&profile, Quadrature::STANDARD, lower_km, lower_km).unwrap();
            let elevations: Vec<f64> = (0..=100)
                .map(|i| {
                    let units = 1.0 - 0.02 * f64::from(i);
                    let k_km = if units >= 0.0 {
                        drop_km_units_above(&column, &profile, b_km, units)
                    } else {
                        drop_km_units_below(&column, &profile, b_km, units)
                    };
                    -elevation_deg_of_k(&column, k_km)
                })
                .collect();
            let far_km = |elevation: f64| {
                let path = atmosphere.slant_path(f, lower_m, lower_m, elevation)?;
                Some(path.central_angle_rad * (PRINTED_R_E_KM + lower_km))
            };
            let far: Vec<f64> = elevations
                .iter()
                .map(|&e| far_km(e).unwrap_or_else(|| panic!("{what} at {e}°")))
                .collect();
            // The 51 rays from 1 unit above the breakpoint down to it, and
            // the 50 below it.
            for side in [&far[..51], &far[51..]] {
                for pair in side.windows(2) {
                    assert!(pair[1] > pair[0], "{what}: {far:?}");
                }
            }
            let jump_km = largest_neighbour_jump_km(far_km, &elevations).unwrap();
            assert!(jump_km < 1e-9, "{what}: {jump_km:e} km");
            // The ray whose invariant is n·r at the breakpoint, as the lower
            // endpoint's near forms read it there, and its neighbours.
            let own = state_at(&profile, b_km).unwrap();
            let on = -elevation_deg_of_k(&column, -column.lower.m_rise(b_km - lower_km, &own));
            let around: Vec<f64> = (-20..=20)
                .map(|j| far_km(super::integral::nudged(on, j)).unwrap())
                .collect();
            for pair in around.windows(2) {
                assert!((pair[1] - pair[0]).abs() < 1e-9, "{what}: {around:?}");
            }
        }
    }

    /// The rays of the part of the profile below a step up of n·r that turn
    /// within a unit in the last place below its breakpoint: in the global
    /// reference atmosphere from 5 and 25 units in the last place above
    /// 11.019 km and 71.802 km, whose breakpoints take the value of the part
    /// below, and in the low-latitude seasonal profile above 17 km, whose
    /// breakpoint takes the value of the part above, level links at 0.5 GHz.
    /// The rays that turn from 0.2 units down to 1 unit below the breakpoint
    /// (41, by their drop K, at the slope of n·r below it), which dip through
    /// the step and cross it just above their turning point: every one has a
    /// path, the far end moves out strictly as the elevation falls, and
    /// between neighbouring `f64` elevations it moves by less than 1 µm
    /// (measured: at most 0.37 µm, next to 17 km, where the far end changes
    /// as the square root of the turning point's depth below the step, and
    /// 0.02 µm next to the global steps).
    ///
    /// **Why:** the grazing height of such a ray rounds onto the breakpoint,
    /// or onto the `f64` below it.  Legs started level at that rounded
    /// height would put the step up to half a unit nearer to or farther from
    /// the turning point than it is, and the part of each leg below the step,
    /// whose central angle grows as the square root of that distance, would
    /// come out wrong: the far end would jump by 9 to 41 mm between
    /// neighbouring elevations next to the global steps.  At 17 km, where the
    /// search for the grazing height reads the part above at every height
    /// that rounds onto the breakpoint, the rays that turn within about half
    /// a unit below it would have no path, and the far end of the others
    /// would jump by up to 5.7 mm.
    #[test]
    fn the_rays_that_turn_just_below_a_step_up_move_continuously() {
        use crate::p835::Season;
        let nudged = super::integral::nudged;
        let f = freq(0.5);
        let low = ReferenceAtmosphere::seasonal(0.0, Season::Summer).unwrap();
        let cases = [
            (global(), GLOBAL_STEPS_UP_KM[0]),
            (global(), GLOBAL_STEPS_UP_KM[5]),
            (low, 17.0),
        ];
        for (profile, b_km) in cases {
            assert!(profile.breakpoints_km().contains(&b_km));
            assert!(nr_step_km(&profile, b_km) > 1e-9, "{b_km} km");
            let atmosphere = LayeredAtmosphere::new(profile);
            for ulps in [5, 25] {
                let what = format!("{profile:?} from {ulps} units above {b_km} km");
                let lower_km = nudged(b_km, ulps);
                let lower_m = metres_of(lower_km);
                let column =
                    Column::new(&profile, Quadrature::STANDARD, lower_km, lower_km).unwrap();
                let elevations: Vec<f64> = (0..=40)
                    .map(|i| {
                        let units = -0.2 - 0.02 * f64::from(i);
                        -elevation_deg_of_k(
                            &column,
                            drop_km_units_below(&column, &profile, b_km, units),
                        )
                    })
                    .collect();
                let far_km = |elevation: f64| {
                    let path = atmosphere.slant_path(f, lower_m, lower_m, elevation)?;
                    Some(path.central_angle_rad * (PRINTED_R_E_KM + lower_km))
                };
                let far: Vec<f64> = elevations
                    .iter()
                    .map(|&e| far_km(e).unwrap_or_else(|| panic!("{what} at {e}°")))
                    .collect();
                for pair in far.windows(2) {
                    assert!(pair[1] > pair[0], "{what}: {far:?}");
                }
                let jump_km = largest_neighbour_jump_km(far_km, &elevations).unwrap();
                assert!(jump_km < 1e-9, "{what}: {jump_km:e} km");
            }
        }
    }

    /// `between` in the global reference atmosphere, level links at 0.5 GHz
    /// from 5 units in the last place above the 71.802 km breakpoint over
    /// 0.1025, 0.1358 and 0.1581 m, and from 25 units above it over 0.1365
    /// and 0.1898 m: one ray joins the endpoints, in a brute force
    /// (`joining_rays`, with trial rays about the ones that level off at the
    /// sides of the breakpoints and next to 71.802 km on either side), one
    /// that dips through the step and turns in the part of the profile below
    /// it.  `between` returns it: its elevation to 10⁻⁵ of that of the brute
    /// force's ray (the ray that turns a unit in the last place of height
    /// below the breakpoint lies 6 × 10⁻⁵ to 2 × 10⁻⁴ of it away), and a ray
    /// that turns in the frame of the breakpoint, below it.
    ///
    /// **Why:** where that ray is the only one, a jump of ψ between
    /// neighbouring elevations among the rays that turn just below the step
    /// can pass over ψ*, and the scan then finds no ray: with those rays
    /// traced from the `f64` height their grazing height rounds to, which
    /// puts the step up to half a unit from where it lies (jumps of up to
    /// 41 mm), `between` would give `None` at all five ranges, and at 1 031
    /// of the 52 194 ranges this crate swept next to that step (all of them
    /// level links, over 0.06 to 0.30 m).
    #[test]
    fn between_reaches_the_lone_ray_that_turns_just_below_a_step_up() {
        let nudged = super::integral::nudged;
        let profile = global();
        let b_km = GLOBAL_STEPS_UP_KM[5];
        let atmosphere = LayeredAtmosphere::new(profile);
        for (ulps, ranges_m) in [(5, &[0.1025, 0.1358, 0.1581][..]), (25, &[0.1365, 0.1898])] {
            let lower_km = nudged(b_km, ulps);
            let lower_m = metres_of(lower_km);
            let pair = EndpointPair::new(&profile, lower_km, lower_km).unwrap();
            let mut anchors = side_anchors(&profile, lower_km);
            anchors.extend(
                [0.0, 0.01, 0.1, 0.5, 1.0, 4.0]
                    .map(|units| drop_km_units_above(&pair.column, &profile, b_km, units)),
            );
            anchors.extend(
                [-0.01, -0.1, -0.3, -0.5, -1.0, -2.0]
                    .map(|units| drop_km_units_below(&pair.column, &profile, b_km, units)),
            );
            for &range_m in ranges_m {
                let what = format!("{ulps} units above {b_km} km over {range_m} m");
                let psi = chord_central_angle(lower_km, lower_km, range_m / 1e3).unwrap();
                let rays = joining_rays(&pair, &profile, psi, 600, &anchors);
                assert_eq!(rays.len(), 1, "{what}: {rays:?}");
                let solved = atmosphere
                    .between(freq(0.5), lower_m, lower_m, range_m)
                    .unwrap_or_else(|| panic!("{what}"));
                assert_relative_eq!(solved.apparent_elevation_deg, rays[0], max_relative = 1e-5);
                let (sin_phi, cos_phi) = sin_cos_deg(solved.apparent_elevation_deg);
                let k_km = super::integral::k_of(pair.column.lower.nr_km, sin_phi, cos_phi);
                assert!(
                    matches!(
                        pair.column.grazing(k_km),
                        Some(super::integral::Grazing::BelowBreakpoint { .. })
                    ),
                    "{what}"
                );
            }
        }
    }

    /// `between` in the global reference atmosphere from 30 µm, 0.1 mm and
    /// 1 mm above the 11.019 km breakpoint, whose own value belongs to the
    /// part of the profile below: by the estimate, the rays that level off
    /// between the breakpoint and the check height 4 units in the last place
    /// above it reach no more than 10 µm beyond the ray at the check height
    /// (6.0, 3.3 and 1.0 µm), and the deepest of them, which levels off just
    /// above the breakpoint, reaches beyond the farthest of the others
    /// (measured: by 0.62, 0.34 and 0.11 µm).  Level links at 0.5 GHz across the
    /// band that only it reaches within 1 mm, from 1 mm beyond the farthest of
    /// the others to 1 mm beyond it, at a quarter, a half and three quarters
    /// of the way: `between` gives a ray within 1 mm that levels off on the
    /// breakpoint or above it.
    ///
    /// **Why:** within 1 mm above every step up, the scan tries that ray
    /// whatever the estimate says.  A scan that does so only where the
    /// breakpoint takes the value of the part above
    /// (`the_scan_tries_the_ray_traced_from_a_breakpoint_within_a_millimetre_of_it`)
    /// returns a ray that dips through the step here instead, and turns
    /// 28 µm, 88 µm and 0.65 mm below it, 0.0015° to 0.0020° lower.
    #[test]
    fn the_scan_tries_the_ray_on_any_step_up_within_a_millimetre_of_it() {
        let f = freq(0.5);
        let profile = global();
        let b_km = GLOBAL_STEPS_UP_KM[0];
        let atmosphere = LayeredAtmosphere::new(profile);
        for above_km in [3e-8, 1e-7, 1e-6] {
            let what = format!("{above_km} km above {b_km} km");
            let lower_m = (b_km + above_km) * 1e3;
            let lower_km = lower_m / 1e3;
            assert!(lower_km - b_km <= ONE_MM_KM, "{what}");
            let pair = EndpointPair::new(&profile, lower_km, lower_km).unwrap();
            let reach_m = |units: f64| {
                let k_km = drop_km_units_above(&pair.column, &profile, b_km, units);
                let psi = pair.central_angle(elevation_of_drop(&pair, k_km)).unwrap();
                chord_m(lower_m, lower_m, psi)
            };
            let on_m = reach_m(0.0);
            let others_m = [0.51, 0.6, 1.0, 2.0, 3.0, 4.0]
                .map(reach_m)
                .into_iter()
                .fold(f64::NEG_INFINITY, f64::max);
            let gain_m = on_m - others_m;
            assert!(gain_m > 0.0, "{what}: {gain_m} m");
            for share in [0.25, 0.5, 0.75] {
                let range_m = others_m + 1e-3 + share * gain_m;
                let solved = atmosphere
                    .between(f, lower_m, lower_m, range_m)
                    .unwrap_or_else(|| panic!("{what} over {range_m} m"));
                let psi = chord_central_angle(lower_km, lower_km, range_m / 1e3).unwrap();
                let miss_km = (solved.central_angle_rad - psi).abs() * (PRINTED_R_E_KM + lower_km);
                assert!(
                    miss_km <= 1.001 * ONE_MM_KM,
                    "{what} over {range_m} m: {miss_km:e} km"
                );
                let grazing_km =
                    grazing_height_km(&profile, lower_km, solved.apparent_elevation_deg).unwrap();
                assert!(
                    grazing_km >= b_km,
                    "{what} over {range_m} m: {grazing_km} km"
                );
            }
        }
    }

    /// The rays just past the jump of ψ next to a step down of n·r small
    /// enough that they turn within the span of the near forms below it,
    /// where they are taken in the breakpoint's frame: in the seasonal
    /// reference atmosphere at 52.5° in winter from 64 units in the last
    /// place (of its height in metres) above 47 km, where n·r steps down by
    /// 2.4 × 10⁻⁹ km, and at 45° in summer from 5 units above 80 km, where it
    /// steps down by 8.2 × 10⁻¹⁰ km; level links at 0.5 GHz.  The rays whose
    /// drop K lies 10⁻²⁴ to 10⁻¹² km past that of the ray whose invariant is
    /// n·r of the part above, carried down to the breakpoint (61, evenly in
    /// logarithm): every one has a path, the far end falls back as they dip
    /// deeper, and between neighbouring `f64` elevations it moves by less
    /// than 1 µm.
    ///
    /// **Why:** these rays cross the breakpoint with G of the part above
    /// within the rounding of 0, a few times 10⁻¹⁹ km or less against a step
    /// of 10⁻⁹ km.  Legs that took G of the part below as the search found
    /// it, and crossed the breakpoint with that G plus the step between the
    /// two readings, a difference of two refractivities that rounds, would
    /// read G of the part above off by that rounding, and would have no path
    /// wherever it took that G to 0 or below; and where they then fell back on
    /// the search from the lower endpoint's frame, the rays within some
    /// 2 × 10⁻¹⁹ km past the jump would end 12 mm short of the others from
    /// 64 units above 47 km, moving the wrong way.  So would they with a
    /// frame cut to a thousandth of its span.
    #[test]
    fn the_rays_just_past_the_jump_next_to_a_step_down_have_a_path() {
        use crate::p835::Season;
        let nudged = super::integral::nudged;
        let f = freq(0.5);
        let cases = [
            (
                ReferenceAtmosphere::seasonal(52.5, Season::Winter).unwrap(),
                47.0,
                64,
            ),
            (
                ReferenceAtmosphere::seasonal(45.0, Season::Summer).unwrap(),
                80.0,
                5,
            ),
        ];
        for (profile, b_km, ulps) in cases {
            let what = format!("{profile:?} from {ulps} units above {b_km} km");
            assert!(profile.breakpoints_km().contains(&b_km), "{what}");
            assert!(nr_step_km(&profile, b_km) < -1e-12, "{what}");
            let atmosphere = LayeredAtmosphere::new(profile);
            // `ulps` units in the last place above the breakpoint in metres,
            // about as many in kilometres.
            let lower_m = nudged(b_km * 1e3, ulps);
            let lower_km = lower_m / 1e3;
            let column = Column::new(&profile, Quadrature::STANDARD, lower_km, lower_km).unwrap();
            // The drop K of the ray whose invariant is n·r of the part of the
            // profile above the breakpoint, carried down to it: the edge of
            // the jump.
            let k_edge_km = drop_km_units_above(&column, &profile, b_km, 0.0);
            let elevations: Vec<f64> = (0..=60)
                .map(|i| {
                    let past_km = 10_f64.powf(-24.0 + 0.2 * f64::from(i));
                    -elevation_deg_of_k(&column, k_edge_km + past_km)
                })
                .collect();
            let far_km = |elevation: f64| {
                let path = atmosphere.slant_path(f, lower_m, lower_m, elevation)?;
                Some(path.central_angle_rad * (PRINTED_R_E_KM + lower_km))
            };
            let far: Vec<f64> = elevations
                .iter()
                .map(|&e| far_km(e).unwrap_or_else(|| panic!("{what} at {e}°")))
                .collect();
            for pair in far.windows(2) {
                assert!(pair[1] <= pair[0], "{what}: {far:?}");
            }
            let jump_km = largest_neighbour_jump_km(far_km, &elevations).unwrap();
            assert!(jump_km < 1e-9, "{what}: {jump_km:e} km");
        }
    }

    /// The rays of the part of the profile below a step up of n·r that the
    /// search for the grazing height, from more than 1 mm above the step,
    /// puts on the breakpoint: there it reads the heights next to the
    /// breakpoint by differences of the refractivities, which carry the part
    /// below up to half a unit in the last place above it.  In the global
    /// reference atmosphere from 2 mm and 1 m above 11.019 km and from 1 m
    /// above 71.802 km, whose breakpoints take the value of the part below,
    /// level and to 2 km higher at 0.5 GHz, the rays whose invariant lies
    /// 0.1, 0.25 and 0.4 units in the last place of height (at the slope of
    /// n·r just below the breakpoint) above n·r of its own value: each has
    /// its grazing height on the breakpoint and a path, ends within 1 mm of
    /// the first ray, going down, that turns in the breakpoint's frame, and
    /// short of the ray that levels off 0.01 units above the breakpoint.
    ///
    /// **Why:** their invariant lies nearer n·r of the part below, carried up
    /// to the breakpoint, than n·r of the part above, so they turn in the part
    /// below and start from the breakpoint's own value, as rays that turn on
    /// it (`Column::grazing_anchor`).  Given the part above's reading there
    /// whatever part they turn in, they would take the invariant of the other
    /// part and reach 237 m farther on the level link from 2 mm above
    /// 11.019 km (0.334 km against 0.097 km).  The comparison with the
    /// frame's first ray also catches that ray's leg up started at the
    /// breakpoint instead of at its turning point below it (0.22 km farther
    /// on the link rising 2 km from 2 mm above 11.019 km), or run to the upper
    /// endpoint measured from the lower endpoint instead of from the
    /// breakpoint.
    #[test]
    fn a_ray_of_the_part_below_put_on_a_step_up_from_farther_above_keeps_it() {
        let f = freq(0.5);
        let profile = global();
        let atmosphere = LayeredAtmosphere::new(profile);
        let cases = [
            (GLOBAL_STEPS_UP_KM[0], 2e-6),
            (GLOBAL_STEPS_UP_KM[0], 1e-3),
            (GLOBAL_STEPS_UP_KM[5], 1e-3),
        ];
        for (b_km, above_km) in cases {
            let lower_m = metres_of(b_km + above_km);
            let lower_km = lower_m / 1e3;
            assert!(lower_km - b_km > ONE_MM_KM);
            for rise_m in [0.0, 2_000.0] {
                let what = format!("{above_km} km above {b_km} km, {rise_m} m up");
                let upper_m = lower_m + rise_m;
                let upper_km = upper_m / 1e3;
                let column =
                    Column::new(&profile, Quadrature::STANDARD, lower_km, upper_km).unwrap();
                let far_km = |elevation: f64| {
                    let path = atmosphere
                        .slant_path(f, lower_m, upper_m, elevation)
                        .unwrap_or_else(|| panic!("{what} at {elevation}°"));
                    path.central_angle_rad * (PRINTED_R_E_KM + upper_km)
                };
                let grazing = |elevation: f64| {
                    let (sin_phi, cos_phi) = sin_cos_deg(elevation);
                    column.grazing(super::integral::k_of(column.lower.nr_km, sin_phi, cos_phi))
                };
                // The ray whose invariant is n·r of the breakpoint's own
                // value, as the search reads it there.
                let own = state_at(&profile, b_km).unwrap();
                let k_own_km = -column.lower.m_rise(b_km - lower_km, &own);
                // The first ray deeper that turns in the breakpoint's frame.
                let (mut shallower, mut deeper) = (
                    -elevation_deg_of_k(&column, k_own_km - 1e-12),
                    -elevation_deg_of_k(&column, k_own_km + 1e-12),
                );
                let framed = |elevation: f64| {
                    matches!(
                        grazing(elevation),
                        Some(super::integral::Grazing::BelowBreakpoint { .. })
                    )
                };
                assert!(!framed(shallower) && framed(deeper), "{what}");
                loop {
                    let mid = shallower + (deeper - shallower) / 2.0;
                    if mid == shallower || mid == deeper {
                        break;
                    }
                    if framed(mid) {
                        deeper = mid;
                    } else {
                        shallower = mid;
                    }
                }
                let frame_km = far_km(deeper);
                let from_above_km = far_km(-elevation_deg_of_k(
                    &column,
                    drop_km_units_above(&column, &profile, b_km, 0.01),
                ));
                let ulp_km = b_km - super::integral::nudged(b_km, -1);
                let slope = (column.lower.m_rise(b_km - ulp_km - lower_km, &own)
                    - column.lower.m_rise(b_km - 1e-3 - lower_km, &own))
                    / (1e-3 - ulp_km);
                for units in [0.1, 0.25, 0.4] {
                    let elevation = -elevation_deg_of_k(&column, k_own_km - units * ulp_km * slope);
                    let Some(super::integral::Grazing::Depth(depth_km)) = grazing(elevation) else {
                        panic!("{what}, {units} units");
                    };
                    assert_eq!(lower_km - depth_km, b_km, "{what}, {units} units");
                    let reach_km = far_km(elevation);
                    assert!(
                        (reach_km - frame_km).abs() < ONE_MM_KM,
                        "{what}, {units} units: {reach_km} km against {frame_km} km"
                    );
                    assert!(
                        reach_km < from_above_km,
                        "{what}, {units} units: {reach_km} km against {from_above_km} km"
                    );
                }
            }
        }
    }

    /// The rays that turn inside the span of a breakpoint's frame, from a
    /// hair below the breakpoint to past the frame's 1 mm edge: below the
    /// global reference atmosphere's 11.019 km step up, and below 10 km in
    /// the seasonal profile at 45° in summer, where the profile only changes
    /// formula; from 5 units in the last place above each and from 12 km and
    /// 10.5 km, level and to 2 km higher, at 0.5 GHz.  The rays whose
    /// invariant is n·r at 0.5 to 2 × 10⁻¹², 10⁻⁹ and 10⁻⁷ km below the
    /// breakpoint and at 0.99 to 1.01 × 10⁻⁶ km, across the frame's edge
    /// (from farther above only the last two, which `f64` elevations
    /// resolve), 11 in each window: every one has a path, and between
    /// neighbouring `f64` elevations the far end moves by less than 1 µm.
    ///
    /// **Why:** inside the frame the root and both legs share one G, and
    /// the legs start at the turning point.  A root solved on a G that
    /// differs from the legs' (M − M at the anchor taken as the change of n
    /// times r plus the depth, without n) would move the far end by 1.7 m
    /// across the frame's edge from 5 units above 11.019 km; a frame cut to a
    /// thousandth of its span, 1 µm, would leave the rays that turn 10⁻⁹ km
    /// below the breakpoint to the `f64` grazing height, with jumps of 7 µm.
    /// On the rising links, a leg up that started at the breakpoint rather
    /// than at the turning point would jump by 121 m across the edge from
    /// 5 units above 11.019 km, and one that ran to the upper endpoint by its
    /// height above the lower endpoint rather than above the breakpoint by
    /// 36.5 km from 12 km.
    #[test]
    fn the_rays_that_turn_in_the_frame_of_a_breakpoint_move_continuously() {
        use crate::p835::Season;
        let f = freq(0.5);
        let summer = ReferenceAtmosphere::seasonal(45.0, Season::Summer).unwrap();
        let cases = [
            (global(), GLOBAL_STEPS_UP_KM[0], 12.0),
            (summer, 10.0, 10.5),
        ];
        for (profile, b_km, far_above_km) in cases {
            let atmosphere = LayeredAtmosphere::new(profile);
            for lower_km in [super::integral::nudged(b_km, 5), far_above_km] {
                let lower_m = metres_of(lower_km);
                for rise_m in [0.0, 2_000.0] {
                    let upper_m = lower_m + rise_m;
                    let upper_km = upper_m / 1e3;
                    let column =
                        Column::new(&profile, Quadrature::STANDARD, lower_km, upper_km).unwrap();
                    // The elevation of the ray that turns `depth_km` below the
                    // breakpoint, whose invariant is n·r there.
                    let at_depth = |depth_km: f64| {
                        let at = state_at(&profile, b_km - depth_km).unwrap();
                        -elevation_deg_of_k(
                            &column,
                            -column.lower.m_rise(b_km - depth_km - lower_km, &at),
                        )
                    };
                    let far_km = |elevation: f64| {
                        let path = atmosphere.slant_path(f, lower_m, upper_m, elevation)?;
                        Some(path.central_angle_rad * (PRINTED_R_E_KM + upper_km))
                    };
                    // From farther above, `f64` elevations resolve the
                    // depth of the shallower turning points too coarsely.
                    let windows: &[(f64, f64)] = if lower_km < b_km + 1e-9 {
                        &[
                            (0.5e-12, 2e-12),
                            (0.5e-9, 2e-9),
                            (0.5e-7, 2e-7),
                            (0.99e-6, 1.01e-6),
                        ]
                    } else {
                        &[(0.5e-7, 2e-7), (0.99e-6, 1.01e-6)]
                    };
                    for &(from_km, to_km) in windows {
                        let what = format!(
                            "{profile:?} from {lower_km} km, {rise_m} m up, {from_km:e} to \
                             {to_km:e} km below {b_km} km"
                        );
                        let elevations: Vec<f64> = (0..=10)
                            .map(|i| at_depth(from_km * (to_km / from_km).powf(0.1 * f64::from(i))))
                            .collect();
                        let jump_km = largest_neighbour_jump_km(far_km, &elevations)
                            .unwrap_or_else(|| panic!("{what}: no path"));
                        assert!(jump_km < 1e-9, "{what}: {jump_km:e} km");
                    }
                }
            }
        }
    }

    /// `between` in a test profile that steps up at 80 km by 0.1 N-units
    /// (0.65 m of n·r) and above the step falls off so steeply that n·r
    /// rises there at a fifth of the rate r does: level links at 0.5 GHz from
    /// 2 mm above the step, where the scan's rule within 1 mm of a step up
    /// does not apply.  By the estimate, the rays that level off between the
    /// breakpoint and the check height 4 units in the last place above it can
    /// reach 10 to 20 µm beyond the ray at the check height (checked), and
    /// the farthest of them do reach more than 5 µm beyond it.  At ranges a
    /// quarter, a half and three quarters of the way across the band that
    /// only they reach within 1 mm, `between` gives a ray within 1 mm that
    /// levels off on the breakpoint or above it.
    ///
    /// **Why:** from more than 1 mm above a step up only the estimate calls
    /// for those rays, and the steps up of the ITU-R P.835-7 profiles give it
    /// more than 10 µm only closer than that.  A threshold raised tenfold, or
    /// an estimate that takes the gain of one leg for that of both (half of
    /// it), would leave them out here, and `between` would return a ray that
    /// dips through the step and turns 9 µm below it.
    #[test]
    fn the_scan_tries_the_rays_next_to_a_step_up_far_below_that_can_reach_farther() {
        let profile = SteepAboveAStep;
        let b_km = SteepAboveAStep::STEP_KM;
        let atmosphere = LayeredAtmosphere::new(profile);
        let f = freq(0.5);
        let lower_m = metres_of(b_km + 2e-6);
        let lower_km = lower_m / 1e3;
        assert!(lower_km - b_km > ONE_MM_KM);
        assert!(nr_step_km(&profile, b_km) > 1e-9);
        let pair = EndpointPair::new(&profile, lower_km, lower_km).unwrap();
        let reach_m = |units: f64| {
            let k_km = drop_km_units_above(&pair.column, &profile, b_km, units);
            let psi = pair.central_angle(elevation_of_drop(&pair, k_km)).unwrap();
            chord_m(lower_m, lower_m, psi)
        };
        // The estimate of how much farther than the ray at the check height
        // the rays between it and the breakpoint can reach.
        let span_km = super::integral::nudged(b_km, 4) - super::integral::nudged(b_km, -1);
        let k_check_km = drop_km_units_above(&pair.column, &profile, b_km, 4.0);
        let estimate_km = span_km * (2.0 * pair.column.lower.radius_km / k_check_km).sqrt();
        assert!(
            estimate_km > 1e-8 && estimate_km < 2e-8,
            "{estimate_km:e} km"
        );
        let check_m = reach_m(4.0);
        let farthest_m = [0.51, 0.6, 1.0, 2.0, 3.0]
            .map(reach_m)
            .into_iter()
            .fold(f64::NEG_INFINITY, f64::max);
        let gain_m = farthest_m - check_m;
        assert!(gain_m > 5e-6, "{gain_m} m");
        for share in [0.25, 0.5, 0.75] {
            let range_m = check_m + 1e-3 + share * gain_m;
            let solved = atmosphere
                .between(f, lower_m, lower_m, range_m)
                .unwrap_or_else(|| panic!("over {range_m} m"));
            let psi = chord_central_angle(lower_km, lower_km, range_m / 1e3).unwrap();
            let miss_km = (solved.central_angle_rad - psi).abs() * (PRINTED_R_E_KM + lower_km);
            assert!(
                miss_km <= 1.001 * ONE_MM_KM,
                "over {range_m} m: {miss_km:e} km"
            );
            let grazing_km =
                grazing_height_km(&profile, lower_km, solved.apparent_elevation_deg).unwrap();
            assert!(grazing_km >= b_km, "over {range_m} m: {grazing_km} km");
        }
    }

    /// A test profile that steps up at 80 km, from 123.9 to 124 N-units, with
    /// N falling by 10 per km below the step and by a factor of e per km above
    /// it, dry air at 250 K: n·r rises with height at about 0.94 of the rate
    /// r does below the step and 0.2 of it just above.  The step is its one
    /// listed breakpoint.
    #[derive(Debug, Clone, Copy)]
    struct SteepAboveAStep;

    impl SteepAboveAStep {
        /// The height (km) of the step.
        const STEP_KM: f64 = 80.0;
    }

    impl VerticalProfile for SteepAboveAStep {
        fn at(&self, height_km: f64) -> Option<ProfilePoint> {
            if !(0.0..=100.0).contains(&height_km) {
                return None;
            }
            // N-units: 10 per km more going down below the step, and above
            // it 124 at the step, falling off over 1 km.
            let refractivity = if height_km <= Self::STEP_KM {
                123.9 + 10.0 * (Self::STEP_KM - height_km)
            } else {
                124.0 * (Self::STEP_KM - height_km).exp()
            };
            // ITU-R P.453-14 eq. 2 with no water vapour, N = 77.6 P / T,
            // solved for P at 250 K.
            Some(ProfilePoint {
                temperature_k: 250.0,
                pressure_hpa: refractivity * 250.0 / 77.6,
                water_vapour_density_g_m3: 0.0,
            })
        }
        fn top_km(&self) -> f64 {
            100.0
        }
        fn breakpoints_km(&self) -> Vec<f64> {
            vec![Self::STEP_KM]
        }
    }

    /// `between` in the global reference atmosphere from 128 units in the
    /// last place above the 51.412 km breakpoint to 2 km higher, at 0.5 GHz,
    /// over 160.303 386 244 682 83 km: the solved elevation lies within
    /// 10⁻⁷° of the highest joining ray that a brute force finds
    /// (`joining_rays`, with trial rays about the ones that level off at the
    /// sides of the breakpoints and from 4 units above 51.412 km to half a
    /// unit below it), which levels off on the breakpoint or just above it;
    /// and the first bracket of the solver stops on an invariant of the step
    /// gap, more than 10⁻⁷° below that ray (the case this test is for).
    ///
    /// **Why:** the rays whose invariant lies in the step gap within the
    /// rounding that the search for the grazing height allows are put on the
    /// breakpoint and traced as the ray that levels off there: over about
    /// 10⁻⁶° of elevation below that ray they all end within the 1 mm of
    /// this range, and the one bracket the solver runs first stops on one of
    /// them.  A scan that takes a trial ray within the 1 mm above it for the
    /// same ray, since every ray between the two joins as well, returns that
    /// lower elevation, 8.5 × 10⁻⁷° below the highest.
    #[test]
    fn between_does_not_return_a_ray_in_a_step_gap_for_the_one_above_it() {
        let profile = global();
        let b_km = GLOBAL_STEPS_UP_KM[4];
        let (lower_m, upper_m): (f64, f64) = (51_412.479_625_791_02, 53_412.479_625_791_02);
        let range_m = 160_303.386_244_682_83;
        let (lower_km, upper_km) = (lower_m / 1e3, upper_m / 1e3);
        assert_eq!(lower_km.to_bits() - b_km.to_bits(), 128);
        let psi = chord_central_angle(lower_km, upper_km, range_m / 1e3).unwrap();
        let solved = LayeredAtmosphere::new(profile)
            .between(freq(0.5), lower_m, upper_m, range_m)
            .unwrap()
            .apparent_elevation_deg;
        let pair = EndpointPair::new(&profile, lower_km, upper_km).unwrap();
        let mut anchors = side_anchors(&profile, lower_km);
        anchors.extend(
            [-0.49, -0.25, 0.0, 0.25, 0.5, 1.0, 2.0, 3.0, 4.0]
                .map(|units| drop_km_units_above(&pair.column, &profile, b_km, units)),
        );
        let rays = joining_rays(&pair, &profile, psi, 600, &anchors);
        assert!(
            grazing_height_km(&profile, lower_km, rays[0]).unwrap() >= b_km,
            "{rays:?}"
        );
        assert_abs_diff_eq!(solved, rays[0], epsilon = 1e-7);
        // The case the test is for: the first bracket stops on an invariant
        // of the step gap, well below the highest ray.
        let first = first_bracket(&pair, psi).unwrap();
        assert!(first < rays[0] - 1e-7, "{first}° against {rays:?}");
        let (sin_phi, cos_phi) = sin_cos_deg(first);
        let k_first = integral::k_of(pair.column.dip_anchor().nr_km, sin_phi, cos_phi);
        let gaps = pair.column.dip_marks().unwrap().gaps;
        assert!(
            gaps.iter()
                .any(|&(upper, lower)| k_first > upper && k_first < lower),
            "{k_first} km against {gaps:?}"
        );
    }

    /// The straight line above the top of the profile, where two endpoints
    /// at or above it are joined: from 120 km and from 1 000 km, over 1 m and
    /// 1 mm of range, level (a dip through the line's lowest point), rising
    /// by half the range (a climb at 30°) and by a thousandth of it; and to
    /// an upper endpoint 1, 8 and 64 units in the last place of altitude above
    /// the lower one, over 1 cm, 10 cm and 1 m.  `between` gives a ray for
    /// each, `slant_path` at the elevation it solves, bit for bit; its central
    /// angle equals that of the straight line from the lower endpoint at that
    /// elevation to the upper one, worked out here from the chord along it
    /// and the law of sines, sin ψ = d·cos φ / r_2, with r_2 − r_1 the
    /// difference of the two heights, to 10⁻¹² of its value (measured: at
    /// most 3.9 × 10⁻¹⁶); and it ends within 1 mm of the range (measured:
    /// within 10⁻¹² mm).
    ///
    /// **Why:** the central angle taken as the difference of the zenith angles
    /// at the two radii cancels between nearby radii of a nearly level line:
    /// it is off by about 2.6 × 10⁻³ of the angle for 1 m at 120 km, and by
    /// half of it for 1 mm, where cos φ rounds to 1 and the dip down to the
    /// lowest point vanishes.  A change of radius taken as the difference of
    /// R_E + h at the two ends drops a difference of heights under a unit in
    /// the last place of the radius (9 × 10⁻¹³ km at 120 km): the line to an
    /// endpoint one unit higher then runs between equal radii and ends 1 cm
    /// short over 1 cm.  A `between` that returned the range's own central
    /// angle, not that of the line it solves, differs from `slant_path` in the
    /// last bits.
    #[test]
    fn the_straight_line_above_the_top_keeps_its_digits() {
        let nudged = super::integral::nudged;
        let atmosphere = LayeredAtmosphere::default();
        let f = freq(22.235);
        let mut cases = Vec::new();
        for lower_km in [120.0, 1_000.0] {
            for range_km in [1e-3, 1e-6] {
                for rise_share in [0.0, 0.5, 1e-3] {
                    let lower_m = lower_km * 1e3;
                    cases.push((lower_m, lower_m + rise_share * range_km * 1e3, range_km));
                }
            }
            for ulps in [1, 8, 64] {
                for range_km in [1e-5, 1e-4, 1e-3] {
                    let lower_m = lower_km * 1e3;
                    cases.push((lower_m, nudged(lower_m, ulps), range_km));
                }
            }
        }
        for (lower_m, upper_m, range_km) in cases {
            let what = format!("{lower_m} to {upper_m} m over {range_km} km");
            if upper_m == nudged(lower_m, 1) {
                // A height difference that the radii drop.
                let (lower_km, upper_km) = (lower_m / 1e3, upper_m / 1e3);
                assert!(upper_km > lower_km, "{what}");
                assert_eq!(
                    PRINTED_R_E_KM + upper_km,
                    PRINTED_R_E_KM + lower_km,
                    "{what}"
                );
            }
            let joined = atmosphere
                .between(f, lower_m, upper_m, range_km * 1e3)
                .unwrap_or_else(|| panic!("{what}"));
            let elevation = joined.apparent_elevation_deg;
            assert_eq!(
                atmosphere.slant_path(f, lower_m, upper_m, elevation),
                Some(joined),
                "{what}"
            );
            let (lower_km, upper_km) = (lower_m / 1e3, upper_m / 1e3);
            let (r_1, r_2) = (PRINTED_R_E_KM + lower_km, PRINTED_R_E_KM + upper_km);
            let squares_km2 = (upper_km - lower_km) * (r_2 + r_1);
            let (sin_phi, cos_phi) = elevation.to_radians().sin_cos();
            let root = (r_1 * r_1 * sin_phi * sin_phi + squares_km2).sqrt();
            // The chord along the line, with no difference of nearly equal
            // numbers on a climb or a dip.
            let chord_km = if sin_phi >= 0.0 {
                squares_km2 / (r_1 * sin_phi + root)
            } else {
                root - r_1 * sin_phi
            };
            let psi = (chord_km * cos_phi / r_2).asin();
            assert_relative_eq!(joined.central_angle_rad, psi, max_relative = 1e-12);
            let target = chord_central_angle(lower_km, upper_km, range_km).unwrap();
            let miss_km = (joined.central_angle_rad - target).abs() * r_2;
            assert!(miss_km <= ONE_MM_KM, "{what}: {miss_km:e} km");
        }
    }

    /// Two endpoints at one height at or above the top of the profile, at 0°:
    /// in the global reference atmosphere at 22.235 GHz, `slant_path` from
    /// 100 km (the top), 120 km and 1 000 km to the same height, and
    /// `earth_space` from there, give the empty path: 0 dB, no bending, no
    /// excess length and a central angle of exactly 0, at 0°.
    ///
    /// **Why:** the straight line between them starts and ends at its lowest
    /// point, where both distances along the line from that point are 0.  A
    /// form that divided the change of radius, 0, by their sum there would
    /// give 0/0, a NaN, and so `None`, where equal radii are no angle at all.
    #[test]
    fn equal_heights_above_the_top_at_0_deg_give_the_empty_path() {
        let atmosphere = LayeredAtmosphere::default();
        let f = freq(22.235);
        for h_m in [100_000.0, 120_000.0, 1_000_000.0] {
            for (what, got) in [
                ("slant_path", atmosphere.slant_path(f, h_m, h_m, 0.0)),
                ("earth_space", atmosphere.earth_space(f, h_m, 0.0)),
            ] {
                let got = got.unwrap_or_else(|| panic!("{what} from {h_m} m"));
                assert_eq!(got.attenuation, Decibel(0.0), "{what} from {h_m} m");
                assert_eq!(got.bending_rad, 0.0, "{what} from {h_m} m");
                assert_eq!(got.excess_path_length_m, 0.0, "{what} from {h_m} m");
                assert_eq!(got.central_angle_rad, 0.0, "{what} from {h_m} m");
                assert_eq!(got.apparent_elevation_deg, 0.0, "{what} from {h_m} m");
            }
        }
    }

    /// The straight part of a ray that leaves the top of the profile: in the
    /// global reference atmosphere at 22.235 GHz, from the surface at 0°,
    /// 0.1° and 1° and from 20 km at −0.5° (a dip whose leg up leaves the
    /// top), the central angle to a geostationary height (35 786 km) less
    /// that to the top (`earth_space`) equals the central angle of the
    /// straight line from the top to that height along the line of the ray's
    /// invariant c = n_1·r_1·cos φ, worked out here from the zenith angles at
    /// the two radii, far enough apart to keep their digits, to 10⁻¹² of its
    /// value (measured: at most 7.1 × 10⁻¹⁶).
    ///
    /// **Why:** the integral takes the height of the top above the line's
    /// lowest point as G at the end of its leg less (n_top − 1)·r_top.
    /// Adding that term instead of subtracting it moved the far end at the
    /// geostationary height by 6 cm, and leaving it out by 3 cm (1.2 × 10⁻⁹
    /// and 5.8 × 10⁻¹⁰ of the straight part's central angle, this crate's
    /// measurements), which no test through `between` sees: its solver moves
    /// the elevation to make up for it.
    #[test]
    fn the_straight_part_above_the_top_continues_the_ray() {
        let atmosphere = LayeredAtmosphere::default();
        let profile = global();
        let f = freq(22.235);
        let geo_m = 35_786_000.0;
        for (lower_m, elevation) in [(0.0, 0.0), (0.0, 0.1), (0.0, 1.0), (20_000.0, -0.5_f64)] {
            let what = format!("from {lower_m} m at {elevation}°");
            let to_geo = atmosphere.slant_path(f, lower_m, geo_m, elevation).unwrap();
            let to_top = atmosphere.earth_space(f, lower_m, elevation).unwrap();
            let straight = to_geo.central_angle_rad - to_top.central_angle_rad;
            let lower_km = lower_m / 1e3;
            let n_1 = state_at(&profile, lower_km).unwrap().refractive_index;
            let c = n_1 * (PRINTED_R_E_KM + lower_km) * elevation.to_radians().cos();
            let zenith = |r: f64| c.atan2(((r - c) * (r + c)).sqrt());
            let r_top = PRINTED_R_E_KM + profile.top_km();
            let expected = zenith(r_top) - zenith(PRINTED_R_E_KM + geo_m / 1e3);
            assert_relative_eq!(straight, expected, max_relative = 1e-12);
            assert!(straight > 1.0, "{what}: {straight}");
        }
    }

    /// Dips too shallow to leave a lower endpoint on a breakpoint where the
    /// profile steps, whose grazing height rounds to the endpoint's own: in
    /// the global reference atmosphere from exactly 47.350 and 86 km, to
    /// 2 km higher at 0.5 GHz, the change of the central angle from the dip
    /// at −10⁻⁹° to those at −2 × 10⁻⁹°, −5 × 10⁻⁹° and −10⁻⁸° equals the
    /// same change from 5 units in the last place below the breakpoint, where
    /// the endpoint is off it, to 10⁻³ of it (measured: 1.4 × 10⁻⁴).
    ///
    /// **Why:** the leg down to the grazing height runs in the reading below
    /// the step, where the ray turns at the leg's own start.  A leg down that
    /// takes the turning point of the leg back up, which the part above sets,
    /// leaves the rule an integrand that is singular at the start of the leg,
    /// and the change comes out 5.1 % short.
    #[test]
    fn a_dip_too_shallow_to_leave_a_step_turns_at_its_own_start() {
        let nudged = super::integral::nudged;
        let profile = global();
        for b_km in [47.350_092_222_120_44, 86.0] {
            assert!(profile.breakpoints_km().contains(&b_km), "{b_km} km");
            assert!(nr_step_km(&profile, b_km).abs() > 1e-9, "{b_km} km");
            let upper_km = b_km + 2.0;
            let psi = |lower_km: f64, elevation: f64| {
                integrated_path(&profile, |_| 0.0, lower_km, upper_km, elevation)
                    .unwrap_or_else(|| panic!("from {lower_km} km at {elevation}°"))
                    .central_angle_rad
            };
            let below_km = nudged(b_km, -5);
            for elevation in [-2e-9, -5e-9, -1e-8] {
                let on = psi(b_km, elevation) - psi(b_km, -1e-9);
                let off = psi(below_km, elevation) - psi(below_km, -1e-9);
                assert_relative_eq!(on, off, max_relative = 1e-3);
            }
        }
    }

    /// Climbs at small elevations, whose virtual turning point lies just
    /// below the lower endpoint: from the surface at 10⁻⁶°, 10⁻³° and 0.3°
    /// to 0.5 km and to 3 km at 22.235 GHz, the standard rule gives the
    /// attenuation and the excess length to 10⁻¹⁰ of their value and the
    /// central angle to 10⁻¹³ rad of `FINE`'s.
    ///
    /// **Why:** the profile has no values below the surface, so a climb from
    /// it takes as its turning point the height where G, continued down with
    /// the value, slope and curvature it has at the surface, falls to 0.  A
    /// continuation fitted to the points above the surface alone, without
    /// the value at the surface, moves the climb to 0.5 km at 10⁻⁶° by about
    /// 2 × 10⁻⁷ of the attenuation; and one whose turning point is off by a
    /// metre moves it by far more (`a_leg_from_a_turning_point_converges`).
    #[test]
    fn a_climb_at_a_small_elevation_converges() {
        let profile = global();
        for upper in [0.5, 3.0] {
            for elevation in [1e-6, 1e-3, 0.3] {
                let what = format!("0–{upper} km at {elevation}°");
                let at = |quadrature| {
                    integral_with(&profile, quadrature, 22.235, 0.0, upper, elevation)
                        .unwrap_or_else(|| panic!("{what}"))
                };
                let (standard, fine) = (at(Quadrature::STANDARD), at(FINE));
                assert_relative_eq!(
                    standard.attenuation_db,
                    fine.attenuation_db,
                    max_relative = 1e-10
                );
                assert_relative_eq!(
                    standard.excess_path_length_km,
                    fine.excess_path_length_km,
                    max_relative = 1e-10
                );
                assert_abs_diff_eq!(
                    standard.central_angle_rad,
                    fine.central_angle_rad,
                    epsilon = 1e-13
                );
            }
        }
    }

    /// The global reference atmosphere with a thin notch in its water
    /// vapour: 80 % of it taken out at 4.707 45 km, falling off over a
    /// Gaussian 0.5 m wide.  It lists the global atmosphere's breakpoints.
    struct NotchedWaterVapour;

    /// The height (km) of the notch of `NotchedWaterVapour`.
    const NOTCH_KM: f64 = 4.707_45;

    impl VerticalProfile for NotchedWaterVapour {
        fn at(&self, height_km: f64) -> Option<ProfilePoint> {
            let base = global().at(height_km)?;
            let x = (height_km - NOTCH_KM) / 0.000_5;
            Some(ProfilePoint {
                water_vapour_density_g_m3: base.water_vapour_density_g_m3
                    * (1.0 - 0.8 * (-x * x).exp()),
                ..base
            })
        }
        fn top_km(&self) -> f64 {
            100.0
        }
        fn breakpoints_km(&self) -> Vec<f64> {
            global().breakpoints_km()
        }
    }

    /// `between` next to a step of n·r.  In the seasonal reference
    /// atmosphere at 45° in summer, whose n·r falls by 0.24 m going up
    /// through 15 km, between two endpoints at 16 km at 0.5 GHz: at the
    /// neighbouring `f64` elevations where the grazing height passes 15 km
    /// (found here by bisection), the ray that levels off just above 15 km,
    /// and the one 10⁻¹²° lower, which dips through the step and levels off
    /// just below it, reach ranges several kilometres apart.  Of the ranges
    /// from 229 to 235 km at 25 m steps, those that give `None` form one run
    /// at least 0.8 km long between those two ranges; every other range
    /// gives a ray within 1 mm of it, the same with the endpoints swapped.
    /// In the global reference atmosphere, between two endpoints at 12 km,
    /// where n·r steps up by 4.6 mm at 11.019 km, every range from 231 to
    /// 235 km at 20 m steps gives `None` or a ray within 1 mm.
    ///
    /// **Why:** the ray that dips through the step goes on below it, so the
    /// central angle jumps where the grazing height passes the step, and the
    /// ranges in the jump that no ray reaches have to be `None`.  Just below
    /// the jump the central angle falls before it rises again, so rays from
    /// that side reach part of the ranges between the two, which the search
    /// still solves.  A solver that returned its last trial or the nearest
    /// ray would give a `Some` in the gap, or one that misses by more than
    /// 1 mm; a grazing height that relabelled the rays next to a step would
    /// leave rays that miss their endpoint.
    #[test]
    fn between_gives_a_ray_or_none_next_to_a_step() {
        let f = freq(0.5);
        let summer = ReferenceAtmosphere::seasonal(45.0, crate::p835::Season::Summer).unwrap();
        let pair = EndpointPair::new(&summer, 16.0, 16.0).unwrap();
        let (mut above, mut below) = (-0.5, -1.5);
        assert!(grazing_height_km(&summer, 16.0, above).unwrap() > 15.0);
        assert!(grazing_height_km(&summer, 16.0, below).unwrap() < 15.0);
        loop {
            let mid = above + (below - above) / 2.0;
            if mid == above || mid == below {
                break;
            }
            if grazing_height_km(&summer, 16.0, mid).unwrap() > 15.0 {
                above = mid;
            } else {
                below = mid;
            }
        }
        let range = |elevation| chord_m(16_000.0, 16_000.0, pair.central_angle(elevation).unwrap());
        let (gap_from_m, gap_to_m) = (range(above), range(below - 1e-12));
        assert!(
            gap_to_m - gap_from_m > 3_000.0,
            "{gap_from_m} m to {gap_to_m} m"
        );
        let within_1_mm = |atmosphere: &LayeredAtmosphere<ReferenceAtmosphere>,
                           height_m: f64,
                           range_m: f64| {
            let solved = atmosphere.between(f, height_m, height_m, range_m)?;
            let psi = chord_central_angle(height_m / 1e3, height_m / 1e3, range_m / 1e3).unwrap();
            let miss_km =
                (solved.central_angle_rad - psi).abs() * (PRINTED_R_E_KM + height_m / 1e3);
            assert!(miss_km <= 1.001 * ONE_MM_KM, "{range_m} m: {miss_km:e} km");
            assert_eq!(
                Some(solved),
                atmosphere.between(f, height_m, height_m, range_m)
            );
            Some(solved)
        };
        let atmosphere = LayeredAtmosphere::new(summer);
        let none: Vec<f64> = (0..=240)
            .map(|k| 229_000.0 + 25.0 * f64::from(k))
            .filter(|&range_m| within_1_mm(&atmosphere, 16_000.0, range_m).is_none())
            .collect();
        let (first, last) = (none[0], none[none.len() - 1]);
        assert!(first > gap_from_m && last < gap_to_m, "{none:?}");
        assert_eq!(none.len(), 1 + ((last - first) / 25.0) as usize, "{none:?}");
        assert!(last - first >= 800.0, "{none:?}");

        let atmosphere = LayeredAtmosphere::default();
        for k in 0..=200 {
            within_1_mm(&atmosphere, 12_000.0, 231_000.0 + 20.0 * f64::from(k));
        }
    }

    /// A duct thinner than the spacing of the check heights, with a node in
    /// it: through `NotchedWaterVapour`, from 4.69 km to 5 km at 0° and at
    /// 10⁻³°, one node of the integral lies in the notch, where n·r is more
    /// than 5 m below the ray's invariant (at the notch itself about 9 m),
    /// while n·r is above the invariant at 0° by 9 m at the eq. 15 boundary
    /// below the notch (4.7007 km), by 51 m at the one above (4.7480 km),
    /// and at the upper endpoint: the integral gives `None`, and through the
    /// global reference atmosphere a path.
    ///
    /// **Why:** a layer this thin lies between every eq. 15 boundary and panel
    /// edge, so only the check at the nodes can see it.  A node whose G is at
    /// or below 0, skipped instead of refused, returns a path through heights
    /// at which the ray has no real elevation.
    #[test]
    fn a_duct_at_a_node_gives_none() {
        let i = continuous_layer_index(NOTCH_KM).floor() as u32;
        let (below, above) = (eq15_boundary_km(i), eq15_boundary_km(i + 1));
        assert!(below < NOTCH_KM - 5e-3 && above > NOTCH_KM + 5e-3);
        let n_r = |h: f64| nr_km(&state_at(&NotchedWaterVapour, h).unwrap());
        let invariant = n_r(4.69);
        assert!(n_r(NOTCH_KM) - invariant < -8e-3);
        assert!(n_r(below) - invariant > 8e-3 && n_r(above) - invariant > 50e-3);
        assert!(n_r(5.0) > invariant);
        for elevation in [0.0, 1e-3] {
            let mut nodes = Vec::new();
            integrated_path(
                &global(),
                |at: &LayerState| {
                    nodes.push(at.height_km);
                    1.0
                },
                4.69,
                5.0,
                elevation,
            )
            .unwrap();
            // The node nearest the notch, where G is below 0.
            let node = nodes
                .iter()
                .copied()
                .min_by(|a, b| (a - NOTCH_KM).abs().total_cmp(&(b - NOTCH_KM).abs()))
                .unwrap();
            let g = n_r(node) - invariant * sin_cos_deg(elevation).1;
            assert!(g < -5e-3, "{elevation}°: G {g:e} km at {node} km");
            assert_eq!(
                integrated_path(&NotchedWaterVapour, |_| 1.0, 4.69, 5.0, elevation),
                None,
                "{elevation}°"
            );
        }
    }

    /// The fixed panel edges: for a profile with a 10⁹ km top whose one
    /// listed breakpoint is at 1 km, the edges of a call that ends at 10 km
    /// are the halvings toward the surface, 187.5 m, 375 m and 3 km (the
    /// 750 m and 1.5 km edges, within 0.75 km of the breakpoint and within
    /// half their own height of it, give way to it), the breakpoint, and the
    /// multiples of 6 km up to 12 km, the first above the call's end; the
    /// 375 m edge, 0.625 km from the breakpoint but more than half its own
    /// height from it, stays.
    ///
    /// **Why:** these are the panels the docs describe.  A merge rule that
    /// dropped an edge for either distance alone loses the 375 m edge, one
    /// that required neither keeps the 750 m and 1.5 km edges beside the
    /// breakpoint, and edges counted up to the top of such a profile take
    /// minutes to list.
    #[test]
    fn panel_edges_are_fixed_heights() {
        struct Tall;
        impl VerticalProfile for Tall {
            fn at(&self, height_km: f64) -> Option<ProfilePoint> {
                Vacuum { top_km: 1e9 }.at(height_km)
            }
            fn top_km(&self) -> f64 {
                1e9
            }
            fn breakpoints_km(&self) -> Vec<f64> {
                vec![1.0]
            }
        }
        let edges = Quadrature::STANDARD.edges_km(&Tall, 10.0);
        let want = [
            (0.187_5, false),
            (0.375, false),
            (1.0, true),
            (3.0, false),
            (6.0, false),
            (12.0, false),
        ];
        assert_eq!(edges, want);
    }

    // --- The highest ray ---

    /// A profile with a layer of strong refractivity gradient: the global
    /// reference atmosphere with `extra_g_m3` of water vapour below
    /// `centre_km` that falls off as a logistic step about `width_km` wide,
    /// so that the refractivity falls by about 6 N-units per g/m³ across the
    /// layer, and at its centre by about 1.5·`extra_g_m3`/`width_km`
    /// N-units/km more steeply than the global profile does there.  It lists
    /// the global atmosphere's breakpoints.
    #[derive(Debug, Clone, Copy)]
    struct GradientLayer {
        extra_g_m3: f64,
        centre_km: f64,
        width_km: f64,
    }

    impl VerticalProfile for GradientLayer {
        fn at(&self, height_km: f64) -> Option<ProfilePoint> {
            let base = global().at(height_km)?;
            let x = (height_km - self.centre_km) / self.width_km;
            Some(ProfilePoint {
                water_vapour_density_g_m3: base.water_vapour_density_g_m3
                    + self.extra_g_m3 / (1.0 + x.exp()),
                ..base
            })
        }
        fn top_km(&self) -> f64 {
            100.0
        }
        fn breakpoints_km(&self) -> Vec<f64> {
            global().breakpoints_km()
        }
    }

    /// The elevation (degrees, negative) of the ray from `pair`'s lower
    /// endpoint whose invariant lies `k_km` below n·r there:
    /// 2 sin²(φ/2) = K / M_1.
    fn elevation_of_drop<P: VerticalProfile>(pair: &EndpointPair<'_, P>, k_km: f64) -> f64 {
        -(2.0 * (k_km / (2.0 * pair.column.lower.nr_km)).sqrt().asin()).to_degrees()
    }

    /// The rays of the integral from the lower endpoint of `pair` that reach
    /// the central angle `psi_rad` to within the solver's 1 mm, highest
    /// first, by brute force.  ψ is traced at `steps` elevations spread
    /// evenly in sin(φ/2) from 0° down to the ray whose invariant is the
    /// least n·r below the lower endpoint (found here on a 1 m grid of
    /// heights of `profile`), at `steps / 4` climbing elevations spread in
    /// their square from 0° to 90°, and around the ray of each invariant drop
    /// in `anchors_km` (K·(1 ± 10⁻ʲ) for j = 1 to 15, and 200 across ±2 % of
    /// K).  Then every pair of neighbours with a ray where ψ − ψ* changes
    /// sign is bisected until a trial ray is within the tolerance, or the
    /// pair closes on a jump of ψ, which has no ray.
    fn joining_rays<P: VerticalProfile>(
        pair: &EndpointPair<'_, P>,
        profile: &P,
        psi_rad: f64,
        steps: u32,
        anchors_km: &[f64],
    ) -> Vec<f64> {
        let tolerance = ONE_MM_KM / pair.r_upper_km;
        let lower_km = pair.lower_km;
        let m_1 = nr_km(&state_at(profile, lower_km).unwrap());
        let least = (0..=(lower_km * 1e3) as u32)
            .map(|m| nr_km(&state_at(profile, f64::from(m) * 1e-3).unwrap()))
            .fold(m_1, f64::min);
        let k_max = m_1 - least;
        let mut elevations: Vec<f64> = (0..=steps / 4)
            .map(|j| 90.0 * (f64::from(j) / f64::from(steps / 4)).powi(2))
            .collect();
        for j in 1..=steps {
            let share = f64::from(j) / f64::from(steps);
            elevations.push(elevation_of_drop(pair, k_max * share * share));
        }
        for &k in anchors_km.iter().filter(|&&k| k > 0.0 && k <= k_max) {
            for j in 1..=15 {
                for sign in [-1.0, 1.0] {
                    elevations.push(elevation_of_drop(pair, k * (1.0 + sign * 10_f64.powi(-j))));
                }
            }
            for j in 0..=200 {
                elevations.push(elevation_of_drop(
                    pair,
                    k * (0.98 + 0.04 * f64::from(j) / 200.0),
                ));
            }
        }
        elevations.retain(|e| e.is_finite());
        elevations.sort_by(|a, b| b.total_cmp(a));
        elevations.dedup();
        let traced: Vec<(f64, Option<f64>)> = elevations
            .iter()
            .map(|&e| (e, pair.central_angle(e).map(|psi| psi - psi_rad)))
            .collect();
        let mut rays = Vec::new();
        for pair_of in traced.windows(2) {
            let [(upper, Some(m_upper)), (lower, Some(m_lower))] = pair_of else {
                continue;
            };
            if m_upper.abs() <= tolerance {
                rays.push(*upper);
                continue;
            }
            if (*m_upper > 0.0) == (*m_lower > 0.0) {
                continue;
            }
            let (mut high, mut low, mut m_high) = (*upper, *lower, *m_upper);
            loop {
                let mid = low + (high - low) / 2.0;
                if mid <= low || mid >= high {
                    break; // a jump
                }
                let Some(m) = pair.central_angle(mid).map(|psi| psi - psi_rad) else {
                    break;
                };
                if m.abs() <= tolerance {
                    rays.push(mid);
                    break;
                }
                if (m > 0.0) == (m_high > 0.0) {
                    (high, m_high) = (mid, m);
                } else {
                    low = mid;
                }
            }
        }
        rays.sort_by(|a, b| b.total_cmp(a));
        rays
    }

    /// The answer of the search that `elevation_for` runs before its scan,
    /// for a ψ* beyond the climbing rays' reach, or next to a band of ducted
    /// climbs, whose edge the lowest climb lies on and where no climb within
    /// the tolerance may have an `f64` elevation: one bracket of the dipping
    /// rays from the lowest one to 0° (`first_dip`).  `elevation_for`
    /// returns it bit for bit where the profile shows that no other dipping
    /// ray joins the endpoints, or the scan finds none higher.
    fn first_bracket<P: VerticalProfile>(pair: &EndpointPair<'_, P>, psi_rad: f64) -> Option<f64> {
        let tolerance = ONE_MM_KM / pair.r_upper_km;
        let miss = |elevation: f64| Some(pair.central_angle(elevation)? - psi_rad);
        let (low, psi_low) = pair.lowest_climb()?;
        let miss_low = psi_low - psi_rad;
        assert!(
            miss_low < -tolerance || low > 0.0,
            "a range that the climbing rays reach"
        );
        pair.first_dip(&miss, psi_rad, low, miss_low, tolerance)
    }

    /// The invariant drops K = M_1 − M_m (km) from the lower endpoint of
    /// `profile` at `lower_km` of the rays whose invariant is a local minimum
    /// M_m of n·r below `upper_km`: found on a 1 m grid of heights, then by a
    /// golden-section search on M − M_1 in its difference form.  The rays
    /// next to each drop pass that least n·r nearly level and reach ever
    /// farther toward it, so the brute force (`joining_rays`) needs them as
    /// anchors to find the rays there.
    fn trough_drops_km<P: VerticalProfile>(profile: &P, lower_km: f64, upper_km: f64) -> Vec<f64> {
        let at_1 = state_at(profile, lower_km).unwrap();
        let rise = |h: f64| {
            let at = state_at(profile, h).unwrap();
            (at.refractivity - at_1.refractivity) * 1e-6 * (EARTH_RADIUS_KM + h)
                + at_1.refractive_index * (h - lower_km)
        };
        let heights: Vec<f64> = (0..=(upper_km * 1e3) as u32)
            .map(|m| f64::from(m) * 1e-3)
            .collect();
        let mut drops = Vec::new();
        for w in heights.windows(3) {
            if !(rise(w[1]) < rise(w[0]) && rise(w[1]) <= rise(w[2])) {
                continue;
            }
            let (mut low, mut high) = (w[0], w[2]);
            for _ in 0..200 {
                let a = low + (high - low) * 0.381_966;
                let b = high - (high - low) * 0.381_966;
                if !(a > low && b < high && a < b) {
                    break;
                }
                if rise(a) <= rise(b) {
                    high = b;
                } else {
                    low = a;
                }
            }
            drops.push(-rise(0.5 * (low + high)));
        }
        drops
    }

    /// For each range (km) between the endpoints at `lower_km` and
    /// `upper_km` of `profile`: `between`'s solver returns the highest of the
    /// joining rays that the brute force finds, to the angle that 2 mm
    /// subtends over the range, and no ray the brute force finds lies higher;
    /// and the first bracket (`first_bracket`) returns `None` or a lower ray.
    /// Returns, for each range, the rays the brute force found, highest
    /// first, and the first bracket's answer.  The brute force takes
    /// `anchors_km` (see `joining_rays`).
    fn assert_the_highest_ray<P: VerticalProfile>(
        profile: &P,
        lower_km: f64,
        upper_km: f64,
        ranges_km: &[f64],
        anchors_km: &[f64],
    ) -> Vec<(Vec<f64>, Option<f64>)> {
        let mut found = Vec::new();
        for &range_km in ranges_km {
            let what = format!("{lower_km}–{upper_km} km over {range_km} km");
            let (got, rays) = the_highest_ray(profile, lower_km, upper_km, range_km, anchors_km);
            let psi = chord_central_angle(lower_km, upper_km, range_km).unwrap();
            let pair = EndpointPair::new(profile, lower_km, upper_km).unwrap();
            let tolerance_deg = (2.0 * ONE_MM_KM / range_km).to_degrees();
            let first = first_bracket(&pair, psi);
            assert!(
                first.is_none_or(|e| e < got - tolerance_deg),
                "{what}: {first:?} against {got}°"
            );
            found.push((rays, first));
        }
        found
    }

    /// `between`'s solver over `range_km` between the endpoints at
    /// `lower_km` and `upper_km` of `profile`, asserted to return the
    /// highest of the joining rays that the brute force (`joining_rays`,
    /// with `anchors_km`) finds, to the angle that 2 mm subtends over the
    /// range: its answer and the brute force's rays, highest first.
    fn the_highest_ray<P: VerticalProfile>(
        profile: &P,
        lower_km: f64,
        upper_km: f64,
        range_km: f64,
        anchors_km: &[f64],
    ) -> (f64, Vec<f64>) {
        let what = format!("{lower_km}–{upper_km} km over {range_km} km");
        let psi = chord_central_angle(lower_km, upper_km, range_km).unwrap();
        let pair = EndpointPair::new(profile, lower_km, upper_km).unwrap();
        let got = pair
            .elevation_for(psi)
            .unwrap_or_else(|| panic!("{what}: no ray"));
        let rays = joining_rays(&pair, profile, psi, 3_000, anchors_km);
        let tolerance_deg = (2.0 * ONE_MM_KM / range_km).to_degrees();
        assert!(!rays.is_empty(), "{what}: the brute force found no ray");
        assert_abs_diff_eq!(got, rays[0], epsilon = tolerance_deg);
        (got, rays)
    }

    /// The rays in `found` (from `assert_the_highest_ray`) that the first
    /// bracket returned, counted from the highest (0) down: `None` where it
    /// returned `None`.  Panics where it returned a ray the brute force did
    /// not find, to the angle that 2 mm subtends over `range_km`.
    fn first_bracket_rank(found: &(Vec<f64>, Option<f64>), range_km: f64) -> Option<usize> {
        let (rays, first) = found;
        let tolerance_deg = (2.0 * ONE_MM_KM / range_km).to_degrees();
        first.map(|e| {
            rays.iter()
                .position(|&ray| (ray - e).abs() <= tolerance_deg)
                .unwrap_or_else(|| panic!("{e}° is none of {rays:?}"))
        })
    }

    /// Through `Duct`, a surface duct whose n·r is least 80 m up, far below
    /// its value at the surface: the level link at 2 km over 300 and 400 km,
    /// and the link from 0.5 to 3 km over 300 km, are joined by one ray each,
    /// which levels off just above the least n·r, and `between` returns it,
    /// while the first bracket, whose lowest ray levels off where n·r equals
    /// its surface value, gives `None`.
    ///
    /// **Why:** the dipping rays reach farther the closer they level off to
    /// the least n·r, not the surface: a search whose deepest ray was the one
    /// that grazes the surface took these ranges as beyond the radio horizon.
    #[test]
    fn a_surface_duct_is_searched_down_to_its_least_n_r() {
        for (lower_km, upper_km, ranges_km) in
            [(2.0, 2.0, &[300.0, 400.0][..]), (0.5, 3.0, &[300.0])]
        {
            let found = assert_the_highest_ray(&Duct, lower_km, upper_km, ranges_km, &[]);
            for (at, &range_km) in found.iter().zip(ranges_km) {
                assert_eq!(at.0.len(), 1, "{lower_km} km over {range_km} km");
                assert_eq!(at.1, None, "{lower_km} km over {range_km} km");
            }
        }
    }

    /// Through `ElevatedDuct`, from 1.9 km, just below its duct, to 5 km,
    /// where the climbs below about 0.54° and the dipping rays above about
    /// −0.54° are ducted under the duct's least n·r: over 380, 420 and
    /// 470 km no climb has an `f64` elevation within the tolerance, two
    /// dipping rays join the endpoints (a brute force with the least n·r as
    /// its anchor), and `between` returns the higher, which passes the duct
    /// just below the band of ducted rays, within 2 × 10⁻⁵° of its edge at
    /// 420 and 470 km (1.2 × 10⁻⁵° and 5 × 10⁻⁹°); the first bracket gives
    /// `None`.
    ///
    /// **Why:** near the edge of the ducted band the rays reach ever
    /// farther, so the highest ray lies next to rays with no path.  A search
    /// that stopped at a ducted trial ray, or bracketed only between the
    /// lowest ray and 0°, finds no ray; a scan that skipped the ducted rays
    /// without closing in on the band's edge finds only the lower one.
    #[test]
    fn a_duct_above_the_lower_endpoint_gives_the_ray_below_its_edge() {
        let ranges_km = [380.0, 420.0, 470.0];
        let anchors = trough_drops_km(&ElevatedDuct, 1.9, 5.0);
        let found = assert_the_highest_ray(&ElevatedDuct, 1.9, 5.0, &ranges_km, &anchors);
        for (at, range_km) in found.iter().zip(ranges_km) {
            assert_eq!(at.0.len(), 2, "{range_km} km");
            assert_eq!(at.1, None, "{range_km} km");
        }
        let edge = elevation_of_drop(
            &EndpointPair::new(&ElevatedDuct, 1.9, 5.0).unwrap(),
            anchors[0],
        );
        for at in &found[1..] {
            assert!(at.0[0] < edge && at.0[0] > edge - 2e-5, "{:?}", at.0);
        }
    }

    /// Through `ElevatedDuct`, between two endpoints at 3 km, above its
    /// duct: over 380, 396 and 420 km two dipping rays join the endpoints
    /// (a brute force with the duct's least n·r as its anchor), the higher
    /// passing the least n·r closer to level, and `between` returns it where
    /// the first bracket returns the lower; over 500 km one ray does, within
    /// 2 × 10⁻⁵° beyond the ray whose invariant is that least n·r, and the
    /// first bracket gives `None`.
    ///
    /// **Why:** the rays that pass just below the least n·r of a trapping
    /// layer reach ever farther, so ψ(φ) grows without bound there, between
    /// two trial elevations of the scan, and falls on the side below.  A
    /// scan that tried only its even steps sees ψ − ψ* keep its sign across
    /// the peak and returns the lower ray, or `None`; the scan closes in on
    /// the ray whose invariant is the least n·r from both sides.
    #[test]
    fn a_duct_below_the_lower_endpoint_gives_the_ray_past_its_top() {
        let ranges_km = [380.0, 396.0, 420.0, 500.0];
        let anchors = trough_drops_km(&ElevatedDuct, 3.0, 3.0);
        let found = assert_the_highest_ray(&ElevatedDuct, 3.0, 3.0, &ranges_km, &anchors);
        let pole = elevation_of_drop(
            &EndpointPair::new(&ElevatedDuct, 3.0, 3.0).unwrap(),
            anchors[0],
        );
        assert!(found[3].0[0] < pole && found[3].0[0] > pole - 2e-5);
        for (at, range_km) in found.iter().zip(ranges_km).take(3) {
            assert_eq!(at.0.len(), 2, "{range_km} km");
            assert_eq!(first_bracket_rank(at, range_km), Some(1), "{range_km} km");
        }
        assert_eq!(found[3].0.len(), 1);
        assert_eq!(found[3].1, None);
    }

    /// The largest departure (km) of `fars` from their least-squares
    /// parabola in `drops`: how far the far end of neighbouring rays strays
    /// from a smooth curve in their invariant.
    fn parabola_departure_km(drops: &[f64], fars: &[f64]) -> f64 {
        let middle = drops.len() / 2;
        let (k0, f0) = (drops[middle], fars[middle]);
        let scale = drops[drops.len() - 1] - drops[0];
        let xs: Vec<f64> = drops.iter().map(|k| (k - k0) / scale).collect();
        let mut normal = [[0.0; 4]; 3];
        for (&x, &f) in xs.iter().zip(fars) {
            let p = [1.0, x, x * x];
            for i in 0..3 {
                for j in 0..3 {
                    normal[i][j] += p[i] * p[j];
                }
                normal[i][3] += p[i] * (f - f0);
            }
        }
        for i in 0..3 {
            let pivot = normal[i];
            for row in normal.iter_mut().skip(i + 1) {
                let factor = row[i] / pivot[i];
                for (value, above) in row.iter_mut().zip(pivot).skip(i) {
                    *value -= factor * above;
                }
            }
        }
        let mut fit = [0.0; 3];
        for i in (0..3).rev() {
            let known: f64 = (i + 1..3).map(|c| normal[i][c] * fit[c]).sum();
            fit[i] = (normal[i][3] - known) / normal[i][i];
        }
        xs.iter()
            .zip(fars)
            .map(|(&x, &f)| (f - f0 - (fit[0] + fit[1] * x + fit[2] * x * x)).abs())
            .fold(0.0, f64::max)
    }

    /// The invariant drops (km) and far ends (km, along the sphere through
    /// the upper endpoint) of the `f64` elevations `middle` ± `half` units in
    /// the last place from `pair`'s lower endpoint.
    fn far_ends<P: VerticalProfile>(
        pair: &EndpointPair<'_, P>,
        middle: f64,
        half: i64,
    ) -> (Vec<f64>, Vec<f64>) {
        let r_km = pair.r_upper_km;
        (-half..=half)
            .map(|j| {
                let elevation = super::integral::nudged(middle, j);
                let (sin_phi, cos_phi) = sin_cos_deg(elevation);
                let k_km = integral::k_of(pair.column.lower.nr_km, sin_phi, cos_phi);
                let psi = pair
                    .central_angle(elevation)
                    .unwrap_or_else(|| panic!("{elevation}° has no path"));
                (k_km, psi * r_km)
            })
            .unzip()
    }

    /// Asserts that `got` and `ray` (degrees) are one ray to the solver's
    /// tolerance for the central angle `psi_rad`: equal, or every `f64`
    /// elevation from `got` to `ray` (at most 10 000 of them) ends within
    /// 1 mm of the far endpoint.
    fn assert_one_ray<P: VerticalProfile>(
        pair: &EndpointPair<'_, P>,
        got: f64,
        ray: f64,
        psi_rad: f64,
    ) {
        let (low, high) = (got.min(ray), got.max(ray));
        let mut at = low;
        for _ in 0..10_000 {
            let miss_km = pair
                .central_angle(at)
                .map(|psi| (psi - psi_rad).abs() * pair.r_upper_km);
            assert!(
                miss_km.is_some_and(|m| m <= ONE_MM_KM),
                "{at}° between {got}° and {ray}° misses by {miss_km:?} km"
            );
            if at == high {
                return;
            }
            // Negative elevations step up by going down in their bits.
            at = f64::from_bits(if at < 0.0 {
                at.to_bits() - 1
            } else if at == 0.0 {
                1
            } else {
                at.to_bits() + 1
            });
        }
        panic!("{got}° and {ray}° lie more than 10 000 units apart");
    }

    /// The rays that pass the least n·r of a trapping layer nearly level,
    /// through `GradientLayer` with 2 g/m³ over about 20 m at 1 km, level at
    /// 1 050 m, whose n·r is least about 20 m above the layer's centre: the
    /// rays whose invariant lies 10⁻³ to 10⁻⁶ km below that least value
    /// (reaching 212 to 474 km) and 10⁻⁷ and 10⁻⁶ km above it (turning just
    /// above it, reaching 238 and 194 km).  Over 33 neighbouring `f64`
    /// elevations about each, the far end departs from a parabola in the
    /// invariant by at most 1 µm.
    ///
    /// **Why:** near the least n·r the integrand 1/√G has a sharp peak, a
    /// few metres wide for these rays, and G there is small next to the
    /// rounding of the profile's refractivities, some 10⁻¹⁵ km in n·r.  An
    /// integral that reads G at each node from those refractivities, with
    /// no change of variable about the least value, moves the far end by up
    /// to 0.85 mm between neighbouring elevations here, in no fixed
    /// direction (this crate's measurement at 10⁻⁷ km of G); a fit of n·r
    /// about the least value that is off, as with wrong end weights in its
    /// sums, makes it jitter too.
    #[test]
    fn the_rays_past_a_trapping_layer_move_smoothly() {
        let layer = GradientLayer {
            extra_g_m3: 2.0,
            centre_km: 1.0,
            width_km: 0.02,
        };
        let h_km = 1.05;
        let pair = EndpointPair::new(&layer, h_km, h_km).unwrap();
        let least_km = trough_drops_km(&layer, h_km, h_km)[0];
        for past_km in [1e-3, 1e-4, 1e-5, 1e-6, -1e-7, -1e-6] {
            let middle = elevation_of_drop(&pair, least_km + past_km);
            let (drops, fars) = far_ends(&pair, middle, 16);
            let departure_km = parabola_departure_km(&drops, &fars);
            assert!(departure_km <= 1e-9, "{past_km:e}: {departure_km:e} km");
        }
    }

    /// A finer composite rule with the standard 8 nodes: panels of 93.75 m,
    /// a 64th of the standard 6 km, and panels in the variable of a trough's
    /// zone (see `integral::Trough`) as much finer.  With 8 nodes, fewer than
    /// `FINE`'s 16, its lowest node keeps farther from a turning point at the
    /// start of a panel, within whose first millimetre the legs take the
    /// profile from the turning point's near forms, a parabola whose
    /// curvature comes from differences over 2 m: through a layer only metres
    /// thick those forms move a node there, and a finer rule's far end with
    /// it.
    const FINER_8: Quadrature = Quadrature {
        panel_km: 0.093_75,
        half_rule: &GAUSS_LEGENDRE_8,
        breakpoints: true,
    };

    /// Through the test profiles with a trough (the layers of 2 and 3 g/m³
    /// at 1 km, level at 1 050 m, and that of 2 g/m³ from 1 050 to 1 300 m,
    /// dipping and climbing; the elevated duct, level at 2.1 and 3 km and
    /// from 1.9 to 2.5 km, dipping and climbing; the surface duct, level at
    /// 100 m and from the surface to 10 km, climbing), the rays whose
    /// invariant lies 10⁻³ to 10⁻⁵ km below the least n·r, passing it
    /// nearly level, and 10⁻³ to 10⁻⁵ km above it, turning just above it
    /// (or, climbing, at the opposite elevations): against `FINER_8` their
    /// far end agrees to 0.01 mm (this crate measured 5.2 × 10⁻⁴ mm and
    /// less) and the attenuation at 22.235 GHz to 10⁻⁸ of its value
    /// (measured: 5.9 × 10⁻¹⁰).  The far end is left out 10⁻³ km above the
    /// least value, where the finer rule's first panel is short enough to
    /// put a node within a millimetre of the turning point (see `FINER_8`).
    ///
    /// **Why:** the legs cross a trough's zone on panels of its change of
    /// variable, which must resolve the profile's own structure there as
    /// well as the peak of 1/sin φ at the least value.  An integral that
    /// leaves out the splits of the panels under the zone puts the far end
    /// 0.7 m off through the elevated duct, and panels four times as wide
    /// in that variable put it up to 0.04 mm off (this crate's
    /// measurements).  Outside the zone the trough's flank is a bend (see
    /// `integral::Bend`): without the panel ends graded about it, the rays
    /// from 1 050 to 1 300 m through the layer of 2 g/m³ are 0.025 mm off.
    #[test]
    fn the_rays_through_a_trough_agree_with_a_finer_rule() {
        fn agree<P: VerticalProfile>(
            profile: &P,
            lower_km: f64,
            upper_km: f64,
            signs: &[f64],
            far_km: f64,
        ) {
            let pair = EndpointPair::new(profile, lower_km, upper_km).unwrap();
            let finer = Column::new(profile, FINER_8, lower_km, upper_km).unwrap();
            let pole_km = trough_drops_km(profile, lower_km, upper_km)[0];
            for g_km in [1e-3, 1e-4, 1e-5, -1e-3, -1e-4, -1e-5] {
                let dip = elevation_of_drop(&pair, pole_km + g_km);
                for &sign in signs {
                    let elevation = sign * dip;
                    let what = format!("{lower_km}–{upper_km} km at {elevation}°");
                    let ours = pair.column.totals(elevation, &mut line_sums(22.235));
                    let theirs = finer.totals(elevation, &mut line_sums(22.235));
                    assert_eq!(ours.is_some(), theirs.is_some(), "{what}");
                    let (Some(ours), Some(theirs)) = (ours, theirs) else {
                        continue;
                    };
                    if g_km != -1e-3 {
                        assert_abs_diff_eq!(
                            ours.central_angle_rad * pair.r_upper_km,
                            theirs.central_angle_rad * pair.r_upper_km,
                            epsilon = far_km
                        );
                    }
                    assert_relative_eq!(
                        ours.attenuation_db,
                        theirs.attenuation_db,
                        max_relative = 1e-8
                    );
                }
            }
        }
        let layer = |extra_g_m3: f64| GradientLayer {
            extra_g_m3,
            centre_km: 1.0,
            width_km: 0.02,
        };
        agree(&layer(2.0), 1.05, 1.05, &[1.0], 1e-8);
        agree(&layer(2.0), 1.05, 1.3, &[1.0, -1.0], 1e-8);
        agree(&layer(3.0), 1.05, 1.05, &[1.0], 1e-8);
        agree(&ElevatedDuct, 2.1, 2.1, &[1.0], 1e-8);
        agree(&ElevatedDuct, 3.0, 3.0, &[1.0], 1e-8);
        agree(&ElevatedDuct, 1.9, 2.5, &[1.0, -1.0], 1e-8);
        agree(&Duct, 0.1, 0.1, &[1.0], 1e-8);
        agree(&Duct, 0.0, 10.0, &[-1.0], 1e-8);
    }

    /// Steep rays through the test profiles with a trough: from the surface
    /// to 10 km through the surface duct, and from 1.9 and 3 km to 5 km
    /// through the elevated duct, at 5° and 30°, `slant_path` agrees with
    /// the printed layer sum (`slant_path_layer_sum`) to 5 × 10⁻⁴ of the
    /// attenuation at 22.235 GHz and of the excess path length (this crate
    /// measured up to 1.3 × 10⁻⁴, the layer sum's own error across the
    /// layer); and at 5°, 30° and 90° from the surface to 10 km through the
    /// surface duct and from 1 to 3 km through the elevated duct, the
    /// integral agrees with one on panels of 20 m with 16 nodes to 10⁻⁸ of
    /// both (this crate measured 1.8 × 10⁻⁹ and less) and to 10⁻¹³ rad in
    /// the central angle.
    ///
    /// **Why:** a steep ray crosses a trough's zone far from level, and the
    /// zone's panels in its change of variable must then still end at the
    /// column's own panel edges: without those, one panel of 8 nodes spans
    /// kilometres, and the attenuation through the surface duct comes out
    /// 10⁻⁵ low; without the splits inside the zone, where the layer lies,
    /// the attenuation from 1 to 3 km through the elevated duct comes out
    /// 3 × 10⁻⁵ low (this crate's measurements).  The layer sum, which knows
    /// nothing of troughs, also catches sums over the zone that are off by
    /// a fixed share, which a finer rule, sharing the zone's code, would
    /// repeat.
    #[test]
    fn steep_rays_through_a_trough_agree_with_the_layer_sum_and_a_finer_rule() {
        fn against_layer_sum<P: VerticalProfile>(profile: P, lower_m: f64, upper_m: f64) {
            let atmosphere = LayeredAtmosphere::new(profile);
            for elevation in [5.0, 30.0] {
                let what = format!("{lower_m}–{upper_m} m at {elevation}°");
                let ours = atmosphere
                    .slant_path(freq(22.235), lower_m, upper_m, elevation)
                    .unwrap();
                let sum = atmosphere
                    .slant_path_layer_sum(freq(22.235), lower_m, upper_m, elevation)
                    .unwrap();
                let off = ours.attenuation.value() / sum.attenuation.value() - 1.0;
                assert!(off.abs() <= 5e-4, "{what}: {off:e}");
                let off = ours.excess_path_length_m / sum.excess_path_length_m - 1.0;
                assert!(off.abs() <= 5e-4, "{what}: {off:e}");
            }
        }
        against_layer_sum(Duct, 0.0, 10e3);
        against_layer_sum(ElevatedDuct, 1.9e3, 5e3);
        against_layer_sum(ElevatedDuct, 3e3, 5e3);

        fn against_finer<P: VerticalProfile>(profile: &P, lower_km: f64, upper_km: f64) {
            let finer_rule = Quadrature {
                panel_km: 0.02,
                half_rule: &GAUSS_LEGENDRE_16,
                breakpoints: true,
            };
            let ours = Column::new(profile, Quadrature::STANDARD, lower_km, upper_km).unwrap();
            let finer = Column::new(profile, finer_rule, lower_km, upper_km).unwrap();
            for elevation in [5.0, 30.0, 90.0] {
                let a = ours.totals(elevation, &mut line_sums(22.235)).unwrap();
                let b = finer.totals(elevation, &mut line_sums(22.235)).unwrap();
                assert_relative_eq!(a.attenuation_db, b.attenuation_db, max_relative = 1e-8);
                assert_relative_eq!(
                    a.excess_path_length_km,
                    b.excess_path_length_km,
                    max_relative = 1e-8
                );
                assert_abs_diff_eq!(a.central_angle_rad, b.central_angle_rad, epsilon = 1e-13);
            }
        }
        against_finer(&Duct, 0.0, 10.0);
        against_finer(&ElevatedDuct, 1.0, 3.0);
    }

    /// Through the same trapping layer, level at 1 050 m, over 203, 219,
    /// 250 and 253.77 km: three rays join the endpoints each (a brute force
    /// with the layer's least n·r as its anchor), the highest one turning
    /// just above that least value, and `between` returns it where the first
    /// bracket returns the lowest.  And over the range that the ray turning
    /// 10⁻⁹ km of G above the least value reaches (about 325 km), `between`
    /// returns that ray, the highest a brute force finds, some 6 × 10⁻⁹° from
    /// the ray whose invariant is the least value.
    ///
    /// **Why:** the highest rays lie next to the ray whose invariant is the
    /// least value, where the far end moves fast with the elevation.  An
    /// integral that is biased or jitters there moves them: with a fixed
    /// 8-point rule through the layer, whose far end moves by millimetres
    /// between neighbouring elevations there, the scan returns a ray
    /// 1.5 × 10⁻⁴° below the highest at 253.77 km, and a fit of n·r about
    /// the least value that is off (wrong end weights in its sums, or a
    /// least value taken on the wrong side of its search) changes which ray
    /// is the highest at these ranges.  The last range needs the scan to
    /// close in on the ray whose invariant is the least value, a pole of ψ,
    /// step after step: a scan that stops after its first step toward it
    /// finds no ray there.
    #[test]
    fn a_trapping_layer_below_the_endpoints_gives_the_highest_ray() {
        let layer = GradientLayer {
            extra_g_m3: 2.0,
            centre_km: 1.0,
            width_km: 0.02,
        };
        let ranges_km = [203.0, 219.0, 250.0, 253.77];
        let anchors = trough_drops_km(&layer, 1.05, 1.05);
        let found = assert_the_highest_ray(&layer, 1.05, 1.05, &ranges_km, &anchors);
        for (at, range_km) in found.iter().zip(ranges_km) {
            assert_eq!(at.0.len(), 3, "{range_km} km");
            assert_eq!(first_bracket_rank(at, range_km), Some(2), "{range_km} km");
        }
        let pair = EndpointPair::new(&layer, 1.05, 1.05).unwrap();
        let pole = elevation_of_drop(&pair, anchors[0]);
        let ray = elevation_of_drop(&pair, anchors[0] - 1e-9);
        let range_km = chord_m(1.05e3, 1.05e3, pair.central_angle(ray).unwrap()) / 1e3;
        let (got, _) = the_highest_ray(&layer, 1.05, 1.05, range_km, &anchors);
        assert!(
            (got - pole).abs() <= 2.0 * (ray - pole).abs(),
            "{got}° against {pole}°"
        );
        if got < ray {
            let psi = chord_central_angle(1.05, 1.05, range_km).unwrap();
            assert_one_ray(&pair, got, ray, psi);
        }
    }

    /// Through `ElevatedDuct`, level at 2.5 and 2.1 km: over the ranges that
    /// the rays 10⁻⁹ and 10⁻¹¹ km of G above the duct's least n·r (turning
    /// just above it) and 10⁻⁹ km below it (passing just below it) reach,
    /// `between` returns that ray, or one above it that ends within 1 mm
    /// with every elevation between, as the highest a brute force with that
    /// least value as its anchor finds: next to the ray whose invariant is
    /// the least value, within 3 × 10⁻⁹°, where neighbouring `f64`
    /// elevations reach ranges millimetres to metres apart.
    ///
    /// **Why:** ψ grows without bound toward that ray from both sides, and
    /// between two trial rays of the scan it can pass ψ* twice.  A scan that
    /// does not close in on the pole from the trial ray beside it gives
    /// `None` or a lower ray here, and so does one whose last bracket stops
    /// a few units in the last place wide without trying each elevation in
    /// it: next to the pole only one `f64` elevation may end within the
    /// tolerance.  The ranges come from traced rays, so that no change of
    /// the integral's last digits leaves them without a ray.
    #[test]
    fn the_scan_closes_in_on_the_least_n_r_of_a_duct() {
        for height_km in [2.5, 2.1] {
            let anchors = trough_drops_km(&ElevatedDuct, height_km, height_km);
            let pair = EndpointPair::new(&ElevatedDuct, height_km, height_km).unwrap();
            let pole = elevation_of_drop(&pair, anchors[0]);
            for g_km in [-1e-9, -1e-11, 1e-9] {
                let ray = elevation_of_drop(&pair, anchors[0] + g_km);
                let psi = pair.central_angle(ray).unwrap();
                let range_km = chord_m(height_km * 1e3, height_km * 1e3, psi) / 1e3;
                let (got, _) =
                    the_highest_ray(&ElevatedDuct, height_km, height_km, range_km, &anchors);
                assert!(
                    (got - pole).abs() <= 2.0 * (ray - pole).abs(),
                    "{height_km} km, {g_km:e}: {got}° against {pole}°"
                );
                if got < ray {
                    let psi_star = chord_central_angle(height_km, height_km, range_km).unwrap();
                    assert_one_ray(&pair, got, ray, psi_star);
                }
            }
        }
    }

    /// Through `ElevatedDuct` from 1.9 km, below its duct, to 2.5 km, above
    /// it: the climbs below about 0.5403° turn under the duct's least n·r,
    /// and those just above it pass that least value nearly level and reach
    /// ever farther.  Over the ranges that the climbs 2⁴, 2¹² and 2²³ units
    /// in the last place above that edge reach, `between` returns that climb
    /// (or one that ends within 1 mm with every elevation between), within
    /// 10⁻⁹° of the edge.
    ///
    /// **Why:** the climbs' search brackets from the lowest climb, on the
    /// edge, where neighbouring `f64` elevations reach ranges millimetres to
    /// kilometres apart; a bracket that stops at a fixed resolution of the
    /// elevation, above that of `f64` there, finds no climb, and the dips it
    /// falls back to give `None`.  The ranges come from traced climbs, so
    /// that no change of the integral's last digits leaves them without a
    /// ray.
    #[test]
    fn a_climb_next_to_a_ducted_band_is_solved() {
        let pair = EndpointPair::new(&ElevatedDuct, 1.9, 2.5).unwrap();
        let (edge, _) = pair.lowest_climb().unwrap();
        for units in [1_u64 << 4, 1 << 12, 1 << 23] {
            let ray = f64::from_bits(edge.to_bits() + units);
            let range_km = chord_m(1.9e3, 2.5e3, pair.central_angle(ray).unwrap()) / 1e3;
            let psi = chord_central_angle(1.9, 2.5, range_km).unwrap();
            let got = EndpointPair::new(&ElevatedDuct, 1.9, 2.5)
                .unwrap()
                .elevation_for(psi)
                .unwrap_or_else(|| panic!("{range_km} km"));
            assert!(
                got >= edge && got < edge + 1e-9,
                "{range_km} km: {got}° against {edge}°"
            );
            assert_one_ray(&pair, got, ray, psi);
        }
    }

    /// Through `GradientLayer` with 2 g/m³ over about 20 m at 1 km, from
    /// 950 m, below the layer, to 1 200 m: n·r has a local minimum just
    /// above the lower endpoint's value, so the dips just below 0° pass it
    /// nearly level and reach farther the deeper they dip, until the dip
    /// itself costs more: ψ peaks just below 0°, above the scan's first even
    /// step.  Over 131.54 and 132.16 km a dipping ray within 0.012° of 0°
    /// joins the endpoints, and `between` returns it as the highest ray the
    /// brute force finds; the first bracket returns a ray near −0.3°.
    ///
    /// **Why:** from 0° to the first even step ψ − ψ* keeps its sign at both
    /// ends; a scan that does not search between them when a trough lies
    /// above the lower endpoint returns the ray near −0.3°.
    #[test]
    fn a_trough_above_the_lower_endpoint_is_searched_below_0_deg() {
        let layer = GradientLayer {
            extra_g_m3: 2.0,
            centre_km: 1.0,
            width_km: 0.02,
        };
        let ranges_km = [131.540_432_168_831_25, 132.156_220_377_154_74];
        let found = assert_the_highest_ray(&layer, 0.95, 1.2, &ranges_km, &[]);
        for (at, range_km) in found.iter().zip(ranges_km) {
            assert!(at.0[0] > -0.012, "{range_km} km: {:?}", at.0);
            assert!(at.1.is_some_and(|e| e < -0.29), "{range_km} km: {:?}", at.1);
        }
    }

    /// Through a layer of strong gradient at 1 km (`GradientLayer`,
    /// 2 g/m³ over about 30 m), not a duct: the refractivity falls there by
    /// more than 130 N-units/km but less than 157, so M = n·r still rises
    /// with height while its slope falls to about a tenth of 1.  Between two
    /// endpoints at 2 km over 310, 330 and 340 km three dipping rays join the
    /// endpoints, and `between` returns the highest, where the first bracket
    /// returns the lowest.
    ///
    /// **Why:** where M rises ever more slowly with height, the rays that
    /// level off in the layer reach farther than those just above and below
    /// it: ψ(φ) has a peak there and several rays share a range.  A search
    /// that took the root its one bracket converges on returns the lowest.
    #[test]
    fn a_strong_gradient_layer_gives_the_highest_of_three_rays() {
        let layer = GradientLayer {
            extra_g_m3: 2.0,
            centre_km: 1.0,
            width_km: 0.03,
        };
        let n = |h: f64| state_at(&layer, h).unwrap().refractivity;
        let gradient = (n(1.0 + 1e-4) - n(1.0 - 1e-4)) / 2e-4;
        assert!(
            (-157.0..-130.0).contains(&gradient),
            "{gradient} N-units/km"
        );
        let m = |h: f64| nr_km(&state_at(&layer, h).unwrap());
        let slope = |h: f64| (m(h + 1e-4) - m(h - 1e-4)) / 2e-4;
        assert!(slope(1.0) > 0.0 && slope(1.0) < 0.2 && slope(0.95) > slope(1.0));
        let ranges_km = [310.0, 330.0, 340.0];
        let found = assert_the_highest_ray(&layer, 2.0, 2.0, &ranges_km, &[]);
        for (at, range_km) in found.iter().zip(ranges_km) {
            assert_eq!(at.0.len(), 3, "{range_km} km");
            assert_eq!(first_bracket_rank(at, range_km), Some(2), "{range_km} km");
        }
    }

    /// A family of `GradientLayer` profiles at 1 km, 30 m wide, whose extra
    /// water vapour grows from 0 to 3 g/m³ in steps of 0.25, so that the
    /// refractivity gradient at the layer grows from about −38 to about
    /// −190 N-units/km, beyond the −157 of a duct: between two endpoints at
    /// 2 km over 320 km, `between` returns the highest ray the brute force
    /// finds at every step.  From one step to the next it moves by less than
    /// 0.05°, save once, where the brute force finds a new ray more than 0.1°
    /// above the previous highest, which it then follows; wherever the brute
    /// force finds more than one ray, the first bracket returns a lower one.
    ///
    /// **Why:** the rule follows one ray smoothly as the profile changes, and
    /// moves to another only where a new one appears above it (here the rays
    /// that level off in the layer come to reach the range) or the one it
    /// follows is lost.  A solver that returned whichever ray its bracket
    /// converged on stayed on the lowest ray, and one that took the highest
    /// ray only where it found several jumped between them.
    #[test]
    fn a_strengthening_layer_moves_the_highest_ray_smoothly() {
        let range_km = 320.0;
        let psi = chord_central_angle(2.0, 2.0, range_km).unwrap();
        let tolerance_deg = (2.0 * ONE_MM_KM / range_km).to_degrees();
        let mut previous: Option<(f64, f64)> = None;
        let mut switches = 0;
        for step in 0..=12 {
            let layer = GradientLayer {
                extra_g_m3: 0.25 * f64::from(step),
                centre_km: 1.0,
                width_km: 0.03,
            };
            let pair = EndpointPair::new(&layer, 2.0, 2.0).unwrap();
            let got = pair.elevation_for(psi).unwrap();
            let rays = joining_rays(&pair, &layer, psi, 3_000, &[]);
            let what = format!("{step}: {got}° against {rays:?}");
            assert_abs_diff_eq!(got, rays[0], epsilon = tolerance_deg);
            if rays.len() > 1 {
                let first = first_bracket(&pair, psi).unwrap();
                assert!(first < got - tolerance_deg, "{what}: {first}°");
            }
            if let Some((before, highest_before)) = previous {
                if (rays[0] - highest_before).abs() > 0.1 {
                    assert!(rays[0] > highest_before, "{what}");
                    switches += 1;
                } else {
                    assert!((got - before).abs() < 0.05, "{what}");
                }
            }
            previous = Some((got, rays[0]));
        }
        assert_eq!(switches, 1);
    }

    /// The invariant drops K = M_1 − c (km), from `lower_km` in `profile`, of
    /// the rays that level off at each listed breakpoint at or below it, on
    /// it and 4 units in the last place either side: anchors for
    /// `joining_rays` next to the steps of a profile.
    fn side_anchors<P: VerticalProfile>(profile: &P, lower_km: f64) -> Vec<f64> {
        let m_1 = nr_km(&state_at(profile, lower_km).unwrap());
        profile
            .breakpoints_km()
            .into_iter()
            .filter(|&b| b > 0.0 && b <= lower_km)
            .flat_map(|b| [-4, 0, 4].map(|ulps| super::integral::nudged(b, ulps)))
            .map(|h| m_1 - nr_km(&state_at(profile, h).unwrap()))
            .collect()
    }

    /// Next to a step up of n·r, the rays that dip through the step and
    /// level off below it join endpoints for which the first bracket gives
    /// `None`.  At 45° in winter, where n·r steps up with height by about 2 m
    /// at 10 km: level links 1 mm above it over 1, 2, 5 and 9 km, and 1 m
    /// above it over 8, 10 and 11 km.  In the global profile, between two
    /// endpoints at 12 km, the ranges near the ray that grazes the 4.6 mm
    /// step at 11.019 km where the first bracket meets a ray with no grazing
    /// height (232.253 437, 233.038 276, 233.199 084 and 233.236 286 km).  At
    /// each, `between` returns the highest ray a brute force finds (with
    /// trial rays about the ones that level off on each side of the
    /// breakpoints), in at most 100 traces, and the first bracket returns
    /// `None`.
    ///
    /// **Why:** a search that gives up at the first trial ray that cannot
    /// level off, as one bracket does, or that never tries the rays that pass
    /// the step, leaves these links without a ray, although rays of the
    /// method join them.  A scan that searched about every trial ray that
    /// stands out from one of its neighbours, not from both, still finds them
    /// but traces far more than 100 rays.
    #[test]
    fn the_rays_through_a_step_up_join_the_endpoints_beside_it() {
        use crate::p835::Season;
        let winter = ReferenceAtmosphere::seasonal(45.0, Season::Winter).unwrap();
        let cases: [(&ReferenceAtmosphere, f64, &[f64]); 3] = [
            (&winter, 10.000_001, &[1.0, 2.0, 5.0, 9.0]),
            (&winter, 10.001, &[8.0, 10.0, 11.0]),
            (
                &ReferenceAtmosphere::global(),
                12.0,
                &[232.253_437, 233.038_276, 233.199_084, 233.236_286],
            ),
        ];
        for (profile, height_km, ranges_km) in cases {
            let anchors_km = side_anchors(profile, height_km);
            for &range_km in ranges_km {
                let what = format!("{height_km} km over {range_km} km");
                let psi = chord_central_angle(height_km, height_km, range_km).unwrap();
                let pair = EndpointPair::new(profile, height_km, height_km).unwrap();
                let got = pair.elevation_for(psi).unwrap_or_else(|| panic!("{what}"));
                assert!(
                    pair.traces.get() <= 100,
                    "{what}: {} traces",
                    pair.traces.get()
                );
                let rays = joining_rays(&pair, profile, psi, 3_000, &anchors_km);
                let tolerance_deg = (2.0 * ONE_MM_KM / range_km).to_degrees();
                assert_abs_diff_eq!(got, rays[0], epsilon = tolerance_deg);
                assert_eq!(first_bracket(&pair, psi), None, "{what}");
            }
        }
    }

    /// Next to a step down of n·r, a jump of ψ that no ray spans: between two
    /// endpoints at 16 km at 45° in summer, where n·r falls by about 0.24 m
    /// going up through 15 km, the ranges 231.4, 231.8 and 232.1 km give
    /// `None`, and a brute force (with trial rays about the ones that level
    /// off on each side of 15 km) finds no ray that reaches them.
    ///
    /// **Why:** the rule never turns a range that no ray reaches into a
    /// `Some`: a scan that took the nearest ray, or its last trial, across
    /// the jump would return one here.
    #[test]
    fn a_step_down_leaves_ranges_no_ray_reaches() {
        let summer = ReferenceAtmosphere::seasonal(45.0, crate::p835::Season::Summer).unwrap();
        let anchors_km = side_anchors(&summer, 16.0);
        for range_km in [231.4, 231.8, 232.1] {
            let psi = chord_central_angle(16.0, 16.0, range_km).unwrap();
            let pair = EndpointPair::new(&summer, 16.0, 16.0).unwrap();
            assert_eq!(pair.elevation_for(psi), None, "{range_km} km");
            let rays = joining_rays(&pair, &summer, psi, 3_000, &anchors_km);
            assert!(rays.is_empty(), "{range_km} km: {rays:?}");
        }
    }

    /// Just past the jump of ψ next to a step down of n·r, ψ falls back
    /// below ψ* before it rises again, so two dipping rays join the
    /// endpoints: between two endpoints at 16 km at 45° in summer (n·r falls
    /// by 0.24 m going up through 15 km) over 232.3 and 234 km, `between`
    /// returns the higher, about −0.9924° and −0.9920°, which the brute force
    /// finds too, where the first bracket returns the lower; and between two
    /// endpoints at 10.001 km at 60° in winter (a step down of 0.12 m at
    /// 10 km) over 9.2 km, where the first bracket gives `None`, it returns
    /// the higher of the two rays the brute force finds.
    ///
    /// **Why:** the ray just past the jump reaches far beyond ψ*, and the
    /// next trial ray below it can reach beyond ψ* too, with the dip of ψ
    /// between them unseen.  A scan that searched only below the marks of a
    /// trapping layer, and not below the one just past the jump, returns the
    /// lower ray there, or `None`.
    #[test]
    fn the_rays_past_the_jump_of_a_step_down_join_the_endpoints() {
        use crate::p835::Season;
        let summer = ReferenceAtmosphere::seasonal(45.0, Season::Summer).unwrap();
        let winter = ReferenceAtmosphere::seasonal(60.0, Season::Winter).unwrap();
        let cases: [(&ReferenceAtmosphere, f64, f64, Option<usize>); 3] = [
            (&summer, 16.0, 232.3, Some(1)),
            (&summer, 16.0, 234.0, Some(1)),
            (&winter, 10.001, 9.2, None),
        ];
        for (profile, height_km, range_km, first_rank) in cases {
            let what = format!("{height_km} km over {range_km} km");
            let psi = chord_central_angle(height_km, height_km, range_km).unwrap();
            let pair = EndpointPair::new(profile, height_km, height_km).unwrap();
            let got = pair.elevation_for(psi).unwrap_or_else(|| panic!("{what}"));
            let rays = joining_rays(
                &pair,
                profile,
                psi,
                3_000,
                &side_anchors(profile, height_km),
            );
            assert_eq!(rays.len(), 2, "{what}: {rays:?}");
            let tolerance_deg = (2.0 * ONE_MM_KM / range_km).to_degrees();
            assert_abs_diff_eq!(got, rays[0], epsilon = tolerance_deg);
            let found = (rays, first_bracket(&pair, psi));
            assert_eq!(first_bracket_rank(&found, range_km), first_rank, "{what}");
        }
    }

    /// Past the jump of ψ next to a step down of n·r below the lower
    /// endpoint, the rays reach the farther the nearer they pass level to
    /// the breakpoint's side above, as the square root of G there.  At 0° in
    /// summer from 100 m and 1 km above the 15 km step down, and at 45° in
    /// summer from 100 m above the 47 km one, level links, 0.5 GHz: the first
    /// ray past the jump reaches farther than the scan's trial ray past it
    /// (`JUMP_ROUNDING` units of round-off beyond the jump), by 10.8, 34.6
    /// and 10.8 mm (this crate's measurement; more than 5 mm here).  Over the
    /// range halfway between the two, and over the ranges 1.5 and 3 mm short
    /// of the first ray's reach, `between` returns a ray between them; every
    /// ray that levels off above the step (from 0° down to the jump, 2 000
    /// of them even in K) falls short of the range halfway by more than
    /// 1 mm.
    ///
    /// **Why:** the scan does not search across the jump, and where its
    /// trial ray past it falls short of ψ* the ray it needs lies between the
    /// jump and that trial ray.  A scan without the first ray past the jump
    /// returns a ray that dips deeper, on the far side of the peak of ψ
    /// there (−0.3159° against −0.3145° at 0°, 100 m above).  Next to the
    /// first ray past the jump the far end moves by up to tenths of a
    /// millimetre from one `f64` elevation to the next, and a search of the
    /// pair it forms with the trial ray that stops at a fixed resolution of
    /// the elevation finds no ray within 1 mm there: the scan then returns a
    /// deeper ray too.
    #[test]
    fn the_first_ray_past_the_jump_of_a_step_down_is_tried() {
        use crate::p835::Season;
        let summer_0 = ReferenceAtmosphere::seasonal(0.0, Season::Summer).unwrap();
        let summer_45 = ReferenceAtmosphere::seasonal(45.0, Season::Summer).unwrap();
        for (profile, b_km, above_km) in [
            (&summer_0, 15.0, 0.1),
            (&summer_0, 15.0, 1.0),
            (&summer_45, 47.0, 0.1),
        ] {
            let lower_km = b_km + above_km;
            let pair = EndpointPair::new(profile, lower_km, lower_km).unwrap();
            let marks = pair.column.dip_marks().unwrap();
            let &(from_km, _) = marks.jumps.iter().find(|j| j.1 == b_km).unwrap();
            let jump_km = marks.gaps.iter().find(|g| g.0 == from_km).unwrap().1;
            let (upper, trial) = (
                elevation_of_drop(&pair, from_km),
                elevation_of_drop(&pair, jump_km),
            );
            let edge = pair.first_past_jump(b_km, upper, trial).unwrap();
            let reach_m = |elevation: f64| {
                chord_m(
                    lower_km * 1e3,
                    lower_km * 1e3,
                    pair.central_angle(elevation).unwrap(),
                )
            };
            let (edge_m, trial_m) = (reach_m(edge), reach_m(trial));
            assert!(
                edge_m - trial_m > 5e-3,
                "{b_km} km: {edge_m} m, {trial_m} m"
            );
            let range_m = 0.5 * (edge_m + trial_m);
            for over_m in [range_m, edge_m - 1.5e-3, edge_m - 3e-3] {
                let got = LayeredAtmosphere::new(*profile)
                    .between(freq(0.5), lower_km * 1e3, lower_km * 1e3, over_m)
                    .unwrap()
                    .apparent_elevation_deg;
                assert!(
                    got <= edge && got > trial,
                    "{b_km} km over {over_m} m: {got}° against {edge}° and {trial}°"
                );
            }
            for j in 0..2_000 {
                let k_km = from_km * 0.999 * f64::from(j) / 2_000.0;
                let elevation = elevation_of_drop(&pair, k_km);
                if let Some(psi) = pair.central_angle(elevation) {
                    let far_m = chord_m(lower_km * 1e3, lower_km * 1e3, psi);
                    assert!(far_m < range_m - 1e-3, "{b_km} km: {elevation}°");
                }
            }
        }
    }

    /// The rays just past the jump of ψ next to the 2.0 and 3.6 mm steps
    /// down of n·r at 47 km (at 52.5° and 45° in summer), which turn some
    /// 2 to 4 mm below the breakpoint: from 1 m above, level links, the
    /// first ray past the jump and the 300 `f64` elevations below it all have
    /// a path, and the far end falls with the elevation without a step back
    /// beyond 1 nm.
    ///
    /// **Why:** their grazing height, an `f64`, misses the ray's invariant
    /// by up to half a unit in the last place of the height times the slope
    /// of n·r, about 3 × 10⁻¹⁵ km, while G at the breakpoint's side above is
    /// smaller than that for the first rays past the jump.  A duct check
    /// that reads G there from the grazing height finds G ≤ 0 for hundreds
    /// of these rays and gives them no path (this crate's measurement); the
    /// legs read it in the lower endpoint's frame, from the ray's own
    /// invariant.
    #[test]
    fn the_rays_past_the_jump_at_47_km_have_a_path() {
        use crate::p835::Season;
        for latitude in [52.5, 45.0] {
            let profile = ReferenceAtmosphere::seasonal(latitude, Season::Summer).unwrap();
            let lower_km = 47.001;
            let pair = EndpointPair::new(&profile, lower_km, lower_km).unwrap();
            let marks = pair.column.dip_marks().unwrap();
            let &(from_km, _) = marks.jumps.iter().find(|j| j.1 == 47.0).unwrap();
            let jump_km = marks.gaps.iter().find(|g| g.0 == from_km).unwrap().1;
            let edge = pair
                .first_past_jump(
                    47.0,
                    elevation_of_drop(&pair, from_km),
                    elevation_of_drop(&pair, jump_km),
                )
                .unwrap();
            let mut last_km = f64::INFINITY;
            for j in 0..=300 {
                let elevation = super::integral::nudged(edge, j);
                let psi = pair
                    .central_angle(elevation)
                    .unwrap_or_else(|| panic!("{latitude}°: {elevation}° has no path"));
                let far_km = psi * (EARTH_RADIUS_KM + lower_km);
                assert!(far_km <= last_km + 1e-12, "{latitude}°: {elevation}°");
                last_km = far_km;
            }
        }
    }

    /// Just below the scan's trial ray past the jump of ψ next to a step
    /// down (`JUMP_ROUNDING` units of round-off beyond the jump), from 1 km
    /// above the 15 km step down at 0° and 30° in summer and the 47 km one
    /// at 45° in summer, level links, 0.5 GHz: over the range 1.01 mm short
    /// of that ray's reach, which it passes by just more than the solver's
    /// 1 mm, `between` returns the highest ray below it that ends within
    /// 1 mm (3 to 4 units in the last place below it), or one that ends
    /// within 1 mm with every elevation between the two.
    ///
    /// **Why:** from that far above the step the rays past the jump reach
    /// the farther the nearer they pass level to the breakpoint, and next to
    /// the trial ray the far end moves by some tenths of a millimetre from
    /// one `f64` elevation to the next (this crate's measurement), so that
    /// only a few elevations end within 1 mm.  Brent's method between the
    /// trial ray and the next trial ray below, stopped at a fixed resolution
    /// of the elevation above that of `f64` there, finds none of them, and
    /// the scan goes on to a ray that dips deeper (0.011° deeper at 30°).
    #[test]
    fn the_rays_just_below_the_trial_ray_past_a_jump_are_searched() {
        use crate::p835::Season;
        for (latitude, b_km) in [(0.0, 15.0), (30.0, 15.0), (45.0, 47.0)] {
            let profile = ReferenceAtmosphere::seasonal(latitude, Season::Summer).unwrap();
            let lower_km = b_km + 1.0;
            let pair = EndpointPair::new(&profile, lower_km, lower_km).unwrap();
            let marks = pair.column.dip_marks().unwrap();
            let &(from_km, _) = marks.jumps.iter().find(|j| j.1 == b_km).unwrap();
            let jump_km = marks.gaps.iter().find(|g| g.0 == from_km).unwrap().1;
            let trial = elevation_of_drop(&pair, jump_km);
            let psi = pair.central_angle(trial).unwrap() - 1.01 * ONE_MM_KM / pair.r_upper_km;
            let range_km = chord_m(lower_km * 1e3, lower_km * 1e3, psi) / 1e3;
            let psi_star = chord_central_angle(lower_km, lower_km, range_km).unwrap();
            let what = format!("{latitude}°, {b_km} km over {range_km} km");
            let got = pair
                .elevation_for(psi_star)
                .unwrap_or_else(|| panic!("{what}: no ray"));
            assert!(got < trial, "{what}: {got}° against {trial}°");
            // The highest `f64` elevation below the trial ray that ends
            // within 1 mm, one unit in the last place down at a time.
            let highest = (1..1_000)
                .map(|units| f64::from_bits(trial.to_bits() + units))
                .find(|&elevation| {
                    pair.central_angle(elevation)
                        .is_some_and(|psi| (psi - psi_star).abs() * pair.r_upper_km <= ONE_MM_KM)
                })
                .unwrap_or_else(|| panic!("{what}: no ray within 1 000 units"));
            assert_one_ray(&pair, got, highest, psi_star);
        }
    }

    /// From 1 km above the 2.0 mm step down of n·r at 47 km at 52.5° in
    /// summer, level link: the rays past the jump of ψ whose drop lies
    /// 10⁻¹² to 10⁻⁸ km beyond that of the first ray past it (17 of them,
    /// even in the logarithm) end on a smooth curve: over 17 neighbouring
    /// `f64` elevations about each, the far end departs from a parabola in
    /// the invariant by at most 1 µm (this crate measured 0.35 µm).
    ///
    /// **Why:** those rays pass the breakpoint nearly level, with G there
    /// from about 10⁻¹² km up, and the part of their legs between the
    /// breakpoint and the lower endpoint covers millimetres of range at such
    /// a G.  Read from the grazing height, an `f64` height, G there rounds
    /// by some 10⁻¹⁵ km; the legs read it in the lower endpoint's frame
    /// where it lies within 10⁻⁵ km of 0 (`BREAKPOINT_FRAME_G_KM`).  With
    /// that bound at 10⁻¹² km, the far end of these rays strays from the
    /// curve by up to 0.41 mm (this crate's measurement).
    #[test]
    fn the_far_end_past_a_small_step_down_follows_a_smooth_curve() {
        use crate::p835::Season;
        let profile = ReferenceAtmosphere::seasonal(52.5, Season::Summer).unwrap();
        let pair = EndpointPair::new(&profile, 48.0, 48.0).unwrap();
        let marks = pair.column.dip_marks().unwrap();
        let &(from_km, _) = marks.jumps.iter().find(|j| j.1 == 47.0).unwrap();
        let jump_km = marks.gaps.iter().find(|g| g.0 == from_km).unwrap().1;
        let edge = pair
            .first_past_jump(
                47.0,
                elevation_of_drop(&pair, from_km),
                elevation_of_drop(&pair, jump_km),
            )
            .unwrap();
        let (sin_phi, cos_phi) = sin_cos_deg(edge);
        let edge_km = integral::k_of(pair.column.lower.nr_km, sin_phi, cos_phi);
        for i in 0..=16 {
            let past_km = 10_f64.powf(-12.0 + 0.25 * f64::from(i));
            let middle = elevation_of_drop(&pair, edge_km + past_km);
            let (drops, fars) = far_ends(&pair, middle, 8);
            let departure_km = parabola_departure_km(&drops, &fars);
            assert!(departure_km <= 1e-9, "{past_km:e}: {departure_km:e} km");
        }
    }

    /// `Column::new` over the seasonal profiles at 45° in summer and 60° in
    /// winter, from the surface to 100 km: each boundary of eq. 15 above the
    /// lower endpoint is read from the profile once.
    ///
    /// **Why:** the column looks for troughs of n·r above the lower
    /// endpoint while it reads those heights for the ducted climbs, and
    /// reads them a second time only where one of them lies below both its
    /// neighbours, none of the three standing for a listed breakpoint.  A
    /// test that also counts the side just above a step down of n·r, which
    /// lies below its neighbours there, reads every height twice in any
    /// profile that steps down, as these do (15 km, and the cut-offs of the
    /// water vapour), and doubles the cost of a column (this crate's
    /// measurement).
    #[test]
    fn a_column_reads_each_check_height_once() {
        use crate::p835::Season;
        use std::sync::Mutex;
        struct Counted {
            profile: ReferenceAtmosphere,
            heights_km: Mutex<Vec<f64>>,
        }
        impl VerticalProfile for Counted {
            fn at(&self, height_km: f64) -> Option<ProfilePoint> {
                self.heights_km.lock().unwrap().push(height_km);
                self.profile.at(height_km)
            }
            fn top_km(&self) -> f64 {
                self.profile.top_km()
            }
            fn breakpoints_km(&self) -> Vec<f64> {
                self.profile.breakpoints_km()
            }
        }
        for (latitude, season) in [(45.0, Season::Summer), (60.0, Season::Winter)] {
            let counted = Counted {
                profile: ReferenceAtmosphere::seasonal(latitude, season).unwrap(),
                heights_km: Mutex::new(Vec::new()),
            };
            Column::new(&counted, Quadrature::STANDARD, 0.0, 100.0).unwrap();
            let heights_km = counted.heights_km.lock().unwrap();
            for i in 2..922 {
                let h_km = eq15_boundary_km(i);
                let reads = heights_km.iter().filter(|&&h| h == h_km).count();
                assert!(reads <= 1, "{latitude}°: {h_km} km read {reads} times");
            }
        }
    }

    /// From 5 units in the last place above the 15 km step down of the
    /// ITU-R P.835-7 seasonal profile at 0° in summer, level links: the rays
    /// just past the jump of ψ, whose drop lies 10⁻¹⁶ to 10⁻¹³ km beyond it
    /// (61 of them, even in the logarithm), turn some 2 mm below the lower
    /// endpoint and pass the breakpoint nearly level; their far end falls as
    /// they dip deeper, without a step back, by at most 0.5 mm from one to
    /// the next (0.38 mm measured).
    ///
    /// **Why:** between the breakpoint and the lower endpoint, 5 units in the
    /// last place of height, these rays run nearly level and cover
    /// millimetres of range.  Legs that end where the depth the search found
    /// puts them, from the grazing height rounded to an `f64`, end up to half
    /// a unit in the last place off the endpoint, which moves the far end by
    /// about 2 mm, forth and back, each time that rounding changes.
    #[test]
    fn the_legs_past_a_step_end_at_the_lower_endpoint() {
        use crate::p835::Season;
        let profile = ReferenceAtmosphere::seasonal(0.0, Season::Summer).unwrap();
        let lower_km = super::integral::nudged(15.0, 5);
        let column = Column::new(&profile, Quadrature::STANDARD, lower_km, lower_km).unwrap();
        let edge_km = drop_km_units_above(&column, &profile, 15.0, 0.0);
        let atmosphere = LayeredAtmosphere::new(profile);
        let mut last_mm = f64::INFINITY;
        for i in 0..=60 {
            let past_km = 10_f64.powf(-16.0 + 0.05 * f64::from(i));
            let elevation = -elevation_deg_of_k(&column, edge_km + past_km);
            let path = atmosphere
                .slant_path(freq(0.5), lower_km * 1e3, lower_km * 1e3, elevation)
                .unwrap();
            let far_mm = path.central_angle_rad * (EARTH_RADIUS_KM + lower_km) * 1e6;
            if last_mm.is_finite() {
                assert!(
                    far_mm <= last_mm,
                    "{past_km:e} km: {far_mm} mm after {last_mm} mm"
                );
                assert!(last_mm - far_mm <= 0.5, "{past_km:e} km");
            }
            last_mm = far_mm;
        }
    }

    /// The scan pairs its last trial ray above the ray of the first bracket
    /// with that ray: through `ElevatedDuct`, between two endpoints at 3 km,
    /// over 373.3, 373.5 and 373.7 km, the first bracket's ray lies near
    /// −1.02°, and the last even step above it, near −0.975°, reaches beyond
    /// ψ*, while just above the first bracket's ray ψ falls short (it is
    /// least, 372.84 km, near −1°).  The brute force finds two rays, more
    /// than 0.03° apart, and `between` returns the higher, near −0.98°; the
    /// first bracket returns the lower.
    ///
    /// **Why:** the first bracket closes on its root from a ray that falls
    /// short of ψ* above it, so a trial ray above that reaches beyond ψ* has
    /// a root of its own in between.  A scan that took the bracket's ray, a
    /// ray within the tolerance, as the lower end of a pair with no change of
    /// sign returns the lower ray.
    #[test]
    fn a_trial_ray_past_the_endpoint_above_the_first_bracket_s_ray_has_a_ray_between() {
        let ranges_km = [373.3, 373.5, 373.7];
        for range_km in ranges_km {
            let psi = chord_central_angle(3.0, 3.0, range_km).unwrap();
            let pair = EndpointPair::new(&ElevatedDuct, 3.0, 3.0).unwrap();
            let got = pair.elevation_for(psi).unwrap();
            let rays = joining_rays(&pair, &ElevatedDuct, psi, 3_000, &[]);
            assert_eq!(rays.len(), 2, "{range_km} km: {rays:?}");
            let tolerance_deg = (2.0 * ONE_MM_KM / range_km).to_degrees();
            assert_abs_diff_eq!(got, rays[0], epsilon = tolerance_deg);
            assert!(rays[0] - rays[1] > 0.03, "{range_km} km: {rays:?}");
            let found = (rays, first_bracket(&pair, psi));
            assert_eq!(
                first_bracket_rank(&found, range_km),
                Some(1),
                "{range_km} km"
            );
        }
    }

    /// Where the scan runs and the ray of the first bracket is the highest,
    /// `elevation_for` returns that ray bit for bit: in the global profile
    /// between two endpoints at 12 km, over 235.566, 300, 450 and 600 km,
    /// where the first bracket's ray levels off below the 11.019 km
    /// breakpoint and so the early exit fails; through `GradientLayer` at
    /// 1 km with 0.25 to 1.25 g/m³ of extra water vapour, level at 2 km over
    /// 320 km, where the brute force finds one ray; and at 60° in winter from
    /// 10 km to 12 km over 188.559 861 km, and from 1 mm lower, where the
    /// lower endpoint lies on the step down of n·r at 10 km, or just below
    /// it.  Between two endpoints at 12 km over 200 km, where the first
    /// bracket's ray levels off above 11.019 km, the early exit holds for the
    /// rays above it and the solver traces exactly the first bracket's rays.
    ///
    /// **Why:** where the first bracket finds the highest ray, the scan must
    /// not move it, not even in its last bits.  A scan that kept its trial
    /// elevations below the first bracket's ray and solved a bracket about
    /// it, or took a trial ray within the tolerance just above it (the search
    /// below the ducted-edge mark from 10 km in winter reaches such a ray) as
    /// a ray of its own, returns the same ray with other bits; an early exit
    /// that ignored the first bracket's ray scans where it need not.
    #[test]
    fn the_scan_keeps_the_first_bracket_s_ray_where_it_is_the_highest() {
        let global = global();
        let winter = ReferenceAtmosphere::seasonal(60.0, crate::p835::Season::Winter).unwrap();
        fn check<P: VerticalProfile>(
            what: &str,
            pair: &EndpointPair<'_, P>,
            psi: f64,
            highest: Option<f64>,
        ) {
            let first = first_bracket(pair, psi).unwrap_or_else(|| panic!("{what}"));
            let (sin_phi, cos_phi) = sin_cos_deg(first);
            let first_k_km = integral::k_of(pair.column.lower.nr_km, sin_phi, cos_phi);
            assert!(!pair.column.dips_are_monotone(Some(first_k_km)), "{what}");
            let got = pair.elevation_for(psi);
            assert_eq!(got.map(f64::to_bits), Some(first.to_bits()), "{what}");
            if let Some(highest) = highest {
                assert_abs_diff_eq!(first, highest, epsilon = 1e-6);
            }
        }
        for range_km in [235.566, 300.0, 450.0, 600.0] {
            let psi = chord_central_angle(12.0, 12.0, range_km).unwrap();
            let pair = EndpointPair::new(&global, 12.0, 12.0).unwrap();
            let rays = joining_rays(&pair, &global, psi, 3_000, &side_anchors(&global, 12.0));
            check(
                &format!("12 km over {range_km} km"),
                &pair,
                psi,
                Some(rays[0]),
            );
        }
        for step in 1..=5 {
            let layer = GradientLayer {
                extra_g_m3: 0.25 * f64::from(step),
                centre_km: 1.0,
                width_km: 0.03,
            };
            let psi = chord_central_angle(2.0, 2.0, 320.0).unwrap();
            let pair = EndpointPair::new(&layer, 2.0, 2.0).unwrap();
            let rays = joining_rays(&pair, &layer, psi, 3_000, &[]);
            assert_eq!(rays.len(), 1, "{step}: {rays:?}");
            check(&format!("layer {step}"), &pair, psi, Some(rays[0]));
        }
        for lower_km in [10.0, 9.999_999] {
            let psi = chord_central_angle(lower_km, lower_km + 2.0, 188.559_861).unwrap();
            let pair = EndpointPair::new(&winter, lower_km, lower_km + 2.0).unwrap();
            check(&format!("winter from {lower_km} km"), &pair, psi, None);
        }

        let psi = chord_central_angle(12.0, 12.0, 200.0).unwrap();
        let solver = EndpointPair::new(&global, 12.0, 12.0).unwrap();
        let first = EndpointPair::new(&global, 12.0, 12.0).unwrap();
        let answer = first_bracket(&first, psi);
        assert!(!solver.column.dips_are_monotone(None));
        assert_eq!(solver.elevation_for(psi), answer);
        assert_eq!(solver.traces.get(), first.traces.get());
    }

    /// Next to a step down of n·r just below the lower endpoint, a band of
    /// level links has no ray: at 45° in summer, 1 mm above the 15 km step
    /// (n·r falls there by 0.24 m going up), the links over 0.3, 1 and
    /// 3.5 km give `None`, and those over 0.1, 5, 50 and 250 km a ray within
    /// 1 mm; 1 m above it, those over 7.5, 8.5 and 9.5 km give `None`, and
    /// those over 5, 12, 50 and 250 km a ray.  A brute force finds no ray for
    /// 1 km from 1 mm above and for 8.5 km from 1 m above, and no call traces
    /// more than 300 rays.
    ///
    /// **Why:** these bands are what the docs quote, and a `None` there is
    /// no ray of the method, not a search that gave up: a scan that searched
    /// about every trial ray that stands out from one of its neighbours, not
    /// from both, runs here to its budget of 1 000 traces, far past the 300
    /// this test allows; one that took a ray across the jump gives a `Some`
    /// inside the band.
    #[test]
    fn a_step_down_just_below_the_endpoint_leaves_a_band_of_ranges() {
        let summer = ReferenceAtmosphere::seasonal(45.0, crate::p835::Season::Summer).unwrap();
        let cases: [(f64, &[f64], &[f64]); 2] = [
            (15.000_001, &[0.3, 1.0, 3.5], &[0.1, 5.0, 50.0, 250.0]),
            (15.001, &[7.5, 8.5, 9.5], &[5.0, 12.0, 50.0, 250.0]),
        ];
        for (height_km, inside_km, outside_km) in cases {
            let anchors_km = side_anchors(&summer, height_km);
            for (range_km, inside) in inside_km
                .iter()
                .map(|&r| (r, true))
                .chain(outside_km.iter().map(|&r| (r, false)))
            {
                let what = format!("{height_km} km over {range_km} km");
                let psi = chord_central_angle(height_km, height_km, range_km).unwrap();
                let pair = EndpointPair::new(&summer, height_km, height_km).unwrap();
                let got = pair.elevation_for(psi);
                assert!(
                    pair.traces.get() <= 300,
                    "{what}: {} traces",
                    pair.traces.get()
                );
                if inside {
                    assert_eq!(got, None, "{what}");
                } else {
                    let got = got.unwrap_or_else(|| panic!("{what}"));
                    let reach = pair.central_angle(got).unwrap();
                    let miss_km = (reach - psi).abs() * (PRINTED_R_E_KM + height_km);
                    assert!(miss_km <= 1.001 * ONE_MM_KM, "{what}: {miss_km:e} km");
                }
                if [1.0, 8.5].contains(&range_km) {
                    let rays = joining_rays(&pair, &summer, psi, 3_000, &anchors_km);
                    assert!(rays.is_empty(), "{what}: {rays:?}");
                }
            }
        }
    }

    /// The even steps of the scan: level at 2 km in the global profile,
    /// where n·r has no breakpoint below the lower endpoint and no minimum
    /// of itself or of its slope there, so that the scan tries no mark, the
    /// trial elevations are 0° and 16 more whose sin(φ/2) divides that of
    /// the lowest dipping ray, which levels off at the surface, into 16
    /// equal steps, to 10⁻¹²; the last is that ray, to 10⁻¹².
    ///
    /// **Why:** the scan resolves no finer than these steps, which the docs
    /// quote.  Fewer steps, or steps even in the invariant drop K (so even
    /// in sin²(φ/2)) instead of in sin(φ/2), crowd the trial rays toward the
    /// deep end and leave the shallow dips, where the rays of a layer near
    /// the lower endpoint level off, between two trial rays.
    #[test]
    fn the_scan_steps_evenly_in_the_sine_of_half_the_elevation() {
        let profile = global();
        let pair = EndpointPair::new(&profile, 2.0, 2.0).unwrap();
        let probes = pair.dip_probes(None, Some(-1.0));
        let steps = 16;
        assert_eq!(probes.len(), steps + 1);
        assert_eq!(probes[0].elevation_deg, 0.0);
        let half_sine = |probe: &Probe| (-probe.elevation_deg / 2.0).to_radians().sin();
        let deepest = half_sine(&probes[steps]);
        for (j, probe) in probes.iter().enumerate() {
            let share = j as f64 / steps as f64;
            assert_abs_diff_eq!(half_sine(probe), share * deepest, epsilon = 1e-12 * deepest);
        }
        let (lowest, _) = pair.lowest_dip().unwrap();
        assert_abs_diff_eq!(probes[steps].elevation_deg, lowest, epsilon = 1e-12);
    }

    /// A scan that runs out of traces returns the ray of the first bracket:
    /// through `ElevatedDuct`, between two endpoints at 3 km over 380 km,
    /// the scan with a budget of 2 traces returns the first bracket's (lower)
    /// ray bit for bit, and with its full budget the higher ray.
    ///
    /// **Why:** that ray ends within 1 mm of the endpoint, so returning it is
    /// no guess; a scan that gave `None` when its budget ran out would call a
    /// path the method has a ray for one it does not cover.
    #[test]
    fn a_scan_out_of_traces_returns_the_first_bracket_s_ray() {
        let psi = chord_central_angle(3.0, 3.0, 380.0).unwrap();
        let pair = EndpointPair::new(&ElevatedDuct, 3.0, 3.0).unwrap();
        let tolerance = ONE_MM_KM / pair.r_upper_km;
        let first = first_bracket(&pair, psi).unwrap();
        let (low, psi_low) = pair.lowest_climb().unwrap();
        assert_eq!(low, 0.0);
        let miss_zero = Some(psi_low - psi);
        let short = pair.highest_dip(psi, Some(first), miss_zero, tolerance, 2);
        assert_eq!(short.map(f64::to_bits), Some(first.to_bits()));
        let full = pair.highest_dip(psi, Some(first), miss_zero, tolerance, MAX_DIP_TRACES);
        assert!(full.unwrap() > first + 0.1);
    }

    /// `Column::dips_are_monotone`, the solver's early exit: in the global
    /// reference atmosphere it holds for the level links at 50 m, 2 km and
    /// 10 km and the links from 1 to 5 km and from 5 to 10 km, at every
    /// range, and there `elevation_for` traces exactly the rays of the first
    /// bracket, and returns its answer; it fails between two endpoints at
    /// 12 km for the rays that level off below the 11.019 km breakpoint
    /// (where n·r steps and its slope drops), and for every dipping ray
    /// through `Duct`, `ElevatedDuct` from 3 km and the strong layer of
    /// `GradientLayer` from 2 km.
    ///
    /// **Why:** where the test holds, no dipping ray above the first bracket's
    /// can join the endpoints and the scan is skipped, which keeps the solver's
    /// cost at that of its first bracket for paths below the global profile's
    /// 11.019 km breakpoint; where it fails, the scan runs.  A test that always
    /// failed would scan every dipping call, and one that held through a
    /// trapping layer or a strong gradient would return the lower rays of the
    /// tests above.
    #[test]
    fn the_early_exit_holds_where_n_r_rises_and_steadies() {
        let profile = global();
        for (lower_km, upper_km) in [
            (0.05, 0.05),
            (2.0, 2.0),
            (10.0, 10.0),
            (1.0, 5.0),
            (5.0, 10.0),
        ] {
            let pair = EndpointPair::new(&profile, lower_km, upper_km).unwrap();
            assert!(
                pair.column.dips_are_monotone(None),
                "{lower_km}–{upper_km} km"
            );
            let reach = pair.lowest_dip().unwrap().1;
            for share in [0.2, 0.6, 0.9, 0.999] {
                let psi = pair.central_angle(0.0).unwrap() * (1.0 - share) + reach * share;
                let first = EndpointPair::new(&profile, lower_km, upper_km).unwrap();
                let answer = first_bracket(&first, psi);
                let solver = EndpointPair::new(&profile, lower_km, upper_km).unwrap();
                assert_eq!(solver.elevation_for(psi), answer, "{lower_km} km, {share}");
                assert_eq!(
                    solver.traces.get(),
                    first.traces.get(),
                    "{lower_km} km, {share}"
                );
            }
        }
        let pair = EndpointPair::new(&profile, 12.0, 12.0).unwrap();
        let side = state_at(&profile, 11.0).unwrap();
        let below_breakpoint = -pair.column.lower.m_rise(side.height_km - 12.0, &side);
        assert!(pair.column.dips_are_monotone(Some(below_breakpoint * 0.5)));
        assert!(!pair.column.dips_are_monotone(Some(below_breakpoint)));
        let layer = GradientLayer {
            extra_g_m3: 2.0,
            centre_km: 1.0,
            width_km: 0.03,
        };
        assert!(
            !EndpointPair::new(&Duct, 2.0, 2.0)
                .unwrap()
                .column
                .dips_are_monotone(None)
        );
        assert!(
            !EndpointPair::new(&ElevatedDuct, 3.0, 3.0)
                .unwrap()
                .column
                .dips_are_monotone(None)
        );
        assert!(
            !EndpointPair::new(&layer, 2.0, 2.0)
                .unwrap()
                .column
                .dips_are_monotone(None)
        );
    }

    /// The global reference atmosphere with `extra_g_m3` of water vapour
    /// from the surface up to `top_km`, where the extra ends in a step down
    /// of n·r, which it lists as a breakpoint beside the global atmosphere's.
    #[derive(Debug, Clone, Copy)]
    struct MoistLayer {
        top_km: f64,
        extra_g_m3: f64,
    }

    impl VerticalProfile for MoistLayer {
        fn at(&self, height_km: f64) -> Option<ProfilePoint> {
            let base = global().at(height_km)?;
            let extra = if height_km <= self.top_km {
                self.extra_g_m3
            } else {
                0.0
            };
            Some(ProfilePoint {
                water_vapour_density_g_m3: base.water_vapour_density_g_m3 + extra,
                ..base
            })
        }
        fn top_km(&self) -> f64 {
            100.0
        }
        fn breakpoints_km(&self) -> Vec<f64> {
            let mut breakpoints = global().breakpoints_km();
            breakpoints.push(self.top_km);
            breakpoints.sort_by(f64::total_cmp);
            breakpoints
        }
    }

    /// `Column::dips_are_monotone` above the lower endpoint and just below
    /// it: from 2 to 5 km through `GradientLayer` at 3 km (30 m wide), the
    /// test holds with 0.5 g/m³ of extra water vapour and fails with 1 g/m³,
    /// where the growth of g across the layer exceeds half of g at the lower
    /// endpoint but not all of it; from 1 to 2 km through `MoistLayer` with
    /// its step down of n·r at 1.2 km, it holds with 1 g/m³ below the step
    /// and fails with 2.4 g/m³, where the bound on what the step adds
    /// exceeds that half but not all of g; and level at 2 km through
    /// `GradientLayer` at 1 km with only 0.125 or 0.25 g/m³, where g grows
    /// with height across the layer below the lower endpoint, it fails, as
    /// it holds without the layer.
    ///
    /// **Why:** these are the terms of the test above the lower endpoint, and
    /// its bound on g below it.  A test that let the growth above reach all
    /// of g at the endpoint, summed the changes of g rather than its
    /// increases, left out what a step down adds or took the step with the
    /// wrong sign holds with 1 g/m³ at 3 km or with 2.4 g/m³ below 1.2 km;
    /// one that let g grow below the lower endpoint by more than the rounding
    /// of its slopes holds at 1 km, where the same layer gives three rays at
    /// greater strengths (`a_strong_gradient_layer_gives_the_highest_of_three_rays`).
    #[test]
    fn the_early_exit_weighs_what_lies_above_and_just_below_the_endpoint() {
        fn holds<P: VerticalProfile>(profile: &P, lower_km: f64, upper_km: f64) -> bool {
            EndpointPair::new(profile, lower_km, upper_km)
                .unwrap()
                .column
                .dips_are_monotone(None)
        }
        let layer = |extra_g_m3: f64, centre_km: f64| GradientLayer {
            extra_g_m3,
            centre_km,
            width_km: 0.03,
        };
        let moist = |extra_g_m3: f64| MoistLayer {
            top_km: 1.2,
            extra_g_m3,
        };
        assert!(holds(&layer(0.5, 3.0), 2.0, 5.0));
        assert!(!holds(&layer(1.0, 3.0), 2.0, 5.0));
        assert!(holds(&moist(1.0), 1.0, 2.0));
        assert!(!holds(&moist(2.4), 1.0, 2.0));
        assert!(holds(&layer(0.0, 1.0), 2.0, 2.0));
        for extra_g_m3 in [0.125, 0.25] {
            assert!(
                !holds(&layer(extra_g_m3, 1.0), 2.0, 2.0),
                "{extra_g_m3} g/m³"
            );
        }
    }

    // --- Bends: layers of strong gradient ---

    /// A rule of panels of 23.4 m, a 256th of the standard 6 km, with 16
    /// nodes: on panels that short, the layers of `GradientLayer` are no bend
    /// (see `integral::Bend`), and the rule resolves them on its own.
    const LAYER_FINE: Quadrature = Quadrature {
        panel_km: 0.023_437_5,
        half_rule: &GAUSS_LEGENDRE_16,
        breakpoints: true,
    };

    /// For each ray from `lower_km` to `upper_km` through `profile` at the
    /// elevations `elevations`: the far end (along the sphere through the
    /// upper endpoint) agrees with `LAYER_FINE`'s to `far_km` and the
    /// attenuation at 22.235 GHz to 10⁻⁸ of its value, and over 33
    /// neighbouring `f64` elevations about it the far end departs from a
    /// parabola in the invariant by at most 1 µm.
    fn assert_across_a_layer<P: VerticalProfile>(
        profile: &P,
        lower_km: f64,
        upper_km: f64,
        elevations: &[f64],
        far_km: f64,
    ) {
        let pair = EndpointPair::new(profile, lower_km, upper_km).unwrap();
        let r_km = PRINTED_R_E_KM + upper_km;
        for &elevation in elevations {
            let what = format!("{lower_km}–{upper_km} km at {elevation}°");
            let at = |quadrature| {
                integral_with(profile, quadrature, 22.235, lower_km, upper_km, elevation)
                    .unwrap_or_else(|| panic!("{what}"))
            };
            let (ours, fine) = (at(Quadrature::STANDARD), at(LAYER_FINE));
            assert_abs_diff_eq!(
                ours.central_angle_rad * r_km,
                fine.central_angle_rad * r_km,
                epsilon = far_km
            );
            assert_relative_eq!(
                ours.attenuation_db,
                fine.attenuation_db,
                max_relative = 1e-8
            );
            let (drops, fars) = far_ends(&pair, elevation, 16);
            let departure_km = parabola_departure_km(&drops, &fars);
            assert!(departure_km <= 1e-9, "{what}: {departure_km:e} km");
        }
    }

    /// Through `GradientLayer` with 1 g/m³ over about 20 m at 1 km, across
    /// which the slope of n·r dips from about 0.75 to 0.28 while n·r still
    /// grows: rays crossing the layer at small elevations, the dips of
    /// the level link at 1 050 m that turn from 850 m to 1 020 m (below the
    /// layer, at its least slope and above it), those of the level link at
    /// 1 000 m, which the layer straddles, that turn from 900 m to 995 m, and
    /// those of the link from 950 m to 1 200 m that turn from 750 m to 945 m,
    /// with that link's climbs at 10⁻⁹°, 10⁻³° and 0.03°.  Against
    /// `LAYER_FINE` the far end agrees to 0.02 mm and the attenuation at
    /// 22.235 GHz to 10⁻⁸ of its value (this crate measured 4.1 × 10⁻³ mm and
    /// 10⁻¹⁰, and on rays like these against an evaluation of the profile's
    /// formulas in 40-digit arithmetic, 4.3 × 10⁻⁴ mm), and over 33
    /// neighbouring `f64` elevations about each ray the far end departs from a
    /// parabola in the invariant by at most 1 µm (measured: 0.1 µm).
    ///
    /// **Why:** the fixed panel that holds the layer is 750 m long, and its
    /// rule does not resolve a layer tens of metres thick that changes G by a
    /// large share for a ray crossing it at a small elevation: without the
    /// panels graded about the layer's least slope, the far end of these rays
    /// is up to 1.7 m off on the level link at 1 050 m, 3.2 mm at 1 000 m and
    /// 85 m from 950 m to 1 200 m (this crate's measurement).  `LAYER_FINE`
    /// resolves the layer with no panels graded about it.
    #[test]
    fn a_layer_of_strong_gradient_is_integrated_on_panels_graded_about_it() {
        let layer = GradientLayer {
            extra_g_m3: 1.0,
            centre_km: 1.0,
            width_km: 0.02,
        };
        let n_r = |h: f64| nr_km(&state_at(&layer, h).unwrap());
        let dips = |lower_km: f64, grazing_km: &[f64]| -> Vec<f64> {
            grazing_km
                .iter()
                .map(|&h| dip_elevation_deg(&layer, lower_km, n_r(h)))
                .collect()
        };
        let far_km = 2e-8;
        let level = dips(1.05, &[0.85, 0.95, 0.98, 0.99, 0.999_95, 1.01, 1.02]);
        assert_across_a_layer(&layer, 1.05, 1.05, &level, far_km);
        let straddled = dips(1.0, &[0.9, 0.97, 0.99, 0.995]);
        assert_across_a_layer(&layer, 1.0, 1.0, &straddled, far_km);
        let mut rising = dips(0.95, &[0.75, 0.85, 0.92, 0.945]);
        rising.extend([1e-9, 1e-3, 0.03]);
        assert_across_a_layer(&layer, 0.95, 1.2, &rising, far_km);
    }

    /// Through `GradientLayer` with 2 g/m³ over about 30 m at 1 km, where the
    /// slope of n·r falls to 0.11, the level link at 2 km: the dips that turn
    /// 30 m and 10 m below the layer's least slope, at it, and 10 m and 30 m
    /// above it, which reach 300 to 380 km.  Over 33 neighbouring `f64`
    /// elevations about each, the far end departs from a parabola in the
    /// invariant by at most 1 µm (this crate measured 0.015 µm), and it
    /// agrees with `LAYER_FINE` to 0.02 mm (measured: 4.5 × 10⁻³ mm; on the
    /// fixed panels alone, 0.3 m to 0.72 km off) and the attenuation to 10⁻⁸.
    ///
    /// **Why:** these rays run nearly level for kilometres about their
    /// turning point, and the panels graded about the layer put nodes a few
    /// millimetres above it whenever it lies a few metres below one of their
    /// ends.  G taken there from the differences of the profile's
    /// refractivities, and not from the fit of n·r about the layer's least
    /// slope, carries their rounding, a few 10⁻¹⁵ km, and moves the far end by
    /// up to 5 µm from one `f64` elevation to the next here (this crate's
    /// measurement).
    #[test]
    fn the_rays_that_turn_in_a_layer_of_strong_gradient_move_smoothly() {
        let layer = GradientLayer {
            extra_g_m3: 2.0,
            centre_km: 1.0,
            width_km: 0.03,
        };
        let n_r = |h: f64| nr_km(&state_at(&layer, h).unwrap());
        let elevations: Vec<f64> = [0.97, 0.99, 0.999_94, 1.01, 1.03]
            .iter()
            .map(|&h| dip_elevation_deg(&layer, 2.0, n_r(h)))
            .collect();
        assert_across_a_layer(&layer, 2.0, 2.0, &elevations, 2e-8);
    }

    /// Level links at 1 050 m through `GradientLayer` with 2 and 3 g/m³ over
    /// about 20 m at 1 km, and at 100 m through `Duct`: the rays that turn
    /// 0.3 m, 1 m and 2 m below the lower endpoint (and 5 m in the layer of
    /// 3 g/m³).  Their legs to the lower endpoint are panels so short that
    /// nodes lie within a millimetre of the turning point, where n comes from
    /// the parabola of the anchor there.  And the rays that turn 0.3 mm and
    /// 0.6 mm below the lower endpoint of the level link at 1 050 m through
    /// the layer of 3 g/m³, 0.3 mm below that at 1 010 m through the layer of
    /// 1 g/m³ and that at 100 m through `Duct`, whose depth follows from the
    /// lower endpoint's own parabola below it.  Their far end agrees to
    /// 0.01 mm with that of an evaluation of each profile's formulas in
    /// 40-digit decimal arithmetic, with the constants of this crate's code
    /// taken exactly, integrated by the 16-point Gauss–Legendre rule on
    /// panels graded about the turning point (this crate's computation,
    /// pinned here; measured: at most 3.1 µm off).
    ///
    /// **Why:** these layers change the curvature of the profile within a few
    /// metres of the turning point.  A curvature for the parabola from two
    /// steps of 2 m to one side of the anchor is the curvature a step away
    /// from it, and puts these far ends 0.05 mm to 0.51 mm off (this crate's
    /// measurement), the parabola below the lower endpoint as well as that
    /// above a turning point; the curvature from a step to either side is
    /// that at the anchor.  A finer rule shares the parabola, and so cannot
    /// show this: hence the pinned values.
    #[test]
    fn the_near_forms_take_the_curvature_at_the_anchor() {
        let layer = |extra_g_m3: f64| GradientLayer {
            extra_g_m3,
            centre_km: 1.0,
            width_km: 0.02,
        };
        // (elevation (°), far end (km) of the 40-digit evaluation).
        let layer_2: &[(f64, f64)] = &[
            (-0.012_281_852_578_893_955, 5.604_824_018_613_149),
            (-0.022_328_301_781_103_347, 10.306_554_576_347_255),
            (-0.031_379_961_264_587_56, 14.732_377_189_664_817),
        ];
        let layer_3: &[(f64, f64)] = &[
            (-0.000_330_346_492_247_887_9, 0.208_133_292_456_267_85),
            (-0.000_467_175_476_195_322_1, 0.294_344_673_684_093_8),
            (-0.010_407_538_192_509_183, 6.622_874_285_914_421),
            (-0.018_832_829_013_547_218, 12.275_838_951_720_369),
            (-0.026_282_522_032_967_888, 17.765_445_861_241_577),
            (-0.039_766_324_817_051, 30.482_242_943_572_114),
        ];
        let layer_1: &[(f64, f64)] = &[(-0.000_306_228_394_816_990_3, 0.224_524_270_386_076_8)];
        let duct: &[(f64, f64)] = &[
            (-0.000_371_874_775_943_337_2, 0.184_887_302_204_497_53),
            (-0.011_734_113_157_861_804, 5.868_006_140_774_866),
            (-0.021_312_015_265_366_687, 10.808_346_041_263_185),
            (-0.029_906_611_435_556_372, 15.491_263_453_740_633),
        ];
        fn check<P: VerticalProfile>(profile: P, h_m: f64, rays: &[(f64, f64)]) {
            let atmosphere = LayeredAtmosphere::new(profile);
            for &(elevation, far_km) in rays {
                let path = atmosphere
                    .slant_path(freq(22.235), h_m, h_m, elevation)
                    .unwrap_or_else(|| panic!("{h_m} m at {elevation}°"));
                let got_km = path.central_angle_rad * (PRINTED_R_E_KM + h_m / 1_000.0);
                assert_abs_diff_eq!(got_km, far_km, epsilon = 1e-8);
            }
        }
        check(layer(2.0), 1_050.0, layer_2);
        check(layer(3.0), 1_050.0, layer_3);
        check(layer(1.0), 1_010.0, layer_1);
        check(Duct, 100.0, duct);
    }

    /// The search for bends takes a least slope of n·r for a bend only where
    /// the slope curves there on a scale shorter than half the fixed panel
    /// that holds it.  In the ITU-R P.835-7 profiles (the global one, and the
    /// seasonal ones at 0°, 15°, 30°, 45°, 52.5°, 60° and 75° in both seasons),
    /// from lower endpoints at 0.05, 0.5, 0.9, 1, 2, 3.5, 5, 10, 12, 20 and
    /// 50 km to 2 km higher, and level, the column finds no bend: not as it is
    /// built, nor for the dips to half the lower endpoint's height or at −1°.
    /// Through `GradientLayer` with 1 g/m³ at 1 km, the column from 950 m to
    /// 1 200 m finds one as it is built, and that of the level link at
    /// 1 050 m for the dips that turn at 900 m; with 0.5 g/m³ over about 30 m
    /// at 3 km, that from 2 km to 5 km as it is built, and that of the level
    /// link at 3 050 m for the dips that turn at 2 900 m.
    ///
    /// **Why:** the seasonal profiles up to 34° of latitude in summer and 42°
    /// in winter have a least slope of n·r over their lowest kilometre, whose
    /// slope curves on at least 3.3 times the fixed panel there (this crate's
    /// computation): a test that took those for bends would grade panels
    /// about them, and change the results of these profiles, whose panels
    /// resolve them already.  One ten times stricter would leave the layers of
    /// the test profiles, whose slope curves on 0.02 to 0.03 times the panel,
    /// to the rule on a whole panel.
    #[test]
    fn only_a_layer_thin_against_its_panel_is_a_bend() {
        use crate::p835::Season;
        let mut profiles = vec![global()];
        for latitude in [0.0, 15.0, 30.0, 45.0, 52.5, 60.0, 75.0] {
            for season in [Season::Summer, Season::Winter] {
                profiles.push(ReferenceAtmosphere::seasonal(latitude, season).unwrap());
            }
        }
        let drop_km = |profile, column: &Column<'_, ReferenceAtmosphere>, h_km: f64| {
            let at = state_at(profile, h_km).unwrap();
            -column.lower.m_rise(h_km - column.lower.height_km(), &at)
        };
        for profile in &profiles {
            for lower_km in [0.05, 0.5, 0.9, 1.0, 2.0, 3.5, 5.0, 10.0, 12.0, 20.0, 50.0] {
                for upper_km in [lower_km, lower_km + 2.0] {
                    let what = format!("{profile:?} from {lower_km} to {upper_km} km");
                    let column =
                        Column::new(profile, Quadrature::STANDARD, lower_km, upper_km).unwrap();
                    assert_eq!(column.bend_count(), 0, "{what}");
                    let (sin_phi, cos_phi) = sin_cos_deg(-1.0);
                    let at_1_deg = integral::k_of(column.lower.nr_km, sin_phi, cos_phi);
                    for k_km in [drop_km(profile, &column, 0.5 * lower_km), at_1_deg] {
                        let count = column.dip_bend_count(k_km);
                        assert!(count.is_none_or(|n| n == 0), "{what}: {count:?}");
                    }
                }
            }
        }
        let layer = |extra_g_m3: f64, centre_km: f64, width_km: f64| GradientLayer {
            extra_g_m3,
            centre_km,
            width_km,
        };
        for (profile, lower_km, upper_km, level_km, grazing_km) in [
            (layer(1.0, 1.0, 0.02), 0.95, 1.2, 1.05, 0.9),
            (layer(0.5, 3.0, 0.03), 2.0, 5.0, 3.05, 2.9),
        ] {
            let column = Column::new(&profile, Quadrature::STANDARD, lower_km, upper_km).unwrap();
            assert!(column.bend_count() > 0, "{profile:?} from {lower_km} km");
            let column = Column::new(&profile, Quadrature::STANDARD, level_km, level_km).unwrap();
            let at = state_at(&profile, grazing_km).unwrap();
            let k_km = -column.lower.m_rise(grazing_km - level_km, &at);
            let count = column.dip_bend_count(k_km).unwrap();
            assert!(count > 0, "{profile:?} level at {level_km} km");
        }
    }

    /// Legs that start inside the layer of `GradientLayer` with 1 g/m³ over
    /// about 20 m at 1 km or just above it, and so above its least slope:
    /// from 990 m and 1 010 m to 1 300 m, the climbs at 10⁻⁹° and 10⁻³° and
    /// the dips that turn at 950 m, below the layer; from 1 060 m to 1 300 m
    /// through the layer of 2 g/m³ over about 30 m, the climbs at 10⁻⁹° and
    /// 10⁻³°.  They agree with `LAYER_FINE` as in `assert_across_a_layer`.
    /// The climbs at 0.1° to 1.6 km from lower endpoints every 2 cm from
    /// 1 015.44 m to 1 015.68 m, on the flank above that layer of 1 g/m³, and
    /// those at 0.1° from 500 m to upper endpoints at 970 m to 1 000 m, just
    /// below the same layer moved up to 1 002.06 m, agree with it to 0.02 mm
    /// and the attenuation to 10⁻⁸ of its value (this crate measured at most
    /// 1.8 × 10⁻³ mm and 2 × 10⁻¹¹ over all these rays).
    ///
    /// **Why:** from these endpoints the windows of boundaries along the path
    /// do not show the layer, and only reading on past the end of the path
    /// meets it (`integral::Column::read_on_down`, `read_on_up`).  A column
    /// that did not read on down would leave these climbs to the fixed panels:
    /// 13 m off from 990 m, 0.35 m from 1 010 m, 0.42 m from about 1 015.5 m
    /// and 0.41 mm from 1 060 m (this crate's measurement).  With the layer at
    /// 1 002.06 m, the
    /// slope's curvature changes sign across a window on its lower flank, and
    /// a reading that tested the curvature alone would stop there: the climbs
    /// to 970 m to 1 000 m would then be 0.12 mm to 4.3 mm off.
    #[test]
    fn a_layer_past_either_end_of_a_path_reaches_into_its_legs() {
        let layer = |extra_g_m3: f64, width_km: f64| GradientLayer {
            extra_g_m3,
            centre_km: 1.0,
            width_km,
        };
        let one = layer(1.0, 0.02);
        let n_r = |h: f64| nr_km(&state_at(&one, h).unwrap());
        for lower_km in [0.99, 1.01] {
            let dip = dip_elevation_deg(&one, lower_km, n_r(0.95));
            assert_across_a_layer(&one, lower_km, 1.3, &[1e-9, 1e-3, dip], 2e-8);
        }
        assert_across_a_layer(&layer(2.0, 0.03), 1.06, 1.3, &[1e-9, 1e-3], 2e-8);
        let moved = GradientLayer {
            centre_km: 1.002_06,
            ..one
        };
        let from_below = (0..=12).map(|step| (&one, 1.015_44 + f64::from(step) * 2e-5, 1.6));
        let to_below = [0.97, 0.98, 0.99, 1.0].map(|upper_km| (&moved, 0.5, upper_km));
        for (profile, lower_km, upper_km) in from_below.chain(to_below) {
            let what = format!("from {lower_km} km to {upper_km} km");
            let at =
                |quadrature| integral_with(profile, quadrature, 22.235, lower_km, upper_km, 0.1);
            let (ours, fine) = (at(Quadrature::STANDARD), at(LAYER_FINE));
            let (ours, fine) = (ours.expect(&what), fine.expect(&what));
            let r_km = PRINTED_R_E_KM + upper_km;
            assert_abs_diff_eq!(
                ours.central_angle_rad * r_km,
                fine.central_angle_rad * r_km,
                epsilon = 2e-8
            );
            assert_relative_eq!(
                ours.attenuation_db,
                fine.attenuation_db,
                max_relative = 1e-8
            );
        }
    }

    /// Through `GradientLayer` with 0.5 and 1 g/m³ over about 30 m at 3 km,
    /// from 3.6 km to 6 km, where the reach of the layer's bend ends some
    /// 270 m above it: the dips that turn at the top of that reach, half and
    /// a whole ramp below it, and just above it.  Over 33 neighbouring `f64`
    /// elevations about each the far end departs from a parabola in the
    /// invariant by at most 1 µm (this crate measured 0.16 µm).  And the
    /// climbs at 10⁻³° to 6 km from lower endpoints at the top of that reach
    /// and at the six `f64` heights on either side: the second differences of
    /// their far ends stay within 1 µm (measured: 0.06 µm).
    ///
    /// **Why:** a dipping ray's search meets the bend only from a turning
    /// point within its reach, and a climb only from a lower endpoint within
    /// it; the heights graded about the bend move onto the fixed panel edges
    /// over the ramp at the top of the reach (`integral::Bend::weight_above`),
    /// so that the bend comes into the panels without a jump.  Heights that
    /// came in at their own places where the search starts to meet the bend
    /// would move the far end by up to 1.85 mm from one `f64` elevation to the
    /// next, and from one lower endpoint to the next (this crate's
    /// measurement).
    #[test]
    fn the_heights_graded_about_a_bend_come_in_continuously() {
        for extra_g_m3 in [0.5, 1.0] {
            let layer = GradientLayer {
                extra_g_m3,
                centre_km: 3.0,
                width_km: 0.03,
            };
            let pair = EndpointPair::new(&layer, 3.6, 6.0).unwrap();
            let n_r = |h: f64| nr_km(&state_at(&layer, h).unwrap());
            // Rays that turn below the layer meet its bend.
            let _ = pair.central_angle(dip_elevation_deg(&layer, 3.6, n_r(2.5)));
            let reaches = pair.column.bend_reaches_km();
            assert_eq!(reaches.len(), 1, "{layer:?}");
            let (_, (_, top_km), (_, ramp_km)) = reaches[0];
            assert!(top_km > 3.2 && top_km < 3.35, "{layer:?}: {top_km}");
            for turn_km in [
                top_km - ramp_km,
                top_km - 0.5 * ramp_km,
                top_km,
                top_km + 1e-6,
            ] {
                let elevation = dip_elevation_deg(&layer, 3.6, n_r(turn_km));
                let (drops, fars) = far_ends(&pair, elevation, 16);
                let departure_km = parabola_departure_km(&drops, &fars);
                assert!(
                    departure_km <= 1e-9,
                    "{layer:?} turning at {turn_km}: {departure_km:e} km"
                );
            }
            let fars: Vec<f64> = (-6..=6)
                .map(|j| {
                    let lower_km = super::integral::nudged(top_km, j);
                    let totals =
                        integral_with(&layer, Quadrature::STANDARD, 22.235, lower_km, 6.0, 1e-3);
                    totals.unwrap().central_angle_rad * (PRINTED_R_E_KM + 6.0)
                })
                .collect();
            for w in fars.windows(3) {
                let second_km = w[2] - 2.0 * w[1] + w[0];
                assert!(second_km.abs() <= 1e-9, "{layer:?}: {second_km:e} km");
            }
        }
    }

    /// Through `GradientLayer` with 0.5 and 1 g/m³ over about 30 m at 3 km,
    /// the heights graded about the layer's bend that lie inside the ramps
    /// at the ends of its reach: 8u above the middle of its least span, at
    /// 3.2515 km, inside the ramp at the top for both layers, and for 1 g/m³
    /// also 8u below it, at 2.7661 km, inside the ramp at the bottom.  For
    /// the dips from 3.6 km to 6 km whose grazing height crosses the one
    /// above, found here by bisection on the elevation to the resolution of
    /// `f64`, the far end departs from a parabola in the invariant by at most
    /// 1 µm over the 33 neighbouring `f64` elevations about the crossing.
    /// For the climbs at 10⁻³° to 6 km from lower endpoints at that height
    /// and the six `f64` heights on either side, and those at 0.1° from 2 km
    /// to upper endpoints at the one below and the six `f64` heights on
    /// either side, the second differences of the far ends stay within 1 µm.
    /// This crate measured at most 0.07 µm over all of them.
    ///
    /// **Why:** a leg that starts in the ramp at the top of a bend's reach
    /// takes the heights above the bend moved part of the way onto the next
    /// fixed panel edge above (`integral::Bend::weight_above`), and one that
    /// ends in the ramp at the bottom those below it moved down; whether the
    /// leg takes such a height must follow from where it has moved to.  Legs
    /// that decided by where the height lay before the move would drop a
    /// panel end well past their start or end the moment it crossed the
    /// height, and the far end would jump there: by 19 µm (0.5 g/m³) and
    /// 38 µm (1 g/m³) on these dips and on these climbs from the lower
    /// endpoints, and by 48 µm on those to the upper endpoints (this crate's
    /// measurement).
    #[test]
    fn a_leg_takes_the_heights_graded_about_a_bend_where_they_have_moved() {
        let second_differences_km = |fars: &[f64]| -> f64 {
            fars.windows(3)
                .map(|w| (w[2] - 2.0 * w[1] + w[0]).abs())
                .fold(0.0, f64::max)
        };
        let mut in_bottom_ramp = 0;
        for extra_g_m3 in [0.5, 1.0] {
            let layer = GradientLayer {
                extra_g_m3,
                centre_km: 3.0,
                width_km: 0.03,
            };
            let pair = EndpointPair::new(&layer, 3.6, 6.0).unwrap();
            let n_r = |h: f64| nr_km(&state_at(&layer, h).unwrap());
            // Rays that turn below the layer meet its bend.
            let _ = pair.central_angle(dip_elevation_deg(&layer, 3.6, n_r(2.5)));
            let reaches = pair.column.bend_reaches_km();
            let heights = pair.column.bend_heights_km();
            assert_eq!(reaches.len(), 1, "{layer:?}");
            let (_, (bottom_km, top_km), (bottom_ramp_km, top_ramp_km)) = reaches[0];
            let above: Vec<f64> = heights[0]
                .iter()
                .copied()
                .filter(|&h| h > top_km - top_ramp_km && h < top_km)
                .collect();
            assert_eq!(above.len(), 1, "{layer:?}: {heights:?}");
            let height_km = above[0];
            let grazing = |elevation| grazing_height_km(&layer, 3.6, elevation).unwrap();
            let (mut over, mut under) = (
                dip_elevation_deg(&layer, 3.6, n_r(height_km + 1e-7)),
                dip_elevation_deg(&layer, 3.6, n_r(height_km - 1e-7)),
            );
            assert!(grazing(over) > height_km && grazing(under) < height_km);
            loop {
                let mid = over + (under - over) / 2.0;
                if mid == over || mid == under {
                    break;
                }
                if grazing(mid) > height_km {
                    over = mid;
                } else {
                    under = mid;
                }
            }
            let (drops, fars) = far_ends(&pair, over, 16);
            let departure_km = parabola_departure_km(&drops, &fars);
            assert!(
                departure_km <= 1e-9,
                "{layer:?} turning at {height_km}: {departure_km:e} km"
            );
            let fars: Vec<f64> = (-6..=6)
                .map(|j| {
                    let lower_km = super::integral::nudged(height_km, j);
                    let totals =
                        integral_with(&layer, Quadrature::STANDARD, 22.235, lower_km, 6.0, 1e-3);
                    totals.unwrap().central_angle_rad * (PRINTED_R_E_KM + 6.0)
                })
                .collect();
            let second_km = second_differences_km(&fars);
            assert!(
                second_km <= 1e-9,
                "{layer:?} from {height_km}: {second_km:e} km"
            );
            for &height_km in heights[0]
                .iter()
                .filter(|&&h| h > bottom_km && h < bottom_km + bottom_ramp_km)
            {
                in_bottom_ramp += 1;
                let fars: Vec<f64> = (-6..=6)
                    .map(|j| {
                        let upper_km = super::integral::nudged(height_km, j);
                        let totals =
                            integral_with(&layer, Quadrature::STANDARD, 22.235, 2.0, upper_km, 0.1);
                        totals.unwrap().central_angle_rad * (PRINTED_R_E_KM + upper_km)
                    })
                    .collect();
                let second_km = second_differences_km(&fars);
                assert!(
                    second_km <= 1e-9,
                    "{layer:?} to {height_km}: {second_km:e} km"
                );
            }
        }
        assert_eq!(in_bottom_ramp, 1);
    }

    /// Through `GradientLayer` with 1 g/m³ over about 20 m at 1 km,
    /// `between` for level links at 2 km over 150 to 230 km, at 1 400 m over
    /// 75 to 120 km and at 1 050 m over 20 to 100 km, and through that with
    /// 1 g/m³ over about 30 m at 3 km, for level links at 3.6 km over 80 to
    /// 135 km, gives a ray, and that ray is `slant_path` at the elevation it
    /// solves for, bit for bit.
    ///
    /// **Why:** `between` traces many rays from one column, and their
    /// searches meet bends below the lower endpoint that the single ray of a
    /// `slant_path` at the solved elevation does not look for; on these links
    /// the solved ray turns above the reach of the layer's bend, or within
    /// it.  The heights a leg takes about each bend depend on the profile and
    /// the leg's own span alone (`integral::Bend::weight_above`), so the
    /// results agree.  Legs that took the heights of every bend the column had
    /// found where they lie would give `between` other rays than
    /// `slant_path`, their far ends up to 1.6 µm apart here (this crate's
    /// measurement).
    #[test]
    fn between_is_slant_path_through_a_layer_of_strong_gradient() {
        let f = freq(22.235);
        let layer = |centre_km: f64, width_km: f64| GradientLayer {
            extra_g_m3: 1.0,
            centre_km,
            width_km,
        };
        let links = |height_m: f64, from_km: u32, to_km: u32, step_km: u32| {
            (from_km..=to_km)
                .step_by(step_km as usize)
                .map(move |range_km| (height_m, 1_000.0 * f64::from(range_km)))
        };
        let cases = [
            (layer(1.0, 0.02), links(2_000.0, 150, 230, 10)),
            (layer(1.0, 0.02), links(1_400.0, 75, 120, 5)),
            (layer(1.0, 0.02), links(1_050.0, 20, 100, 10)),
            (layer(3.0, 0.03), links(3_600.0, 80, 135, 5)),
        ];
        for (profile, links) in cases {
            let atmosphere = LayeredAtmosphere::new(profile);
            for (height_m, range_m) in links {
                let what = format!("{profile:?}, {height_m} m over {range_m} m");
                let solved = atmosphere
                    .between(f, height_m, height_m, range_m)
                    .unwrap_or_else(|| panic!("{what}"));
                let elevation = solved.apparent_elevation_deg;
                assert_eq!(
                    atmosphere.slant_path(f, height_m, height_m, elevation),
                    Some(solved),
                    "{what}"
                );
            }
        }
    }

    // --- The type ---

    /// `LayeredAtmosphere` is `Copy` and `PartialEq` when its profile is, and
    /// two compare equal exactly when their profiles do; its type parameter
    /// has no bound on the struct, nor on `new` and `profile`, only on the
    /// impls that trace a path.
    ///
    /// **Why:** the type holds its profile and nothing else, so copying it
    /// and comparing it must mean copying and comparing the profile, as for
    /// `RainAtmosphere`.  A bound on the struct, or on `new` and `profile`,
    /// would make every generic holder of the type repeat it; the functions
    /// below name, build and read the type with a parameter that is not a
    /// profile, and stop compiling if a bound comes back.
    #[test]
    fn layered_atmosphere_is_its_profile() {
        fn copied<T: Copy + PartialEq>(value: T) -> (T, T) {
            (value, value)
        }
        fn unbounded<T>(_: Option<LayeredAtmosphere<T>>) {}
        unbounded::<String>(None);
        const fn wrapped<T>(value: T) -> LayeredAtmosphere<T> {
            LayeredAtmosphere::new(value)
        }
        assert_eq!(
            wrapped(String::from("not a profile")).profile(),
            "not a profile"
        );
        let winter = ReferenceAtmosphere::seasonal(45.0, crate::p835::Season::Winter).unwrap();
        let (a, b) = copied(LayeredAtmosphere::new(winter));
        assert_eq!(a, b);
        assert_eq!(a, LayeredAtmosphere::new(winter));
        assert_ne!(a, LayeredAtmosphere::default());
        assert_eq!(
            LayeredAtmosphere::default(),
            LayeredAtmosphere::new(global())
        );
    }

    // --- Below the horizontal from above the top ---

    /// From a lower endpoint at or above the top of the global profile
    /// (100 km) at 22.235 GHz: `slant_path` from 150 km to 300 km at −5°,
    /// whose straight line stays above the top (lowest point
    /// r_1 cos φ ≈ 6 496 km, 25 km above it), is loss-free and unbent, with
    /// zero excess length, and its central angle is that of the straight
    /// line, acos(r_1 cos φ / r_2) − φ with radii from the printed R_E, to
    /// 10⁻¹² rad; at −10°, whose line dips to about 51 km, `None`, and so
    /// does `earth_space`.  `earth_space` from 150 km at −5° is the empty
    /// path (all fields 0 but the elevation).  For two endpoints above the
    /// top, `slant_path` at the elevation `between` solves gives
    /// `between`'s breakdown, the central angle to 10⁻¹² rad: level at
    /// 500 km over 1 000 km and from 200 to 400 km over 2 000 km.  At the
    /// tangent, with r_1 cos φ exactly R_E + 100 km in `f64` (searched here
    /// among the elevations next to it), the path is covered, and at the
    /// neighbouring products one unit in the last place below and above
    /// it, `None` and covered.
    ///
    /// **Why:** above the profile n = 1 and nothing is absorbed, so a ray
    /// that never enters the profile is the straight line, whether it
    /// climbs or dips; one that would enter it from above is not covered.
    /// A rule that refused every negative elevation from above the top would
    /// make `slant_path` refuse the elevation `between` returns there; one that
    /// tested the endpoints instead of the lowest point, or compared with `>`
    /// in place of `>=`, fails at −10° or at the tangent.  `earth_space`
    /// from above the top has nothing between it and space.
    #[test]
    fn a_dip_from_above_the_top_is_the_straight_line_while_it_stays_above() {
        let atmosphere = LayeredAtmosphere::default();
        let f = freq(22.235);
        let (r_1, r_2) = (PRINTED_R_E_KM + 150.0, PRINTED_R_E_KM + 300.0);
        let dip = atmosphere
            .slant_path(f, 150_000.0, 300_000.0, -5.0)
            .unwrap();
        assert_eq!(dip.attenuation, Decibel(0.0));
        assert_eq!((dip.bending_rad, dip.excess_path_length_m), (0.0, 0.0));
        let phi = -5.0_f64.to_radians();
        let angle = (r_1 * phi.cos() / r_2).acos() - phi;
        assert_abs_diff_eq!(dip.central_angle_rad, angle, epsilon = 1e-12);
        assert_eq!(atmosphere.slant_path(f, 150_000.0, 300_000.0, -10.0), None);
        assert_eq!(atmosphere.earth_space(f, 150_000.0, -10.0), None);
        let empty = atmosphere.earth_space(f, 150_000.0, -5.0).unwrap();
        assert_eq!(empty.attenuation, Decibel(0.0));
        assert_eq!(
            (
                empty.bending_rad,
                empty.excess_path_length_m,
                empty.central_angle_rad
            ),
            (0.0, 0.0, 0.0)
        );
        assert_eq!(empty.apparent_elevation_deg, -5.0);

        for (lower_m, upper_m, range_m) in [
            (500_000.0, 500_000.0, 1_000_000.0),
            (200_000.0, 400_000.0, 2_000_000.0),
        ] {
            let joined = atmosphere.between(f, lower_m, upper_m, range_m).unwrap();
            assert!(joined.apparent_elevation_deg < 0.0);
            let traced = atmosphere
                .slant_path(f, lower_m, upper_m, joined.apparent_elevation_deg)
                .unwrap();
            assert_eq!(traced.attenuation, joined.attenuation);
            assert_eq!(
                (traced.bending_rad, traced.excess_path_length_m),
                (joined.bending_rad, joined.excess_path_length_m)
            );
            assert_eq!(traced.apparent_elevation_deg, joined.apparent_elevation_deg);
            assert_abs_diff_eq!(
                traced.central_angle_rad,
                joined.central_angle_rad,
                epsilon = 1e-12
            );
        }

        // The tangent: the lowest point exactly at the top.
        let r_top = EARTH_RADIUS_KM + 100.0;
        let lower_m = 150_000.0;
        let r_lower = EARTH_RADIUS_KM + lower_m / 1_000.0;
        let tangent_deg = -(r_top / r_lower).acos().to_degrees();
        let lowest = |elevation: f64| r_lower * sin_cos_deg(elevation).1;
        let mut at = tangent_deg;
        for _ in 0..4 {
            at = at
                - (lowest(at) - r_top) / (r_lower * at.to_radians().sin() * -1.0_f64.to_radians());
        }
        let near: Vec<f64> = (-20_000..=20_000)
            .map(|k| super::integral::nudged(-at, k))
            .map(|magnitude| -magnitude)
            .collect();
        let find = |target: f64| near.iter().copied().find(|&e| lowest(e) == target);
        let below = f64::from_bits(r_top.to_bits() - 1);
        let above = f64::from_bits(r_top.to_bits() + 1);
        let (Some(on), Some(under), Some(over)) = (find(r_top), find(below), find(above)) else {
            panic!("no elevation gives the tangent and its neighbours near {at}°");
        };
        assert!(atmosphere.slant_path(f, lower_m, 300_000.0, on).is_some());
        assert_eq!(atmosphere.slant_path(f, lower_m, 300_000.0, under), None);
        assert!(atmosphere.slant_path(f, lower_m, 300_000.0, over).is_some());
        assert!(atmosphere.earth_space(f, lower_m, on).is_some());
        assert_eq!(atmosphere.earth_space(f, lower_m, under), None);
    }

    /// The scan's answer for the ψ* of a dipping ray, run on its own, as
    /// `elevation_for` runs it where the profile does not show the first
    /// bracket's ray to be the highest: the first bracket, then the scan.
    fn scan_answer<P: VerticalProfile>(pair: &EndpointPair<'_, P>, psi_rad: f64) -> Option<f64> {
        let tolerance = ONE_MM_KM / pair.r_upper_km;
        let miss = |elevation: f64| Some(pair.central_angle(elevation)? - psi_rad);
        let (low, psi_low) = pair.lowest_climb()?;
        let miss_low = psi_low - psi_rad;
        assert!(
            miss_low < -tolerance,
            "a range that only dipping rays reach"
        );
        pair.column.read_all_below();
        let (first, _) = pair.first_dip_or_horizon(&miss, psi_rad, low, miss_low, tolerance);
        let miss_zero = (low == 0.0).then_some(miss_low);
        pair.highest_dip(psi_rad, first, miss_zero, tolerance, MAX_DIP_TRACES)
    }

    /// Next to a step up of n·r (from the 10 km step of the ITU-R P.835-7
    /// seasonal profile at 45° in winter, and from 1 mm above it; from the
    /// global profile's 11.019 km step and from 1 mm above it), over level
    /// links from 100 m to 400 km and links rising 2 km from the step:
    /// `elevation_for` returns the ray the scan returns on its own, bit for
    /// bit, at every range, `None` included, with fewer traces in all.  From
    /// 1 mm above each step, over some 240 m to 330 m, where the first bracket
    /// finds no ray and a ray that levels off just above the step joins the
    /// endpoints, it returns that ray.
    ///
    /// **Why:** the exit by groups (`no_higher_group_reaches`) skips the scan
    /// where the profile shows that no dipping ray above the first bracket's
    /// can join the endpoints, so it must leave every result as the scan gives
    /// it.  An exit that left out the trace of the deepest ray above a step
    /// would return the first bracket's `None` at those short ranges; one that
    /// compared that ray's central angle with ψ* the wrong way round would
    /// return the first bracket's answer where the ray above the step joins
    /// the endpoints; and one that never fired would leave the traces as they
    /// were.  The margin of twice the tolerance is a safeguard for the rays
    /// next to the step that the scan does not try: no case this crate found
    /// needs it, and this test does not pin its size.
    #[test]
    fn the_exit_by_groups_gives_the_scan_s_answer_next_to_a_step_up() {
        use crate::p835::Season;
        let winter = ReferenceAtmosphere::seasonal(45.0, Season::Winter).unwrap();
        let global = global();
        let b_km = GLOBAL_STEPS_UP_KM[0];
        fn check<P: VerticalProfile>(profile: &P, lower_km: f64, upper_km: f64, what: &str) -> u32 {
            let mut ranges_km: Vec<f64> = (0..40)
                .map(|i| 0.1 * 4_000.0_f64.powf(f64::from(i) / 39.0))
                .collect();
            if upper_km == lower_km {
                ranges_km.extend((0..10).map(|i| 0.24 + 0.01 * f64::from(i)));
            }
            let (mut exit_traces, mut scan_traces, mut above_first) = (0, 0, 0);
            let zero = EndpointPair::new(profile, lower_km, upper_km)
                .unwrap()
                .central_angle(0.0)
                .unwrap();
            for range_km in ranges_km {
                let Some(psi) = chord_central_angle(lower_km, upper_km, range_km) else {
                    continue;
                };
                if zero >= psi {
                    continue; // a climbing ray reaches it
                }
                let exit = EndpointPair::new(profile, lower_km, upper_km).unwrap();
                let got = exit.elevation_for(psi);
                let scan = EndpointPair::new(profile, lower_km, upper_km).unwrap();
                let want = scan_answer(&scan, psi);
                assert_eq!(
                    got.map(f64::to_bits),
                    want.map(f64::to_bits),
                    "{what} over {range_km} km"
                );
                exit_traces += exit.traces.get();
                scan_traces += scan.traces.get();
                let first = first_bracket(
                    &EndpointPair::new(profile, lower_km, upper_km).unwrap(),
                    psi,
                );
                above_first += u32::from(got.is_some() && first.is_none());
            }
            assert!(
                exit_traces < scan_traces,
                "{what}: {exit_traces} against {scan_traces} traces"
            );
            above_first
        }
        assert_eq!(check(&winter, 10.0, 10.0, "winter on 10 km"), 0);
        assert_eq!(check(&winter, 10.0, 12.0, "winter on 10 km, rising"), 0);
        assert!(check(&winter, 10.000_001, 10.000_001, "winter 1 mm above 10 km") >= 5);
        assert_eq!(check(&global, b_km, b_km, "global on 11.019 km"), 0);
        assert!(
            check(
                &global,
                b_km + 1e-6,
                b_km + 1e-6,
                "global 1 mm above 11.019 km"
            ) >= 5
        );
    }

    /// `Column::dips_are_monotone_by_groups`, the test of the exit by groups:
    /// from an endpoint on a step up of n·r (11.019 km in the global profile,
    /// 10 km at 45° in winter, level and rising 2 km) it holds with no group
    /// (the step lies above every dip); from 1 mm above 11.019 km it holds with
    /// that step as the one group boundary; from 12 km, for the rays that
    /// level off below 11.019 km, it fails, since g = n / (dM/dh) grows by
    /// about 2 % going up across that breakpoint, where the slope of n·r
    /// drops as the temperature stops falling; and from an endpoint on the
    /// 15 km step down at 45° in summer, rising 2 km, it fails, since n·r above
    /// the step lies below n·r at the endpoint.  The strict test
    /// (`dips_are_monotone`) fails in every one of these cases.
    ///
    /// **Why:** this is the ground the exit by groups stands on.  A test that
    /// let a step up through below the endpoint without comparing g across it
    /// would hold at 12 km, where the sign-only argument does not cover the
    /// rays that level off below the step; one that took a step down at the
    /// endpoint for a step up would hold on 15 km, where the dips that climb
    /// back through the step are ducted; and one that recorded no group for a
    /// step below the endpoint would skip the trace of the deepest ray above
    /// it.
    #[test]
    fn the_test_by_groups_splits_the_dips_at_the_steps_up() {
        use crate::p835::Season;
        let global = global();
        let winter = ReferenceAtmosphere::seasonal(45.0, Season::Winter).unwrap();
        let summer = ReferenceAtmosphere::seasonal(45.0, Season::Summer).unwrap();
        let b_km = GLOBAL_STEPS_UP_KM[0];
        let groups = |pair: &EndpointPair<'_, ReferenceAtmosphere>, floor: Option<f64>| {
            assert!(!pair.column.dips_are_monotone(floor));
            pair.column.dips_are_monotone_by_groups(floor)
        };
        for (profile, lower_km) in [(global, b_km), (winter, 10.0)] {
            for upper_km in [lower_km, lower_km + 2.0] {
                let pair = EndpointPair::new(&profile, lower_km, upper_km).unwrap();
                assert_eq!(groups(&pair, None), Some(Vec::new()), "on {lower_km} km");
            }
        }
        let above = EndpointPair::new(&global, b_km + 1e-6, b_km + 1e-6).unwrap();
        assert_eq!(groups(&above, None), Some(vec![b_km]));
        let high = EndpointPair::new(&global, 12.0, 12.0).unwrap();
        let side = state_at(&global, 11.0).unwrap();
        let below_step = -high.column.lower.m_rise(side.height_km - 12.0, &side);
        assert_eq!(groups(&high, Some(below_step)), None);
        let on_step_down = EndpointPair::new(&summer, 15.0, 17.0).unwrap();
        assert_eq!(groups(&on_step_down, None), None);
    }

    // --- Tables of levels (`TabulatedProfile`) ---

    /// The heights (km) of `count` levels from 0 to 100 km, closer together
    /// near the ground: 100·(e^{3j/(count − 1)} − 1)/(e³ − 1) for j = 0 to
    /// count − 1, so that the lowest two lie 0.53 km apart for 32 levels and
    /// 16 m apart for 1 000.
    fn graded_levels_km(count: u32) -> Vec<f64> {
        (0..count)
            .map(|j| {
                if j + 1 == count {
                    100.0
                } else {
                    100.0 * (3.0 * f64::from(j) / f64::from(count - 1)).exp_m1() / 3.0_f64.exp_m1()
                }
            })
            .collect()
    }

    /// `profile` sampled at `heights_km`, as a table.
    fn sampled<P: VerticalProfile>(
        profile: &P,
        heights_km: &[f64],
    ) -> crate::p676::TabulatedProfile {
        let points = heights_km.iter().map(|&h| profile.at(h).unwrap()).collect();
        crate::p676::TabulatedProfile::new(heights_km.to_vec(), points).unwrap()
    }

    /// A sounding written as 19 levels from the surface to 100 km, with the
    /// pressure of the global reference atmosphere at each: a moist layer
    /// (18 g/m³ at 298 K at the surface) capped at 0.8 km by an inversion
    /// that is 5.8 K warmer and 9.5 g/m³ drier 20 m up, across which n·r
    /// falls with height by about 0.37 km, so that its least n·r lies on the
    /// level at 0.82 km, some 0.12 to 0.16 km below its value at 0.5 km; dry
    /// from 20 km up.
    fn sounding() -> crate::p676::TabulatedProfile {
        let rows: [(f64, f64, f64); 19] = [
            (0.0, 298.0, 18.0),
            (0.1, 297.2, 17.5),
            (0.3, 295.5, 16.8),
            (0.6, 293.0, 16.0),
            (0.8, 291.2, 15.5),
            (0.82, 297.0, 6.0),
            (0.9, 297.5, 5.0),
            (1.2, 295.5, 4.2),
            (2.0, 290.0, 3.0),
            (3.0, 283.0, 2.2),
            (5.0, 269.0, 1.0),
            (8.0, 248.0, 0.25),
            (12.0, 220.0, 0.02),
            (16.0, 208.0, 0.002),
            (20.0, 213.0, 0.0),
            (30.0, 226.0, 0.0),
            (50.0, 270.0, 0.0),
            (80.0, 196.0, 0.0),
            (100.0, 195.0, 0.0),
        ];
        crate::p676::TabulatedProfile::new(
            rows.iter().map(|r| r.0).collect(),
            rows.iter()
                .map(|&(h, t, rho)| ProfilePoint {
                    temperature_k: t,
                    pressure_hpa: global().at(h).unwrap().pressure_hpa,
                    water_vapour_density_g_m3: rho,
                })
                .collect(),
        )
        .unwrap()
    }

    /// `ElevatedDuct` as a table: every 5 m from 1.9 to 2.2 km, across its
    /// trapping layer, whose least n·r then lies on the level at 2.04 km, and
    /// at 21 heights from 0 to 100 km.
    fn elevated_duct_table() -> crate::p676::TabulatedProfile {
        let mut heights: Vec<f64> = (0..=60).map(|j| 1.9 + 0.005 * f64::from(j)).collect();
        heights.extend([
            0.0, 0.25, 0.5, 1.0, 1.5, 3.0, 5.0, 8.0, 11.0, 15.0, 20.0, 23.0, 30.0, 40.0, 50.0,
            60.0, 70.0, 80.0, 90.0, 100.0,
        ]);
        heights.sort_by(f64::total_cmp);
        heights.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
        sampled(&ElevatedDuct, &heights)
    }

    /// A table read with `listed_km` as its breakpoints instead of its own
    /// levels.
    struct Relisted<'a> {
        table: &'a crate::p676::TabulatedProfile,
        listed_km: Vec<f64>,
    }

    impl VerticalProfile for Relisted<'_> {
        fn at(&self, height_km: f64) -> Option<ProfilePoint> {
            self.table.at(height_km)
        }
        fn top_km(&self) -> f64 {
            self.table.top_km()
        }
        fn surface_km(&self) -> f64 {
            self.table.surface_km()
        }
        fn breakpoints_km(&self) -> Vec<f64> {
            self.listed_km.clone()
        }
    }

    /// A table sampled from the ITU-R P.835-7 global reference atmosphere at
    /// 1 000 levels (`graded_levels_km`) gives the layered model nearly the
    /// profile's own results at 22.235 GHz: from the surface to the top at 5°
    /// and to 3 km at 1°, the attenuation within 10⁻⁶ of the profile's (this
    /// crate measured 7 × 10⁻⁸ and 9 × 10⁻⁸), and between two endpoints at
    /// 2 km, 150 km apart, the elevation within 10⁻⁵° (measured 1.4 × 10⁻⁶°)
    /// and the attenuation within 10⁻⁶ (measured 2.8 × 10⁻⁷).
    ///
    /// **Why:** the table is the profile it samples up to the interpolation
    /// between its levels, which for levels this close is small, so the
    /// layered model must give nearly the same paths through it.  A table
    /// read as metres, a pressure taken as the dry pressure, or a vapour
    /// density interpolated linearly fails here.  (Levels left unlisted move
    /// these paths by less than the tolerance;
    /// `a_table_is_integrated_as_accurately_as_the_profiles` catches that.)
    #[test]
    fn a_dense_table_of_the_global_profile_gives_its_results() {
        let table = sampled(&global(), &graded_levels_km(1_000));
        let (from_table, from_profile) =
            (LayeredAtmosphere::new(table), LayeredAtmosphere::default());
        let f = freq(22.235);
        let share = |a: LayeredPathBreakdown, b: LayeredPathBreakdown| {
            (a.attenuation.value() / b.attenuation.value() - 1.0).abs()
        };
        let up = |atmosphere: &LayeredAtmosphere<_>| atmosphere.earth_space(f, 0.0, 5.0).unwrap();
        assert!(
            share(
                up(&from_table),
                from_profile.earth_space(f, 0.0, 5.0).unwrap()
            ) < 1e-6
        );
        let to_3_km = from_table.slant_path(f, 0.0, 3_000.0, 1.0).unwrap();
        assert!(
            share(
                to_3_km,
                from_profile.slant_path(f, 0.0, 3_000.0, 1.0).unwrap()
            ) < 1e-6
        );
        let link = from_table.between(f, 2_000.0, 2_000.0, 150_000.0).unwrap();
        let own = from_profile
            .between(f, 2_000.0, 2_000.0, 150_000.0)
            .unwrap();
        assert_abs_diff_eq!(
            link.apparent_elevation_deg,
            own.apparent_elevation_deg,
            epsilon = 1e-5
        );
        assert!(share(link, own) < 1e-6);
    }

    /// Through a table of 32 levels sampled from the global reference
    /// atmosphere, the integral agrees with a finer rule (panels of 1.5 km
    /// with 16 nodes) to 10⁻¹¹ of the attenuation and the excess path length
    /// and 10⁻¹³ rad of the central angle, from the surface to the top at 1°
    /// and 30°, from 20 km to the top at 0.3°, from 10 to 12 km at 0.3° and
    /// for a dip from 2 km at −0.5° (this crate measured 1.6 × 10⁻¹³ and
    /// 5 × 10⁻¹⁵ rad on paths like these, at 22.235, 60 and 183.31 GHz).
    /// Read with its levels left unlisted, the same table is off by more than
    /// 10⁻⁵ from 20 km at 0.3° (measured 1.6 × 10⁻⁴).
    ///
    /// **Why:** each level is a change of slope of the interpolation, and a
    /// Gauss–Legendre panel across one loses its order.  A table whose
    /// `breakpoints_km` left its levels out, or listed them wrongly, loses
    /// three to four orders here; so, differently, does an interpolation with
    /// a kink inside an interval.
    #[test]
    fn a_table_is_integrated_as_accurately_as_the_profiles() {
        let table = sampled(&global(), &graded_levels_km(32));
        let f_ghz = 22.235;
        for (lower_km, upper_km, elevation) in [
            (0.0, 100.0, 1.0),
            (0.0, 100.0, 30.0),
            (20.0, 100.0, 0.3),
            (10.0, 12.0, 0.3),
            (2.0, 2.0, -0.5),
        ] {
            let what = format!("{lower_km}–{upper_km} km at {elevation}°");
            let standard = integral_with(
                &table,
                Quadrature::STANDARD,
                f_ghz,
                lower_km,
                upper_km,
                elevation,
            )
            .unwrap();
            let finer =
                integral_with(&table, REFERENCE, f_ghz, lower_km, upper_km, elevation).unwrap();
            assert_relative_eq!(
                standard.attenuation_db,
                finer.attenuation_db,
                max_relative = 1e-11
            );
            assert_relative_eq!(
                standard.excess_path_length_km,
                finer.excess_path_length_km,
                max_relative = 1e-11
            );
            assert_abs_diff_eq!(
                standard.central_angle_rad,
                finer.central_angle_rad,
                epsilon = 1e-13
            );
            assert!(standard.attenuation_db > 0.0, "{what}");
        }
        let unlisted = Relisted {
            table: &table,
            listed_km: Vec::new(),
        };
        let off = integral_with(&unlisted, Quadrature::STANDARD, f_ghz, 20.0, 100.0, 0.3).unwrap();
        let finer = integral_with(&table, REFERENCE, f_ghz, 20.0, 100.0, 0.3).unwrap();
        assert!((off.attenuation_db / finer.attenuation_db - 1.0).abs() > 1e-5);
    }

    /// `Duct` as a table: every 5 m from 5 to 200 m, across its trapping
    /// layer, whose least n·r then lies on the level at 80 m, and at 21
    /// heights from 0 to 100 km.
    fn surface_duct_table() -> crate::p676::TabulatedProfile {
        let mut heights: Vec<f64> = (1..=40).map(|j| 0.005 * f64::from(j)).collect();
        heights.extend([
            0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 8.0, 11.0, 15.0, 20.0, 23.0, 30.0, 40.0, 50.0,
            60.0, 70.0, 80.0, 90.0, 100.0,
        ]);
        heights.sort_by(f64::total_cmp);
        heights.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
        sampled(&Duct, &heights)
    }

    /// Through `sounding`, whose inversion traps the rays that leave 0.5 km
    /// nearly level: `slant_path` to 3 km and `earth_space` from 0.5 km give
    /// `None` at 0.1° and 0.35° and a path at 0.4° and 0.5°.  Between two
    /// endpoints at 0.9 km, above the inversion, `between` returns the
    /// highest of the rays a brute force finds (`the_highest_ray`, with the
    /// least n·r, on the level at 0.82 km, as its anchor) over 60,
    /// 100, 250 and 300 km, where over 250 km a second ray, some 0.26°
    /// lower, dips below the inversion and levels off in the moist layer; and
    /// `None` over 150 and 200 km, which no ray reaches.
    ///
    /// **Why:** a sounding with a trapping layer is the case where a table
    /// matters most.  A duct check that missed the least n·r on a level (a
    /// breakpoint, both of whose sides the integral checks) would give the
    /// trapped climbs a path; a solver that stopped at its first bracket, or
    /// took the ray nearest a first guess, returns the lower ray over 250 km;
    /// and one that bridged the ranges no ray reaches returns a ray that
    /// misses the far endpoint.
    #[test]
    fn a_sounding_with_a_trapping_layer_has_ducted_rays_and_several() {
        let table = sounding();
        let atmosphere = LayeredAtmosphere::new(table.clone());
        let f = freq(22.235);
        for elevation in [0.1, 0.35] {
            assert_eq!(atmosphere.slant_path(f, 500.0, 3_000.0, elevation), None);
            assert_eq!(atmosphere.earth_space(f, 500.0, elevation), None);
        }
        for elevation in [0.4, 0.5] {
            assert!(
                atmosphere
                    .slant_path(f, 500.0, 3_000.0, elevation)
                    .is_some()
            );
            assert!(atmosphere.earth_space(f, 500.0, elevation).is_some());
        }
        let anchors = trough_drops_km(&table, 0.9, 0.9);
        for range_km in [60.0, 100.0, 250.0, 300.0] {
            let (_, rays) = the_highest_ray(&table, 0.9, 0.9, range_km, &anchors);
            if range_km == 250.0 {
                assert_eq!(rays.len(), 2);
                assert!(rays[0] - rays[1] > 0.2, "{rays:?}");
            }
        }
        for range_km in [150.0, 200.0] {
            assert_eq!(atmosphere.between(f, 900.0, 900.0, range_km * 1e3), None);
        }
    }

    /// Where a table's least n·r lies on a level, the rays that pass it, or
    /// turn next to a level of the layer, agree with a finer rule to 0.05 mm
    /// at the far end and 10⁻⁸ of the attenuation at 22.235 GHz: `between`'s
    /// rays through `elevated_duct_table` (level at 2.1 km over 314.8 km, at
    /// 2.5 km over 420 km, from 1.9 to 2.5 km over 137 km), `sounding` (level
    /// at 0.9 km over 250 and 306.6 km, from 0.5 to 1.5 km over 176 km) and
    /// `surface_duct_table` (level at 100 m over 60, 65 and 72.1 km, from
    /// 50 to 200 m over 109.3 km), and climbs through `sounding` to 3 km that
    /// start inside its inversion, below the least n·r on the level at
    /// 0.82 km (from 0.81 km at 0.39° to 0.45°, from 0.815 km at 0.26° and
    /// 0.3°), traced by the standard rule and by panels of 0.25 km with 16
    /// nodes that also end 1 m, 1 cm, 0.1 mm and so on down to 1 nm on either
    /// side of every level.  (This crate measured the standard rule on 122
    /// rays of `between` through these tables against an evaluation of the
    /// tables in 40-digit arithmetic: the far end within 0.13 mm, and within
    /// 0.02 mm but for rays that turn a few micrometres below a level.  None
    /// of those rays, and none here, ends inside a layer where n·r falls with
    /// height, where a leg that arrives nearly level is less accurate: see
    /// `LayeredAtmosphere`'s docs, under Profiles with a duct.)
    ///
    /// **Why:** these are the rays the table's interpolation makes hard: n·r
    /// has a corner at each level, and below the least one it falls with
    /// height toward it, so 1/sin φ peaks at the top of that panel; above it
    /// n·r can rise too slowly for the floor of the continuation below a
    /// breakpoint; and within a layer of levels 5 m apart an anchor has no
    /// room for the 2 m steps of its curvature.  Integrated with the
    /// substitution about a point below the panel, the far end is 2.3 km off
    /// over 314.8 km at 2.1 km; with that panel turned over past an edge but
    /// not from the start of a leg, a climb from 0.81 km at 0.39° is 3.6 m
    /// off and one from 0.815 km at 0.26° 1.9 m; with the floor of the
    /// continuation at a level, 0.34 m off over 60 km at 100 m; with no
    /// curvature at the anchor, 2.8 mm off there.
    #[test]
    fn the_rays_past_a_least_n_r_on_a_level_agree_with_a_finer_rule() {
        fn graded(table: &crate::p676::TabulatedProfile) -> Vec<f64> {
            let heights = table.heights_km();
            let mut listed = table.breakpoints_km();
            for (k, &h) in heights.iter().enumerate() {
                let below = if k > 0 { heights[k - 1] } else { 0.0 };
                let above = heights.get(k + 1).copied().unwrap_or(h);
                for j in 3..=12 {
                    for x in [h - 10_f64.powi(-j), h + 10_f64.powi(-j)] {
                        if x > below && x < above && x > 0.0 {
                            listed.push(x);
                        }
                    }
                }
            }
            listed.sort_by(f64::total_cmp);
            listed
        }
        let finer_rule = Quadrature {
            panel_km: 0.25,
            half_rule: &GAUSS_LEGENDRE_16,
            breakpoints: true,
        };
        let cases: [(crate::p676::TabulatedProfile, f64, f64, &[f64]); 3] = [
            (elevated_duct_table(), 2.1, 2.1, &[314.8]),
            (elevated_duct_table(), 2.5, 2.5, &[420.0]),
            (elevated_duct_table(), 1.9, 2.5, &[137.0]),
        ];
        let more: [(crate::p676::TabulatedProfile, f64, f64, &[f64]); 4] = [
            (sounding(), 0.9, 0.9, &[250.0, 306.6]),
            (sounding(), 0.5, 1.5, &[176.0]),
            (surface_duct_table(), 0.1, 0.1, &[60.0, 65.0, 72.1]),
            (surface_duct_table(), 0.05, 0.2, &[109.3]),
        ];
        let mut checked = 0;
        for (table, lower_km, upper_km, ranges_km) in cases.into_iter().chain(more) {
            let finer = Relisted {
                listed_km: graded(&table),
                table: &table,
            };
            let pair = EndpointPair::new(&table, lower_km, upper_km).unwrap();
            for &range_km in ranges_km {
                let what = format!("{lower_km}–{upper_km} km over {range_km} km");
                let psi = chord_central_angle(lower_km, upper_km, range_km).unwrap();
                let elevation = pair.elevation_for(psi).unwrap_or_else(|| panic!("{what}"));
                let standard = pair.totals(elevation, line_sums(22.235)).unwrap();
                let fine = Column::new(&finer, finer_rule, lower_km, upper_km)
                    .unwrap()
                    .totals(elevation, &mut line_sums(22.235))
                    .unwrap();
                let far_km =
                    (standard.central_angle_rad - fine.central_angle_rad).abs() * pair.r_upper_km;
                assert!(far_km < 5e-8, "{what}: {} mm", far_km * 1e6);
                assert_relative_eq!(
                    standard.attenuation_db,
                    fine.attenuation_db,
                    max_relative = 1e-8
                );
                checked += 1;
            }
        }
        assert_eq!(checked, 10);
        // Climbs that start between two levels below a least n·r on a level,
        // over which G falls from the start toward it.
        let table = sounding();
        let finer = Relisted {
            listed_km: graded(&table),
            table: &table,
        };
        let (upper_km, climbs): (f64, [(f64, &[f64]); 2]) =
            (3.0, [(0.81, &[0.39, 0.42, 0.45]), (0.815, &[0.26, 0.3])]);
        for (lower_km, elevations) in climbs {
            for &elevation in elevations {
                let what = format!("{lower_km}–{upper_km} km at {elevation}°");
                let standard = integral_with(
                    &table,
                    Quadrature::STANDARD,
                    22.235,
                    lower_km,
                    upper_km,
                    elevation,
                )
                .unwrap_or_else(|| panic!("{what}"));
                let fine = Column::new(&finer, finer_rule, lower_km, upper_km)
                    .unwrap()
                    .totals(elevation, &mut line_sums(22.235))
                    .unwrap();
                let far_km = (standard.central_angle_rad - fine.central_angle_rad).abs()
                    * (EARTH_RADIUS_KM + upper_km);
                assert!(far_km < 5e-8, "{what}: {} mm", far_km * 1e6);
                assert_relative_eq!(
                    standard.attenuation_db,
                    fine.attenuation_db,
                    max_relative = 1e-8
                );
                checked += 1;
            }
        }
        assert_eq!(checked, 15);
    }

    /// Through `GradientLayer` of 2 g/m³ at 1 km sampled every 5 m across
    /// its layer, whose least n·r then lies on the level at 1.02 km, above
    /// n·r at a lower endpoint at 0.95 km: from 0.95 to 1.2 km over
    /// 131.54 km, `between` returns the highest of the three rays a brute
    /// force finds, one that leaves just below 0° (−0.005°) and passes that
    /// least n·r nearly level, and not the lowest, 0.29° lower, which dips
    /// into the moist layer.
    ///
    /// **Why:** ψ can peak just below 0°, before the first even step of the
    /// scan, where the dipping rays pass a least n·r above the lower endpoint
    /// nearly level; the scan searches there for a trough, and a least n·r on
    /// a level of a table is no trough, since it lies on a breakpoint.  A scan
    /// that searched below 0° for troughs alone returns the lowest ray.
    #[test]
    fn a_least_n_r_on_a_level_above_the_endpoint_is_searched_below_0_deg() {
        let layer = GradientLayer {
            extra_g_m3: 2.0,
            centre_km: 1.0,
            width_km: 0.02,
        };
        let mut heights: Vec<f64> = (0..=80).map(|j| 0.8 + 0.005 * f64::from(j)).collect();
        heights.extend([
            0.0, 0.25, 0.5, 1.5, 2.0, 3.0, 5.0, 8.0, 11.0, 15.0, 20.0, 23.0, 30.0, 40.0, 50.0,
            60.0, 70.0, 80.0, 90.0, 100.0,
        ]);
        heights.sort_by(f64::total_cmp);
        heights.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
        let table = sampled(&layer, &heights);
        let (got, rays) = the_highest_ray(&table, 0.95, 1.2, 131.54, &[]);
        assert!(got < 0.0 && got > -0.01, "{got}°");
        assert!(rays.len() == 3 && got - rays[2] > 0.2, "{rays:?}");
    }

    /// `GradientLayer` of `extra_g_m3` at 1 km as a table: every 5 m from
    /// 0.8 to 1.2 km, across its layer, and at 21 heights from 0 to 100 km.
    fn gradient_layer_table(extra_g_m3: f64) -> crate::p676::TabulatedProfile {
        let layer = GradientLayer {
            extra_g_m3,
            centre_km: 1.0,
            width_km: 0.02,
        };
        let mut heights: Vec<f64> = (0..=80).map(|j| 0.8 + 0.005 * f64::from(j)).collect();
        heights.extend([
            0.0, 0.25, 0.5, 1.5, 2.0, 3.0, 5.0, 8.0, 11.0, 15.0, 20.0, 23.0, 30.0, 40.0, 50.0,
            60.0, 70.0, 80.0, 90.0, 100.0,
        ]);
        heights.sort_by(f64::total_cmp);
        heights.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
        sampled(&layer, &heights)
    }

    /// The central angle (rad) and the path length ∫ dh / sin φ (km, the
    /// attenuation with γ = 1 dB/km) of the ray from `lower_km` to
    /// `upper_km` at `elevation_deg`, by the integral.
    fn angle_and_length<P: VerticalProfile>(
        profile: &P,
        lower_km: f64,
        upper_km: f64,
        elevation_deg: f64,
    ) -> (f64, f64) {
        let totals = integrated_path(profile, |_| 1.0, lower_km, upper_km, elevation_deg)
            .unwrap_or_else(|| panic!("{lower_km}–{upper_km} km at {elevation_deg}°"));
        (totals.central_angle_rad, totals.attenuation_db)
    }

    /// A profile behind a reference to the trait, which reads it as it is.
    struct DynProfile<'a>(&'a dyn VerticalProfile);

    impl VerticalProfile for DynProfile<'_> {
        fn at(&self, height_km: f64) -> Option<ProfilePoint> {
            self.0.at(height_km)
        }
        fn top_km(&self) -> f64 {
            self.0.top_km()
        }
        fn surface_km(&self) -> f64 {
            self.0.surface_km()
        }
        fn breakpoints_km(&self) -> Vec<f64> {
            self.0.breakpoints_km()
        }
    }

    /// `ElevatedDuct` as a coarser table: every 25 m from 1.9 to 2.2 km, with
    /// one more level inside the falling part of its trapping layer, at
    /// 2.0301 km, and at 21 heights from 0 to 100 km.
    fn coarse_duct_table() -> crate::p676::TabulatedProfile {
        let mut heights: Vec<f64> = (0..=12).map(|j| 1.9 + 0.025 * f64::from(j)).collect();
        heights.extend([
            2.0301, 0.0, 0.25, 0.5, 1.0, 1.5, 3.0, 5.0, 8.0, 11.0, 15.0, 20.0, 23.0, 30.0, 40.0,
            50.0, 60.0, 70.0, 80.0, 90.0, 100.0,
        ]);
        heights.sort_by(f64::total_cmp);
        heights.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
        sampled(&ElevatedDuct, &heights)
    }

    /// `ElevatedDuct` with 0.02 g/m³ less water vapour above 2.02 km, inside
    /// the falling part of its trapping layer, a height it lists as a
    /// breakpoint: n·r steps down there by about 0.8 mm.
    struct StepInDuct;

    impl VerticalProfile for StepInDuct {
        fn at(&self, height_km: f64) -> Option<ProfilePoint> {
            let point = ElevatedDuct.at(height_km)?;
            Some(if height_km > 2.02 {
                ProfilePoint {
                    water_vapour_density_g_m3: point.water_vapour_density_g_m3 - 0.02,
                    ..point
                }
            } else {
                point
            })
        }
        fn top_km(&self) -> f64 {
            100.0
        }
        fn breakpoints_km(&self) -> Vec<f64> {
            let mut listed = global().breakpoints_km();
            listed.push(2.02);
            listed.sort_by(f64::total_cmp);
            listed
        }
    }

    /// Legs that end nearly level at an endpoint where n·r falls with height
    /// agree with evaluations of the same profiles in 40-digit arithmetic
    /// (this crate's, with panels graded geometrically toward both ends of
    /// each leg, about every level of a table and every least n·r), whose
    /// central angle and path length are pinned here, each ray within a few
    /// times the gap this crate measured for it (at most 0.047 mm, most
    /// within 10⁻⁴ mm; the path length within 3 × 10⁻¹⁰ of its value).  The
    /// rays: level links from inside the trapping layers of `ElevatedDuct`
    /// (2.0058 and 2.0334 km, K = 10⁻⁵ km), of `elevated_duct_table`
    /// (2.035 km at −0.005°), of `GradientLayer` of 2 g/m³ (1.0164 km,
    /// K = 10⁻⁷ and 10⁻¹¹ km; 0.9836 km, 3.6 m above the local maximum of n·r
    /// at the layer's base, K = 10⁻³ km), of its table (0.984 km,
    /// K = 10⁻⁹ km, 1 m below a level) and of the table of the layer of
    /// 3 g/m³ (1.028 km, K = 10⁻⁵ km), from inside the inversion of `sounding`
    /// (0.81 km at −0.05°), and from 1 cm and 8 cm below the least n·r of
    /// `ElevatedDuct` (2.03787 km at K = 10⁻⁵ km and 2.0378 km at
    /// K = 10⁻³ km); level links from 10⁻¹¹ km above a level inside the
    /// falling part of `coarse_duct_table` (2.0301 km, at −0.0002°) and of
    /// `elevated_duct_table` (2.02 km, at −0.0002°), and from above the step
    /// of `StepInDuct` (2.02 km + 10⁻¹¹ km at −0.002°, and 2.021 km at
    /// −0.02°); a climb that arrives there, from 1.99 to 2.0242 km through
    /// `ElevatedDuct` with G = 10⁻⁷ km at its end; and a dip from 2.035 km
    /// through the elevated-duct table up to 2.535 km, whose leg down ends in
    /// the layer.
    ///
    /// **Why:** where n·r falls toward the end of a leg, G falls to its value
    /// at the end and 1/sin φ peaks there, over a height of about G/s, far
    /// less than a panel, or over √(2G/q) just below a least n·r, where G
    /// curves up.  With the panels about the turning point alone, as every
    /// other leg takes them, these rays were 3.4 mm to 4.1 km off at the far
    /// end and up to 5.7 % off in the path length, save the two from just
    /// above a level of a table, whose panel below the level is integrated
    /// about that level's own point where G falls to 0.  A leg that ran only
    /// its last panel about the point where G, continued up from the end,
    /// falls to 0 left the first eight up to 65 mm off, since the panel
    /// before it still spans the layer; heights graded toward the end but no
    /// such point, several millimetres.  Heights graded from that point
    /// alone and not from the scale of the curvature leave the rays below
    /// the least n·r 0.43 m and 12 m off; the curvature left out of the rise
    /// as well, 0.31 m and 9.7 m, and 0.1 mm at 0.9836 km; heights graded
    /// past the level below the end with the end's own rise, 0.13 mm at
    /// 0.984 km; heights graded no farther than the next listed breakpoint
    /// below the end, 45 m at 2.021 km; the end's slope read across a level
    /// up to 10⁻¹⁰ km below the end, 3.7 mm and 0.42 mm above the levels;
    /// and the rule dropped for a part of the profile thinner than that above
    /// the step, 2.5 km.
    #[test]
    fn a_leg_that_ends_nearly_level_where_n_r_falls_agrees_with_a_40_digit_evaluation() {
        let layer_2 = GradientLayer {
            extra_g_m3: 2.0,
            centre_km: 1.0,
            width_km: 0.02,
        };
        let (table, coarse) = (elevated_duct_table(), coarse_duct_table());
        let (layer_2_table, layer_3) = (gradient_layer_table(2.0), gradient_layer_table(3.0));
        // (lower km, upper km, elevation °, (ψ, ∫ dh / sin φ) here, and in
        // 40 digits: ψ rad, path km; and the tolerances: far end mm, share
        // of the path).
        type Case = (f64, f64, f64, (f64, f64), f64, f64, f64, f64);
        let cases: [Case; 17] = [
            (
                2.0334,
                2.0334,
                -0.003_209_312_348_155_748_3,
                angle_and_length(&ElevatedDuct, 2.0334, 2.0334, -0.003_209_312_348_155_748_3),
                0.030_186_657_937_348_642,
                192.375_073_021_817_1,
                1e-4,
                1e-12,
            ),
            (
                2.035,
                2.035,
                -0.005,
                angle_and_length(&table, 2.035, 2.035, -0.005),
                0.030_391_177_227_827_05,
                193.678_465_767_542_4,
                5e-5,
                1e-12,
            ),
            (
                1.0164,
                1.0164,
                -0.000_320_950_977_116_564_7,
                angle_and_length(&layer_2, 1.0164, 1.0164, -0.000_320_950_977_116_564_7),
                0.029_320_364_060_813_86,
                186.829_194_517_691_04,
                2e-3,
                1e-11,
            ),
            (
                1.0164,
                1.0164,
                -0.000_003_209_509_771_161_451_6,
                angle_and_length(&layer_2, 1.0164, 1.0164, -0.000_003_209_509_771_161_451_6),
                0.029_487_030_116_747_734,
                187.891_193_350_214_2,
                6e-2,
                4e-10,
            ),
            (
                1.028,
                1.028,
                -0.003_209_507_705_045_627,
                angle_and_length(&layer_3, 1.028, 1.028, -0.003_209_507_705_045_627),
                0.025_777_404_874_315_415,
                164.253_250_987_271_46,
                3e-4,
                2e-12,
            ),
            (
                0.81,
                0.81,
                -0.05,
                angle_and_length(&sounding(), 0.81, 0.81, -0.05),
                0.022_773_344_044_150_733,
                145.104_546_665_315_9,
                1e-4,
                1e-12,
            ),
            (
                1.99,
                2.0242,
                0.568_812_290_983_093_6,
                angle_and_length(&ElevatedDuct, 1.99, 2.0242, 0.568_812_290_983_093_6),
                0.000_952_940_378_612_896_8,
                6.073_234_948_605_353,
                5e-5,
                5e-12,
            ),
            (
                2.035,
                2.535,
                -0.023,
                angle_and_length(&table, 2.035, 2.535, -0.023),
                0.047_860_387_732_149_48,
                305.014_570_267_060_9,
                2e-4,
                1e-12,
            ),
            (
                0.9836,
                0.9836,
                -0.032_095_084_771_399_74,
                angle_and_length(&layer_2, 0.9836, 0.9836, -0.032_095_084_771_399_74),
                0.011_249_342_940_413_406,
                71.680_531_971_278_71,
                1e-3,
                1e-11,
            ),
            (
                0.984,
                0.984,
                -3.209_508_452_103_729e-5,
                angle_and_length(&layer_2_table, 0.984, 0.984, -3.209_508_452_103_729e-5),
                0.023_641_263_423_429_707,
                150.641_644_670_168_72,
                8e-2,
                1e-9,
            ),
            (
                2.0058,
                2.0058,
                -0.003_209_233_695_698_366,
                angle_and_length(&ElevatedDuct, 2.0058, 2.0058, -0.003_209_233_695_698_366),
                0.010_844_387_892_671_198,
                69.111_058_375_003_38,
                2e-4,
                2e-12,
            ),
            (
                2.03787,
                2.03787,
                -0.003_209_312_888_873_987_6,
                angle_and_length(
                    &ElevatedDuct,
                    2.03787,
                    2.03787,
                    -0.003_209_312_888_873_987_6,
                ),
                0.035_540_680_715_105_53,
                226.496_418_193_239_4,
                1e-3,
                3e-12,
            ),
            (
                2.0378,
                2.0378,
                -0.032_093_129_302_770_42,
                angle_and_length(&ElevatedDuct, 2.0378, 2.0378, -0.032_093_129_302_770_42),
                0.031_325_669_247_263_71,
                199.633_975_810_531,
                1e-4,
                1e-12,
            ),
            (
                2.030_100_000_01,
                2.030_100_000_01,
                -0.0002,
                angle_and_length(&coarse, 2.030_100_000_01, 2.030_100_000_01, -0.0002),
                0.028_913_126_377_391_525,
                184.258_911_311_118_17,
                2e-4,
                1e-12,
            ),
            (
                2.020_000_000_01,
                2.020_000_000_01,
                -0.0002,
                angle_and_length(&table, 2.020_000_000_01, 2.020_000_000_01, -0.0002),
                0.024_399_537_121_776_622,
                155.495_238_931_992_87,
                5e-4,
                3e-12,
            ),
            (
                2.020_000_000_01,
                2.020_000_000_01,
                -0.002,
                angle_and_length(&StepInDuct, 2.020_000_000_01, 2.020_000_000_01, -0.002),
                0.024_334_826_662_994_666,
                155.082_833_088_870_87,
                1e-4,
                1e-12,
            ),
            (
                2.021,
                2.021,
                -0.02,
                angle_and_length(&StepInDuct, 2.021, 2.021, -0.02),
                0.025_021_734_306_323_578,
                159.460_248_428_096_12,
                1e-4,
                1e-12,
            ),
        ];
        for (
            lower_km,
            upper_km,
            elevation,
            (psi, length_km),
            want_psi,
            want_length_km,
            mm,
            share,
        ) in cases
        {
            let what = format!("{lower_km}–{upper_km} km at {elevation}°");
            let far_mm = (psi - want_psi).abs() * (EARTH_RADIUS_KM + upper_km) * 1e6;
            assert!(far_mm < mm, "{what}: {far_mm} mm");
            assert_relative_eq!(length_km, want_length_km, max_relative = share);
        }
    }

    /// The rays that end just above a level of a table inside the falling
    /// part of a trapping layer, or just above a listed step there, agree with
    /// the 40-digit evaluation on either side of the 10⁻¹⁰ km at which the
    /// rule stops reading the end's own part of the profile and reads the
    /// part below the breakpoint: level links from 10⁻¹³, 5 × 10⁻¹¹,
    /// 0.99 × 10⁻¹⁰ and 1.01 × 10⁻¹⁰ km above the level at 2.0301 km of
    /// `coarse_duct_table` at −0.0002° and above the step at 2.02 km of
    /// `StepInDuct` at −0.002°, within 5 × 10⁻⁴ mm at the far end (this crate
    /// measured at most 1.3 × 10⁻⁴ mm) and 10⁻¹¹ of the path length; and the
    /// far ends at 0.999, 1 and 1.001 × 10⁻¹⁰ km above those breakpoints lie
    /// within 1 µm of a straight line (measured 0.02 µm; the far end moves by
    /// some 55 µm over those steps).
    ///
    /// **Why:** a level that lies less than a few units in the last place
    /// below the end is the end, but above it the sliver of the part the end
    /// stands in carries its own slope.  A rule that took a level up to
    /// 10⁻¹⁰ km below the end for the end itself, and read the end's slope
    /// across it, put the rays above the level at 2.0301 km up to 36 mm off;
    /// one that dropped the rule for a sliver that thin left the rays above
    /// the step 2.5 km off, and, reading the curvature over points
    /// 2 × 10⁻¹¹ km apart at its full weight, where it is the rounding of G,
    /// jumped to 0.18 km off at 1.01 × 10⁻¹⁰ km.
    #[test]
    fn a_ray_that_ends_just_above_a_level_where_n_r_falls_agrees_across_the_threshold() {
        let coarse = coarse_duct_table();
        // (profile, breakpoint km, elevation °, [(offset km, ψ rad, path km)]).
        type Rays = [(f64, f64, f64); 4];
        let cases: [(&dyn VerticalProfile, f64, f64, Rays); 2] = [
            (
                &coarse,
                2.0301,
                -0.0002,
                [
                    (1e-13, 0.028_913_125_526_822_46, 184.258_905_890_415_95),
                    (5e-11, 0.028_913_129_813_794_885, 184.258_933_211_420_07),
                    (0.99e-10, 0.028_913_134_022_919_132, 184.258_960_036_295_4),
                    (1.01e-10, 0.028_913_134_194_724_886, 184.258_961_131_218_63),
                ],
            ),
            (
                &StepInDuct,
                2.02,
                -0.002,
                [
                    (1e-13, 0.024_334_826_573_349_698, 155.082_832_517_564_3),
                    (5e-11, 0.024_334_827_025_176_437, 155.082_835_397_051_95),
                    (0.99e-10, 0.024_334_827_468_810_72, 155.082_838_224_329_18),
                    (1.01e-10, 0.024_334_827_486_919, 155.082_838_339_733_1),
                ],
            ),
        ];
        for (profile, level_km, elevation, rays) in cases {
            let profile = DynProfile(profile);
            for (offset_km, want_psi, want_length_km) in rays {
                let h = level_km + offset_km;
                let (psi, length_km) = angle_and_length(&profile, h, h, elevation);
                let far_mm = (psi - want_psi).abs() * (EARTH_RADIUS_KM + h) * 1e6;
                assert!(far_mm < 5e-4, "{h} km at {elevation}°: {far_mm} mm");
                assert_relative_eq!(length_km, want_length_km, max_relative = 1e-11);
            }
            let across = far_ends_mm(&profile, 2, |u| {
                let h = level_km + (0.999 + 0.002 * u) * 1e-10;
                (h, h, elevation)
            });
            let bend = largest_second_difference(&across);
            assert!(bend < 1e-3, "{level_km} km: {bend} mm");
        }
    }

    /// In the ITU-R P.835-7 profiles every leg ends where n·r rises with
    /// height, so no leg takes the panels of a leg that ends where n·r falls:
    /// climbs, dips and level links in the global profile and the seasonal
    /// ones at 45° in summer and 60° in winter, from and to endpoints on,
    /// next to (3 and 5 units in the last place, 1 µm and 1 mm) and away
    /// from their breakpoints, and two `between` calls, give the bits of the
    /// integral without that rule (pinned here: the attenuation at
    /// 22.235 GHz, the central angle and the excess path length); and the
    /// same calls, with level links, climbs from the surface and `between`
    /// calls ending 5 to 30 units in the last place and 10⁻¹⁴ to
    /// 5 × 10⁻¹¹ km above breakpoints of the global profile (11.019, 23.3,
    /// 51.4, 71.8, 86 and 91 km) and of the seasonal ones (10 and 15 km),
    /// give the same bits with the rule left out (`END_RULE_OFF`).
    ///
    /// **Why:** the rule decides from the slope of G at the end, which the
    /// rounding of the heights can reverse over points a few units in the
    /// last place apart.  A rule that read that slope with its sign
    /// reversed, or that graded the panels toward every end, would move the
    /// pinned results; one that read it over a part of the profile thinner
    /// than `END_PANEL_MIN_KM` above a breakpoint applies at 5 to 30 units in
    /// the last place above the breakpoints at 51.4, 71.8, 86 and 91 km and
    /// at 10 km in summer, where G rounds by some 10⁻¹⁴ km.
    #[test]
    fn the_reference_atmospheres_keep_the_rule_free_integral_bit_for_bit() {
        use crate::p835::Season;
        let f = freq(22.235);
        let global = LayeredAtmosphere::default();
        let summer =
            LayeredAtmosphere::new(ReferenceAtmosphere::seasonal(45.0, Season::Summer).unwrap());
        let winter =
            LayeredAtmosphere::new(ReferenceAtmosphere::seasonal(60.0, Season::Winter).unwrap());
        let above =
            |km: f64, ulps: i64| 1_000.0 * f64::from_bits(km.to_bits().wrapping_add_signed(ulps));
        let breaks = ReferenceAtmosphere::global().breakpoints_km();
        let near = |target: f64| {
            breaks
                .iter()
                .copied()
                .find(|b| (b - target).abs() < 1e-2)
                .unwrap()
        };
        let (b11, b20, b23) = (near(11.019), near(20.063), near(23.3065));
        let cases: [(Option<LayeredPathBreakdown>, Option<[u64; 3]>); 12] = [
            (
                global.slant_path(f, 0.0, 3_000.0, 1.0),
                Some([0x402dae7558887fd0, 0x3f9395f0c67fe87d, 0x40402ed7ea27decb]),
            ),
            (
                global.slant_path(f, 2_000.0, 2_000.0, -0.3),
                Some([0x401ee12d3e435323, 0x3f8ac33e772b36ff, 0x40344c968a9840b6]),
            ),
            (
                global.slant_path(f, above(b11, 0), 13_000.0, -0.01),
                Some([0x3fe0fa95d01fb238, 0x3f9ac07bb8654b5f, 0x40288ee3e64428ec]),
            ),
            (
                global.slant_path(f, above(b20, 5), above(b20, 5), -0.001),
                None,
            ),
            (
                global.slant_path(f, 15_000.0, above(b20, 5), 0.2),
                Some([0x3fc31b426a7b9551, 0x3fa300e4dbf00060, 0x401fc11892af7f85]),
            ),
            (
                global.slant_path(f, 1_000.0 * b23 + 1e-6, 1_000.0 * b23 + 1e-6, -0.002),
                Some([0x3eff277d636a9e16, 0x3f128542f11262ef, 0x3f75989d8c552086]),
            ),
            (
                global.earth_space(f, 12_000.0, -1.0),
                Some([0x3ff29210cd061b7d, 0x3fc808aeacdc4d61, 0x403ed55049865c77]),
            ),
            (
                global.between(f, 10_000.0, 10_000.0, 250e3),
                Some([0x3ffbf35c3b62bda8, 0x3fa40f92e180a219, 0x4039654d558a340d]),
            ),
            (
                summer.slant_path(f, 15_000.001, 17_000.0, -0.02),
                Some([0x3fb479c045e0532d, 0x3f9aca50f43eada3, 0x401dea9bb254b1f1]),
            ),
            (
                summer.slant_path(f, 14_999.999, 14_999.999, -0.01),
                Some([0x3f6634863319bf9a, 0x3f37fbc7cbe4f8c1, 0x3fbd60ea45527a99]),
            ),
            (
                winter.slant_path(f, above(8.5, 3), above(8.5, 3), -0.001),
                Some([0x3f49de04f6d672d5, 0x3f03ffa05f827fcd, 0x3f9ac2237f69ffc7]),
            ),
            (
                winter.between(f, 8_500.0, 10_000.0, 180e3),
                Some([0x3fe07abc45c02587, 0x3f9ce39c6895ee75, 0x40325f8729ab9526]),
            ),
        ];
        let bits = |got: Option<LayeredPathBreakdown>| {
            got.map(|p| {
                [
                    p.attenuation.value().to_bits(),
                    p.central_angle_rad.to_bits(),
                    p.excess_path_length_m.to_bits(),
                    p.bending_rad.to_bits(),
                ]
            })
        };
        for (k, (got, want)) in cases.into_iter().enumerate() {
            assert_eq!(bits(got).map(|b| [b[0], b[1], b[2]]), want, "case {k}");
        }
        // Every call here, with the rule in and with it left out.
        let (b51, b72) = (near(51.413), near(71.802));
        let calls = |off: bool| {
            super::integral::END_RULE_OFF.with(|cell| cell.set(off));
            let mut got = Vec::new();
            let steps = [
                (&global, b11),
                (&global, b23),
                (&global, b51),
                (&global, b72),
                (&global, 86.0),
                (&global, 91.0),
                (&summer, 10.0),
                (&summer, 15.0),
                (&winter, 10.0),
            ];
            for (atmosphere, b_km) in steps {
                let ulps = [5, 7, 10, 30].map(|n| f64::from_bits(b_km.to_bits() + n));
                let offsets = [1e-14, 1e-12, 5e-11].map(|offset_km| b_km + offset_km);
                for h_km in ulps.into_iter().chain(offsets) {
                    let m = 1_000.0 * h_km;
                    for elevation in [-1e-4, -0.01, -0.5] {
                        got.push(bits(atmosphere.slant_path(f, m, m, elevation)));
                    }
                    for elevation in [0.05, 1.0, 10.0] {
                        got.push(bits(atmosphere.slant_path(f, 0.0, m, elevation)));
                    }
                    got.push(bits(atmosphere.slant_path(f, m - 5_000.0, m, 0.2)));
                    got.push(bits(atmosphere.between(f, m, m, 150e3)));
                }
            }
            got.push(bits(global.slant_path(f, 0.0, 3_000.0, 1.0)));
            got.push(bits(global.slant_path(f, 2_000.0, 2_000.0, -0.3)));
            got.push(bits(global.earth_space(f, 12_000.0, -1.0)));
            got.push(bits(global.between(f, 10_000.0, 10_000.0, 250e3)));
            got.push(bits(winter.between(f, 8_500.0, 10_000.0, 180e3)));
            super::integral::END_RULE_OFF.with(|cell| cell.set(false));
            got
        };
        let (with_rule, without) = (calls(false), calls(true));
        assert!(with_rule.iter().filter(|b| b.is_some()).count() > 100);
        assert_eq!(with_rule, without);
    }

    /// The far end of `n + 1` rays of the integral (mm, the central angle
    /// times the upper radius), whose endpoints and elevation `ray` gives
    /// for j = 0 to n.
    fn far_ends_mm<P: VerticalProfile>(
        profile: &P,
        n: u32,
        ray: impl Fn(f64) -> (f64, f64, f64),
    ) -> Vec<f64> {
        (0..=n)
            .map(|j| {
                let (lower_km, upper_km, elevation) = ray(f64::from(j) / f64::from(n));
                let totals = integrated_path(profile, |_| 0.0, lower_km, upper_km, elevation)
                    .unwrap_or_else(|| panic!("{lower_km}–{upper_km} km at {elevation}°"));
                totals.central_angle_rad * (EARTH_RADIUS_KM + upper_km) * 1e6
            })
            .collect()
    }

    /// The largest second difference of `values`.
    fn largest_second_difference(values: &[f64]) -> f64 {
        values
            .windows(3)
            .map(|w| (w[0] - 2.0 * w[1] + w[2]).abs())
            .fold(0.0, f64::max)
    }

    /// The rays that end where n·r falls with height move continuously with
    /// the endpoint height and the elevation, where the panels of such legs
    /// take over or change: level links through `ElevatedDuct` at −0.02°,
    /// with the endpoint across the height at the base of its trapping layer
    /// where n·r turns from rising to falling (steps of 10⁻¹³ km), whose far
    /// ends lie within 5 µm of a straight line through their neighbours
    /// (measured 1.4 µm, the noise of the profile's rounding), and the same
    /// at −0.01° over steps of 10⁻¹¹ km within 0.05 mm (measured 7.5 µm, the
    /// same noise, larger for a ray nearer level); level links
    /// at 2.02 km at elevations across −0.001°, where the point at which G
    /// falls to 0 passes 1 mm above the end (steps of 10⁻⁶°), within 2 µm
    /// (measured 1.0 µm, mostly the curvature of the far end); and level
    /// links through `elevated_duct_table` with the endpoint across its level
    /// at 2.02 km at −0.002° (steps of 5 × 10⁻¹³ km), whose far end has a
    /// corner there, as the table has, and no step: its change from one
    /// height to the next keeps within 0.1 µm of one value below the level
    /// and of another above it.  And across 40 neighbouring `f64` elevations
    /// and 40 neighbouring `f64` endpoint heights of level links through
    /// `ElevatedDuct` from 2, 2.02, 2.03 and 2.035 km, the far end lies
    /// within 2 µm of a straight line through its neighbours (measured
    /// 0.8 µm, the rounding of the profile).
    ///
    /// **Why:** the rule's panels come from the profile, the end and the
    /// ray's G there alone, and change only where their panel has no width
    /// or its form tends to the plain one.  Heights graded from 1 mm below
    /// the end whatever that point's height, which appear at once where n·r
    /// starts to fall, step the far end by 1.1 mm there at −0.01°; that point
    /// taken from a second fit, whose slope need not vanish where the first
    /// does, by 13 µm at −0.002°; and a rule whose graded heights came in at a
    /// level would step the far end there.
    #[test]
    fn the_rays_that_end_where_n_r_falls_move_continuously() {
        let base_km = 1.992_171_831_273;
        let across_base = far_ends_mm(&ElevatedDuct, 20, |u| {
            let h = base_km + 2e-12 * u;
            (h, h, -0.02)
        });
        let jump = largest_second_difference(&across_base);
        assert!(jump < 5e-3, "{jump} mm");
        let nearer_level = far_ends_mm(&ElevatedDuct, 20, |u| {
            let h = 1.992_171_831_2 + 2e-10 * u;
            (h, h, -0.01)
        });
        let jump = largest_second_difference(&nearer_level);
        assert!(jump < 5e-2, "{jump} mm");
        let across_1_mm = far_ends_mm(&ElevatedDuct, 30, |u| (2.02, 2.02, -0.001 - 3e-5 * u));
        let jump = largest_second_difference(&across_1_mm);
        assert!(jump < 2e-3, "{jump} mm");
        let table = elevated_duct_table();
        let across_level = far_ends_mm(&table, 20, |u| {
            let h = 2.02 + 1e-11 * (u - 0.5);
            (h, h, -0.002)
        });
        let changes: Vec<f64> = across_level.windows(2).map(|w| w[1] - w[0]).collect();
        let (below, above) = changes.split_at(10);
        for side in [below, above] {
            let (least, most) = side
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &c| {
                    (a.min(c), b.max(c))
                });
            assert!(most - least < 1e-4, "{side:?}");
        }
        let next = |x: f64, n: f64| f64::from_bits(x.to_bits() + n.round() as u64);
        for (h, elevation) in [
            (2.0_f64, -0.02_f64),
            (2.02, -0.002),
            (2.03, -0.0002),
            (2.035, -0.002),
        ] {
            let by_elevation =
                far_ends_mm(&ElevatedDuct, 39, |u| (h, h, next(elevation, 39.0 * u)));
            let by_height = far_ends_mm(&ElevatedDuct, 39, |u| {
                let h = next(h, 39.0 * u);
                (h, h, elevation)
            });
            for ends in [by_elevation, by_height] {
                let jump = largest_second_difference(&ends);
                assert!(jump < 2e-3, "{h} km at {elevation}°: {jump} mm");
            }
        }
    }

    /// The height (km) of the least n·r of `ElevatedDuct`, at the top of its
    /// trapping layer: 2.037 882 207 165 404 5 km by a golden-section search
    /// on the profile's formulas in 40-digit arithmetic.
    const ELEVATED_LEAST_KM: f64 = 2.037_882_207_165_404;

    /// Rays that pass the least n·r of `ElevatedDuct` just below their end,
    /// with no check height between the two, agree with an evaluation of the
    /// profile in 40-digit arithmetic (panels graded about each turning point,
    /// least value and end): level links 10⁻⁷, 10⁻⁵ and 10⁻⁴ km above the
    /// least n·r at −0.003°, dips from 10⁻⁵ km above and from 10⁻⁵ km below it
    /// to an endpoint 5 m higher at −0.003°, and a climb from the base of the
    /// layer that arrives nearly level 10⁻⁶ km above it (G = 10⁻⁶ km there),
    /// within 5 µm at the far end (this crate measured at most 2.4 µm); the
    /// level link 10⁻⁷ km above it at −0.0003°, whose G at the least value is
    /// about 9 × 10⁻⁸ km, within 0.2 mm (measured 0.093 mm, the rounding of G
    /// there); and level links 1 m above it at −0.003° and 0.1 m above it at
    /// −0.0003°, whose rays turn between the endpoint and the least value,
    /// within 5 µm and 0.1 mm (measured 0.07 and 27 µm); the path lengths
    /// within 10⁻¹¹ to 2 × 10⁻⁸ of their value.
    ///
    /// **Why:** such a least value is a trough's only where the column finds
    /// it next to the end, since the scan of the check heights needs one above
    /// it.  On the plain panels these level links were 23 m to 84 m off at
    /// −0.003° and 3.1 km at −0.0003°, the dips up to 1 km and the climb
    /// 0.3 km; a search for the grazing height that read only the check
    /// heights gave the turning rays no path; and G at the least value taken
    /// from the lower endpoint's near forms, whose curvature comes from 2 m
    /// either side, put the level links 10⁻⁷ km above it 58 µm off at −0.003°
    /// and 6 mm off at −0.0003°.
    #[test]
    fn the_rays_that_pass_a_least_n_r_just_below_their_end_agree_with_a_40_digit_evaluation() {
        // (lower km, upper km, elevation °, ψ rad, path km, far end mm, share).
        let cases: [(f64, f64, f64, f64, f64, f64, f64); 9] = [
            (
                2.037_882_307_165_404,
                2.037_882_307_165_404,
                -0.003,
                0.035_740_253_384_366_17,
                227.768_302_355_869_05,
                5e-3,
                1e-11,
            ),
            (
                2.037_892_207_165_404,
                2.037_892_207_165_404,
                -0.003,
                0.035_800_489_907_184_964,
                228.152_191_998_374_83,
                5e-3,
                1e-11,
            ),
            (
                2.037_982_207_165_404_3,
                2.037_982_207_165_404_3,
                -0.003,
                0.036_449_873_131_826_76,
                232.290_735_910_475_83,
                5e-3,
                2e-11,
            ),
            (
                2.037_892_207_165_404,
                2.042_892_207_165_404,
                -0.003,
                0.039_306_884_486_544_874,
                250.498_583_454_713_87,
                5e-3,
                1e-11,
            ),
            (
                2.037_872_207_165_404,
                2.042_872_207_165_404,
                -0.003,
                0.039_242_318_319_451_94,
                250.087_100_795_523_73,
                5e-3,
                1e-11,
            ),
            (
                1.992_171_831_273,
                2.037_883_207_165_404_3,
                0.603_922_503,
                0.005_720_861_377_365_46,
                36.459_385_371_400_08,
                5e-3,
                5e-10,
            ),
            (
                2.037_882_307_165_404,
                2.037_882_307_165_404,
                -0.0003,
                0.040_300_773_350_349_33,
                256.832_668_450_638_7,
                0.2,
                2e-9,
            ),
            (
                2.038_882_207_165_404,
                2.038_882_207_165_404,
                -0.003,
                7.583_146_268_828_985e-4,
                4.832_768_572_516_684,
                5e-3,
                1e-10,
            ),
            (
                2.037_982_207_165_404_3,
                2.037_982_207_165_404_3,
                -0.0003,
                6.964_836_047_660_879e-4,
                4.438_716_464_502_242,
                0.1,
                2e-8,
            ),
        ];
        for (lower_km, upper_km, elevation, want_psi, want_length_km, mm, share) in cases {
            let what = format!("{lower_km}–{upper_km} km at {elevation}°");
            let (psi, length_km) = angle_and_length(&ElevatedDuct, lower_km, upper_km, elevation);
            let far_mm = (psi - want_psi).abs() * (EARTH_RADIUS_KM + upper_km) * 1e6;
            assert!(far_mm < mm, "{what}: {far_mm} mm");
            assert_relative_eq!(length_km, want_length_km, max_relative = share);
        }
    }

    /// Level links through `ElevatedDuct` at −0.003° move continuously as the
    /// endpoint rises through the least n·r at the top of its trapping layer,
    /// where the leg's end passes from the rule for an end where n·r falls,
    /// through that rule's limit, into the zone of the trough next to the
    /// end: with the endpoint from 2 × 10⁻⁸ km below to 4 × 10⁻⁸ km above the
    /// least value every 10⁻⁹ km, and from it to 1.5 × 10⁻⁸ km above every
    /// 2.5 × 10⁻¹⁰ km, the far end lies within 5 µm of a straight line through
    /// its neighbours (measured 1.8 and 2.8 µm, the latter where the rule
    /// gives way to the zone; the far end moves by 38 mm and 9.5 mm a step);
    /// over 40 neighbouring `f64` elevations and endpoint heights 10⁻⁷ and
    /// 10⁻⁵ km above it, within 3 µm (measured 1.5 µm).
    ///
    /// **Why:** where n·r stops falling at the end, the rule's point above the
    /// end runs off to infinity, and just above the least value the leg ends
    /// in a trough's zone that only the end brings to light.  A rule that
    /// stopped where the slope of G at the end reaches 0, short of where the
    /// zone takes over, left the endpoints between on the plain panels, 23 m
    /// off; a column that took no trough next to the end jumped by as much at
    /// the least value itself.
    #[test]
    fn the_level_links_across_a_least_n_r_below_their_end_move_continuously() {
        for (from_km, to_km) in [(-2e-8, 4e-8), (0.0, 1.5e-8)] {
            let ends = far_ends_mm(&ElevatedDuct, 60, |u| {
                let h = ELEVATED_LEAST_KM + from_km + (to_km - from_km) * u;
                (h, h, -0.003)
            });
            let jump = largest_second_difference(&ends);
            assert!(jump < 5e-3, "{from_km} to {to_km} km: {jump} mm");
        }
        let next = |x: f64, n: f64| f64::from_bits(x.to_bits() + n.round() as u64);
        for above_km in [1e-7, 1e-5] {
            let h = ELEVATED_LEAST_KM + above_km;
            let by_elevation = far_ends_mm(&ElevatedDuct, 39, |u| (h, h, next(-0.003, 39.0 * u)));
            let by_height = far_ends_mm(&ElevatedDuct, 39, |u| {
                let h = next(h, 39.0 * u);
                (h, h, -0.003)
            });
            for ends in [by_elevation, by_height] {
                let jump = largest_second_difference(&ends);
                assert!(jump < 3e-3, "{above_km} km above: {jump} mm");
            }
        }
    }

    /// `between` finds the ray that the 40-digit evaluation puts at −0.003° on
    /// level links through `ElevatedDuct` 10⁻⁷, 10⁻⁵ and 10⁻⁴ km above its
    /// least n·r, and 1 m above it, where that ray turns between the endpoint
    /// and the least value: over the chord that ray spans by that evaluation
    /// (227.8, 228.1, 232.3 and 4.8 km), the elevation `between` returns ends
    /// within 1.05 mm of the far endpoint by that evaluation, its own 1 mm and
    /// the integral's error there (this crate measured at most 0.62 mm).
    ///
    /// **Why:** `between` checks its 1 mm against the same integral, so its
    /// rays are only as good as the integral next to the end.  With the least
    /// value left to the plain panels, the rays it returned from such
    /// endpoints ended 0.6 m to 448 m from the far endpoint.
    #[test]
    fn between_just_above_a_least_n_r_reaches_the_far_endpoint() {
        let atmosphere = LayeredAtmosphere::new(ElevatedDuct);
        let f = freq(22.235);
        for (h, want_psi) in [
            (2.037_882_307_165_404, 0.035_740_253_384_366_17),
            (2.037_892_207_165_404, 0.035_800_489_907_184_964),
            (2.037_982_207_165_404_3, 0.036_449_873_131_826_76),
            (2.038_882_207_165_404, 7.583_146_268_828_985e-4),
        ] {
            let m = 1_000.0 * h;
            let range_m = chord_m(m, m, want_psi);
            let got = atmosphere
                .between(f, m, m, range_m)
                .unwrap_or_else(|| panic!("{h} km over {range_m} m"));
            // The far end (mm) against the elevation about −0.003°, from the
            // integral, which agrees with the 40-digit evaluation there to
            // micrometres.
            let step = 1e-9;
            let far_mm = |elevation: f64| {
                let (psi, _) = angle_and_length(&ElevatedDuct, h, h, elevation);
                psi * (EARTH_RADIUS_KM + h) * 1e6
            };
            let per_deg = (far_mm(-0.003 + step) - far_mm(-0.003 - step)) / (2.0 * step);
            let miss_mm = (per_deg * (got.apparent_elevation_deg + 0.003)).abs();
            assert!(miss_mm < 1.05, "{h} km over {range_m} m: {miss_mm} mm");
        }
    }

    /// A profile that panics where it is read below its ground.
    #[derive(Clone)]
    struct Watched<P>(P);

    impl<P: VerticalProfile> VerticalProfile for Watched<P> {
        fn at(&self, height_km: f64) -> Option<ProfilePoint> {
            let ground_km = self.0.surface_km();
            assert!(
                height_km >= ground_km || height_km.is_nan(),
                "read at {height_km} km, below {ground_km} km"
            );
            self.0.at(height_km)
        }
        fn top_km(&self) -> f64 {
            self.0.top_km()
        }
        fn surface_km(&self) -> f64 {
            self.0.surface_km()
        }
        fn breakpoints_km(&self) -> Vec<f64> {
            self.0.breakpoints_km()
        }
    }

    /// The global reference atmosphere as a table from a station at
    /// `ground_km` to 100 km: levels 10 m apart at the ground, each a
    /// quarter farther from the one below, up to 2 km apart.
    fn raised_table(ground_km: f64) -> crate::p676::TabulatedProfile {
        let mut heights = vec![ground_km];
        let (mut h, mut step) = (ground_km, 0.01);
        while h + step < 100.0 {
            h += step;
            heights.push(h);
            step = (step * 1.25).min(2.0);
        }
        heights.push(100.0);
        sampled(&global(), &heights)
    }

    /// Over a table whose lowest level, its ground, lies at 1.5 km: a dip
    /// from 2 km to 3 km has a path while it levels off above the ground
    /// (at −0.5°, some 1.7 km) and none once it would reach below it
    /// (at −0.7°), although the global profile, from 0 km, has both; no ray
    /// leaves the ground downward, while the climb at 0° has a path; an
    /// endpoint below the ground counts as on it, for `earth_space`,
    /// `slant_path` and `between` alike; the radio horizon of two endpoints
    /// at 2 km lies between 179 and 181 km, where the rays graze the ground
    /// (376 km over the global profile); `between` joins the ground to 3 km
    /// over 100 km; and `CachingLayeredAtmosphere` traces the same rays over
    /// the table, bit for bit.  Neither model reads the table below its
    /// ground, in any of these calls.
    ///
    /// **Why:** P.676-13 § 5 item 5 starts the path at the height of the
    /// Earth's surface, and a sounding from a station knows nothing below it.
    /// A model that kept its floor at 0 km under such a table would read the
    /// profile below its ground, where it has no point, and give `None` for
    /// every path; a table has no state below its ground to carry a ray on
    /// with, so the dip at −0.7° and the horizon show that the model gets
    /// none there, and a model whose search for the grazing height, or whose
    /// tables, read below the ground (as one that took the depth of a grazing
    /// height at the ground from 0 km would) fails on the first such read.
    /// One that refused an endpoint below the ground rather than placing it
    /// there, or placed it at 0 km, fails the comparisons.
    #[test]
    fn a_raised_ground_bounds_the_rays_and_the_radio_horizon() {
        let table = raised_table(1.5);
        assert_eq!(table.surface_km(), 1.5);
        let (atmosphere, from_sea) = (
            LayeredAtmosphere::new(Watched(table.clone())),
            LayeredAtmosphere::default(),
        );
        let f = freq(22.235);
        assert!(atmosphere.slant_path(f, 2_000.0, 3_000.0, -0.5).is_some());
        assert_eq!(atmosphere.slant_path(f, 2_000.0, 3_000.0, -0.7), None);
        assert!(from_sea.slant_path(f, 2_000.0, 3_000.0, -0.7).is_some());
        assert_eq!(atmosphere.slant_path(f, 1_500.0, 3_000.0, -0.1), None);
        assert_eq!(atmosphere.earth_space(f, 1_500.0, -0.1), None);
        assert!(atmosphere.earth_space(f, 1_500.0, 0.0).is_some());
        assert_eq!(
            atmosphere.earth_space(f, 1_000.0, 0.5),
            atmosphere.earth_space(f, 1_500.0, 0.5)
        );
        assert_eq!(
            atmosphere.slant_path(f, 1_200.0, 3_000.0, 0.5),
            atmosphere.slant_path(f, 1_500.0, 3_000.0, 0.5)
        );
        assert_eq!(
            atmosphere.between(f, 1_200.0, 3_000.0, 150e3),
            atmosphere.between(f, 1_500.0, 3_000.0, 150e3)
        );
        assert!(atmosphere.between(f, 2_000.0, 2_000.0, 179e3).is_some());
        assert_eq!(atmosphere.between(f, 2_000.0, 2_000.0, 181e3), None);
        assert!(from_sea.between(f, 2_000.0, 2_000.0, 376e3).is_some());
        let up = atmosphere.between(f, 1_500.0, 3_000.0, 100e3).unwrap();
        assert!(up.apparent_elevation_deg >= 0.0);
        let cached = CachingLayeredAtmosphere::new(Watched(table));
        for (lower_m, upper_m, range_m) in [(1_500.0, 3_000.0, 100e3), (2_000.0, 2_000.0, 150e3)] {
            let (exact, kept) = (
                atmosphere.between(f, lower_m, upper_m, range_m).unwrap(),
                cached.between(f, lower_m, upper_m, range_m).unwrap(),
            );
            assert_eq!(exact.central_angle_rad, kept.central_angle_rad);
            assert_eq!(exact.apparent_elevation_deg, kept.apparent_elevation_deg);
            assert_relative_eq!(
                exact.attenuation.value(),
                kept.attenuation.value(),
                max_relative = 5e-7
            );
        }
    }

    /// Over a ground at 1.5 km the printed layer sum counts eqs. 14 to 16d
    /// from the ground: from there to the top its first layer is the 10 cm of
    /// eq. 14, rescaled by eq. 16c (9.9 cm), where the same heights counted
    /// from mean sea level give layers of 15 m; and `earth_space_layer_sum`
    /// from the ground agrees with the integral to 2 × 10⁻⁵ of the
    /// attenuation at 1°, 5° and 90° (measured 8 × 10⁻⁶ to 1.0 × 10⁻⁵, as
    /// from the surface of the global profile), where layers counted from
    /// sea level leave 4.3 × 10⁻⁴ at 1°.  Over a ground at 0 km the rule is
    /// the printed one, the 922 layers of eqs. 14 and 15 included.
    ///
    /// **Why:** § 5 item 3 takes the layers of eq. 14 and item 5 starts the
    /// sum at the height of the surface, so eq. 15 counts from there and
    /// eqs. 16a–16b, which preserve "the exponentially increasing height
    /// progression relative to the surface of the Earth", take the heights
    /// above it.  A grid that started at the ground but counted its indices
    /// from sea level would start with the layers of 1.5 km, and a layer sum
    /// on it would carry the error of a raised lower endpoint; one that
    /// counted only i_upper of eq. 16b from sea level would take 922 layers
    /// from the ground to the top where 98.5 km above it hold 921, which
    /// eq. 16c would rescale almost unseen, so the indices are pinned.
    #[test]
    fn the_layer_sum_counts_its_layers_from_the_ground() {
        let (i_lower, i_upper, _) = eq16_indices_above(1.5, 1.5, 100.0);
        assert_eq!((i_lower, i_upper), (1, 922));
        let from_ground = printed_grid_above(1.5, 1.5, 100.0, 100.0);
        assert_eq!(from_ground.len(), 922);
        assert_eq!(from_ground[0], 1.5);
        assert_eq!(*from_ground.last().unwrap(), 100.0);
        assert_relative_eq!(from_ground[1] - 1.5, FIRST_LAYER_KM, max_relative = 0.02);
        let from_sea = printed_grid(1.5, 100.0, 100.0);
        assert!(from_sea[1] - from_sea[0] > 0.01);
        assert_eq!(
            printed_grid_above(0.0, 0.0, 100.0, 100.0),
            surface_grid(100.0)
        );
        assert_eq!(
            printed_grid_above(0.0, 5.0, 60.0, 100.0),
            eq16_grid(5.0, 60.0)
        );
        let table = raised_table(1.5);
        let atmosphere = LayeredAtmosphere::new(table);
        let f = freq(22.235);
        for elevation in [1.0, 5.0, 90.0] {
            let sum = atmosphere
                .earth_space_layer_sum(f, 1_500.0, elevation)
                .unwrap();
            let integral = atmosphere.earth_space(f, 1_500.0, elevation).unwrap();
            let gap = sum.attenuation.value() / integral.attenuation.value() - 1.0;
            assert!(gap.abs() < 2e-5, "{elevation}°: {gap}");
        }
    }

    /// Dense soundings from a station at 1.5 km, their levels 5 m apart over
    /// the first 200 m and sampled from the global profile with ±0.3 K,
    /// ±0.02 % of the pressure and ±5 % of the water-vapour density added at
    /// each (20 of them, from a fixed sequence), are accepted as tables with
    /// their ground at the station, and give paths from the ground, between
    /// the ground and 3 km, and on a level link at 2 km.  (Carried on to 200
    /// soundings from the same sequence, a continuation of the lowest
    /// interval down to 0 km would have left the valid states for 78, five
    /// of them among these 20.)
    ///
    /// **Why:** a raised sounding with a little noise between its lowest
    /// levels is the common case, and its lowest interval carried down to
    /// 0 km can give a vapour pressure above the total pressure long before
    /// it gets there.  A table that continued it, and refused the sounding
    /// for it, fails on those five; so does a model that read the profile
    /// below the station.
    #[test]
    fn dense_soundings_from_a_raised_station_are_accepted_and_traced() {
        let f = freq(22.235);
        let mut state: u64 = 0x2545_f491_4f6c_dd1d;
        let mut uniform = move || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            ((state >> 11) as f64 / (1u64 << 53) as f64) * 2.0 - 1.0
        };
        for _ in 0..20 {
            let mut heights = Vec::new();
            let mut h: f64 = 1.5;
            while h < 1.7 - 1e-9 {
                heights.push(h);
                h += 0.005;
            }
            while h < 3.0 - 1e-9 {
                heights.push(h);
                h += 0.025;
            }
            while h < 20.0 - 1e-9 {
                heights.push(h);
                h += 0.25;
            }
            heights.extend([22.0, 24.0, 26.0, 28.0, 30.0]);
            let points = heights
                .iter()
                .map(|&h| {
                    let at = global().at(h).unwrap();
                    ProfilePoint {
                        temperature_k: at.temperature_k + 0.3 * uniform(),
                        pressure_hpa: at.pressure_hpa * (1.0 + 2e-4 * uniform()),
                        water_vapour_density_g_m3: at.water_vapour_density_g_m3
                            * (1.0 + 0.05 * uniform()),
                    }
                })
                .collect();
            let table = crate::p676::TabulatedProfile::new(heights, points)
                .expect("a raised sounding is a valid table");
            assert_eq!(table.surface_km(), 1.5);
            let atmosphere = LayeredAtmosphere::new(table);
            assert!(atmosphere.earth_space(f, 1_500.0, 1.0).is_some());
            assert!(atmosphere.between(f, 1_500.0, 3_000.0, 100e3).is_some());
            assert!(atmosphere.between(f, 2_000.0, 2_000.0, 150e3).is_some());
        }
    }

    /// Tables of the global profile from a ground at 1.5 km whose second level
    /// lies 1 m or two units in the last place above the ground give the same
    /// kinds of paths as one whose levels start 10 m apart (from the ground,
    /// between the ground and 3 km, and a dip from 2 km), in both layered
    /// models, the caching one with the exact one's geometry bit for bit;
    /// and a raised table read with its breakpoints and with 0.5 km, 1 km
    /// and 1.5 km added to them, at and below its ground, gives the same
    /// results bit for bit.
    ///
    /// **Why:** a surface level and a first sounding level can lie that close,
    /// and the profile's contract lets it list breakpoints outside its range,
    /// which a model ignores.  A breakpoint two units above the ground, read
    /// on its side below, reads below the ground and left every such table
    /// without a path; points above a breakpoint spaced by its height above
    /// sea level rather than above the ground left the table with a level 1 m
    /// up without one; and a model that kept the breakpoints at or below the
    /// ground built edges below it and gave no path either.
    #[test]
    fn a_raised_ground_ignores_what_lies_at_or_below_it() {
        let f = freq(22.235);
        let with_second = |second_km: f64| {
            let mut heights = vec![1.5, second_km];
            heights.extend(
                raised_table(1.5)
                    .heights_km()
                    .iter()
                    .copied()
                    .filter(|&h| h > second_km),
            );
            sampled(&global(), &heights)
        };
        let two_ulps = f64::from_bits(1.5_f64.to_bits() + 2);
        for table in [raised_table(1.5), with_second(1.501), with_second(two_ulps)] {
            let second_km = table.heights_km()[1];
            let (exact, cached) = (
                LayeredAtmosphere::new(Watched(table.clone())),
                CachingLayeredAtmosphere::new(Watched(table)),
            );
            let pairs = [
                (
                    exact.earth_space(f, 1_500.0, 1.0),
                    cached.earth_space(f, 1_500.0, 1.0),
                ),
                (
                    exact.between(f, 1_500.0, 3_000.0, 100e3),
                    cached.between(f, 1_500.0, 3_000.0, 100e3),
                ),
                (
                    exact.slant_path(f, 2_000.0, 3_000.0, -0.3),
                    cached.slant_path(f, 2_000.0, 3_000.0, -0.3),
                ),
            ];
            for (exact, kept) in pairs {
                let what = format!("second level {second_km} km");
                let (exact, kept) = (exact.expect(&what), kept.expect(&what));
                assert_eq!(exact.central_angle_rad, kept.central_angle_rad, "{what}");
                assert_eq!(exact.bending_rad, kept.bending_rad, "{what}");
            }
        }
        let table = raised_table(1.5);
        let listing = Relisted {
            table: &table,
            listed_km: [0.5, 1.0, 1.5]
                .into_iter()
                .chain(table.breakpoints_km())
                .collect(),
        };
        let (plain, relisted) = (
            LayeredAtmosphere::new(table.clone()),
            LayeredAtmosphere::new(listing),
        );
        assert_eq!(
            plain.slant_path(f, 1_500.0, 3_000.0, 0.3),
            relisted.slant_path(f, 1_500.0, 3_000.0, 0.3)
        );
        assert_eq!(
            plain.slant_path(f, 2_000.0, 2_000.0, -0.3),
            relisted.slant_path(f, 2_000.0, 2_000.0, -0.3)
        );
        assert_eq!(
            plain.between(f, 1_500.0, 3_000.0, 100e3),
            relisted.between(f, 1_500.0, 3_000.0, 100e3)
        );
        assert!(plain.between(f, 2_000.0, 2_000.0, 150e3).is_some());
        assert_eq!(
            plain.between(f, 2_000.0, 2_000.0, 150e3),
            relisted.between(f, 2_000.0, 2_000.0, 150e3)
        );
    }

    /// A profile whose ground breaks the contract of `surface_km` (NaN,
    /// below 0 km, infinite, at the top or above it) gives `None` from every
    /// entry point of both layered models, `one_way_loss` included, where the
    /// same profile with its ground at 0 km gives paths; and building the
    /// caching model over it reads the profile at no height, however far
    /// below 0 km its ground lies.
    ///
    /// **Why:** the ground sets the floor of every column and the clamp of
    /// every endpoint; one that is not a height inside the profile would put
    /// the edges and the layers of eq. 14 nowhere, or a floor above the top.
    /// A model that took such a ground as it is would read the profile
    /// outside its range or return a path the profile does not support, and
    /// tables built from a ground at −∞ would ask for a grid of γ of unbounded
    /// length (a panic), and from −10¹² km for one that no memory holds.
    #[test]
    fn a_ground_outside_the_profile_gives_no_path() {
        use std::sync::atomic::{AtomicUsize, Ordering};
        struct Grounded(f64, AtomicUsize);
        impl VerticalProfile for Grounded {
            fn at(&self, height_km: f64) -> Option<ProfilePoint> {
                self.1.fetch_add(1, Ordering::Relaxed);
                global().at(height_km)
            }
            fn top_km(&self) -> f64 {
                100.0
            }
            fn surface_km(&self) -> f64 {
                self.0
            }
        }
        let f = freq(22.235);
        let calls = |ground_km: f64| {
            let (exact, cached) = (
                LayeredAtmosphere::new(Grounded(ground_km, AtomicUsize::new(0))),
                CachingLayeredAtmosphere::new(Grounded(ground_km, AtomicUsize::new(0))),
            );
            let reads_building = cached.profile().1.load(Ordering::Relaxed);
            let conditions = AtmosphericConditions::default();
            let loss = |model: &dyn RfAtmosphereProvider| {
                model
                    .one_way_loss(f, 1_000.0, 5_000.0, 50e3, &conditions)
                    .map(|_| exact.slant_path(f, 1_000.0, 5_000.0, 1.0).unwrap())
            };
            let paths = [
                exact.slant_path(f, 1_000.0, 5_000.0, 1.0),
                exact.earth_space(f, 1_000.0, -0.5),
                exact.between(f, 1_000.0, 5_000.0, 50e3),
                exact.slant_path_layer_sum(f, 1_000.0, 5_000.0, 1.0),
                exact.earth_space_layer_sum(f, 1_000.0, 1.0),
                cached.slant_path(f, 1_000.0, 5_000.0, 1.0),
                cached.earth_space(f, 1_000.0, -0.5),
                cached.between(f, 1_000.0, 5_000.0, 50e3),
                loss(&exact),
                loss(&cached),
            ];
            (paths, reads_building)
        };
        let (paths, reads_building) = calls(0.0);
        assert!(paths.iter().all(Option::is_some));
        assert!(reads_building > 0);
        for ground_km in [
            f64::NAN,
            -0.5,
            100.0,
            150.0,
            f64::INFINITY,
            f64::NEG_INFINITY,
            -1e12,
        ] {
            let (paths, reads_building) = calls(ground_km);
            assert!(paths.iter().all(Option::is_none), "{ground_km}");
            assert_eq!(reads_building, 0, "{ground_km}");
        }
    }

    /// A table of levels at 0, 0.5, 1, 3, 10 and 30 km with the global
    /// profile's temperature and pressure, and 25 g/m³ of water vapour at the
    /// ground falling to 2.05 g/m³ at 0.5 km, so that n·r at the ground lies
    /// above n·r higher up and is least at 0.348 km, inside the lowest
    /// interval.
    fn wet_ground_table() -> crate::p676::TabulatedProfile {
        let heights_km = [0.0, 0.5, 1.0, 3.0, 10.0, 30.0];
        let rho = [25.0, 2.05, 1.5, 0.5, 0.05, 0.001];
        let points = heights_km
            .iter()
            .zip(rho)
            .map(|(&h, water_vapour_density_g_m3)| ProfilePoint {
                water_vapour_density_g_m3,
                ..global().at(h).unwrap()
            })
            .collect();
        crate::p676::TabulatedProfile::new(heights_km.to_vec(), points).unwrap()
    }

    /// Climbs through `Duct` from 81 m, 100 m and 300 m, 1.1 m to 220 m
    /// above its least n·r at 79.9 m, up to 5 km: their far ends agree to
    /// 0.01 mm with an evaluation of the profile's formulas in 40-digit
    /// arithmetic, integrated by the 16-point Gauss–Legendre rule on panels
    /// graded geometrically from the lower endpoint and about the least value
    /// (this crate's computation, pinned here; measured: at most 0.002 mm).
    /// From 100 m, and from 0.38 km in a table whose least n·r lies inside
    /// its lowest interval, the climb at 10⁻¹⁰° ends within 0.05 mm of the
    /// climb at 0°; and `between` from 100 m to 5 km finds a ray at 294,
    /// 295 and 296 km.
    ///
    /// **Why:** n·r at the ground of a surface duct lies above n·r at these
    /// endpoints, so G of a climb is above 0 at the floor of its change of
    /// variable, the ground, while it falls to 0 just below the endpoint, or
    /// passes close to 0 at the least n·r.  A climb that took its virtual
    /// turning point from the floor's continuation alone put it below the
    /// ground and left the start of the leg to a fixed panel: the far end
    /// 2.5 km short at 10⁻⁴° from 100 m, the central angle jumping by
    /// 4 × 10⁻⁴ rad between 0° and 10⁻¹⁰° (8.9 × 10⁻⁴ rad in the table),
    /// `between` without a ray from 294 to 296 km, and the rays from 81 m
    /// that pass the least value clear of it 3.7 m to 109 m off.  A search
    /// for the root that did not read on below it for the trough left the
    /// climb from 81 m at 10⁻³° 1.7 m off (this crate's measurements).
    #[test]
    fn a_climb_above_a_surface_duct_turns_where_its_dip_would() {
        let atmosphere = LayeredAtmosphere::new(Duct);
        let r_km = PRINTED_R_E_KM + 5.0;
        // (lower endpoint (m), elevation (°), far end (km) of the 40-digit
        // evaluation).
        let rays: &[(f64, f64, f64)] = &[
            (81.0, 1e-3, 329.297_093_335_432_7),
            (81.0, 0.01, 316.097_734_093_470_4),
            (81.0, 0.02, 308.503_916_213_442_3),
            (81.0, 0.05, 295.697_331_211_849_6),
            (100.0, 1e-4, 296.349_374_963_492_44),
            (100.0, 0.01, 293.981_044_142_839_3),
            (100.0, 0.03, 289.633_800_070_613_23),
            (300.0, 0.01, 279.867_128_479_705_74),
        ];
        for &(h_m, elevation, far_km) in rays {
            let path = atmosphere
                .slant_path(freq(22.235), h_m, 5_000.0, elevation)
                .unwrap_or_else(|| panic!("{h_m} m at {elevation}°"));
            assert_abs_diff_eq!(path.central_angle_rad * r_km, far_km, epsilon = 1e-8);
        }
        let far_end_km = |atmosphere: &dyn Fn(f64) -> Option<LayeredPathBreakdown>, e: f64| {
            atmosphere(e)
                .map(|path| path.central_angle_rad * r_km)
                .unwrap()
        };
        let from_100_m = |e: f64| atmosphere.slant_path(freq(22.235), 100.0, 5_000.0, e);
        assert_abs_diff_eq!(
            far_end_km(&from_100_m, 1e-10),
            far_end_km(&from_100_m, 0.0),
            epsilon = 5e-8
        );
        let coarse = LayeredAtmosphere::new(wet_ground_table());
        let from_380_m = |e: f64| coarse.slant_path(freq(22.235), 380.0, 5_000.0, e);
        assert_abs_diff_eq!(
            far_end_km(&from_380_m, 1e-10),
            far_end_km(&from_380_m, 0.0),
            epsilon = 5e-8
        );
        for range_km in [294.0, 295.0, 296.0] {
            assert!(
                atmosphere
                    .between(freq(22.235), 100.0, 5_000.0, range_km * 1e3)
                    .is_some(),
                "{range_km} km"
            );
        }
    }

    /// From exactly the 2 km level of a sounding (the table of the README
    /// example), which the profile lists as a breakpoint where it only
    /// changes formula: every level link from 0.1 mm to 20 mm long has a
    /// ray, `between` to 5 km at 221 195.1848 m has one, and over 401 dips
    /// from −10⁻¹⁰° to −10⁻⁵° the far end never moves back toward the
    /// endpoint by more than 0.1 mm as the dip deepens (measured: not at
    /// all).  From the 0.5 km level of `wet_ground_table`, over 401 dips
    /// from −10⁻¹⁰° to −10⁻⁶°, every dip has a path.
    ///
    /// **Why:** an anchor on the breakpoint itself has no near forms on either
    /// side, since the breakpoint bounds both, so the legs of a shallow dip
    /// read their first millimetre below the endpoint by differences of the
    /// refractivities at `f64` heights.  Its far end then jumped by up to
    /// 4.8 mm between neighbouring elevations (11 mm from the level of
    /// `wet_ground_table`), 6 of 200 level links from 0.1 to 20 mm had no ray
    /// (41 from that level), and `between` had none at 221 195.1848 m, where
    /// the endpoint a millimetre higher has one.  An anchor of the side below,
    /// with the legs of a root that lies a few units in the last place down
    /// traced from a grazing anchor there, whose near forms reach up to the
    /// breakpoint only, left 52 of 2 001 dips from that level ducted (this
    /// crate's measurements): their legs read G at the endpoint by a difference
    /// of the refractivities.  Traced in the breakpoint's frame, from the
    /// endpoint's own anchor, the legs read G on the parabola the root was
    /// found on.
    #[test]
    fn dips_from_exactly_on_a_level_read_the_part_below() {
        let level = |temperature_k: f64, pressure_hpa: f64, rho: f64| ProfilePoint {
            temperature_k,
            pressure_hpa,
            water_vapour_density_g_m3: rho,
        };
        let sounding = crate::p676::TabulatedProfile::new(
            vec![1.2, 2.0, 3.0, 5.0, 10.0, 20.0, 30.0],
            vec![
                level(284.0, 878.0, 8.0),
                level(279.0, 795.0, 6.0),
                level(273.0, 701.0, 4.0),
                level(260.0, 540.0, 1.5),
                level(228.0, 265.0, 0.1),
                level(217.0, 55.0, 0.0),
                level(227.0, 12.0, 0.0),
            ],
        )
        .unwrap();
        let atmosphere = LayeredAtmosphere::new(sounding);
        let f = freq(22.235);
        for i in 0..200 {
            let range_m = 1e-4 * 200.0_f64.powf(f64::from(i) / 199.0);
            assert!(
                atmosphere.between(f, 2_000.0, 2_000.0, range_m).is_some(),
                "{range_m} m"
            );
        }
        assert!(
            atmosphere
                .between(f, 2_000.0, 5_000.0, 221_195.184_8)
                .is_some()
        );
        let r_km = PRINTED_R_E_KM + 2.0;
        let mut last_km = 0.0_f64;
        for i in 0..=400 {
            let elevation = -1e-10 * 1e5_f64.powf(f64::from(i) / 400.0);
            let far_km = atmosphere
                .slant_path(f, 2_000.0, 2_000.0, elevation)
                .unwrap_or_else(|| panic!("{elevation}°"))
                .central_angle_rad
                * r_km;
            assert!(far_km > last_km - 1e-7, "{elevation}°");
            last_km = far_km;
        }
        let coarse = LayeredAtmosphere::new(wet_ground_table());
        for i in 0..=400 {
            let elevation = -1e-10 * 1e4_f64.powf(f64::from(i) / 400.0);
            assert!(
                coarse.slant_path(f, 500.0, 500.0, elevation).is_some(),
                "{elevation}°"
            );
        }
    }

    /// A profile whose top lies above 1 000 km (the next `f64`, 10¹² km, or
    /// +∞, which the contract rules out) gives `None` from every entry
    /// point of both layered models, `one_way_loss` included, where the same
    /// profile topped at exactly 1 000 km gives paths; and building the
    /// caching model over it reads the profile at no height.
    ///
    /// **Why:** the integral's work and memory, and the cached model's tables
    /// of γ (one reading per kilometre up to the top, per frequency), grow
    /// with the height of the top whatever the path.  A model that took any
    /// top the contract allows asked for 0.3 GB and seconds per call at
    /// 10⁶ km, ran out of memory from about 10⁷ km, aborted the process on an
    /// allocation of terabytes at 10¹¹ km and panicked on a capacity
    /// overflow at 10³⁰⁰ km; with the top at +∞ it wrapped a count of panel
    /// edges and returned a path (this crate's measurements).
    #[test]
    fn a_profile_topped_above_1_000_km_gives_no_path() {
        use std::sync::atomic::{AtomicUsize, Ordering};
        struct Topped(f64, AtomicUsize);
        impl VerticalProfile for Topped {
            fn at(&self, height_km: f64) -> Option<ProfilePoint> {
                self.1.fetch_add(1, Ordering::Relaxed);
                if !(0.0..=self.0).contains(&height_km) {
                    return None;
                }
                // Dry air thinning with a 7 km scale height above 100 km.
                global().at(height_km).or_else(|| {
                    let at_100 = global().at(100.0)?;
                    Some(ProfilePoint {
                        pressure_hpa: at_100.pressure_hpa * (-(height_km - 100.0) / 7.0).exp(),
                        water_vapour_density_g_m3: 0.0,
                        ..at_100
                    })
                })
            }
            fn top_km(&self) -> f64 {
                self.0
            }
        }
        let f = freq(22.235);
        let calls = |top_km: f64| {
            let (exact, cached) = (
                LayeredAtmosphere::new(Topped(top_km, AtomicUsize::new(0))),
                CachingLayeredAtmosphere::new(Topped(top_km, AtomicUsize::new(0))),
            );
            let reads_building = cached.profile().1.load(Ordering::Relaxed);
            let conditions = AtmosphericConditions::default();
            let paths = [
                exact
                    .slant_path(f, 1_000.0, 5_000.0, 1.0)
                    .map(|p| p.attenuation),
                exact.earth_space(f, 1_000.0, 30.0).map(|p| p.attenuation),
                exact
                    .between(f, 1_000.0, 5_000.0, 50e3)
                    .map(|p| p.attenuation),
                exact
                    .slant_path_layer_sum(f, 1_000.0, 5_000.0, 1.0)
                    .map(|p| p.attenuation),
                exact
                    .earth_space_layer_sum(f, 1_000.0, 30.0)
                    .map(|p| p.attenuation),
                cached
                    .slant_path(f, 1_000.0, 5_000.0, 1.0)
                    .map(|p| p.attenuation),
                cached.earth_space(f, 1_000.0, 30.0).map(|p| p.attenuation),
                cached
                    .between(f, 1_000.0, 5_000.0, 50e3)
                    .map(|p| p.attenuation),
                exact.one_way_loss(f, 1_000.0, 5_000.0, 50e3, &conditions),
                cached.one_way_loss(f, 1_000.0, 5_000.0, 50e3, &conditions),
            ];
            (paths, reads_building)
        };
        let (paths, reads_building) = calls(1_000.0);
        assert!(paths.iter().all(Option::is_some));
        assert!(reads_building > 0);
        for top_km in [super::integral::nudged(1_000.0, 1), 1e12, f64::INFINITY] {
            let (paths, reads_building) = calls(top_km);
            assert!(paths.iter().all(Option::is_none), "{top_km}");
            assert_eq!(reads_building, 0, "{top_km}");
        }
    }

    /// A table the constructor accepts but whose states lie far outside the
    /// conditions of Annex 1's line sums, where they give a negative
    /// attenuation, gives `None` from both layered models: a sounding whose
    /// temperatures (28 to 10) were given in degrees Celsius as if they were
    /// kelvin, at 80, 94, 118.75 and 183.31 GHz, and a dry table at 10 K at
    /// 60, 98.1 and 118.75 GHz, where the same calls at 22.235 GHz still
    /// give a (meaningless) positive loss.
    ///
    /// **Why:** the attenuation is a positive magnitude, which a link budget
    /// subtracts; a model that returned the negative totals (−13 787 dB for a
    /// 30 km link at 80 GHz through the first table, −24 715 dB for
    /// `earth_space` at 30° and 98.1 GHz through the second, this crate's
    /// measurements) would hand the budget a gain.
    #[test]
    fn a_negative_attenuation_gives_no_path() {
        let level = |temperature_k: f64, pressure_hpa: f64, rho: f64| ProfilePoint {
            temperature_k,
            pressure_hpa,
            water_vapour_density_g_m3: rho,
        };
        let in_celsius = crate::p676::TabulatedProfile::new(
            vec![0.0, 1.0, 2.0, 3.0],
            vec![
                level(28.0, 1_010.0, 18.0),
                level(22.0, 900.0, 14.0),
                level(16.0, 800.0, 9.0),
                level(10.0, 710.0, 5.0),
            ],
        )
        .unwrap();
        let conditions = AtmosphericConditions::default();
        let exact = LayeredAtmosphere::new(in_celsius.clone());
        let cached = CachingLayeredAtmosphere::new(in_celsius);
        for ghz in [80.0, 94.0, 118.75, 183.31] {
            for model in [&exact as &dyn RfAtmosphereProvider, &cached] {
                let loss = model.one_way_loss(freq(ghz), 0.0, 2_000.0, 30e3, &conditions);
                assert_eq!(loss, None, "{ghz} GHz");
            }
            assert_eq!(exact.slant_path(freq(ghz), 0.0, 3_000.0, 10.0), None);
        }
        let cold = crate::p676::TabulatedProfile::new(
            vec![0.0, 1.0, 3.0],
            vec![
                level(10.0, 1_000.0, 0.0),
                level(10.0, 500.0, 0.0),
                level(10.0, 50.0, 0.0),
            ],
        )
        .unwrap();
        let exact = LayeredAtmosphere::new(cold.clone());
        let cached = CachingLayeredAtmosphere::new(cold);
        for ghz in [60.0, 98.1, 118.75] {
            let f = freq(ghz);
            assert_eq!(exact.earth_space(f, 0.0, 30.0), None, "{ghz} GHz");
            assert_eq!(exact.earth_space_layer_sum(f, 0.0, 30.0), None);
            assert_eq!(exact.between(f, 0.0, 3_000.0, 20e3), None);
            assert_eq!(cached.earth_space(f, 0.0, 30.0), None);
        }
        let positive = exact.earth_space(freq(22.235), 0.0, 30.0).unwrap();
        assert!(positive.attenuation.0 > 0.0);
    }

    /// Two endpoints at one height below the top whose range is so short
    /// that the central angle underflows to 0 (10⁻¹⁵⁵, 10⁻¹⁶⁰ and 10⁻³⁰⁰ m)
    /// are joined by the empty path at 0°, as at 10⁻¹⁰⁰ m and 0.5 mm; two
    /// endpoints the height difference apart still get the vertical path.
    ///
    /// **Why:** a central angle of 0 stands for the vertical chord, and a
    /// solver that took it so whatever the heights returned 90° for a level
    /// chord from about 10⁻¹⁵⁰ m down (this crate's measurement), against the
    /// 0° its documentation gives for such endpoints.
    #[test]
    fn a_level_chord_too_short_for_its_angle_is_level() {
        let atmosphere = LayeredAtmosphere::new(global());
        let f = freq(22.235);
        for range_m in [5e-4, 1e-100, 1e-155, 1e-160, 1e-300] {
            let path = atmosphere.between(f, 1_000.0, 1_000.0, range_m).unwrap();
            assert_eq!(path.apparent_elevation_deg, 0.0, "{range_m} m");
            assert_eq!(path.attenuation.0, 0.0, "{range_m} m");
        }
        let vertical = atmosphere.between(f, 1_000.0, 2_000.0, 1_000.0).unwrap();
        assert_eq!(vertical.apparent_elevation_deg, 90.0);
    }
}
