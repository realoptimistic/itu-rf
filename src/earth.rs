//! The Earth under a radio path: effective radius, ground electrical
//! constants, and terrain heights sampled along the path.
//!
//! These are validated inputs for models that work over a curved Earth, such
//! as diffraction over terrain. Each type rejects NaN, infinities, values of
//! the wrong sign and samples out of order when it is built, so the models
//! that take it need not check those again.
//!
//! | Type | Holds |
//! |---|---|
//! | [`EffectiveRadius`] | Earth radius with the mean atmospheric refraction folded in |
//! | [`GroundConstants`] | Relative permittivity and conductivity of the ground |
//! | [`HeightSamples`] | Heights above sea level at distances along the path |
//!
//! None of them has a default: an effective radius and ground constants depend
//! on the climate and the ground under the path, and only the caller knows
//! those.

use std::fmt;

/// Mean Earth radius (km) that an effective-radius factor k scales:
/// a_e = k × 6 371 km (ITU-R P.526-16 § 4.4, definitions below eq. 44).
const MEAN_EARTH_RADIUS_KM: f64 = 6_371.0;

/// Validation error from the [`EffectiveRadius`] constructors, naming the
/// value the caller gave.
///
/// Later releases may add variants: the enum is `#[non_exhaustive]`, so a
/// `match` on it outside this crate needs a wildcard arm.
///
/// ```
/// use itu_rf::earth::{EffectiveRadius, RadiusError};
///
/// match EffectiveRadius::from_k_factor(0.0) {
///     Err(RadiusError::KFactor) => {} // k must be above 0
///     Err(other) => panic!("another error: {other}"),
///     Ok(radius) => panic!("k = 0 accepted as {radius:?}"),
/// }
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum RadiusError {
    /// The radius is not finite and positive in each form the getters
    /// return: metres, kilometres and the factor k. A finite, positive input
    /// fails too when it overflows in metres (`from_kilometres(1e306)`) or
    /// when its value in kilometres or its k factor rounds to zero
    /// (`from_metres(5e-324)`).
    Radius,
    /// The effective-radius factor k is not finite and positive, or gives a
    /// radius that [`Radius`](Self::Radius) would reject: a finite, positive
    /// k fails too when k × 6 371 km overflows in metres
    /// (`from_k_factor(f64::MAX)`).
    KFactor,
}

impl fmt::Display for RadiusError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let msg = match self {
            Self::Radius => {
                "effective Earth radius must be finite and > 0, \
                 and stay so in metres, kilometres and as the factor k"
            }
            Self::KFactor => {
                "effective Earth-radius factor k must be finite and > 0, \
                 and k × 6 371 km must stay finite in metres"
            }
        };
        f.write_str(msg)
    }
}

impl std::error::Error for RadiusError {}

/// Effective Earth radius a_e: the radius of an Earth over which radio rays
/// travel in straight lines, with the mean atmospheric refraction folded into
/// the curvature.
///
/// Build it from a radius in either unit, or from the effective-radius factor
/// k. The constructors name their unit because a_e is the one length where a
/// km/m slip is easy: 8 500 km is `8_500_000.0` in metres. They are `const`,
/// so a fixed radius can be a constant.
///
/// ```
/// use itu_rf::earth::EffectiveRadius;
///
/// let a_e = EffectiveRadius::from_kilometres(8_500.0).unwrap();
/// assert_eq!(a_e, EffectiveRadius::from_metres(8_500_000.0).unwrap());
/// ```
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct EffectiveRadius {
    radius_m: f64,
}

impl EffectiveRadius {
    /// Effective radius from a length in **kilometres**.
    ///
    /// Rejects a radius that is not finite and positive, including one so
    /// large that it overflows in metres or so small that its value in
    /// kilometres or its k factor rounds to zero.
    pub const fn from_kilometres(radius_km: f64) -> Result<Self, RadiusError> {
        Self::from_metres(radius_km * 1_000.0)
    }

    /// Effective radius from a length in **metres**.
    ///
    /// Rejects a radius that is not finite and positive, including one so
    /// small that its value in kilometres or its k factor rounds to zero.
    pub const fn from_metres(radius_m: f64) -> Result<Self, RadiusError> {
        // radius_m / 1 000 / 6 371 is exactly how the getters derive k, so
        // requiring it > 0 keeps every getter positive, not just radius_m.
        if radius_m.is_finite() && radius_m / 1_000.0 / MEAN_EARTH_RADIUS_KM > 0.0 {
            Ok(Self { radius_m })
        } else {
            Err(RadiusError::Radius)
        }
    }

    /// Effective radius a_e = k × 6 371 km from the effective-radius factor k
    /// (ITU-R P.526-16 § 4.4, definitions below eq. 44). k = 4/3 gives
    /// 8 494.7 km.
    ///
    /// Rejects k that is not finite and positive, and a k so large that
    /// k × 6 371 km overflows in metres. Every other positive k gives a
    /// radius the other constructors accept.
    pub const fn from_k_factor(k: f64) -> Result<Self, RadiusError> {
        match Self::from_kilometres(k * MEAN_EARTH_RADIUS_KM) {
            Ok(radius) => Ok(radius),
            Err(_) => Err(RadiusError::KFactor),
        }
    }

    /// The radius in metres.
    pub const fn radius_m(self) -> f64 {
        self.radius_m
    }

    /// The radius in kilometres.
    pub const fn radius_km(self) -> f64 {
        self.radius_m / 1_000.0
    }

    /// The effective-radius factor k = a_e / 6 371 km.
    pub const fn k_factor(self) -> f64 {
        self.radius_km() / MEAN_EARTH_RADIUS_KM
    }
}

/// Validation error from [`GroundConstants::new`], naming the offending
/// constant.
///
/// Later releases may add variants: the enum is `#[non_exhaustive]`, so a
/// `match` on it outside this crate needs a wildcard arm.
///
/// ```
/// use itu_rf::earth::{GroundConstants, GroundError};
///
/// // Sea water, with the sign of the conductivity lost on the way.
/// let constant = match GroundConstants::new(80.0, -5.0) {
///     Ok(_) => "none",
///     Err(GroundError::RelativePermittivity) => "the relative permittivity",
///     Err(GroundError::Conductivity) => "the conductivity",
///     Err(_) => "another constant",
/// };
/// assert_eq!(constant, "the conductivity");
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum GroundError {
    /// The relative permittivity is not finite and ≥ 1.
    RelativePermittivity,
    /// The conductivity is not finite and ≥ 0 S/m.
    Conductivity,
}

impl fmt::Display for GroundError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let msg = match self {
            Self::RelativePermittivity => "relative permittivity must be finite and ≥ 1",
            Self::Conductivity => "conductivity must be finite and ≥ 0 S/m",
        };
        f.write_str(msg)
    }
}

impl std::error::Error for GroundError {}

/// Effective electrical constants of the ground along a path: relative
/// permittivity ε and conductivity σ.
///
/// Diffraction over a smooth Earth depends on them through the surface
/// admittance, most at low frequencies and in vertical polarisation. Values
/// vary widely between sea water, wet ground and dry ground; the caller
/// supplies them. The constructor is `const`, so fixed values can be
/// constants.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct GroundConstants {
    relative_permittivity: f64,
    conductivity_s_per_m: f64,
}

impl GroundConstants {
    /// Ground constants from ε (dimensionless) and σ (S/m). Rejects ε that is
    /// not finite and ≥ 1, and σ that is not finite and ≥ 0.
    pub const fn new(
        relative_permittivity: f64,
        conductivity_s_per_m: f64,
    ) -> Result<Self, GroundError> {
        if !(relative_permittivity.is_finite() && relative_permittivity >= 1.0) {
            return Err(GroundError::RelativePermittivity);
        }
        if !(conductivity_s_per_m.is_finite() && conductivity_s_per_m >= 0.0) {
            return Err(GroundError::Conductivity);
        }
        Ok(Self {
            relative_permittivity,
            conductivity_s_per_m,
        })
    }

    /// Relative permittivity ε (dimensionless).
    pub const fn relative_permittivity(self) -> f64 {
        self.relative_permittivity
    }

    /// Conductivity σ (S/m).
    pub const fn conductivity_s_per_m(self) -> f64 {
        self.conductivity_s_per_m
    }
}

/// Validation error from [`HeightSamples::new`], naming the first rule the
/// input breaks. The rules are checked in the order of the variants.
///
/// Later releases may add variants, and fields to the variants that have
/// some: the enum and each of those variants are `#[non_exhaustive]`. Outside
/// this crate, a `match` on it therefore needs a wildcard arm, and a pattern
/// for a variant with fields ends in `..`, as below; such a variant can be
/// matched there but not built.
///
/// ```
/// use itu_rf::earth::{HeightSamples, SamplesError};
///
/// // The third distance goes back.
/// let samples = HeightSamples::new(vec![0.0, 500.0, 400.0, 1_000.0], vec![10.0; 4]);
/// match samples {
///     Err(SamplesError::NotIncreasing { index, .. }) => assert_eq!(index, 2),
///     Err(other) => panic!("another error: {other}"),
///     Ok(_) => panic!("samples out of order accepted"),
/// }
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SamplesError {
    /// `distances_m` and `heights_m` differ in length.
    #[non_exhaustive]
    LengthMismatch {
        /// Length of `distances_m`.
        distances: usize,
        /// Length of `heights_m`.
        heights: usize,
    },
    /// Fewer than 3 samples: a path needs at least one sample between its
    /// two ends.
    #[non_exhaustive]
    TooFewSamples {
        /// Number of samples supplied.
        len: usize,
    },
    /// A distance or a height is NaN or infinite.
    #[non_exhaustive]
    NotFinite {
        /// Index of the first such sample.
        index: usize,
    },
    /// The first distance is not exactly 0 m.
    FirstDistanceNotZero,
    /// Distance `index` is not greater than the one before it, or, measured
    /// from the far end, not smaller.
    #[non_exhaustive]
    NotIncreasing {
        /// Index of the first sample out of order.
        index: usize,
    },
}

impl fmt::Display for SamplesError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::LengthMismatch { distances, heights } => write!(
                f,
                "{distances} distances but {heights} heights; the two must have the same length"
            ),
            Self::TooFewSamples { len } => {
                write!(f, "{len} samples; a path needs at least 3")
            }
            Self::NotFinite { index } => write!(f, "sample {index} is not finite"),
            Self::FirstDistanceNotZero => f.write_str("the first distance must be exactly 0 m"),
            Self::NotIncreasing { index } => write!(
                f,
                "distance {index} is not greater than the one before it, \
                 or not smaller when measured from the far end"
            ),
        }
    }
}

impl std::error::Error for SamplesError {}

/// Pins `#[non_exhaustive]` on `RadiusError`, `GroundError` and `SamplesError`
/// from outside the crate, where doctests are compiled and the attribute binds:
/// each `compile_fail` block of the first group repeats one function of the
/// compiling block before it, with the import of its one enum, and leaves out
/// only that function's wildcard arm, so it fails for that reason alone.
/// Without the attribute each `match` would be exhaustive and each
/// `compile_fail` block would compile.
///
/// The second group pins the attribute on each variant of `SamplesError` that
/// has fields. Its compiling block binds every field of those variants, each
/// pattern ending in `..`; each `compile_fail` block after it drops the `..`
/// from one pattern and changes nothing else. Without the attribute on that
/// variant, a pattern naming all its fields would need no `..`, and the block
/// would compile. Not part of the public surface.
///
/// Rustdoc checks the error code after `compile_fail` only on a nightly
/// toolchain; on stable a block passes whatever error stops it. So each
/// block differs from the code it repeats in one place only, and
/// `cargo +nightly test --doc --all-features NonExhaustivePins` also checks
/// the codes.
///
/// ```
/// use itu_rf::earth::{GroundError, RadiusError, SamplesError};
///
/// fn radius(error: RadiusError) -> u8 {
///     match error {
///         RadiusError::Radius => 0,
///         RadiusError::KFactor => 1,
///         _ => 2,
///     }
/// }
/// fn ground(error: GroundError) -> u8 {
///     match error {
///         GroundError::RelativePermittivity => 0,
///         GroundError::Conductivity => 1,
///         _ => 2,
///     }
/// }
/// fn samples(error: SamplesError) -> u8 {
///     match error {
///         SamplesError::LengthMismatch { .. } => 0,
///         SamplesError::TooFewSamples { .. } => 1,
///         SamplesError::NotFinite { .. } => 2,
///         SamplesError::FirstDistanceNotZero => 3,
///         SamplesError::NotIncreasing { .. } => 4,
///         _ => 5,
///     }
/// }
/// ```
///
/// ```compile_fail,E0004
/// use itu_rf::earth::RadiusError;
///
/// fn radius(error: RadiusError) -> u8 {
///     match error {
///         RadiusError::Radius => 0,
///         RadiusError::KFactor => 1,
///     }
/// }
/// ```
///
/// ```compile_fail,E0004
/// use itu_rf::earth::GroundError;
///
/// fn ground(error: GroundError) -> u8 {
///     match error {
///         GroundError::RelativePermittivity => 0,
///         GroundError::Conductivity => 1,
///     }
/// }
/// ```
///
/// ```compile_fail,E0004
/// use itu_rf::earth::SamplesError;
///
/// fn samples(error: SamplesError) -> u8 {
///     match error {
///         SamplesError::LengthMismatch { .. } => 0,
///         SamplesError::TooFewSamples { .. } => 1,
///         SamplesError::NotFinite { .. } => 2,
///         SamplesError::FirstDistanceNotZero => 3,
///         SamplesError::NotIncreasing { .. } => 4,
///     }
/// }
/// ```
///
/// ```
/// use itu_rf::earth::SamplesError;
///
/// fn fields(error: SamplesError) -> [usize; 2] {
///     match error {
///         SamplesError::LengthMismatch { distances, heights, .. } => [distances, heights],
///         SamplesError::TooFewSamples { len, .. } => [len, 0],
///         SamplesError::NotFinite { index, .. } => [index, 0],
///         SamplesError::NotIncreasing { index, .. } => [index, 0],
///         _ => [0, 0],
///     }
/// }
/// ```
///
/// ```compile_fail,E0638
/// use itu_rf::earth::SamplesError;
///
/// fn fields(error: SamplesError) -> [usize; 2] {
///     match error {
///         SamplesError::LengthMismatch { distances, heights } => [distances, heights],
///         SamplesError::TooFewSamples { len, .. } => [len, 0],
///         SamplesError::NotFinite { index, .. } => [index, 0],
///         SamplesError::NotIncreasing { index, .. } => [index, 0],
///         _ => [0, 0],
///     }
/// }
/// ```
///
/// ```compile_fail,E0638
/// use itu_rf::earth::SamplesError;
///
/// fn fields(error: SamplesError) -> [usize; 2] {
///     match error {
///         SamplesError::LengthMismatch { distances, heights, .. } => [distances, heights],
///         SamplesError::TooFewSamples { len } => [len, 0],
///         SamplesError::NotFinite { index, .. } => [index, 0],
///         SamplesError::NotIncreasing { index, .. } => [index, 0],
///         _ => [0, 0],
///     }
/// }
/// ```
///
/// ```compile_fail,E0638
/// use itu_rf::earth::SamplesError;
///
/// fn fields(error: SamplesError) -> [usize; 2] {
///     match error {
///         SamplesError::LengthMismatch { distances, heights, .. } => [distances, heights],
///         SamplesError::TooFewSamples { len, .. } => [len, 0],
///         SamplesError::NotFinite { index } => [index, 0],
///         SamplesError::NotIncreasing { index, .. } => [index, 0],
///         _ => [0, 0],
///     }
/// }
/// ```
///
/// ```compile_fail,E0638
/// use itu_rf::earth::SamplesError;
///
/// fn fields(error: SamplesError) -> [usize; 2] {
///     match error {
///         SamplesError::LengthMismatch { distances, heights, .. } => [distances, heights],
///         SamplesError::TooFewSamples { len, .. } => [len, 0],
///         SamplesError::NotFinite { index, .. } => [index, 0],
///         SamplesError::NotIncreasing { index } => [index, 0],
///         _ => [0, 0],
///     }
/// }
/// ```
#[cfg(doctest)]
struct NonExhaustivePins;

/// Terrain heights sampled along a path, from the station at its first sample
/// to the station at its last.
///
/// Distances are in metres from the first sample, which is at exactly 0 m,
/// and the last distance is the path length. Heights are in metres above sea
/// level and may be negative. The first and last heights are the ground under
/// the two antennas; the antenna heights above that ground are given
/// separately to the model that takes the samples, such as
/// [`SphericalEarth::general_path_loss`](crate::p526::SphericalEarth::general_path_loss).
///
/// The spacing need not be even, but it should not be coarse compared with the
/// terrain data it comes from. The models do not interpolate between samples,
/// so a long flat stretch, such as water, still needs samples along it: across
/// a wide gap the Earth's curvature is lost.
///
/// ```
/// use itu_rf::earth::HeightSamples;
///
/// // A 10 km path over a 150 m ridge, sampled every 2.5 km.
/// let samples = HeightSamples::new(
///     vec![0.0, 2_500.0, 5_000.0, 7_500.0, 10_000.0],
///     vec![20.0, 60.0, 150.0, 40.0, 10.0],
/// )
/// .unwrap();
/// assert_eq!(samples.path_length_m(), 10_000.0);
/// assert_eq!(samples.reversed().heights_m()[0], 10.0);
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct HeightSamples {
    distances_m: Vec<f64>,
    heights_m: Vec<f64>,
}

impl HeightSamples {
    /// Validate and take ownership of the samples.
    ///
    /// Requires equal lengths, at least 3 samples, finite values, a first
    /// distance of exactly 0 m, and distances that strictly increase, both as
    /// given and as measured from the far end. The last rule is what makes
    /// [`reversed`](Self::reversed) always valid: in `f64`, two distances a
    /// hair apart near the far end can round to the same distance from it.
    pub fn new(mut distances_m: Vec<f64>, heights_m: Vec<f64>) -> Result<Self, SamplesError> {
        if distances_m.len() != heights_m.len() {
            return Err(SamplesError::LengthMismatch {
                distances: distances_m.len(),
                heights: heights_m.len(),
            });
        }
        if distances_m.len() < 3 {
            return Err(SamplesError::TooFewSamples {
                len: distances_m.len(),
            });
        }
        if let Some(index) = (0..distances_m.len())
            .find(|&i| !(distances_m[i].is_finite() && heights_m[i].is_finite()))
        {
            return Err(SamplesError::NotFinite { index });
        }
        if distances_m[0] != 0.0 {
            return Err(SamplesError::FirstDistanceNotZero);
        }
        // −0.0 passed the check above; store +0.0 so the start is always the
        // same value, whatever its sign bit was.
        distances_m[0] = 0.0;
        let d = distances_m[distances_m.len() - 1];
        if let Some(index) = (1..distances_m.len()).find(|&i| {
            let (before, here) = (distances_m[i - 1], distances_m[i]);
            !(here > before && d - here < d - before)
        }) {
            return Err(SamplesError::NotIncreasing { index });
        }
        Ok(Self {
            distances_m,
            heights_m,
        })
    }

    /// Distances from the first sample (m), starting at 0.
    pub fn distances_m(&self) -> &[f64] {
        &self.distances_m
    }

    /// Terrain heights above sea level (m), in path order.
    pub fn heights_m(&self) -> &[f64] {
        &self.heights_m
    }

    /// Number of samples, at least 3.
    pub fn sample_count(&self) -> usize {
        self.distances_m.len()
    }

    /// Path length (m): the distance of the last sample.
    pub fn path_length_m(&self) -> f64 {
        self.distances_m[self.distances_m.len() - 1]
    }

    /// The same path seen from the other end: samples in reverse order, with
    /// distances d − dᵢ measured from the last station. Pair it with the
    /// antenna heights swapped.
    ///
    /// Never fails. The result is a valid `HeightSamples` whose first distance
    /// is exactly 0 m and whose path length is exactly the same, and it can
    /// itself be reversed again.
    #[must_use]
    pub fn reversed(&self) -> Self {
        let d = self.path_length_m();
        let distances_m: Vec<f64> = self.distances_m.iter().rev().map(|&di| d - di).collect();
        let heights_m: Vec<f64> = self.heights_m.iter().rev().copied().collect();
        debug_assert!(
            Self::new(distances_m.clone(), heights_m.clone()).is_ok(),
            "reversal broke the sample invariants"
        );
        Self {
            distances_m,
            heights_m,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    /// k = 4/3 gives 4/3 × 6 371 km = 8 494.67 km, and `k_factor` inverts it.
    ///
    /// **Why:** catches a different mean radius (6 378 km is the equatorial
    /// one) and the common slip of treating k = 4/3 as exactly 8 500 km; the
    /// two differ by 5.3 km.
    #[test]
    fn k_factor_scales_the_mean_earth_radius() {
        let a_e = EffectiveRadius::from_k_factor(4.0 / 3.0).unwrap();
        assert_relative_eq!(a_e.radius_km(), 8_494.666_666_666_667, max_relative = 1e-12);
        assert_relative_eq!(a_e.k_factor(), 4.0 / 3.0, max_relative = 1e-12);
        assert_ne!(a_e, EffectiveRadius::from_kilometres(8_500.0).unwrap());
    }

    /// The kilometre and metre constructors agree, and the getters return
    /// each unit.
    ///
    /// **Why:** a factor of 1 000 dropped or applied twice in either
    /// constructor or getter would make 8 500 km an 8.5 km or 8 500 000 km
    /// Earth, and every diffraction result built on it wrong.
    #[test]
    fn radius_units_agree() {
        let from_km = EffectiveRadius::from_kilometres(8_500.0).unwrap();
        let from_m = EffectiveRadius::from_metres(8_500_000.0).unwrap();
        assert_eq!(from_km, from_m);
        assert_eq!(from_km.radius_m(), 8_500_000.0);
        assert_eq!(from_km.radius_km(), 8_500.0);
    }

    /// Zero, negative, NaN and infinite radii and k factors are rejected, each
    /// with the error that names it, and so are finite, positive inputs that
    /// overflow in metres or round to zero in kilometres or as k.
    ///
    /// **Why:** a_e divides and takes roots in the diffraction formulas; a
    /// zero or negative radius would come back as NaN or a plausible-looking
    /// wrong loss instead of an error at the call that caused it. A subnormal
    /// radius is positive but reads back as 0 km, so it is rejected too.
    /// `from_kilometres` checks the radius after converting it to metres: a
    /// check on the kilometre value alone would accept 1e306 km, stored as
    /// +∞ m, and 5e-324 km, whose k factor is 0.
    #[test]
    fn radius_rejects_non_positive_and_non_finite() {
        for bad in [0.0, -0.0, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(EffectiveRadius::from_metres(bad), Err(RadiusError::Radius));
            assert_eq!(
                EffectiveRadius::from_kilometres(bad),
                Err(RadiusError::Radius)
            );
            assert_eq!(
                EffectiveRadius::from_k_factor(bad),
                Err(RadiusError::KFactor)
            );
        }
        // Finite, but k × 6 371 km overflows: still reported against k.
        assert_eq!(
            EffectiveRadius::from_k_factor(f64::MAX),
            Err(RadiusError::KFactor)
        );
        // Positive, but so small that the radius in km, and so k, round to 0.
        assert_eq!(
            EffectiveRadius::from_metres(5e-324),
            Err(RadiusError::Radius)
        );
        // Finite in km, but infinite in metres; and positive in metres, but
        // with a k factor that rounds to 0.
        assert_eq!(
            EffectiveRadius::from_kilometres(1e306),
            Err(RadiusError::Radius)
        );
        assert_eq!(
            EffectiveRadius::from_kilometres(5e-324),
            Err(RadiusError::Radius)
        );
    }

    /// Each error's message names the quantity it is about, and the samples
    /// errors give the counts and the 0-based index they carry.
    ///
    /// **Why:** callers show these messages to whoever supplied the input.  A
    /// message attached to the wrong variant (the radius text on a bad k, or
    /// the two ground constants swapped), or a count or index printed from
    /// the wrong field, would send them to fix the wrong value.
    #[test]
    fn error_messages_name_the_quantity_and_index() {
        let cases: [(String, &str); 9] = [
            (
                RadiusError::Radius.to_string(),
                "effective Earth radius must",
            ),
            (
                RadiusError::KFactor.to_string(),
                "effective Earth-radius factor k must",
            ),
            (
                GroundError::RelativePermittivity.to_string(),
                "relative permittivity must",
            ),
            (GroundError::Conductivity.to_string(), "conductivity must"),
            (
                SamplesError::LengthMismatch {
                    distances: 3,
                    heights: 2,
                }
                .to_string(),
                "3 distances but 2 heights",
            ),
            (
                SamplesError::TooFewSamples { len: 2 }.to_string(),
                "2 samples",
            ),
            (
                SamplesError::NotFinite { index: 4 }.to_string(),
                "sample 4 is not finite",
            ),
            (
                SamplesError::FirstDistanceNotZero.to_string(),
                "the first distance must be exactly 0 m",
            ),
            (
                SamplesError::NotIncreasing { index: 7 }.to_string(),
                "distance 7 is not greater",
            ),
        ];
        for (message, start) in cases {
            assert!(
                message.starts_with(start),
                "{message:?} should start with {start:?}"
            );
        }
    }

    /// ε = 1 and σ = 0 are accepted as the limits; anything below them, and
    /// NaN or ∞, is rejected with the error naming that constant.
    ///
    /// **Why:** pins both boundaries as inclusive and checks that the two
    /// constants are not swapped in the error, so a caller is told which
    /// argument was wrong.
    #[test]
    fn ground_constants_bounds() {
        let limits = GroundConstants::new(1.0, 0.0).unwrap();
        assert_eq!(limits.relative_permittivity(), 1.0);
        assert_eq!(limits.conductivity_s_per_m(), 0.0);

        let sea = GroundConstants::new(80.0, 5.0).unwrap();
        assert_eq!(
            (sea.relative_permittivity(), sea.conductivity_s_per_m()),
            (80.0, 5.0)
        );

        for bad in [0.999, f64::NAN, f64::INFINITY] {
            assert_eq!(
                GroundConstants::new(bad, 0.01),
                Err(GroundError::RelativePermittivity)
            );
        }
        for bad in [-1e-9, f64::NAN, f64::INFINITY] {
            assert_eq!(
                GroundConstants::new(15.0, bad),
                Err(GroundError::Conductivity)
            );
        }
    }

    fn ridge() -> HeightSamples {
        HeightSamples::new(
            vec![0.0, 2_500.0, 5_000.0, 7_500.0, 10_000.0],
            vec![20.0, 60.0, 150.0, 40.0, 10.0],
        )
        .unwrap()
    }

    /// The accessors return the samples as given, and the path length is the
    /// last distance.
    ///
    /// **Why:** pins the orientation: index 0 is the first station. A
    /// constructor that sorted or reversed its input would pass every
    /// validation test and still hand the models the path backwards.
    #[test]
    fn samples_keep_their_order() {
        let s = ridge();
        assert_eq!(s.distances_m(), &[0.0, 2_500.0, 5_000.0, 7_500.0, 10_000.0]);
        assert_eq!(s.heights_m(), &[20.0, 60.0, 150.0, 40.0, 10.0]);
        assert_eq!(s.sample_count(), 5);
        assert_eq!(s.path_length_m(), 10_000.0);
    }

    /// Each rule is reported with its own error, in the documented order.
    ///
    /// **Why:** callers act on the variant and index. This pins that a
    /// short, mismatched, non-finite, offset or unordered input is rejected at
    /// all; the inputs that break two rules at once pin that the first rule in
    /// the documented order, and the first bad index, is the one reported.
    #[test]
    fn samples_report_the_first_broken_rule() {
        let new = |d: &[f64], h: &[f64]| HeightSamples::new(d.to_vec(), h.to_vec());

        assert_eq!(
            new(&[0.0, 1.0, 2.0], &[0.0, 0.0]),
            Err(SamplesError::LengthMismatch {
                distances: 3,
                heights: 2
            })
        );
        assert_eq!(
            new(&[0.0, 1.0], &[0.0, 0.0]),
            Err(SamplesError::TooFewSamples { len: 2 })
        );
        assert_eq!(
            new(&[0.0, 1.0, f64::NAN], &[0.0, 0.0, 0.0]),
            Err(SamplesError::NotFinite { index: 2 })
        );
        assert_eq!(
            new(&[0.0, 1.0, 2.0], &[0.0, f64::INFINITY, 0.0]),
            Err(SamplesError::NotFinite { index: 1 })
        );
        // A NaN first distance is reported as non-finite, not as a non-zero start.
        assert_eq!(
            new(&[f64::NAN, 1.0, 2.0], &[0.0, 0.0, 0.0]),
            Err(SamplesError::NotFinite { index: 0 })
        );
        assert_eq!(
            new(&[1.0, 2.0, 3.0], &[0.0, 0.0, 0.0]),
            Err(SamplesError::FirstDistanceNotZero)
        );
        assert_eq!(
            new(&[0.0, 2.0, 2.0, 3.0], &[0.0, 0.0, 0.0, 0.0]),
            Err(SamplesError::NotIncreasing { index: 2 })
        );
        assert_eq!(
            new(&[0.0, 3.0, 2.0], &[0.0, 0.0, 0.0]),
            Err(SamplesError::NotIncreasing { index: 2 })
        );
        // Two rules broken at once: the earlier rule, and the earlier index, wins.
        assert_eq!(
            new(&[0.0, 1.0], &[0.0]),
            Err(SamplesError::LengthMismatch {
                distances: 2,
                heights: 1
            })
        );
        assert_eq!(
            new(&[0.0, f64::NAN], &[0.0, 0.0]),
            Err(SamplesError::TooFewSamples { len: 2 })
        );
        assert_eq!(
            new(&[0.0, f64::NAN, f64::INFINITY], &[0.0, 0.0, 0.0]),
            Err(SamplesError::NotFinite { index: 1 })
        );
        assert_eq!(
            new(&[5.0, 1.0, 2.0], &[0.0, 0.0, 0.0]),
            Err(SamplesError::FirstDistanceNotZero)
        );
        // Negative heights (below sea level) are fine.
        assert!(new(&[0.0, 1.0, 2.0], &[-400.0, -390.0, -410.0]).is_ok());
    }

    /// A first distance of −0.0 is accepted and stored as +0.0.
    ///
    /// **Why:** −0.0 equals 0.0, so the check lets it through, but its sign
    /// bit would reach the models (`atan2(0.0, -0.0)` is π and `1.0 / -0.0`
    /// is −∞), and the path would no longer match itself reversed twice, bit
    /// for bit.
    #[test]
    fn negative_zero_start_is_stored_as_positive_zero() {
        let s = HeightSamples::new(vec![-0.0, 1.0, 3.0], vec![0.0, 0.0, 0.0]).unwrap();
        assert_eq!(s.distances_m()[0].to_bits(), 0.0_f64.to_bits());
        assert_eq!(s.reversed().reversed(), s);
    }

    /// The radius and ground constructors can build `const` items.
    ///
    /// **Why:** a fixed radius, such as the 8 500 km a Recommendation offers
    /// as a fallback, and fixed ground values have to be constants. This stops
    /// compiling if a constructor loses `const`.
    #[test]
    fn constructors_are_const() {
        const A_E: EffectiveRadius = match EffectiveRadius::from_kilometres(8_500.0) {
            Ok(radius) => radius,
            Err(_) => panic!("8 500 km is a valid radius"),
        };
        const SEA: GroundConstants = match GroundConstants::new(80.0, 5.0) {
            Ok(ground) => ground,
            Err(_) => panic!("ε = 80, σ = 5 S/m are valid"),
        };
        assert_eq!(A_E.radius_km(), 8_500.0);
        assert_eq!(SEA.relative_permittivity(), 80.0);
    }

    /// Distances 1e-11 m apart at the start of a 1 000 km path are distinct,
    /// but their distances from the far end round to the same `f64`, so they
    /// are rejected.
    ///
    /// **Why:** without the far-end check, `reversed` would produce two equal
    /// distances and break the invariant it promises. This pins the check.
    #[test]
    fn samples_reject_distances_that_collide_from_the_far_end() {
        let d = 1_000_000.0_f64;
        assert_eq!(d - 1e-11, d, "premise: the far-end distances collide");
        assert_eq!(
            HeightSamples::new(vec![0.0, 1e-11, d], vec![0.0, 0.0, 0.0]),
            Err(SamplesError::NotIncreasing { index: 1 })
        );
    }

    /// Reversal mirrors the path: heights in reverse order, distances d − dᵢ,
    /// first distance exactly 0, same path length. Reversing twice gives the
    /// original back when the distances are exact in `f64`.
    ///
    /// **Why:** reciprocity tests of the diffraction models rest on this. A
    /// reversal that kept the distances, or reversed only one of the two
    /// vectors, would still be a valid `HeightSamples`.
    #[test]
    fn reversal_mirrors_the_path() {
        let r = ridge().reversed();
        assert_eq!(r.distances_m(), &[0.0, 2_500.0, 5_000.0, 7_500.0, 10_000.0]);
        assert_eq!(r.heights_m(), &[10.0, 40.0, 150.0, 60.0, 20.0]);
        assert_eq!(r.path_length_m(), 10_000.0);
        assert_eq!(r.reversed(), ridge());

        let uneven = HeightSamples::new(vec![0.0, 100.0, 1_000.0], vec![5.0, 6.0, 7.0]).unwrap();
        assert_eq!(uneven.reversed().distances_m(), &[0.0, 900.0, 1_000.0]);
    }

    /// Reversal stays valid, repeatedly, for irregular spacings down to a few
    /// ulps of the path length, where `f64` rounding bites.
    ///
    /// **Why:** `reversed` promises a valid result without re-checking. Its
    /// proof rests on Sterbenz's lemma (d − x is exact for x ≥ d/2); this
    /// exercises it over 2 000 pseudo-random paths, re-validating each
    /// reversal through `new`.
    #[test]
    fn reversal_is_always_valid() {
        // Deterministic xorshift, so the test needs no random-number crate.
        let mut state = 0x9E37_79B9_7F4A_7C15_u64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1_u64 << 53) as f64
        };
        let mut checked = 0;
        for _ in 0..2_000 {
            let d = 1.0 + next() * 1e6;
            let n = 3 + (next() * 20.0) as usize;
            let mut distances = vec![0.0];
            for i in 1..n - 1 {
                // Mix wide gaps with gaps of a few ulps near either end.
                let x = match i % 3 {
                    0 => next() * d,
                    1 => d * (1.0 - next() * 1e-15),
                    _ => next() * 1e-12 * d,
                };
                distances.push(x);
            }
            distances.push(d);
            distances.sort_by(f64::total_cmp);
            let heights = vec![0.0; n];
            let Ok(samples) = HeightSamples::new(distances, heights) else {
                continue; // collisions are rejected; only valid inputs matter here
            };
            let mut current = samples;
            for _ in 0..3 {
                current = current.reversed();
                let again = HeightSamples::new(
                    current.distances_m().to_vec(),
                    current.heights_m().to_vec(),
                );
                assert_eq!(again.as_ref(), Ok(&current));
            }
            checked += 1;
        }
        assert!(checked > 500, "only {checked} of 2 000 paths were valid");
    }
}
