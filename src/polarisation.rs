//! Wave polarisation model.
//!
//! Describes the polarisation state of a transmitted RF wave.  Used by:
//!
//! - [`RainAtmosphere`][crate::p838::RainAtmosphere] for the H/V
//!   coupling correction in ITU-R P.838-3.
//! - [`polarisation_mismatch_loss`][crate::link::polarisation_mismatch_loss]
//!   to compute the power loss when TX and RX polarisations differ.
//!
//! Linear polarisations are described by the tilt angle **τ** of the
//! E-field, measured in the antenna-aperture plane around the
//! propagation axis (`0 rad` = horizontal, `π/2 rad` = vertical).  Use
//! the [`Polarisation::linear_deg`] / [`Polarisation::linear_rad`]
//! constructors to build a `Linear(τ)` value without reaching for the
//! underlying [`Angle`] type.

use crate::units::{Angle, degree, radian};

/// Polarisation state of an RF wave.
///
/// Five common cases are modelled directly:
///
/// | Variant | Description |
/// |---|---|
/// | [`RightCircular`][Self::RightCircular] | RHCP. Common default for terrestrial and satellite links. |
/// | [`LeftCircular`][Self::LeftCircular]   | LHCP. Opposite handedness to RHCP. |
/// | [`Horizontal`][Self::Horizontal]       | Linear, τ = 0. |
/// | [`Vertical`][Self::Vertical]           | Linear, τ = π/2. |
/// | [`Linear`][Self::Linear]`(τ)`          | Linear at an arbitrary tilt angle. |
///
/// The default variant is [`RightCircular`][Self::RightCircular].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Polarisation {
    /// Right-hand circular polarisation.  Elevation-independent;
    /// common default for terrestrial and satellite links.
    RightCircular,
    /// Left-hand circular polarisation.  Elevation-independent.
    /// Opposite handedness to [`Self::RightCircular`].
    LeftCircular,
    /// Horizontal linear polarisation (τ = 0).
    Horizontal,
    /// Vertical linear polarisation (τ = π/2 rad).
    Vertical,
    /// General linear polarisation.
    ///
    /// The inner [`Angle`] is the tilt angle **τ** of the E-field,
    /// measured in the antenna-aperture plane around the propagation
    /// axis (`0 rad` = horizontal, `π/2 rad` = vertical).  Not to be
    /// confused with the slant-path elevation angle θ used by
    /// [`crate::p838::RainAtmosphere`].
    ///
    /// Prefer the [`Polarisation::linear_deg`] /
    /// [`Polarisation::linear_rad`] constructors at call sites.
    Linear(Angle),
}

impl Default for Polarisation {
    /// Right-hand circular — a sensible default for terrestrial and
    /// satellite links.
    fn default() -> Self {
        Self::RightCircular
    }
}

impl Polarisation {
    /// Build a [`Polarisation::Linear`] from a tilt angle in **degrees**.
    /// `0°` = horizontal, `90°` = vertical.
    ///
    /// ```rust
    /// use itu_rf::prelude::Polarisation;
    /// let p = Polarisation::linear_deg(45.0);
    /// ```
    pub fn linear_deg(tau_deg: f64) -> Self {
        Self::Linear(Angle::new::<degree>(tau_deg))
    }

    /// Build a [`Polarisation::Linear`] from a tilt angle in **radians**.
    /// `0` = horizontal, `π/2` = vertical.
    ///
    /// ```rust
    /// use itu_rf::prelude::Polarisation;
    /// let p = Polarisation::linear_rad(std::f64::consts::FRAC_PI_4);
    /// ```
    pub fn linear_rad(tau_rad: f64) -> Self {
        Self::Linear(Angle::new::<radian>(tau_rad))
    }

    /// Project to the linear subset.  Returns `None` for the circular
    /// variants.
    ///
    /// Internal helper for code paths (currently
    /// [`crate::link::polarisation_mismatch_loss`]) that need to
    /// pattern-match exhaustively against the linear branch without an
    /// `unreachable!` arm.
    pub(crate) fn as_linear(self) -> Option<LinearPolarisation> {
        match self {
            Self::Horizontal => Some(LinearPolarisation::Horizontal),
            Self::Vertical => Some(LinearPolarisation::Vertical),
            Self::Linear(tau) => Some(LinearPolarisation::Tilt(tau)),
            Self::LeftCircular | Self::RightCircular => None,
        }
    }
}

/// The linear subset of [`Polarisation`].
///
/// Internal helper used by [`crate::link::polarisation_mismatch_loss`] to make
/// pattern-matching exhaustive without an `unreachable!` branch.  Not
/// part of the public API — external callers should keep working with
/// the flat [`Polarisation`] enum.
#[derive(Debug, Clone, Copy)]
pub(crate) enum LinearPolarisation {
    /// τ = 0.
    Horizontal,
    /// τ = π/2.
    Vertical,
    /// τ at an arbitrary angle.
    Tilt(Angle),
}

impl LinearPolarisation {
    /// Tilt angle τ in radians, measured in the antenna-aperture plane.
    pub(crate) fn tilt_rad(self) -> f64 {
        match self {
            Self::Horizontal => 0.0,
            Self::Vertical => std::f64::consts::FRAC_PI_2,
            Self::Tilt(tau) => tau.get::<radian>(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `linear_deg(45)` and `linear_rad(π/4)` are sugar for the explicit
    /// `Linear(Angle::new::<degree>(45.0))` form.
    ///
    /// **Why:** equality comparisons (used by `polarisation_mismatch_loss`'s
    /// circular arm) must hold however the value was built.  A `linear_deg`
    /// that stored its argument as radians, or a `linear_rad` that read it as
    /// degrees, builds a different angle and fails the equality.
    #[test]
    fn linear_constructors_match_explicit_form() {
        let explicit_deg = Polarisation::Linear(Angle::new::<degree>(45.0));
        let helper_deg = Polarisation::linear_deg(45.0);
        assert_eq!(helper_deg, explicit_deg);

        let explicit_rad = Polarisation::Linear(Angle::new::<radian>(std::f64::consts::FRAC_PI_4));
        let helper_rad = Polarisation::linear_rad(std::f64::consts::FRAC_PI_4);
        assert_eq!(helper_rad, explicit_rad);
    }

    /// `as_linear()` returns `None` for both circular variants and
    /// `Some(_)` for every linear variant.
    ///
    /// **Why:** this is the partitioning contract relied on by
    /// `polarisation_mismatch_loss`.  A regression here (e.g. a new
    /// circular-like variant added without updating `as_linear`) would
    /// push `unreachable!()` panics back into the mismatch-loss code.
    #[test]
    fn as_linear_partitions_variants() {
        assert!(Polarisation::LeftCircular.as_linear().is_none());
        assert!(Polarisation::RightCircular.as_linear().is_none());

        assert!(Polarisation::Horizontal.as_linear().is_some());
        assert!(Polarisation::Vertical.as_linear().is_some());
        assert!(Polarisation::linear_deg(37.0).as_linear().is_some());
    }

    /// `LinearPolarisation::tilt_rad` returns 0 for `Horizontal`, π/2
    /// for `Vertical`, and the tilt for `Tilt(τ)`.
    ///
    /// **Why:** the mismatch formula takes its angles from this helper, so
    /// the named variants must give the same tilt as the equivalent
    /// `Linear(τ)`.  A `Vertical` arm written in degrees (90 in place of
    /// π/2), or a `Tilt` arm that returned degrees (45 in place of π/4),
    /// fails here.
    #[test]
    fn linear_tilt_rad_named_variants() {
        let h = Polarisation::Horizontal.as_linear().unwrap();
        let v = Polarisation::Vertical.as_linear().unwrap();
        let t = Polarisation::linear_deg(45.0).as_linear().unwrap();
        assert_eq!(h.tilt_rad(), 0.0);
        assert!((v.tilt_rad() - std::f64::consts::FRAC_PI_2).abs() < 1e-6);
        assert!((t.tilt_rad() - std::f64::consts::FRAC_PI_4).abs() < 1e-5);
    }

    /// `Polarisation::default()` is RHCP.
    ///
    /// **Why:** a caller that builds its `Polarisation` with `Default`
    /// gets whatever this returns.  Changing the default silently shifts
    /// every such caller's behaviour, so this is pinned here.
    #[test]
    fn default_is_right_circular() {
        assert_eq!(Polarisation::default(), Polarisation::RightCircular);
    }
}
