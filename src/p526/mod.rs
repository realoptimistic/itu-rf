//! ITU-R P.526-16 (11/2025) — propagation by diffraction.
//!
//! Diffraction loss is the loss **in excess of free space** that an obstacle,
//! or the Earth itself, adds when it blocks part of the path. It goes in
//! [`LinkBudget::diffraction_loss`](crate::link::LinkBudget::diffraction_loss),
//! next to the free-space path loss, never in place of it.
//!
//! # Implemented
//!
//! | Section | Method | Entry points |
//! |---|---|---|
//! | § 4.1 | Single knife-edge obstacle | [`diffraction_parameter`] (eq. 26), [`fresnel_kirchhoff_loss`] (eq. 31) |
//! | § 3.1.1, § 3.2 | Smooth spherical Earth, any path length, 10 MHz and above | [`SphericalEarth::smooth_path_loss`] |
//! | § 4.5 | General terrestrial path from terrain samples, 10 MHz and above | [`SphericalEarth::general_path_loss`], [`SphericalEarth::general_path_breakdown`] |
//!
//! [`FALLBACK_EFFECTIVE_RADIUS`] is the 8 500 km effective Earth radius that
//! § 1 offers when nothing better is known. Nothing in this module applies it
//! by default.
//!
//! # Units
//!
//! Frequencies are typed; lengths are `f64` in metres, with an `_m` suffix.
//! The Recommendation's own km/m mixes stay inside the implementation.
//!
//! # Example
//!
//! ```
//! use itu_rf::p526::{diffraction_parameter, fresnel_kirchhoff_loss};
//! use itu_rf::units::{Frequency, megahertz};
//!
//! // A ridge 25 m above the line between two stations 8 km and 12 km away.
//! let nu = diffraction_parameter(Frequency::new::<megahertz>(600.0), 25.0, 8_000.0, 12_000.0)
//!     .unwrap();
//! match fresnel_kirchhoff_loss(nu) {
//!     Some(loss) => assert!((11.5..12.5).contains(&loss.value())), // ν ≈ 0.72: 12.0 dB
//!     None => unreachable!("ν ≈ 0.72 is inside eq. 31's range"),
//! }
//! ```

mod smooth_earth;
mod terrestrial_path;

pub use smooth_earth::SphericalEarth;
pub use terrestrial_path::GeneralPathBreakdown;

use crate::earth::EffectiveRadius;
use crate::units::{Decibel, Frequency, SPEED_OF_LIGHT_M_PER_S, hertz};

/// Effective Earth radius of 8 500 km, which ITU-R P.526-16 § 1 says "may be
/// taken as a basis" if no other information is available.
///
/// A named fallback, not a default: nothing in this crate uses it unless the
/// caller passes it. P.526-16 § 1 asks for the effective radius appropriate
/// to the mean atmospheric refraction on the path, and for that refers to
/// Recommendation ITU-R P.834, from which this crate takes nothing. It is
/// also not the radius for k = 4/3, which is 8 494.7 km.
pub const FALLBACK_EFFECTIVE_RADIUS: EffectiveRadius =
    match EffectiveRadius::from_kilometres(8_500.0) {
        Ok(radius) => radius,
        Err(_) => panic!("8 500 km is a valid effective radius"),
    };

/// Diffraction parameter ν of a single knife-edge obstacle, ITU-R P.526-16
/// § 4.1 eq. 26:
///
/// ```text
/// ν = h · √( (2/λ) · (1/d₁ + 1/d₂) ),    λ = c / f
/// ```
///
/// - `obstacle_height_m`: height of the top of the obstacle above the
///   straight line joining the two ends of the path (m). It is negative when
///   the top is below that line, and so is ν.
/// - `d1_m`, `d2_m`: distances from the two ends of the path to the obstacle
///   (m).
///
/// Returns `None` if any input is not finite, if the frequency is not
/// positive, if either distance is not positive, or if ν itself overflows.
///
/// The Recommendation assumes a diffraction angle below about 0.2 rad (12°),
/// and says § 4 applies mainly above 30 MHz. Neither is checked.
#[doc(alias = "knife-edge")]
pub fn diffraction_parameter(
    frequency: Frequency,
    obstacle_height_m: f64,
    d1_m: f64,
    d2_m: f64,
) -> Option<f64> {
    let f_hz = frequency.get::<hertz>();
    let positive = |x: f64| x.is_finite() && x > 0.0;
    if !(positive(f_hz) && positive(d1_m) && positive(d2_m)) {
        return None;
    }
    let wavelength_m = SPEED_OF_LIGHT_M_PER_S / f_hz;
    let nu = obstacle_height_m * (2.0 / wavelength_m * (1.0 / d1_m + 1.0 / d2_m)).sqrt();
    nu.is_finite().then_some(nu)
}

/// Knife-edge diffraction loss J(ν), in excess of free space, from the
/// approximation of ITU-R P.526-16 § 4.1 eq. 31:
///
/// ```text
/// J(ν) = 6.9 + 20·log₁₀( √((ν − 0.1)² + 1) + ν − 0.1 )  dB,    ν > −0.78
/// ```
///
/// Returns `None` for ν ≤ −0.78, where the Recommendation does not offer
/// eq. 31, and for a ν that is not finite. Just above −0.78, eq. 31 gives
/// about 0 dB; below it, eq. 31 falls away to large negative values while the
/// exact loss (eq. 30) only ripples between about −1.4 and +1.1 dB.
///
/// For ν up to 4 eq. 31 stays within 0.13 dB of the exact eq. 30 (this
/// crate's own comparison, not a figure from the Recommendation).
/// At ν = 0, where the edge just touches the line between the two ends, it
/// gives 6.03 dB against the exact 6.02 dB.
#[doc(alias = "knife-edge")]
pub fn fresnel_kirchhoff_loss(nu: f64) -> Option<Decibel> {
    if !(nu > -0.78 && nu.is_finite()) {
        return None;
    }
    Some(Decibel(j31_db(nu)))
}

/// ITU-R P.526-16 § 4.1 eq. 31 without its range check (dB). § 4.5.1 applies
/// its own rule from ν = −0.78 down, so it shares only the formula.
pub(crate) fn j31_db(nu: f64) -> f64 {
    // hypot is √((ν − 0.1)² + 1) without the overflow of squaring a huge ν.
    let x = nu - 0.1;
    6.9 + 20.0 * (x.hypot(1.0) + x).log10()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::units::megahertz;
    use approx::assert_relative_eq;
    use std::f64::consts::PI;

    /// The frequency whose wavelength is exactly 1 m: λ = c / f.
    fn one_metre_wavelength() -> Frequency {
        Frequency::new::<hertz>(SPEED_OF_LIGHT_M_PER_S)
    }

    /// Fresnel integrals C(ν) and S(ν) from their power series (DLMF
    /// 7.6.4–7.6.5), independent of the Recommendation. Accurate to 1e-9 up to
    /// |ν| ≈ 3.5 and to 2e-7 at |ν| = 4, where the alternating terms (up to
    /// about 6e9) start to cancel badly in `f64`; that moves eq. 30 by under
    /// 1e-5 dB.
    fn fresnel(nu: f64) -> (f64, f64) {
        let t = PI * nu * nu / 2.0;
        let (mut c, mut s) = (0.0, 0.0);
        let mut term = 1.0; // t^k / k!
        let mut k = 0_u32;
        while k < 200 {
            let sign = if (k / 2) % 2 == 0 { 1.0 } else { -1.0 };
            let part = sign * term / f64::from(2 * k + 1);
            if k % 2 == 0 {
                c += part;
            } else {
                s += part;
            }
            k += 1;
            term *= t / f64::from(k);
            if term < 1e-18 && f64::from(k) > t {
                break;
            }
        }
        (nu * c, nu * s)
    }

    /// Exact knife-edge loss, P.526-16 § 4.1 eq. 30, from the series above.
    fn exact_loss_db(nu: f64) -> f64 {
        let (c, s) = fresnel(nu);
        let magnitude = ((1.0 - c - s).powi(2) + (c - s).powi(2)).sqrt() / 2.0;
        -20.0 * magnitude.log10()
    }

    /// The test's own Fresnel series reproduces tabulated values
    /// (Abramowitz & Stegun Table 7.7) to 1e-7.
    ///
    /// **Why:** the eq. 30 comparison below is only as good as this series. A
    /// wrong term in it would move the reference, not the code under test.
    #[test]
    fn reference_fresnel_series_matches_tables() {
        let (c1, s1) = fresnel(1.0);
        let (c2, s2) = fresnel(2.0);
        assert_relative_eq!(c1, 0.779_893_4, epsilon = 1e-7);
        assert_relative_eq!(s1, 0.438_259_1, epsilon = 1e-7);
        assert_relative_eq!(c2, 0.488_253_4, epsilon = 1e-7);
        assert_relative_eq!(s2, 0.343_415_7, epsilon = 1e-7);
        // Exact J(0) = 20·log₁₀ 2: the edge on the line halves the field.
        assert_relative_eq!(exact_loss_db(0.0), 20.0 * 2.0_f64.log10(), epsilon = 1e-12);
    }

    /// Eq. 31 stays within 0.13 dB of the exact eq. 30 for every ν in
    /// (−0.78, 4], sampled every 0.01.
    ///
    /// **Why:** this is the one anchor for eq. 31 that does not re-type its
    /// own formula. A wrong constant (6.9, 0.1), a natural logarithm, a
    /// dropped square or a flipped sign all move it by far more than
    /// 0.13 dB somewhere in the range.
    #[test]
    fn approximation_tracks_the_exact_loss() {
        let mut worst: f64 = 0.0;
        for i in 1..=478 {
            let nu = -0.78 + f64::from(i) * 0.01;
            let approx = fresnel_kirchhoff_loss(nu).unwrap().value();
            worst = worst.max((approx - exact_loss_db(nu)).abs());
        }
        assert!(worst < 0.13, "eq. 31 departs from eq. 30 by {worst:.3} dB");
    }

    /// ν = −0.78 exactly, and anything below, gives `None`; just above it
    /// eq. 31 gives a loss between 0 and 0.005 dB.
    ///
    /// **Why:** pins the printed threshold, exclusive, and pins that it is
    /// where eq. 31 crosses zero. A mistyped threshold would either return a
    /// negative "loss" (−0.87 → eq. 31 is below 0) or cut off real losses.
    #[test]
    fn range_ends_at_minus_0_78() {
        assert_eq!(fresnel_kirchhoff_loss(-0.78), None);
        assert_eq!(fresnel_kirchhoff_loss(-3.0), None);
        let edge = fresnel_kirchhoff_loss(-0.78 + 1e-12).unwrap().value();
        assert!((0.0..0.005).contains(&edge), "J just above −0.78 = {edge}");
    }

    /// NaN and ±∞ give `None`; a huge but finite ν gives the finite
    /// asymptote 6.9 + 20·log₁₀(2ν − 0.2).
    ///
    /// **Why:** a NaN must not come back as a loss, and squaring a large ν
    /// directly would overflow to an infinite loss where eq. 31 is finite.
    #[test]
    fn non_finite_and_huge_inputs() {
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(fresnel_kirchhoff_loss(bad), None);
        }
        let nu = 1e200;
        let loss = fresnel_kirchhoff_loss(nu).unwrap().value();
        assert_relative_eq!(loss, 6.9 + 20.0 * (2.0 * nu).log10(), max_relative = 1e-12);
    }

    /// J(ν) from eq. 31 rises strictly across its whole range.
    ///
    /// **Why:** extends the check beyond ν = 4, where the eq. 30 comparison
    /// stops, out to ν ≈ 19: a deeper obstacle always costs more.  A sign
    /// slip in eq. 31, √((ν − 0.1)² + 1) − (ν − 0.1), makes J fall with ν and
    /// fails at the first step.
    #[test]
    fn loss_rises_with_nu() {
        let mut previous = fresnel_kirchhoff_loss(-0.779).unwrap().value();
        for i in 1..=2_000 {
            let nu = -0.779 + f64::from(i) * 0.01;
            let loss = fresnel_kirchhoff_loss(nu).unwrap().value();
            assert!(loss > previous, "J({nu}) = {loss} ≤ {previous}");
            previous = loss;
        }
    }

    /// With λ = 1 m, h = 10 m and d₁ = d₂ = 1 km, eq. 26 gives
    /// ν = 10·√(2·(2/1 000)) = √0.4.
    ///
    /// **Why:** pins eq. 26 with an exact wavelength. Using λ = 300/f instead
    /// of c/f, kilometres for the distances, or dropping the factor 2 all
    /// change ν by far more than the 1e-12 tolerance.
    #[test]
    fn parameter_matches_eq_26() {
        let nu = diffraction_parameter(one_metre_wavelength(), 10.0, 1_000.0, 1_000.0).unwrap();
        assert_relative_eq!(nu, 0.4_f64.sqrt(), max_relative = 1e-12);
    }

    /// Eq. 26 agrees with the angle forms eq. 27
    /// (ν = θ·√(2/(λ·(1/d₁ + 1/d₂)))), eq. 28 (ν = √(2hθ/λ)) and eq. 29
    /// (ν = √((2d/λ)·α₁α₂)), taking the small angles θ = h/d₁ + h/d₂,
    /// α₁ = h/d₁ and α₂ = h/d₂ over an unequal split of the path. With those
    /// angles each form is eq. 26 rewritten, so they agree to rounding.
    ///
    /// **Why:** the four forms describe one geometry. Agreement pins which
    /// distance is which: swapping in the whole path length d for d₁ or d₂
    /// in eq. 26 breaks each of the three comparisons.
    #[test]
    fn parameter_matches_the_angle_forms() {
        let (h, d1, d2) = (12.0, 3_000.0, 17_000.0);
        let f = Frequency::new::<megahertz>(900.0);
        let lambda = SPEED_OF_LIGHT_M_PER_S / f.get::<hertz>();
        let nu = diffraction_parameter(f, h, d1, d2).unwrap();

        let theta = h / d1 + h / d2;
        let (alpha1, alpha2) = (h / d1, h / d2);
        assert_relative_eq!(
            nu,
            theta * (2.0 / (lambda * (1.0 / d1 + 1.0 / d2))).sqrt(),
            max_relative = 1e-12
        );
        assert_relative_eq!(nu, (2.0 * h * theta / lambda).sqrt(), max_relative = 1e-12);
        assert_relative_eq!(
            nu,
            (2.0 * (d1 + d2) / lambda * alpha1 * alpha2).sqrt(),
            max_relative = 1e-12
        );
    }

    /// ν has the sign of the obstacle height, and is zero when the edge
    /// touches the line between the two ends.
    ///
    /// **Why:** a clearance (negative h) must give a negative ν, which
    /// [`fresnel_kirchhoff_loss`] turns into little or no loss. Taking the
    /// square root of h·(…) instead would lose the sign.
    #[test]
    fn parameter_has_the_sign_of_the_height() {
        let f = one_metre_wavelength();
        let above = diffraction_parameter(f, 10.0, 1_000.0, 2_000.0).unwrap();
        let below = diffraction_parameter(f, -10.0, 1_000.0, 2_000.0).unwrap();
        assert!(above > 0.0);
        assert_eq!(below, -above);
        assert_eq!(diffraction_parameter(f, 0.0, 1_000.0, 2_000.0), Some(0.0));
    }

    /// Non-positive distances or frequency, and non-finite inputs, give
    /// `None`.
    ///
    /// **Why:** eq. 26 divides by both distances and by λ; a zero would come
    /// back as an infinite or NaN ν, which the loss function would then have
    /// to reject without knowing why.
    #[test]
    fn parameter_rejects_bad_geometry() {
        let f = one_metre_wavelength();
        assert_eq!(diffraction_parameter(f, 10.0, 0.0, 1_000.0), None);
        assert_eq!(diffraction_parameter(f, 10.0, 1_000.0, -1.0), None);
        assert_eq!(
            diffraction_parameter(Frequency::new::<hertz>(0.0), 10.0, 1.0, 1.0),
            None
        );
        assert_eq!(diffraction_parameter(f, f64::NAN, 1_000.0, 1_000.0), None);
        assert_eq!(diffraction_parameter(f, 10.0, f64::INFINITY, 1_000.0), None);
        assert_eq!(
            diffraction_parameter(Frequency::new::<hertz>(f64::NAN), 10.0, 1.0, 1.0),
            None
        );
    }

    /// The fallback radius is exactly 8 500 km, not the k = 4/3 radius.
    ///
    /// **Why:** P.526-16 § 1 prints 8 500 km. Building it from k = 4/3
    /// instead would give 8 494.7 km, a different Earth.
    #[test]
    fn fallback_radius_is_8500_km() {
        assert_eq!(FALLBACK_EFFECTIVE_RADIUS.radius_km(), 8_500.0);
    }
}
