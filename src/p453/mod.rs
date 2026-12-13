//! ITU-R P.453-14 (08/2019) § 1 — the formula for the radio refractive index.
//!
//! [`radio_refractivity`] is eq. 2, the radio refractivity N in N-units from
//! the dry-air pressure, the water-vapour partial pressure and the
//! temperature, and [`refractive_index`] is eq. 1, n = 1 + N · 10⁻⁶.
//! Recommends 1 names this formula for the atmospheric radio refractive
//! index.
//!
//! # Dry and total pressure
//!
//! Eq. 2 takes the **dry-air** pressure P_d, not the total (barometric)
//! pressure P; eq. 5 relates the two, P = P_d + e.  A total pressure passed
//! in place of P_d overstates N by 77.6 · e / T: by 2.7 N-units (0.85 %) at
//! the surface of the ITU-R P.835-7 Annex 1 reference atmosphere.  A
//! [`ProfilePoint`](crate::atmosphere::ProfilePoint) holds the total
//! pressure, so subtract its
//! [`vapour_pressure_hpa`](crate::atmosphere::ProfilePoint::vapour_pressure_hpa)
//! first:
//!
//! ```
//! use itu_rf::atmosphere::VerticalProfile;
//! use itu_rf::p453::{radio_refractivity, refractive_index};
//! use itu_rf::p835::ReferenceAtmosphere;
//!
//! let surface = ReferenceAtmosphere::global()
//!     .at(0.0)
//!     .expect("0 km is inside the profile");
//! let e_hpa = surface.vapour_pressure_hpa();
//! let dry_hpa = surface.pressure_hpa - e_hpa; // eq. 5: P = P_d + e
//!
//! let n_units = radio_refractivity(dry_hpa, e_hpa, surface.temperature_k);
//! assert!((n_units - 317.7).abs() < 0.1);
//! let n = refractive_index(dry_hpa, e_hpa, surface.temperature_k);
//! assert!((n - 1.000_317_7).abs() < 1e-7);
//! ```
//!
//! # No guards
//!
//! Both functions are plain formulas and check nothing.  A NaN input gives a
//! NaN result, and an infinite pressure an infinite or NaN one.  An infinite
//! temperature with finite pressures gives N = 0 and so n = 1 exactly,
//! because every term of eq. 2 divides by T.  A finite value outside any
//! physical range (a negative pressure, a temperature at or below 0 K) goes
//! through the formula unchanged.  Pressures are in hPa and the temperature
//! is the absolute temperature, in kelvin.
//!
//! # Not implemented
//!
//! - The rest of § 1 has no function of its own.  Eqs. 3 and 4 are the dry
//!   and the wet term of eq. 2, the first term and the other two.  Eqs. 6
//!   and 7 rewrite eq. 2 for the total pressure, eq. 7 with reduced accuracy.
//!   Eqs. 8 and 9 give *e* from the relative humidity, with eq. 9's
//!   saturation vapour pressure; the single-layer P.676-13 providers in
//!   [`crate::p676`] keep this crate's own Magnus approximation for that
//!   step.  Eq. 10, *e*
//!   from the water-vapour density, is the relation that
//!   [`ProfilePoint::vapour_pressure_hpa`](crate::atmosphere::ProfilePoint::vapour_pressure_hpa)
//!   implements from ITU-R P.835-7 Annex 1 § 1.2 eq. 7.
//! - § 2 onwards: the refractivity as a function of height, the statistics of
//!   the surface refractivity and of the refractivity gradients, and ducts.
//!   The refractivity statistics of §§ 2.2, 3.1 and 3.2 are digital maps in
//!   the Recommendation's supplement file, which this crate neither
//!   implements nor bundles.

/// Radio refractivity N (N-units): ITU-R P.453-14 § 1 eq. 2,
///
/// N = 77.6 · P_d / T + 72 · e / T + 3.75 · 10⁵ · e / T²
///
/// - `dry_pressure_hpa`: the dry-air pressure P_d (hPa).  **Not the total
///   pressure**: the total is P = P_d + e (eq. 5).
/// - `vapour_pressure_hpa`: the water-vapour partial pressure e (hPa).
/// - `temperature_k`: the absolute temperature T (K).
///
/// The first term is the dry term of eq. 3 and the other two are the wet
/// term of eq. 4.  Nothing is checked: NaN, infinite and out-of-range values
/// pass through the formula (see the [module docs](crate::p453)).
pub const fn radio_refractivity(
    dry_pressure_hpa: f64,
    vapour_pressure_hpa: f64,
    temperature_k: f64,
) -> f64 {
    let (p_d, e, t) = (dry_pressure_hpa, vapour_pressure_hpa, temperature_k);
    77.6 * p_d / t + 72.0 * e / t + 3.75e5 * e / (t * t)
}

/// Radio refractive index n: ITU-R P.453-14 § 1 eq. 1, n = 1 + N · 10⁻⁶,
/// with N from [`radio_refractivity`] (eq. 2) for the same arguments.
///
/// `dry_pressure_hpa` is the dry-air pressure, not the total pressure, as for
/// [`radio_refractivity`].  Nothing is checked.
pub const fn refractive_index(
    dry_pressure_hpa: f64,
    vapour_pressure_hpa: f64,
    temperature_k: f64,
) -> f64 {
    1.0 + radio_refractivity(dry_pressure_hpa, vapour_pressure_hpa, temperature_k) * 1e-6
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::atmosphere::{ProfilePoint, VerticalProfile};
    use crate::p835::ReferenceAtmosphere;
    use approx::{assert_abs_diff_eq, assert_relative_eq};

    /// With no water vapour (e = 0) the refractivity is exactly the dry term
    /// of eq. 3, 77.6 · P_d / T, at pressures from 0.3 to 1 100 hPa and
    /// temperatures from 190 to 313.15 K.
    ///
    /// **Why:** both wet terms of eq. 4 are proportional to *e* and must
    /// vanish, exactly, for dry air.  A different dry coefficient (77.7, say),
    /// a pressure scaled to Pa or kPa, a temperature converted from °C inside
    /// the formula, T² in place of T in the dry term, or a wet term with a
    /// constant part fails here.
    #[test]
    fn dry_air_gives_exactly_the_dry_term() {
        for (p_d, t) in [
            (1_013.25, 288.15),
            (500.0, 250.0),
            (0.3, 190.0),
            (1_100.0, 313.15),
        ] {
            assert_eq!(
                radio_refractivity(p_d, 0.0, t),
                77.6 * p_d / t,
                "{p_d} hPa, {t} K"
            );
        }
    }

    /// Eq. 6, 77.6 · P / T − 5.6 · e / T + 3.75 · 10⁵ · e / T², evaluated with
    /// the total pressure P = P_d + e (eq. 5), equals `radio_refractivity`
    /// called with the dry pressure P_d, to 10⁻¹² relative, for moist and
    /// dry, warm and cold states.
    ///
    /// **Why:** eq. 6 is eq. 2 rewritten for the total pressure, so it agrees
    /// only with an eq. 2 whose pressure argument is the dry pressure.  An
    /// implementation written as eq. 6 on its first argument (reading it as
    /// the total pressure), or one that adds *e* to the pressure it is given,
    /// is 77.6 · e / T off, 0.85 % at the surface of the reference
    /// atmosphere.  Eq. 6's −5.6 is 72 − 77.6, so an eq. 2 whose 72 · e / T
    /// coefficient is misread (7.2 or 27, say) fails here too.
    #[test]
    fn the_pressure_argument_is_the_dry_pressure() {
        let eq_6 = |p: f64, e: f64, t: f64| 77.6 * p / t - 5.6 * e / t + 3.75e5 * e / (t * t);
        for (p_total, e, t) in [
            (1_013.25, 9.97, 288.15),
            (1_013.25, 42.0, 303.15),
            (700.0, 3.0, 268.15),
            (300.0, 0.4, 228.15),
            (1_050.0, 0.0, 250.0),
        ] {
            assert_relative_eq!(
                radio_refractivity(p_total - e, e, t),
                eq_6(p_total, e, t),
                max_relative = 1e-12
            );
        }
    }

    /// Eq. 7, 77.6 / T · (P + 4 810 · e / T) with the total pressure P, is
    /// within 0.02 % of eq. 2 with the dry pressure P_d = P − e, at every
    /// temperature from −50 °C to +40 °C in steps of 0.5 °C, every vapour
    /// pressure from 0 to saturation in tenths, and total pressures of 950,
    /// 1 013.25 and 1 050 hPa.  Eq. 7 is evaluated here, as a test-only
    /// reference; the crate does not offer it.
    ///
    /// P.453-14 § 1 states that eq. 7 "yields values of N within 0.02 percent
    /// of the value obtained from equation (2) for the temperature range from
    /// −50°C to +40°C".  The saturation vapour pressure comes from the Magnus
    /// formula, e_s = 6.1078 · exp(17.27 · t / (t + 237.3)) hPa (t in °C, over
    /// water), which is this crate's approximation, not P.453-14's, and here
    /// only generates the test inputs.  The largest difference in the sweep is
    /// about 0.008 %, near +16.5 °C at saturation.
    ///
    /// **Why:** each of these moves eq. 2 by more than 0.02 % somewhere in
    /// the sweep: a wet coefficient misread by a digit or a power of ten,
    /// e / T in place of e / T², a temperature in °C, a vapour pressure in
    /// the wrong unit, and the total pressure in place of the dry one in the
    /// dry term (up to 3.5 %, in saturated air at +40 °C).
    #[test]
    fn eq_7_is_within_0_02_percent_of_eq_2_from_minus_50_to_plus_40_c() {
        let eq_7 = |p: f64, e: f64, t: f64| 77.6 / t * (p + 4_810.0 * e / t);
        let magnus_saturation_hpa = |t_c: f64| 6.1078 * (17.27 * t_c / (t_c + 237.3)).exp();
        let mut worst = 0.0_f64;
        for p_total in [950.0, 1_013.25, 1_050.0] {
            for step in 0..=180 {
                let t_c = -50.0 + 0.5 * f64::from(step);
                let t = t_c + 273.15;
                let e_s = magnus_saturation_hpa(t_c);
                for tenth in 0..=10 {
                    let e = e_s * f64::from(tenth) / 10.0;
                    let n_2 = radio_refractivity(p_total - e, e, t);
                    let relative = (eq_7(p_total, e, t) - n_2).abs() / n_2;
                    assert!(
                        relative <= 2e-4,
                        "{p_total} hPa, {t_c} °C, e = {e} hPa: eq. 7 is {:.4} % off",
                        relative * 100.0
                    );
                    worst = worst.max(relative);
                }
            }
        }
        // The sweep reaches the humid states where the two forms differ most.
        assert!(worst > 5e-5, "largest difference {worst:e}");
    }

    /// `refractive_index` is exactly 1 + N · 10⁻⁶ with N from
    /// `radio_refractivity` for the same arguments, for three states whose
    /// arguments all differ, and exactly 1 for a vacuum.  Both functions are
    /// `const fn`, and a constant evaluated at compile time equals the value
    /// at run time.
    ///
    /// **Why:** this pins eq. 1: the index returned as N, a scale of 10⁻³, a
    /// missing 1, or the arguments passed on to eq. 2 in another order (each
    /// state's three values are distinct, so any swap changes N) fails here.
    /// The constants stop compiling if either function loses its `const`.
    #[test]
    fn refractive_index_is_one_plus_n_times_1e_minus_6() {
        for (p_d, e, t) in [
            (1_003.28, 9.97, 288.15),
            (250.0, 0.05, 220.0),
            (20.0, 1e-4, 205.0),
        ] {
            assert_eq!(
                refractive_index(p_d, e, t),
                1.0 + radio_refractivity(p_d, e, t) * 1e-6,
                "{p_d} hPa, {e} hPa, {t} K"
            );
        }
        assert_eq!(refractive_index(0.0, 0.0, 250.0), 1.0);

        const SURFACE_N: f64 = radio_refractivity(1_003.28, 9.97, 288.15);
        const SURFACE_INDEX: f64 = refractive_index(1_003.28, 9.97, 288.15);
        assert_eq!(SURFACE_N, radio_refractivity(1_003.28, 9.97, 288.15));
        assert_eq!(SURFACE_INDEX, refractive_index(1_003.28, 9.97, 288.15));
    }

    /// Nothing is checked or clamped.  A NaN in any argument gives NaN, from
    /// both functions; an infinite dry or vapour pressure gives +∞ at 280 K;
    /// a temperature of +∞ or −∞ with finite pressures gives exactly N = 0
    /// and n = 1; and two impossible states, a negative vapour pressure at
    /// 280 K and a negative dry pressure at 0.5 K, give exactly what the
    /// printed eq. 2 gives for them.
    ///
    /// **Why:** the module docs promise plain formulas and say what each
    /// non-finite input gives.  A clamp copied from the P.676-13 providers'
    /// derivation (`e.max(0)`, or `(p − e).max(0)` on the dry pressure), a
    /// floor on the temperature, or a guard that returns a plausible value
    /// such as 0 or 1 for a NaN or non-finite input fails here.
    #[test]
    fn inputs_pass_through_unchecked() {
        let eq_2 = |p_d: f64, e: f64, t: f64| 77.6 * p_d / t + 72.0 * e / t + 3.75e5 * e / (t * t);
        for (p_d, e, t) in [(1_000.0, -5.0, 280.0), (-50.0, 5.0, 0.5)] {
            assert_eq!(
                radio_refractivity(p_d, e, t),
                eq_2(p_d, e, t),
                "{p_d} hPa, {e} hPa, {t} K"
            );
        }

        let (p_d, e, t) = (1_000.0, 10.0, 280.0);
        for (args, what) in [
            ((f64::NAN, e, t), "dry pressure"),
            ((p_d, f64::NAN, t), "vapour pressure"),
            ((p_d, e, f64::NAN), "temperature"),
        ] {
            let (p_d, e, t) = args;
            assert!(radio_refractivity(p_d, e, t).is_nan(), "NaN {what}");
            assert!(refractive_index(p_d, e, t).is_nan(), "NaN {what}");
        }
        assert_eq!(radio_refractivity(f64::INFINITY, e, t), f64::INFINITY);
        assert_eq!(radio_refractivity(p_d, f64::INFINITY, t), f64::INFINITY);
        for t in [f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(radio_refractivity(p_d, e, t), 0.0, "{t} K");
            assert_eq!(refractive_index(p_d, e, t), 1.0, "{t} K");
        }
    }

    /// At the surface of the ITU-R P.835-7 Annex 1 reference atmosphere
    /// (288.15 K, 1 013.25 hPa total, 7.5 g/m³, so e = ρ · T / 216.7 =
    /// 9.9729 hPa and P_d = 1 003.2771 hPa) N is 317.720 N-units, to
    /// 10⁻³: 270.1867 from the dry term, 2.4919 from 72 · e / T and 45.0417
    /// from 3.75 · 10⁵ · e / T², worked out by hand from eq. 2.
    ///
    /// **Why:** a sanity value for the composition a caller writes, a profile
    /// point turned into eq. 2's arguments.  An eq. 2 that subtracts *e* from
    /// its pressure argument a second time gives 315.03, and the total
    /// pressure in place of the dry one gives 320.41; a pressure in Pa, a
    /// temperature in °C or a missing wet term is far off.
    #[test]
    fn reference_atmosphere_surface_gives_317_72_n_units() {
        let surface = ReferenceAtmosphere::global()
            .at(0.0)
            .expect("0 km is inside the profile");
        assert_eq!(
            surface,
            ProfilePoint {
                temperature_k: 288.15,
                pressure_hpa: 1_013.25,
                water_vapour_density_g_m3: 7.5,
            }
        );
        let e = surface.vapour_pressure_hpa();
        let n = radio_refractivity(surface.pressure_hpa - e, e, surface.temperature_k);
        assert_abs_diff_eq!(n, 317.720, epsilon = 1e-3);
    }
}
