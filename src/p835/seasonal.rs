//! ITU-R P.835-7 (08/2024) Annex 2: the five seasonal reference atmospheres,
//! each from mean sea level to 100 km by geometric height Z.
//!
//! | Profile | Section | Temperature | Pressure | Water vapour |
//! |---|---|---|---|---|
//! | Low latitude (15° N), all seasons | § 1.1 | eqs. 9a–9e | eqs. 10a–10c | eqs. 11a–11b |
//! | Mid-latitude (45° N) summer | § 1.2.1 | eqs. 12a–12f | eqs. 13a–13c | eqs. 14a–14b |
//! | Mid-latitude (45° N) winter | § 1.2.2 | eqs. 15a–15f | eqs. 16a–16c | eqs. 17a–17b |
//! | High latitude (60° N) summer | § 1.3.1 | eqs. 18a–18f | eqs. 19a–19c | eqs. 20a–20b |
//! | High latitude (60° N) winter | § 1.3.2 | eqs. 21a–21e | eqs. 22a–22c | eqs. 23a–23b |
//!
//! The temperature ranges are printed half open, `lower ≤ Z < upper`, with
//! the last one closed at 100 km; the code follows them. The printed
//! polynomials do not all meet at those boundaries: at 17 km the low-latitude
//! eq. 9a gives 194.117 K and eq. 9b gives 194 K, and 17 km takes eq. 9b.
//!
//! Every pressure profile has the same form: a quadratic in Z for
//! `0 ≤ Z ≤ 10`, then `P10·exp(−k₁(Z − 10))` for `10 < Z ≤ 72` and
//! `P72·exp(−k₂(Z − 72))` for `72 < Z ≤ 100`, where P10 and P72 are the
//! pressures at 10 and 72 km, so the pressure is continuous by construction.
//! The water-vapour density is zero above 15 km (low latitude, and both
//! summer profiles) or 10 km (both winter profiles), and the cut height
//! itself still takes the exponential.

use crate::atmosphere::ProfilePoint;

/// One of the five printed seasonal reference atmospheres.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum SeasonalProfile {
    /// § 1.1, the low-latitude (15° N) annual profile: eqs. 9–11.
    LowLatitude,
    /// § 1.2.1, mid-latitude (45° N) summer: eqs. 12–14.
    MidLatitudeSummer,
    /// § 1.2.2, mid-latitude (45° N) winter: eqs. 15–17.
    MidLatitudeWinter,
    /// § 1.3.1, high-latitude (60° N) summer: eqs. 18–20.
    HighLatitudeSummer,
    /// § 1.3.2, high-latitude (60° N) winter: eqs. 21–23.
    HighLatitudeWinter,
}

impl SeasonalProfile {
    /// The geometric heights (km) at which this profile changes formula, in
    /// increasing order: the bounds of its temperature ranges, the 10 and
    /// 72 km joins of its pressure, and the height above which its
    /// water-vapour density is zero (15 km, or 10 km in winter at mid and
    /// high latitude), each listed once.
    pub(super) const fn breakpoints_km(self) -> &'static [f64] {
        match self {
            // Eqs. 9a–9e, 10a–10c and 11a–11b.
            Self::LowLatitude => &[10.0, 15.0, 17.0, 47.0, 52.0, 72.0, 80.0],
            // Eqs. 12a–12f, 13a–13c and 14a–14b.
            Self::MidLatitudeSummer => &[10.0, 13.0, 15.0, 17.0, 47.0, 53.0, 72.0, 80.0],
            // Eqs. 15a–15f, 16a–16c and 17a–17b.
            Self::MidLatitudeWinter => &[10.0, 33.0, 47.0, 53.0, 72.0, 80.0],
            // Eqs. 18a–18f, 19a–19c and 20a–20b.
            Self::HighLatitudeSummer => &[10.0, 15.0, 23.0, 48.0, 53.0, 72.0, 79.0],
            // Eqs. 21a–21e, 22a–22c and 23a–23b.
            Self::HighLatitudeWinter => &[8.5, 10.0, 30.0, 50.0, 54.0, 72.0],
        }
    }

    /// Temperature, total pressure and water-vapour density at geometric
    /// height `z` (km), which the caller has checked lies in 0–100 km.
    pub(super) fn point(self, z: f64) -> ProfilePoint {
        let (temperature_k, pressure_hpa, water_vapour_density_g_m3) = match self {
            Self::LowLatitude => (
                low_latitude_temperature_k(z),
                // Eqs. 10a–10c.
                pressure_hpa(z, [1012.0306, -109.0338, 3.6316], 0.147, 0.165),
                if z <= 15.0 {
                    // Eq. 11a.
                    19.6542
                        * (-0.2313 * z - 0.1122 * z.powi(2) + 0.01351 * z.powi(3)
                            - 0.000_592_3 * z.powi(4))
                        .exp()
                } else {
                    0.0 // eq. 11b
                },
            ),
            Self::MidLatitudeSummer => (
                mid_latitude_summer_temperature_k(z),
                // Eqs. 13a–13c.
                pressure_hpa(z, [1012.8186, -111.5569, 3.8646], 0.147, 0.165),
                if z <= 15.0 {
                    // Eq. 14a.
                    14.3542 * (-0.4174 * z - 0.022_90 * z.powi(2) + 0.001_007 * z.powi(3)).exp()
                } else {
                    0.0 // eq. 14b
                },
            ),
            Self::MidLatitudeWinter => (
                mid_latitude_winter_temperature_k(z),
                // Eqs. 16a–16c.
                pressure_hpa(z, [1018.8627, -124.2954, 4.8307], 0.147, 0.155),
                if z <= 10.0 {
                    // Eq. 17a.
                    3.4742 * (-0.2697 * z - 0.036_04 * z.powi(2) + 0.000_448_9 * z.powi(3)).exp()
                } else {
                    0.0 // eq. 17b
                },
            ),
            Self::HighLatitudeSummer => (
                high_latitude_summer_temperature_k(z),
                // Eqs. 19a–19c.
                pressure_hpa(z, [1008.0278, -113.2494, 3.9408], 0.140, 0.165),
                if z <= 15.0 {
                    // Eq. 20a.
                    8.988 * (-0.3614 * z - 0.005_402 * z.powi(2) - 0.001_955 * z.powi(3)).exp()
                } else {
                    0.0 // eq. 20b
                },
            ),
            Self::HighLatitudeWinter => (
                high_latitude_winter_temperature_k(z),
                // Eqs. 22a–22c.
                pressure_hpa(z, [1010.8828, -122.2411, 4.554], 0.147, 0.150),
                if z <= 10.0 {
                    // Eq. 23a.
                    1.2319 * (0.074_81 * z - 0.0981 * z.powi(2) + 0.002_81 * z.powi(3)).exp()
                } else {
                    0.0 // eq. 23b
                },
            ),
        };
        ProfilePoint {
            temperature_k,
            pressure_hpa,
            water_vapour_density_g_m3,
        }
    }
}

/// The pressure (hPa) of eqs. 10, 13, 16, 19 and 22 at height `z` (km):
/// `c₀ + c₁·Z + c₂·Z²` up to 10 km, then `P10·exp(−k_10_72·(Z − 10))` up to
/// 72 km and `P72·exp(−k_72_100·(Z − 72))` above, where P10 and P72 are the
/// pressures the part below gives at 10 and 72 km.
fn pressure_hpa(z: f64, quadratic: [f64; 3], k_10_72: f64, k_72_100: f64) -> f64 {
    let [c0, c1, c2] = quadratic;
    let near_surface = |z: f64| c0 + c1 * z + c2 * z.powi(2);
    if z <= 10.0 {
        return near_surface(z);
    }
    let p10 = near_surface(10.0);
    if z <= 72.0 {
        return p10 * (-k_10_72 * (z - 10.0)).exp();
    }
    let p72 = p10 * (-k_10_72 * (72.0 - 10.0)).exp();
    p72 * (-k_72_100 * (z - 72.0)).exp()
}

/// Low-latitude temperature (K), eqs. 9a–9e.
fn low_latitude_temperature_k(z: f64) -> f64 {
    if z < 17.0 {
        300.4222 - 6.3533 * z + 0.005_886 * z.powi(2) // eq. 9a
    } else if z < 47.0 {
        194.0 + 2.533 * (z - 17.0) // eq. 9b
    } else if z < 52.0 {
        270.0 // eq. 9c
    } else if z < 80.0 {
        270.0 - 3.0714 * (z - 52.0) // eq. 9d
    } else {
        184.0 // eq. 9e
    }
}

/// Mid-latitude summer temperature (K), eqs. 12a–12f.
fn mid_latitude_summer_temperature_k(z: f64) -> f64 {
    if z < 13.0 {
        294.9838 - 5.2159 * z - 0.071_09 * z.powi(2) // eq. 12a
    } else if z < 17.0 {
        215.15 // eq. 12b
    } else if z < 47.0 {
        215.15 * (0.008_128 * (z - 17.0)).exp() // eq. 12c
    } else if z < 53.0 {
        275.0 // eq. 12d
    } else if z < 80.0 {
        275.0 + 111.577_55 * (1.0 - (0.0237 * (z - 53.0)).exp()) // eq. 12e
    } else {
        175.0 // eq. 12f
    }
}

/// Mid-latitude winter temperature (K), eqs. 15a–15f.
fn mid_latitude_winter_temperature_k(z: f64) -> f64 {
    if z < 10.0 {
        272.7241 - 3.6217 * z - 0.1759 * z.powi(2) // eq. 15a
    } else if z < 33.0 {
        218.0 // eq. 15b
    } else if z < 47.0 {
        218.0 + 3.3571 * (z - 33.0) // eq. 15c
    } else if z < 53.0 {
        265.0 // eq. 15d
    } else if z < 80.0 {
        265.0 - 2.0370 * (z - 53.0) // eq. 15e
    } else {
        210.0 // eq. 15f
    }
}

/// High-latitude summer temperature (K), eqs. 18a–18f.
fn high_latitude_summer_temperature_k(z: f64) -> f64 {
    if z < 10.0 {
        286.8374 - 4.7805 * z - 0.1402 * z.powi(2) // eq. 18a
    } else if z < 23.0 {
        225.0 // eq. 18b
    } else if z < 48.0 {
        225.0 * (0.008_317 * (z - 23.0)).exp() // eq. 18c
    } else if z < 53.0 {
        277.0 // eq. 18d
    } else if z < 79.0 {
        277.0 - 4.0769 * (z - 53.0) // eq. 18e
    } else {
        171.0 // eq. 18f
    }
}

/// High-latitude winter temperature (K), eqs. 21a–21e.
fn high_latitude_winter_temperature_k(z: f64) -> f64 {
    if z < 8.5 {
        257.4345 + 2.3474 * z - 1.5479 * z.powi(2) + 0.084_73 * z.powi(3) // eq. 21a
    } else if z < 30.0 {
        217.5 // eq. 21b
    } else if z < 50.0 {
        217.5 + 2.125 * (z - 30.0) // eq. 21c
    } else if z < 54.0 {
        260.0 // eq. 21d
    } else {
        260.0 - 1.667 * (z - 54.0) // eq. 21e
    }
}

#[cfg(test)]
mod tests {
    use super::SeasonalProfile::{self, *};
    use approx::{assert_abs_diff_eq, assert_relative_eq, relative_eq};

    const ALL: [SeasonalProfile; 5] = [
        LowLatitude,
        MidLatitudeSummer,
        MidLatitudeWinter,
        HighLatitudeSummer,
        HighLatitudeWinter,
    ];

    /// The next `f64` above a positive, finite `x`.
    fn next_up(x: f64) -> f64 {
        f64::from_bits(x.to_bits() + 1)
    }

    /// At Z = 0 each profile gives exactly the constant terms of its printed
    /// equations: T, P and ρ of eqs. 9a/10a/11a, 12a/13a/14a, 15a/16a/17a,
    /// 18a/19a/20a and 21a/22a/23a.
    ///
    /// **Why:** the five profiles share one form and differ in their
    /// coefficients. Summer and winter swapped, the mid- and high-latitude
    /// sets swapped, or a coefficient set pasted into the wrong profile shows
    /// here first, since no two profiles share a surface value.
    #[test]
    fn surface_values_are_the_printed_constant_terms() {
        let printed: [(SeasonalProfile, f64, f64, f64); 5] = [
            (LowLatitude, 300.4222, 1012.0306, 19.6542),
            (MidLatitudeSummer, 294.9838, 1012.8186, 14.3542),
            (MidLatitudeWinter, 272.7241, 1018.8627, 3.4742),
            (HighLatitudeSummer, 286.8374, 1008.0278, 8.988),
            (HighLatitudeWinter, 257.4345, 1010.8828, 1.2319),
        ];
        for (profile, t_k, p_hpa, rho) in printed {
            let surface = profile.point(0.0);
            assert_eq!(surface.temperature_k, t_k, "{profile:?}");
            assert_eq!(surface.pressure_hpa, p_hpa, "{profile:?}");
            assert_eq!(surface.water_vapour_density_g_m3, rho, "{profile:?}");
        }
    }

    /// In every profile the pressure is continuous at 10 km and at 72 km,
    /// where P10 and P72 carry the part below into the exponential above.
    ///
    /// **Why:** P10 and P72 are defined as the pressures at 10 and 72 km, not
    /// printed as numbers. Taking P10 from the wrong profile, evaluating it at
    /// another height, or computing P72 with the decay constant of the layer
    /// above (0.165 or 0.155 or 0.150 instead of 0.147 or 0.140) would open a
    /// step at one of the joins. Which part the join height itself takes
    /// cannot show: both give the same value there.
    #[test]
    fn pressure_is_continuous_at_10_and_72_km() {
        for profile in ALL {
            for join in [10.0, 72.0] {
                let at = profile.point(join).pressure_hpa;
                let above = profile.point(next_up(join)).pressure_hpa;
                assert_relative_eq!(at, above, max_relative = 1e-12);
            }
        }
    }

    /// In every profile the pressure follows its printed coefficients: the
    /// quadratic at 5 km and at 10 km (P10) against its value worked out by
    /// hand, then P10·exp(−k₁·0.5) at 10.5 km, P72 = P10·exp(−k₁·62) at
    /// 72 km, P72·exp(−k₂·0.5) at 72.5 km and P72·exp(−k₂·28) at 100 km, with
    /// k₁ and k₂ the printed decay constants (eqs. 10, 13, 16, 19 and 22).
    ///
    /// **Why:** the surface test sees only each quadratic's constant term, and
    /// the continuity test holds for any coefficients, so neither notices a
    /// misread linear or quadratic coefficient or a decay constant copied
    /// from a neighbouring profile (0.155 in place of 0.165 moves P(100) by
    /// about 32 %). The points at 5 and 10 km pin both of the other
    /// coefficients of each quadratic, and the points just above 10 km and
    /// 72 km catch a quadratic or first exponential run past its printed
    /// range.
    #[test]
    fn pressure_follows_the_printed_coefficients_in_every_profile() {
        let printed: [(SeasonalProfile, f64, f64, f64, f64); 5] = [
            (LowLatitude, 557.6516, 284.8526, 0.147, 0.165),
            (MidLatitudeSummer, 551.6491, 283.7096, 0.147, 0.165),
            (MidLatitudeWinter, 518.1532, 258.9787, 0.147, 0.155),
            (HighLatitudeSummer, 540.3008, 269.6138, 0.140, 0.165),
            (HighLatitudeWinter, 513.5273, 243.8718, 0.147, 0.150),
        ];
        for (profile, p5, p10, k1, k2) in printed {
            let p72 = p10 * (-k1 * 62.0).exp();
            for (z, expected) in [
                (5.0, p5),
                (10.0, p10),
                (10.5, p10 * (-k1 * 0.5).exp()),
                (72.0, p72),
                (72.5, p72 * (-k2 * 0.5).exp()),
                (100.0, p72 * (-k2 * 28.0).exp()),
            ] {
                let got = profile.point(z).pressure_hpa;
                assert!(
                    relative_eq!(got, expected, max_relative = 1e-12),
                    "{profile:?} at {z} km: {got} hPa, printed {expected} hPa"
                );
            }
        }
    }

    /// The water-vapour density is positive at the printed cut height (15 km,
    /// or 10 km for the winter profiles), zero just above it, and zero up to
    /// 100 km.
    ///
    /// **Why:** eqs. 11a, 14a, 17a, 20a and 23a include the cut height and
    /// eqs. 11b, 14b, 17b, 20b and 23b start just above it. A cut at the
    /// wrong height (10 km for a summer profile, 15 km for a winter one), a
    /// `<` in place of the printed `≤`, or the exponential left running above
    /// the cut would each fail here.
    #[test]
    fn water_vapour_is_zero_above_the_printed_cut_height() {
        let cuts = [
            (LowLatitude, 15.0),
            (MidLatitudeSummer, 15.0),
            (MidLatitudeWinter, 10.0),
            (HighLatitudeSummer, 15.0),
            (HighLatitudeWinter, 10.0),
        ];
        for (profile, cut_km) in cuts {
            assert!(
                profile.point(cut_km).water_vapour_density_g_m3 > 0.0,
                "{profile:?}"
            );
            for z in [next_up(cut_km), cut_km + 1.0, 50.0, 100.0] {
                assert_eq!(
                    profile.point(z).water_vapour_density_g_m3,
                    0.0,
                    "{profile:?} at {z} km"
                );
            }
        }
    }

    /// A printed temperature equation: the height (km) its range starts at,
    /// and T (K) at Z.
    type Layer = (f64, fn(f64) -> f64);

    /// The printed temperature equations of `profile`, each with the height
    /// its range starts at, written out here from the Recommendation.
    fn printed_temperature(profile: SeasonalProfile) -> Vec<Layer> {
        match profile {
            LowLatitude => vec![
                (0.0, |z| 300.4222 - 6.3533 * z + 0.005_886 * z.powi(2)),
                (17.0, |z| 194.0 + 2.533 * (z - 17.0)),
                (47.0, |_| 270.0),
                (52.0, |z| 270.0 - 3.0714 * (z - 52.0)),
                (80.0, |_| 184.0),
            ],
            MidLatitudeSummer => vec![
                (0.0, |z| 294.9838 - 5.2159 * z - 0.071_09 * z.powi(2)),
                (13.0, |_| 215.15),
                (17.0, |z| 215.15 * (0.008_128 * (z - 17.0)).exp()),
                (47.0, |_| 275.0),
                (53.0, |z| {
                    275.0 + 111.577_55 * (1.0 - (0.0237 * (z - 53.0)).exp())
                }),
                (80.0, |_| 175.0),
            ],
            MidLatitudeWinter => vec![
                (0.0, |z| 272.7241 - 3.6217 * z - 0.1759 * z.powi(2)),
                (10.0, |_| 218.0),
                (33.0, |z| 218.0 + 3.3571 * (z - 33.0)),
                (47.0, |_| 265.0),
                (53.0, |z| 265.0 - 2.0370 * (z - 53.0)),
                (80.0, |_| 210.0),
            ],
            HighLatitudeSummer => vec![
                (0.0, |z| 286.8374 - 4.7805 * z - 0.1402 * z.powi(2)),
                (10.0, |_| 225.0),
                (23.0, |z| 225.0 * (0.008_317 * (z - 23.0)).exp()),
                (48.0, |_| 277.0),
                (53.0, |z| 277.0 - 4.0769 * (z - 53.0)),
                (79.0, |_| 171.0),
            ],
            HighLatitudeWinter => vec![
                (0.0, |z| {
                    257.4345 + 2.3474 * z - 1.5479 * z.powi(2) + 0.084_73 * z.powi(3)
                }),
                (8.5, |_| 217.5),
                (30.0, |z| 217.5 + 2.125 * (z - 30.0)),
                (50.0, |_| 260.0),
                (54.0, |z| 260.0 - 1.667 * (z - 54.0)),
            ],
        }
    }

    /// At every printed temperature bound of every profile (23 in all), the
    /// bound itself and a point 50 m above it take the equation that starts
    /// there, and a point 50 m below it takes the equation below, each to
    /// 10⁻¹² relative. The two equations differ at the bound itself at 13 of
    /// the 23 bounds, listed here; at the other 10 they meet exactly.
    ///
    /// **Why:** the ranges are printed half open (`lower ≤ Z < upper`), and
    /// the printed equations do not all meet. A `<=` in place of a `<` hands
    /// the bound to the equation below, which is off by 0.0006 K to 0.92 K
    /// there, and fails at each of the 13 bounds listed; at the other 10 no
    /// choice can show. A bound moved by 50 m or more, such as
    /// high-latitude summer's 79 km copied as 80 km from the other profiles,
    /// fails at the probe on the side it moved into.
    #[test]
    fn temperature_bounds_follow_the_printed_half_open_ranges() {
        let mut with_a_step = Vec::new();
        for profile in ALL {
            let layers = printed_temperature(profile);
            for pair in layers.windows(2) {
                let (_, below) = pair[0];
                let (bound, above) = pair[1];
                for (z, printed) in [(bound - 0.05, below), (bound, above), (bound + 0.05, above)] {
                    let got = profile.point(z).temperature_k;
                    assert!(
                        relative_eq!(got, printed(z), max_relative = 1e-12),
                        "{profile:?} at {z} km: {got} K, printed {} K",
                        printed(z)
                    );
                }
                if !relative_eq!(below(bound), above(bound), max_relative = 1e-12) {
                    with_a_step.push((profile, bound));
                }
            }
        }
        assert_eq!(
            with_a_step,
            [
                (LowLatitude, 17.0),
                (LowLatitude, 47.0),
                (LowLatitude, 80.0),
                (MidLatitudeSummer, 13.0),
                (MidLatitudeSummer, 47.0),
                (MidLatitudeSummer, 80.0),
                (MidLatitudeWinter, 10.0),
                (MidLatitudeWinter, 47.0),
                (MidLatitudeWinter, 80.0),
                (HighLatitudeSummer, 10.0),
                (HighLatitudeSummer, 48.0),
                (HighLatitudeSummer, 79.0),
                (HighLatitudeWinter, 8.5),
            ]
        );
    }

    /// The four largest temperature steps are the ones the documentation
    /// lists: just below 17 km the low-latitude profile gives 194.117 K
    /// against eq. 9b's 194 K at 17 km, and likewise mid-latitude summer at
    /// 47 km, mid-latitude winter at 10 km and high-latitude winter at
    /// 8.5 km.
    ///
    /// **Why:** these are the only steps above 0.015 K, and the
    /// documentation quotes them. A misread constant term or lapse rate in
    /// the equation below a bound changes the step, and so does a bound
    /// assigned to the equation below.
    #[test]
    fn largest_temperature_steps_are_the_documented_ones() {
        let steps = [
            (LowLatitude, 17.0, 194.0, 194.117),
            (MidLatitudeSummer, 47.0, 275.0, 274.562),
            (MidLatitudeWinter, 10.0, 218.0, 218.917),
            (HighLatitudeWinter, 8.5, 217.5, 217.586),
        ];
        for (profile, boundary, at, just_below) in steps {
            assert_eq!(profile.point(boundary).temperature_k, at, "{profile:?}");
            let below = profile.point(boundary - 1e-9).temperature_k;
            assert_abs_diff_eq!(below, just_below, epsilon = 1e-3);
        }
    }

    /// Spot values inside each profile's temperature layers, one per printed
    /// equation, against the equation evaluated by hand.
    ///
    /// **Why:** the surface test sees only the constant term of each
    /// profile's first equation. A misread lapse rate or constant in any
    /// layer (eq. 12a's 5.2159 or 0.071 09, eq. 12e's 111.577 55, eq. 18c's
    /// 0.008 317, eq. 21e's 1.667) shows here, against values worked out by
    /// hand rather than the equations the bound test writes out.
    #[test]
    fn temperature_layers_match_the_printed_equations() {
        let cases = [
            (LowLatitude, 10.0, 300.4222 - 63.533 + 0.5886),
            (LowLatitude, 30.0, 194.0 + 2.533 * 13.0),
            (LowLatitude, 50.0, 270.0),
            (LowLatitude, 60.0, 270.0 - 3.0714 * 8.0),
            (LowLatitude, 90.0, 184.0),
            (MidLatitudeSummer, 5.0, 294.9838 - 26.0795 - 1.777_25),
            (MidLatitudeSummer, 15.0, 215.15),
            (
                MidLatitudeSummer,
                30.0,
                215.15 * (0.008_128_f64 * 13.0).exp(),
            ),
            (MidLatitudeSummer, 50.0, 275.0),
            (
                MidLatitudeSummer,
                60.0,
                275.0 + 111.577_55 * (1.0 - (0.0237_f64 * 7.0).exp()),
            ),
            (MidLatitudeSummer, 90.0, 175.0),
            (MidLatitudeWinter, 5.0, 272.7241 - 18.1085 - 4.3975),
            (MidLatitudeWinter, 20.0, 218.0),
            (MidLatitudeWinter, 40.0, 218.0 + 3.3571 * 7.0),
            (MidLatitudeWinter, 50.0, 265.0),
            (MidLatitudeWinter, 60.0, 265.0 - 2.0370 * 7.0),
            (MidLatitudeWinter, 90.0, 210.0),
            (HighLatitudeSummer, 5.0, 286.8374 - 23.9025 - 3.505),
            (HighLatitudeSummer, 15.0, 225.0),
            (
                HighLatitudeSummer,
                30.0,
                225.0 * (0.008_317_f64 * 7.0).exp(),
            ),
            (HighLatitudeSummer, 50.0, 277.0),
            (HighLatitudeSummer, 60.0, 277.0 - 4.0769 * 7.0),
            (HighLatitudeSummer, 90.0, 171.0),
            (
                HighLatitudeWinter,
                5.0,
                257.4345 + 11.737 - 38.6975 + 0.084_73 * 125.0,
            ),
            (HighLatitudeWinter, 20.0, 217.5),
            (HighLatitudeWinter, 40.0, 217.5 + 21.25),
            (HighLatitudeWinter, 52.0, 260.0),
            (HighLatitudeWinter, 100.0, 260.0 - 1.667 * 46.0),
        ];
        for (profile, z, expected) in cases {
            assert_relative_eq!(
                profile.point(z).temperature_k,
                expected,
                max_relative = 1e-12
            );
        }
    }

    /// Spot values of the water-vapour density at 5 km, against eqs. 11a,
    /// 14a, 17a, 20a and 23a with each term of the exponent worked out by
    /// hand.
    ///
    /// **Why:** the surface test sees only each exponential's leading factor.
    /// A misread coefficient or power inside it (eq. 11a's quartic term, the
    /// sign of eq. 20a's cubic, eq. 23a's positive linear term) changes the
    /// density at 5 km by more than the tolerance.
    #[test]
    fn water_vapour_matches_the_printed_exponentials() {
        let exp = f64::exp;
        let z = 5.0;
        let cases = [
            (
                LowLatitude,
                19.6542 * exp(-1.1565 - 2.805 + 1.688_75 - 0.370_187_5),
            ),
            (
                MidLatitudeSummer,
                14.3542 * exp(-2.087 - 0.5725 + 0.125_875),
            ),
            (
                MidLatitudeWinter,
                3.4742 * exp(-1.3485 - 0.901 + 0.056_112_5),
            ),
            (
                HighLatitudeSummer,
                8.988 * exp(-1.807 - 0.135_05 - 0.244_375),
            ),
            (
                HighLatitudeWinter,
                1.2319 * exp(0.374_05 - 2.4525 + 0.351_25),
            ),
        ];
        for (profile, expected) in cases {
            assert_relative_eq!(
                profile.point(z).water_vapour_density_g_m3,
                expected,
                max_relative = 1e-12
            );
        }
    }

    /// Each printed profile lists as its breakpoints exactly the bounds of
    /// its temperature ranges, the 10 km and 72 km joins of its pressure and
    /// the height above which its water vapour is zero, written out here from
    /// the printed ranges of Annex 2: 17, 47, 52 and 80 km, 15 km (low
    /// latitude); 13, 17, 47, 53 and 80 km, 15 km (mid-latitude summer); 10,
    /// 33, 47, 53 and 80 km, 10 km (mid-latitude winter); 10, 23, 48, 53 and
    /// 79 km, 15 km (high-latitude summer); 8.5, 30, 50 and 54 km, 10 km
    /// (high-latitude winter).
    ///
    /// **Why:** these are the heights at which the equations of the profile
    /// change, where an integration along it puts its panel edges.  A bound
    /// copied from the wrong profile (the mid-latitude 53 km for the
    /// low-latitude 52 km), a season swapped, or the water-vapour cut of the
    /// winter profiles taken as 15 km, leaves a kink inside a panel.
    #[test]
    fn breakpoints_are_the_printed_range_bounds() {
        let printed: [(SeasonalProfile, &[f64], f64); 5] = [
            (LowLatitude, &[17.0, 47.0, 52.0, 80.0], 15.0),
            (MidLatitudeSummer, &[13.0, 17.0, 47.0, 53.0, 80.0], 15.0),
            (MidLatitudeWinter, &[10.0, 33.0, 47.0, 53.0, 80.0], 10.0),
            (HighLatitudeSummer, &[10.0, 23.0, 48.0, 53.0, 79.0], 15.0),
            (HighLatitudeWinter, &[8.5, 30.0, 50.0, 54.0], 10.0),
        ];
        for (profile, temperature_bounds, water_vapour_cut) in printed {
            let mut want: Vec<f64> = temperature_bounds.to_vec();
            want.extend([10.0, 72.0, water_vapour_cut]);
            want.sort_by(f64::total_cmp);
            want.dedup();
            assert_eq!(profile.breakpoints_km(), &want[..], "{profile:?}");
        }
    }
}
