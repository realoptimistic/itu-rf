//! ITU-R P.835-7 (08/2024) Annex 1: the ITU-R reference atmosphere, one global
//! profile from mean sea level to 100 km.
//!
//! Temperature and pressure (§ 1.1) come from two height regimes. Below
//! 86 km the geometric height Z is converted to the geopotential height H by
//! eq. 1a, and T and P follow from eqs. 2a–2g and 3a–3g at H. From 86 km to
//! 100 km, T is eq. 4a or 4b and P is eq. 5, both by Z. The water-vapour
//! density (§ 1.2) is eq. 6 while the mixing ratio e/P, with e from eq. 7,
//! stays at or above 2 × 10⁻⁶, and eq. 8 above the height where it falls
//! below that.
//!
//! The printed ranges of eqs. 2 and 3 are `0 ≤ H ≤ 11` and then
//! `lower < H ≤ upper` up to 84.852 km′, so each boundary belongs to the
//! regime below it. This module decides the regime by Z, against the
//! boundaries' geometric heights: eq. 1b evaluated once in `f64`
//! arithmetic, the same values that [`breakpoints_km`] lists. Each of those
//! values stands for its boundary: it gets the regime below, and the next
//! `f64` up the regime above. Taken exactly, the values for 51 and 71 km′
//! lie a fraction of a unit in the last place above their boundaries (their
//! H exceeds 51 and 71 km′ by about 2 × 10⁻¹⁵ and 10⁻¹⁴ km′), so on those
//! two heights the regime below is this crate's rule at the resolution of
//! `f64`, not what the printed ranges give the two numbers. Deciding by H
//! would follow the numbers: eq. 1a gives 71.000 000 000 000 01 km′ for the
//! listed height of the 71 km′ boundary, in the range of eqs. 2g and 3g,
//! and the switch would fall one `f64` below that height.
//!
//! The printed ranges stop just short of 86 km: eq. 1a gives
//! H = 84.852 05 km′ there. So this module applies eqs. 2g and 3g to every
//! Z below 86 km, and eqs. 4a and 5 at Z = 86 km itself, where their printed
//! ranges start.

use crate::atmosphere::ProfilePoint;

/// Earth radius (km) in the conversion between geometric and geopotential
/// height, eq. 1a.
const GEOPOTENTIAL_RADIUS_KM: f64 = 6_356.766;

/// Geometric height (km) at which the second height regime (eqs. 4a, 4b and
/// 5) starts.
const GEOMETRIC_REGIME_KM: f64 = 86.0;

/// Mixing ratio e/P below which eq. 8 replaces eq. 6, § 1.2.
const MIXING_RATIO_FLOOR: f64 = 2e-6;

/// The coefficients a₀…a₄ of eq. 5, the pressure from 86 km to 100 km.
const EQ_5_COEFFICIENTS: [f64; 5] = [
    95.571_899,
    -4.011_801,
    6.424_731e-2,
    -4.789_660e-4,
    1.340_543e-6,
];

/// The geopotential heights (km′) at which eqs. 2a–2g and 3a–3g hand over
/// from one regime to the next: the ends of their printed ranges below
/// 84.852 km′.
const GEOPOTENTIAL_BOUNDARIES_KM: [f64; 6] = [11.0, 20.0, 32.0, 47.0, 51.0, 71.0];

/// [`GEOPOTENTIAL_BOUNDARIES_KM`] as geometric heights (km) by eq. 1b,
/// Z = 6 356.766·H / (6 356.766 − H), evaluated once in `f64` arithmetic
/// (about 11.019, 20.063, 32.162, 47.350, 51.412 and 71.802 km, each within
/// a unit in the last place of the exact value). [`first_regime`] takes each
/// as its boundary, and [`breakpoints_km`] lists them, so that a listed
/// height is exactly where the profile switches.
const GEOMETRIC_BOUNDARIES_KM: [f64; 6] = geometric_boundaries_km();

/// Eq. 1b at each of [`GEOPOTENTIAL_BOUNDARIES_KM`], evaluated once, at
/// compile time; `f64` arithmetic in a `const fn` rounds as it does at run
/// time.
const fn geometric_boundaries_km() -> [f64; 6] {
    let mut heights = GEOPOTENTIAL_BOUNDARIES_KM;
    let mut i = 0;
    while i < heights.len() {
        let h = heights[i];
        heights[i] = GEOPOTENTIAL_RADIUS_KM * h / (GEOPOTENTIAL_RADIUS_KM - h);
        i += 1;
    }
    heights
}

/// Geometric height (km) at which eq. 4b takes over from eq. 4a.
const EQ_4B_FROM_KM: f64 = 91.0;

/// The geometric heights (km) at which the profile changes formula, in
/// increasing order: each geopotential boundary of eqs. 2 and 3 through
/// eq. 1b ([`GEOMETRIC_BOUNDARIES_KM`], the heights at which [`point`]
/// switches regime); the switch from eq. 6 to eq. 8; 86 km, where the
/// second height regime starts; and 91 km, where eq. 4b takes over from
/// eq. 4a.
///
/// The water-vapour switch has no printed height: § 1.2 defines it by the
/// mixing ratio.  It is found here by bisection between 20 and 26 km on the
/// same test that [`point`] makes, to 6 km / 2³², about 1.4 µm, near
/// 23.3065 km.
pub(super) fn breakpoints_km() -> Vec<f64> {
    let (mut low, mut high) = (20.0, 26.0);
    for _ in 0..32 {
        let mid = 0.5 * (low + high);
        if uses_eq_8(mid) {
            high = mid;
        } else {
            low = mid;
        }
    }
    let mut heights = GEOMETRIC_BOUNDARIES_KM.to_vec();
    heights.extend([0.5 * (low + high), GEOMETRIC_REGIME_KM, EQ_4B_FROM_KM]);
    heights.sort_by(f64::total_cmp);
    heights
}

/// Whether `z_km` is above the height where eq. 8 replaces eq. 6: the test
/// that [`point`] makes, [`below_the_mixing_ratio_floor`] on eq. 6's point.
fn uses_eq_8(z_km: f64) -> bool {
    below_the_mixing_ratio_floor(&eq_6_point(z_km))
}

/// The temperature and pressure of eqs. 2 to 5 at geometric height `z_km`,
/// with the water-vapour density of eq. 6.
fn eq_6_point(z_km: f64) -> ProfilePoint {
    let (temperature_k, pressure_hpa) = if z_km < GEOMETRIC_REGIME_KM {
        first_regime(z_km)
    } else {
        geometric_regime(z_km)
    };
    ProfilePoint {
        temperature_k,
        pressure_hpa,
        water_vapour_density_g_m3: 7.5 * (-z_km / 2.0).exp(),
    }
}

/// Whether the mixing ratio e/P of `point`, with e from eq. 7, is below
/// 2 × 10⁻⁶, where § 1.2 hands the water vapour over to eq. 8.
fn below_the_mixing_ratio_floor(point: &ProfilePoint) -> bool {
    point.vapour_pressure_hpa() / point.pressure_hpa < MIXING_RATIO_FLOOR
}

/// Temperature, total pressure and water-vapour density at geometric height
/// `z_km`, which the caller has checked lies in 0–100 km.
pub(super) fn point(z_km: f64) -> ProfilePoint {
    // Eq. 6, and eq. 7 for its partial pressure.
    let exponential = eq_6_point(z_km);
    if below_the_mixing_ratio_floor(&exponential) {
        // Eq. 8: the density that holds the mixing ratio at 2 × 10⁻⁶.
        ProfilePoint {
            water_vapour_density_g_m3: MIXING_RATIO_FLOOR * exponential.pressure_hpa * 216.7
                / exponential.temperature_k,
            ..exponential
        }
    } else {
        exponential
    }
}

/// Geopotential height H (km′) of geometric height `z_km`, eq. 1a:
/// H = 6 356.766·Z / (6 356.766 + Z).
fn geopotential_height_km(z_km: f64) -> f64 {
    GEOPOTENTIAL_RADIUS_KM * z_km / (GEOPOTENTIAL_RADIUS_KM + z_km)
}

/// Temperature (K) and pressure (hPa) at geometric height `z_km` below
/// 86 km, in the first height regime: eqs. 2a–2g and 3a–3g at the
/// geopotential height of eq. 1a, by the regime whose range, in geometric
/// heights ([`GEOMETRIC_BOUNDARIES_KM`]), holds `z_km`.
///
/// The printed ranges put each boundary in the regime below it, and so does
/// this function with each listed boundary height: on it the regime below
/// applies, and from the next `f64` up the regime above. The last regime runs
/// past the printed 84.852 km′ to 86 km.
fn first_regime(z_km: f64) -> (f64, f64) {
    // The number of boundaries strictly below `z_km`, by a chain of
    // comparisons: heights read in no particular order cost more through a
    // binary search, whose branches the processor predicts less well.
    let [b0, b1, b2, b3, b4, b5] = GEOMETRIC_BOUNDARIES_KM;
    let regime = if z_km <= b0 {
        0
    } else if z_km <= b1 {
        1
    } else if z_km <= b2 {
        2
    } else if z_km <= b3 {
        3
    } else if z_km <= b4 {
        4
    } else if z_km <= b5 {
        5
    } else {
        6
    };
    eqs_2_and_3(regime, geopotential_height_km(z_km))
}

/// Temperature (K) and pressure (hPa) at geopotential height `h` (km′) by
/// the equations of one regime of eqs. 2a–2g and 3a–3g: `regime` 0 is
/// eqs. 2a and 3a, 1 is eqs. 2b and 3b, and so on up to 6 (and above), eqs.
/// 2g and 3g.
fn eqs_2_and_3(regime: usize, h: f64) -> (f64, f64) {
    match regime {
        0 => {
            // Eqs. 2a and 3a.
            let t = 288.15 - 6.5 * h;
            (t, 1_013.25 * (288.15 / t).powf(-34.1632 / 6.5))
        }
        1 => {
            // Eqs. 2b and 3b.
            (216.65, 226.3226 * (-34.1632 * (h - 11.0) / 216.65).exp())
        }
        2 => {
            // Eqs. 2c and 3c.
            let t = 216.65 + (h - 20.0);
            (t, 54.749_80 * (216.65 / t).powf(34.1632))
        }
        3 => {
            // Eqs. 2d and 3d.
            let t = 228.65 + 2.8 * (h - 32.0);
            (t, 8.680_422 * (228.65 / t).powf(34.1632 / 2.8))
        }
        4 => {
            // Eqs. 2e and 3e.
            (270.65, 1.109_106 * (-34.1632 * (h - 47.0) / 270.65).exp())
        }
        5 => {
            // Eqs. 2f and 3f.
            let t = 270.65 - 2.8 * (h - 51.0);
            (t, 0.669_416_7 * (270.65 / t).powf(-34.1632 / 2.8))
        }
        _ => {
            // Eqs. 2g and 3g.
            let t = 214.65 - 2.0 * (h - 71.0);
            (t, 0.039_566_49 * (214.65 / t).powf(-34.1632 / 2.0))
        }
    }
}

/// Temperature (K) and pressure (hPa) at geometric height `z` (km) in the
/// second height regime, 86–100 km: eqs. 4a, 4b and 5.
fn geometric_regime(z: f64) -> (f64, f64) {
    let temperature_k = if z <= EQ_4B_FROM_KM {
        186.8673 // eq. 4a
    } else {
        263.1905 - 76.3232 * (1.0 - ((z - 91.0) / 19.9429).powi(2)).sqrt() // eq. 4b
    };
    // Eq. 5, the polynomial in Horner form.
    let [a0, a1, a2, a3, a4] = EQ_5_COEFFICIENTS;
    let pressure_hpa = (a0 + z * (a1 + z * (a2 + z * (a3 + z * a4)))).exp();
    (temperature_k, pressure_hpa)
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::{assert_abs_diff_eq, assert_relative_eq, relative_eq};

    /// The next `f64` above a positive, finite `x`.
    fn next_up(x: f64) -> f64 {
        f64::from_bits(x.to_bits() + 1)
    }

    /// A regime of eqs. 2 and 3: the geopotential height (km′) its range
    /// starts at, and its printed equations, giving (T, P) at H.
    type Regime = (f64, fn(f64) -> (f64, f64));

    /// The next `f64` below a positive, finite `x`.
    fn next_down(x: f64) -> f64 {
        f64::from_bits(x.to_bits() - 1)
    }

    /// T (K) and P (hPa) of eqs. 2a–2g and 3a–3g at geopotential height `h`
    /// (km′), by the regime whose printed range holds `h`, each boundary in
    /// the regime below it: the printed ranges read in km′, for the tests
    /// that probe the equations of `eqs_2_and_3` there.  It does not go
    /// through the profile, which picks the regime by geometric height
    /// (`first_regime`); where the profile switches is pinned by
    /// `breakpoints_are_the_regime_boundaries` and
    /// `each_listed_geopotential_boundary_takes_the_regime_below_it`.
    fn geopotential_regime(h: f64) -> (f64, f64) {
        eqs_2_and_3(GEOPOTENTIAL_BOUNDARIES_KM.partition_point(|&b| b < h), h)
    }

    /// At mean sea level the profile is exactly the printed constants:
    /// 288.15 K (eq. 2a), 1 013.25 hPa (eq. 3a) and 7.5 g/m³ (eq. 6).
    ///
    /// **Why:** the three constants anchor every height above. A lapse rate or
    /// exponent applied at H = 0, a conversion that does not map 0 km to
    /// 0 km′, or eq. 8 chosen at the surface would each move one of them.
    #[test]
    fn surface_values_are_the_printed_constants() {
        let surface = point(0.0);
        assert_eq!(surface.temperature_k, 288.15);
        assert_eq!(surface.pressure_hpa, 1_013.25);
        assert_eq!(surface.water_vapour_density_g_m3, 7.5);
    }

    /// Eq. 1a maps 86 km to 84.852 km′ to five significant digits, the
    /// correspondence § 1.1 states, and 10 km to 9.984 293 44 km′.
    ///
    /// **Why:** the first regime is defined by geopotential height. Feeding
    /// Z to eqs. 2 and 3 unconverted, or converting with another Earth radius
    /// (6 371 km gives 84.855 km′ at 86 km), shifts every temperature and
    /// pressure below 86 km.
    #[test]
    fn geopotential_conversion_is_eq_1a() {
        assert_abs_diff_eq!(geopotential_height_km(86.0), 84.852, epsilon = 5e-4);
        assert_relative_eq!(
            geopotential_height_km(10.0),
            9.984_293_439,
            max_relative = 1e-10
        );
    }

    /// At each boundary of eqs. 3a–3g (H = 11, 20, 32, 47, 51 and 71 km′),
    /// read in km′ through the test helper `geopotential_regime`, and
    /// between eq. 3g and eq. 5 at Z = 86 km, through the profile, the
    /// pressure on the two sides agrees to within 2 × 10⁻⁵ relative; at the
    /// H boundaries the helper's value on the boundary itself matches the
    /// value one `f64` below it to 10⁻¹².
    ///
    /// **Why:** each printed base pressure continues the regime below, up to
    /// a small mismatch in the printed values (at most 1.6 × 10⁻⁵, at
    /// 71 km′; 1.4 × 10⁻⁵ between eq. 3g and eq. 5). A wrong exponent (34.1632
    /// without its division by the lapse rate), a lapse rate with the wrong
    /// sign, or a base pressure misread by more than the mismatch, in
    /// `eqs_2_and_3`, jumps by far more. The check on the boundary value
    /// keeps the helper's reading of the printed ranges, each boundary in the
    /// regime below, on which the other km′ probes rely. Which regime the
    /// profile gives each listed boundary height is pinned by
    /// `each_listed_geopotential_boundary_takes_the_regime_below_it`, and
    /// every digit of the base pressures by
    /// `each_regime_follows_its_printed_equations_up_to_its_bounds`.
    #[test]
    fn pressure_is_continuous_across_the_regimes() {
        for boundary in [11.0, 20.0, 32.0, 47.0, 51.0, 71.0] {
            let (_, below) = geopotential_regime(next_down(boundary));
            let (_, at) = geopotential_regime(boundary);
            let (_, above) = geopotential_regime(next_up(boundary));
            assert_relative_eq!(at, below, max_relative = 1e-12);
            assert_relative_eq!(above, at, max_relative = 2e-5);
        }
        let below_86 = point(next_down(86.0)).pressure_hpa;
        let at_86 = point(86.0).pressure_hpa;
        assert_relative_eq!(at_86, below_86, max_relative = 2e-5);
    }

    /// Either side of every printed bound, T and P are the printed equations
    /// that own that side, written out here from the Recommendation. For
    /// eqs. 2a–2g and 3a–3g the test reads `eqs_2_and_3` in km′, through the
    /// test helper `geopotential_regime`, at 10.95 and 11.05 km′ and so on up
    /// to 71.05 km′; for the second height regime it reads the profile: eqs.
    /// 2g and 3g through eq. 1a at 85.95 km, and eqs. 4a, 4b and 5 at 86.05,
    /// 90.95 and 91.05 km. T and P must match to 10⁻¹² relative.
    ///
    /// **Why:** the continuity tests probe one `f64` either side of each
    /// bound, so a bound moved by half a kilometre puts both probes in the
    /// same regime and passes them, although it changes the temperature by
    /// up to about 3 K. Probing each side against its own equation catches a
    /// bound of the second height regime moved by 50 m or more in the
    /// profile, and a regime of `eqs_2_and_3` that holds another regime's
    /// equations. Where the profile switches between the regimes of eqs. 2
    /// and 3 is pinned by `breakpoints_are_the_regime_boundaries` and
    /// `each_listed_geopotential_boundary_takes_the_regime_below_it`. The
    /// comparison at 10⁻¹² also pins every printed digit of the base
    /// pressures of eqs. 3b–3g and of the coefficients a₀…a₄, which the
    /// 2 × 10⁻⁵ continuity tolerance cannot: 226.3226 read as 226.3236
    /// changes P by 4 × 10⁻⁶.
    #[test]
    fn each_regime_follows_its_printed_equations_up_to_its_bounds() {
        let regimes: [Regime; 7] = [
            (0.0, |h| {
                let t = 288.15 - 6.5 * h;
                (t, 1_013.25 * (288.15 / t).powf(-34.1632 / 6.5))
            }),
            (11.0, |h| {
                (216.65, 226.3226 * (-34.1632 * (h - 11.0) / 216.65).exp())
            }),
            (20.0, |h| {
                let t = 216.65 + (h - 20.0);
                (t, 54.749_80 * (216.65 / t).powf(34.1632))
            }),
            (32.0, |h| {
                let t = 228.65 + 2.8 * (h - 32.0);
                (t, 8.680_422 * (228.65 / t).powf(34.1632 / 2.8))
            }),
            (47.0, |h| {
                (270.65, 1.109_106 * (-34.1632 * (h - 47.0) / 270.65).exp())
            }),
            (51.0, |h| {
                let t = 270.65 - 2.8 * (h - 51.0);
                (t, 0.669_416_7 * (270.65 / t).powf(-34.1632 / 2.8))
            }),
            (71.0, |h| {
                let t = 214.65 - 2.0 * (h - 71.0);
                (t, 0.039_566_49 * (214.65 / t).powf(-34.1632 / 2.0))
            }),
        ];
        let check = |got: (f64, f64), printed: (f64, f64), at: &str| {
            assert!(
                relative_eq!(got.0, printed.0, max_relative = 1e-12)
                    && relative_eq!(got.1, printed.1, max_relative = 1e-12),
                "{at}: (T, P) = {got:?}, printed {printed:?}"
            );
        };
        for pair in regimes.windows(2) {
            let (_, below) = pair[0];
            let (bound, above) = pair[1];
            for (h, printed) in [(bound - 0.05, below), (bound + 0.05, above)] {
                check(geopotential_regime(h), printed(h), &format!("{h} km′"));
            }
        }

        let eq_1a = |z: f64| 6_356.766 * z / (6_356.766 + z);
        let eq_2g_3g = regimes[6].1;
        let eq_4b = |z: f64| 263.1905 - 76.3232 * (1.0 - ((z - 91.0) / 19.9429).powi(2)).sqrt();
        let eq_5 = |z: f64| {
            (95.571_899 - 4.011_801 * z + 6.424_731e-2 * z.powi(2) - 4.789_660e-4 * z.powi(3)
                + 1.340_543e-6 * z.powi(4))
            .exp()
        };
        let at = |z: f64| {
            let p = point(z);
            (p.temperature_k, p.pressure_hpa)
        };
        check(at(85.95), eq_2g_3g(eq_1a(85.95)), "85.95 km");
        check(at(86.05), (186.8673, eq_5(86.05)), "86.05 km");
        check(at(90.95), (186.8673, eq_5(90.95)), "90.95 km");
        check(at(91.05), (eq_4b(91.05), eq_5(91.05)), "91.05 km");
    }

    /// The temperature is continuous at the H boundaries of eqs. 2a–2g (read
    /// in km′ through the test helper `geopotential_regime`) and at
    /// Z = 91 km between eqs. 4a and 4b, and steps down by 0.0786 K at 86 km,
    /// from eq. 2g (186.946 K) to eq. 4a (186.8673 K), as printed.
    ///
    /// **Why:** every lapse-rate segment starts where the previous one ends,
    /// so a misread base temperature or lapse rate breaks continuity at one
    /// of these boundaries, and eq. 4b's square root taken with the wrong
    /// sign breaks it at 91 km. The step at 86 km is the printed equations';
    /// it shows that eq. 2g runs right up to 86 km and eq. 4a starts there.
    /// Eq. 4a used below 86 km, or eq. 2g used above it, would change or
    /// remove the step.
    #[test]
    fn temperature_is_continuous_except_for_the_printed_step_at_86_km() {
        for boundary in [11.0, 20.0, 32.0, 47.0, 51.0, 71.0] {
            let (below, _) = geopotential_regime(next_down(boundary));
            let (above, _) = geopotential_regime(next_up(boundary));
            assert_abs_diff_eq!(below, above, epsilon = 1e-9);
        }
        let below_91 = point(next_down(91.0)).temperature_k;
        let above_91 = point(next_up(91.0)).temperature_k;
        assert_abs_diff_eq!(below_91, above_91, epsilon = 1e-9);

        let below_86 = point(next_down(86.0)).temperature_k;
        let at_86 = point(86.0).temperature_k;
        assert_eq!(at_86, 186.8673);
        assert_abs_diff_eq!(below_86 - at_86, 0.0786, epsilon = 1e-4);
    }

    /// Every height between the printed end of eq. 2g, 84.852 km′ (a
    /// geometric 85.999 953 km), and 86 km gets eq. 2g and eq. 3g: a finite
    /// temperature on the eq. 2g side of the 86 km step, and a pressure
    /// continuous with the one just below.
    ///
    /// **Why:** eq. 1a maps 86 km to 84.852 05 km′, which lies beyond the
    /// 84.852 km′ where the printed range of eqs. 2g and 3g ends. Cutting the
    /// first regime off at H ≤ 84.852 would leave those 4.7 cm with no formula
    /// (or with a fall-through to eq. 4a, whose range starts only at 86 km).
    #[test]
    fn no_gap_below_86_km() {
        let reference = point(85.999_9);
        for z in [85.999_96, 85.999_98, next_down(86.0)] {
            assert!(geopotential_height_km(z) > 84.852);
            let p = point(z);
            assert!(p.temperature_k > 186.94, "{z} km: {p:?}");
            assert_relative_eq!(p.pressure_hpa, reference.pressure_hpa, max_relative = 1e-4);
        }
    }

    /// The density follows eq. 6 up to the height where the mixing ratio e/P
    /// falls to 2 × 10⁻⁶, which bisection places at 23.3065 km, and eq. 8
    /// above it, which holds e/P at 2 × 10⁻⁶; the density is continuous at the
    /// crossing, and 1 mm either side of it takes the equation of its side.
    ///
    /// **Why:** § 1.2 defines the switch by the mixing ratio, not by a fixed
    /// height. A switch at a rounded height (23.3 km or 23.31 km) gives the
    /// other equation within 1 mm of the crossing or at a listed height. A
    /// mixing ratio taken against the dry pressure P − e moves the crossing
    /// up by about 6 mm, so eq. 6 is still used 1 mm above it and e/P misses
    /// 2 × 10⁻⁶ there by about 3 × 10⁻⁷ of its value. Eq. 8 with T and P
    /// swapped, or without the 216.7, leaves e/P off 2 × 10⁻⁶ above the
    /// crossing.
    #[test]
    fn water_vapour_switches_to_eq_8_at_a_mixing_ratio_of_2e_6() {
        let eq6 = |z: f64| 7.5 * (-z / 2.0).exp();
        let eq6_ratio = |z: f64| {
            let p = point(z);
            eq6(z) * p.temperature_k / 216.7 / p.pressure_hpa
        };
        let (mut low, mut high) = (20.0, 26.0);
        for _ in 0..60 {
            let mid = 0.5 * (low + high);
            if eq6_ratio(mid) >= 2e-6 {
                low = mid;
            } else {
                high = mid;
            }
        }
        assert_abs_diff_eq!(low, 23.3065, epsilon = 1e-4);
        assert_relative_eq!(
            point(low).water_vapour_density_g_m3,
            point(high).water_vapour_density_g_m3,
            max_relative = 1e-9
        );

        let millimetre_km = 1e-6;
        for z in [0.0, 5.0, 10.0, 20.0, 23.3, low - millimetre_km] {
            assert_eq!(point(z).water_vapour_density_g_m3, eq6(z), "{z} km");
        }
        for z in [
            high + millimetre_km,
            23.31,
            30.0,
            50.0,
            85.0,
            86.0,
            95.0,
            100.0,
        ] {
            let p = point(z);
            assert_relative_eq!(
                p.vapour_pressure_hpa() / p.pressure_hpa,
                2e-6,
                max_relative = 1e-12
            );
        }
    }

    /// At 100 km the profile gives eq. 4b and eq. 5 written out here from the
    /// Recommendation, to 10⁻¹², which come to 195.081 K and
    /// 3.201 24 × 10⁻⁴ hPa.
    ///
    /// **Why:** these are the ends of the second regime, where eq. 5's
    /// polynomial cancels terms of several hundred to an exponent of about
    /// −8. A misread coefficient a₀…a₄, even in its last printed digit, or a
    /// misplaced power of ten moves the pressure by more than the tolerance;
    /// so does evaluating the polynomial in the wrong variable. At 100 km,
    /// eq. 4b's 19.9429 enters without the 91 km continuity check's help:
    /// read as 19.9439 it moves T by 0.9 mK, which the 10⁻¹² comparison
    /// catches.
    #[test]
    fn top_of_the_profile() {
        let top = point(100.0);
        let eq_4b = 263.1905 - 76.3232 * (1.0 - (9.0 / 19.9429_f64).powi(2)).sqrt();
        let eq_5 = (95.571_899_f64 - 4.011_801 * 100.0 + 6.424_731e-2 * 1e4 - 4.789_660e-4 * 1e6
            + 1.340_543e-6 * 1e8)
            .exp();
        assert_relative_eq!(top.temperature_k, eq_4b, max_relative = 1e-12);
        assert_relative_eq!(top.pressure_hpa, eq_5, max_relative = 1e-12);
        assert_abs_diff_eq!(top.temperature_k, 195.081, epsilon = 1e-3);
        assert_relative_eq!(top.pressure_hpa, 3.201_24e-4, max_relative = 1e-5);
    }

    /// The breakpoints of the global profile are, in increasing order, the
    /// geopotential boundaries 11, 20, 32, 47, 51 and 71 km′ as geometric
    /// heights by eq. 1b, Z = 6 356.766·H / (6 356.766 − H), written out
    /// here from the Recommendation, to 10⁻¹² km; the height where eq. 6's
    /// mixing ratio e/P falls to 2 × 10⁻⁶, found here by bisection on eq. 6
    /// and eq. 7, to 10⁻⁵ km; and 86 km and 91 km exactly.  At each
    /// geopotential boundary the lapse rate over the metre below and over
    /// the metre above differs by more than 0.5 K/km.
    ///
    /// **Why:** an integration along the profile puts its panel edges at
    /// these heights, where the equations change.  Eq. 1a in place of eq. 1b
    /// (H of Z where Z of H is meant) moves the 71 km′ boundary by 1.6 km,
    /// a boundary left out leaves a kink inside a panel, and a mixing-ratio
    /// switch taken at a rounded height misses the kink of the water vapour
    /// by up to tens of metres.
    #[test]
    fn breakpoints_are_the_regime_boundaries() {
        let eq_1b = |h: f64| 6_356.766 * h / (6_356.766 - h);
        let eq6_ratio = |z: f64| {
            let p = point(z);
            7.5 * (-z / 2.0).exp() * p.temperature_k / 216.7 / p.pressure_hpa
        };
        let (mut low, mut high) = (20.0, 26.0);
        for _ in 0..60 {
            let mid = 0.5 * (low + high);
            if eq6_ratio(mid) >= 2e-6 {
                low = mid;
            } else {
                high = mid;
            }
        }
        let got = breakpoints_km();
        assert_eq!(got.len(), 9);
        let geopotential = [11.0, 20.0, 32.0, 47.0, 51.0, 71.0].map(eq_1b);
        let want = [
            geopotential[0],
            geopotential[1],
            low,
            geopotential[2],
            geopotential[3],
            geopotential[4],
            geopotential[5],
            86.0,
            91.0,
        ];
        for (g, w) in got.iter().zip(want) {
            let tolerance = if w == low { 1e-5 } else { 1e-12 };
            assert_abs_diff_eq!(*g, w, epsilon = tolerance);
        }
        // The lapse rate changes within a metre of each boundary: the slope
        // over the metre below it and over the metre above it differ by at
        // least 0.5 K/km (the smallest change, at 20 km′, is 1 K/km′).
        let t = |z: f64| point(z).temperature_k;
        for z in geopotential {
            let below = (t(z - 1e-3) - t(z - 2e-3)) / 1e-3;
            let above = (t(z + 2e-3) - t(z + 1e-3)) / 1e-3;
            assert!(
                (above - below).abs() > 0.5,
                "{z} km: {below} → {above} K/km"
            );
        }
    }

    /// On the listed height of each geopotential boundary (11.019, 20.063,
    /// 32.162, 47.350, 51.412 and 71.802 km: the entries of `breakpoints_km`
    /// within 10⁻⁹ km of eq. 1b) and on the 4 `f64` below it, T and P are
    /// those of the regime below the boundary at H = eq. 1a(Z), to 10⁻⁹; on
    /// the 4 `f64` above it, those of the regime above.  The two regimes'
    /// pressures differ there by more than 10⁻⁶ of their value (the
    /// mismatch of the printed base pressures, 3.1 × 10⁻⁶ at 51 km′ and up to
    /// 1.64 × 10⁻⁵ at 71 km′), so the comparison tells them apart.
    ///
    /// **Why:** the printed ranges put each boundary in the regime below it,
    /// and the profile lets each listed height stand for its boundary.  Next to
    /// a step, the layered slant path reads the value at the listed height
    /// itself (to choose the rays it tries above a step up, and the state it
    /// traces a ray from when that ray levels off on the breakpoint), so all
    /// six boundaries give it the same side there.  A regime chosen by
    /// H = eq. 1a(Z) fails at 71.802 km, whose listed height eq. 1a maps to
    /// 71.000 000 000 000 01 km′; a boundary counted as lying below a height
    /// equal to it puts every listed height in the regime above; and
    /// boundaries worked out apart from the list put the switch a unit or
    /// more away from the listed height where they differ from it.
    #[test]
    fn each_listed_geopotential_boundary_takes_the_regime_below_it() {
        let eq_1a = |z: f64| 6_356.766 * z / (6_356.766 + z);
        let eq_1b = |h: f64| 6_356.766 * h / (6_356.766 - h);
        let listed = breakpoints_km();
        let nudged = |z: f64, units: i64| f64::from_bits(z.to_bits().wrapping_add_signed(units));
        for (below, boundary) in [11.0, 20.0, 32.0, 47.0, 51.0, 71.0].into_iter().enumerate() {
            let z_b = listed
                .iter()
                .copied()
                .find(|&z| (z - eq_1b(boundary)).abs() < 1e-9)
                .unwrap_or_else(|| panic!("{boundary} km′ not in {listed:?}"));
            let h_b = eq_1a(z_b);
            let (p_below, p_above) = (eqs_2_and_3(below, h_b).1, eqs_2_and_3(below + 1, h_b).1);
            assert!(
                (p_above - p_below).abs() > 1e-6 * p_below,
                "{boundary} km′: {p_below} against {p_above} hPa"
            );
            for units in -4..=4 {
                let z = nudged(z_b, units);
                let regime = if units <= 0 { below } else { below + 1 };
                let got = point(z);
                let (t, p) = eqs_2_and_3(regime, eq_1a(z));
                assert!(
                    relative_eq!(got.temperature_k, t, max_relative = 1e-9)
                        && relative_eq!(got.pressure_hpa, p, max_relative = 1e-9),
                    "{z} km, {units} units from the {boundary} km′ boundary: {got:?}, \
                     regime {regime} gives ({t}, {p})"
                );
            }
        }
    }
}
