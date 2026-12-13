//! ITU-R P.526-16 § 3: diffraction over a smooth spherical Earth.
//!
//! § 3.1.1 gives the first term of the residue series (eqs. 11–18b), in its
//! self-consistent (SI) forms; § 3.2 turns it into a loss for a path of any
//! length (eqs. 21–25). The core functions here never return `None`: the
//! public methods of [`SphericalEarth`] hold every guard. The general-path
//! method of § 4.5 reuses the core for the smooth surface it fits, whose
//! antenna heights are never below the ones it has checked.

use crate::earth::{EffectiveRadius, GroundConstants};
use crate::polarisation::Polarisation;
use crate::units::{Decibel, Frequency, SPEED_OF_LIGHT_M_PER_S, hertz};

/// Lowest frequency § 3 covers (Hz). Below 10 MHz, ITU-R P.526-16 § 3 says
/// the ground-wave program it refers to in Recommendation ITU-R P.368
/// "should always be used"; this crate implements nothing from P.368.
const MIN_FREQUENCY_HZ: f64 = 10e6;

/// The two polarisations § 3.1.1 defines the surface admittance for.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum HvPolarisation {
    Horizontal,
    Vertical,
}

/// The Earth under a path, as ITU-R P.526-16 § 3 models it: a smooth sphere
/// of effective radius a_e, ground with relative permittivity ε and
/// conductivity σ, and a horizontally or vertically polarised wave.
///
/// It carries both methods that need that Earth:
/// [`smooth_path_loss`](Self::smooth_path_loss) (§ 3.2), for a path over the
/// smooth sphere itself, and [`general_path_loss`](Self::general_path_loss)
/// (§ 4.5), for a path over terrain given by height samples, which uses § 3.2
/// for a smooth surface fitted to the terrain.
///
/// The polarisation is fixed by the constructor. § 3.1.1 defines the surface
/// admittance only for horizontal and vertical polarisation, so circular and
/// tilted polarisations cannot be expressed here.
///
/// ```
/// use itu_rf::earth::GroundConstants;
/// use itu_rf::p526::{FALLBACK_EFFECTIVE_RADIUS, SphericalEarth};
/// use itu_rf::units::{Frequency, megahertz};
///
/// let sea = GroundConstants::new(80.0, 5.0).unwrap();
/// let earth = SphericalEarth::vertical(FALLBACK_EFFECTIVE_RADIUS, sea);
///
/// // 100 MHz over 80 km of sea between antennas 30 m and 10 m high: beyond
/// // the radio horizon, so the Earth itself blocks the direct ray.
/// let loss = earth.smooth_path_loss(Frequency::new::<megahertz>(100.0), 80_000.0, 30.0, 10.0);
/// match loss {
///     Some(loss) => assert!(loss.value() > 20.0),
///     None => unreachable!("100 MHz over sea is inside § 3's range"),
/// }
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SphericalEarth {
    radius: EffectiveRadius,
    ground: GroundConstants,
    polarisation: HvPolarisation,
}

impl SphericalEarth {
    /// A smooth Earth for a horizontally polarised wave.
    pub const fn horizontal(radius: EffectiveRadius, ground: GroundConstants) -> Self {
        Self {
            radius,
            ground,
            polarisation: HvPolarisation::Horizontal,
        }
    }

    /// A smooth Earth for a vertically polarised wave.
    pub const fn vertical(radius: EffectiveRadius, ground: GroundConstants) -> Self {
        Self {
            radius,
            ground,
            polarisation: HvPolarisation::Vertical,
        }
    }

    /// The effective Earth radius.
    pub const fn radius(&self) -> EffectiveRadius {
        self.radius
    }

    /// The ground's electrical constants.
    pub const fn ground(&self) -> GroundConstants {
        self.ground
    }

    /// The polarisation: [`Polarisation::Horizontal`] or
    /// [`Polarisation::Vertical`], never any other variant.
    pub const fn polarisation(&self) -> Polarisation {
        match self.polarisation {
            HvPolarisation::Horizontal => Polarisation::Horizontal,
            HvPolarisation::Vertical => Polarisation::Vertical,
        }
    }

    /// Diffraction loss in excess of free space over the smooth Earth, for a
    /// path of any length, ITU-R P.526-16 § 3.2 (eqs. 21–25) with § 3.1.1.
    ///
    /// - `distance_m`: path length along the Earth's surface (m).
    /// - `h1_m`, `h2_m`: antenna heights above the smooth Earth's surface
    ///   (m), ≥ 0.
    ///
    /// Beyond the radio horizon the loss is the first term of the residue
    /// series (§ 3.1.1). Inside it, the loss falls from that value at the
    /// horizon to zero once the path clears the Earth by 0.552 of the first
    /// Fresnel radius, the clearance where the knife-edge loss of eq. 31
    /// reaches zero.
    ///
    /// Returns `None`:
    /// - below 10 MHz: § 3 then refers to a ground-wave program in
    ///   Recommendation ITU-R P.368, from which this crate implements
    ///   nothing;
    /// - when the normalised surface admittance K of § 3.1.1.1 exceeds 1 at
    ///   the effective radius, where § 3.1.1.1 says the method no longer
    ///   applies. The text places that below 10 MHz over sea and 200 kHz over
    ///   land, which the 10 MHz limit already excludes; at 10 MHz and above
    ///   it takes unusual ground constants, such as σ above about 8 S/m over
    ///   a sea-like permittivity, or ε near 1 with σ near 0;
    /// - beyond the radio horizon, when the first term gives a field stronger
    ///   than free space (a negative loss), which happens in vertical
    ///   polarisation over sea at low frequencies. The Recommendation calls
    ///   such a result invalid for its nomograms (§ 3.1.2, NOTE 1), which
    ///   evaluate the same first term;
    /// - for a frequency, distance or height that is not finite, a distance
    ///   ≤ 0 or a height < 0, and when the result itself is not finite
    ///   (finite but extreme inputs can overflow).
    ///
    /// Inside the horizon a negative intermediate loss is zero, as § 3.2
    /// prescribes.
    pub fn smooth_path_loss(
        &self,
        frequency: Frequency,
        distance_m: f64,
        h1_m: f64,
        h2_m: f64,
    ) -> Option<Decibel> {
        let wavelength_m = self.applicable_wavelength_m(frequency)?;
        let non_negative = |x: f64| x.is_finite() && x >= 0.0;
        if !(distance_m.is_finite() && distance_m > 0.0) {
            return None;
        }
        if !(non_negative(h1_m) && non_negative(h2_m)) {
            return None;
        }
        let result = self.smooth_loss(wavelength_m, distance_m, h1_m, h2_m);
        if result.beyond_horizon && result.loss_db < 0.0 {
            return None;
        }
        result
            .loss_db
            .is_finite()
            .then_some(Decibel(result.loss_db))
    }

    /// The wavelength λ = c/f (m), if § 3 covers this frequency over this
    /// Earth: f finite and at least 10 MHz, and K ≤ 1 at the effective radius
    /// (§ 3.1.1.1). A NaN or infinite K, as from ε = 1 with σ = 0, fails too.
    /// Every public method that computes a loss checks this first.
    pub(crate) fn applicable_wavelength_m(&self, frequency: Frequency) -> Option<f64> {
        let f_hz = frequency.get::<hertz>();
        if !(f_hz.is_finite() && f_hz >= MIN_FREQUENCY_HZ) {
            return None;
        }
        let wavelength_m = SPEED_OF_LIGHT_M_PER_S / f_hz;
        let k = surface_admittance(
            wavelength_m,
            self.radius.radius_m(),
            self.ground,
            self.polarisation,
        );
        (k <= 1.0).then_some(wavelength_m)
    }

    /// § 3.2 with this Earth's first term, unguarded: the core the public
    /// method and § 4.5 share.
    pub(crate) fn smooth_loss(
        &self,
        wavelength_m: f64,
        distance_m: f64,
        h1_m: f64,
        h2_m: f64,
    ) -> SmoothEarthLoss {
        smooth_earth_loss(
            distance_m,
            h1_m,
            h2_m,
            self.radius.radius_m(),
            wavelength_m,
            |radius_m| {
                first_term_loss_db(
                    wavelength_m,
                    radius_m,
                    distance_m,
                    h1_m,
                    h2_m,
                    self.ground,
                    self.polarisation,
                )
            },
        )
    }
}

/// Normalised factor for surface admittance K, ITU-R P.526-16 § 3.1.1.1
/// eqs. 11 (horizontal) and 12 (vertical), self-consistent units: λ and a in
/// metres, σ in S/m.
pub(crate) fn surface_admittance(
    wavelength_m: f64,
    radius_m: f64,
    ground: GroundConstants,
    polarisation: HvPolarisation,
) -> f64 {
    let eps = ground.relative_permittivity();
    let x = 60.0 * wavelength_m * ground.conductivity_s_per_m();
    let k_h = (2.0 * std::f64::consts::PI * radius_m / wavelength_m).powf(-1.0 / 3.0)
        * ((eps - 1.0).powi(2) + x * x).powf(-0.25);
    match polarisation {
        HvPolarisation::Horizontal => k_h,
        HvPolarisation::Vertical => k_h * (eps * eps + x * x).sqrt(),
    }
}

/// β, ITU-R P.526-16 § 3.1.1.2 eq. 16. Always computed. Where the
/// Recommendation allows β = 1, eq. 16 gives within 1 % of 1 at the caller's
/// radius; at the much smaller a_em of § 3.2, K is larger and β can be well
/// below 1, so taking β = 1 there would change the result.
pub(crate) fn beta(k: f64) -> f64 {
    let k2 = k * k;
    let k4 = k2 * k2;
    (1.0 + 1.6 * k2 + 0.67 * k4) / (1.0 + 4.5 * k2 + 1.53 * k4)
}

/// Normalised path length X, eq. 14 (self-consistent units).
pub(crate) fn normalised_distance(beta: f64, wavelength_m: f64, radius_m: f64, d_m: f64) -> f64 {
    beta * (std::f64::consts::PI / (wavelength_m * radius_m * radius_m)).cbrt() * d_m
}

/// Normalised antenna height Y, eq. 15 (self-consistent units).
pub(crate) fn normalised_height(beta: f64, wavelength_m: f64, radius_m: f64, h_m: f64) -> f64 {
    let pi = std::f64::consts::PI;
    2.0 * beta * (pi * pi / (wavelength_m * wavelength_m * radius_m)).cbrt() * h_m
}

/// Distance term F(X) (dB), eqs. 17a (X ≥ 1.6) and 17b (X < 1.6).
pub(crate) fn distance_term_db(x: f64) -> f64 {
    if x >= 1.6 {
        11.0 + 10.0 * x.log10() - 17.6 * x
    } else {
        -20.0 * x.log10() - 5.6488 * x.powf(1.425)
    }
}

/// Height-gain term G(Y) (dB), eqs. 18 (B > 2) and 18a (B ≤ 2) with
/// B = βY (eq. 18b), raised to 2 + 20·log₁₀ K where it falls below that.
///
/// The floor also covers an antenna on the ground: B = 0 gives
/// 20·log₁₀ 0 = −∞ from eq. 18a.
pub(crate) fn height_gain_db(b: f64, k: f64) -> f64 {
    let g = if b > 2.0 {
        17.6 * (b - 1.1).sqrt() - 5.0 * (b - 1.1).log10() - 8.0
    } else {
        20.0 * (b + 0.1 * b.powi(3)).log10()
    };
    g.max(2.0 + 20.0 * k.log10())
}

/// First-term loss −20·log₁₀(E/E₀) (dB), ITU-R P.526-16 § 3.1.1 eq. 13, at
/// effective radius `radius_m`. K and β are computed at that radius, so the
/// § 3.2 interpolation recomputes them at its modified radius.
pub(crate) fn first_term_loss_db(
    wavelength_m: f64,
    radius_m: f64,
    d_m: f64,
    h1_m: f64,
    h2_m: f64,
    ground: GroundConstants,
    polarisation: HvPolarisation,
) -> f64 {
    let k = surface_admittance(wavelength_m, radius_m, ground, polarisation);
    let beta = beta(k);
    let x = normalised_distance(beta, wavelength_m, radius_m, d_m);
    let g = |h_m| {
        height_gain_db(
            beta * normalised_height(beta, wavelength_m, radius_m, h_m),
            k,
        )
    };
    -(distance_term_db(x) + g(h1_m) + g(h2_m))
}

/// Result of the § 3.2 procedure before any public guard.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct SmoothEarthLoss {
    /// A (dB). Beyond the horizon this is the raw first-term loss, which can
    /// be negative; inside it, never negative.
    pub(crate) loss_db: f64,
    /// Whether d ≥ d_los (eq. 21), so the first term applied directly.
    pub(crate) beyond_horizon: bool,
}

/// Where the path comes closest to the Earth, § 3.2 eqs. 22–22e: the
/// distances d₁, d₂ of the reflection point from the two antennas and the
/// clearance h of the ray above the curved Earth there (all m).
pub(crate) fn closest_approach(d_m: f64, h1_m: f64, h2_m: f64, radius_m: f64) -> (f64, f64, f64) {
    // An antenna on the ground is itself the point of closest approach, with
    // zero clearance. Eq. 22c gives b = ±1 there only through cancellation,
    // and rounding can put the point just off the path, so take it exactly.
    if h1_m == 0.0 {
        return (0.0, d_m, 0.0);
    }
    if h2_m == 0.0 {
        return (d_m, 0.0, 0.0);
    }
    let c = (h1_m - h2_m) / (h1_m + h2_m);
    let m = d_m * d_m / (4.0 * radius_m * (h1_m + h2_m));
    // The arccos argument peaks at exactly 1 (c = 1, m = 0.5); clamp the
    // rounding just past it.
    let arg = (1.5 * c * (3.0 * m / (m + 1.0).powi(3)).sqrt()).clamp(-1.0, 1.0);
    let b = 2.0
        * ((m + 1.0) / (3.0 * m)).sqrt()
        * (std::f64::consts::FRAC_PI_3 + arg.acos() / 3.0).cos();
    // Clamped to the path: for antennas a few µm high the same cancellation
    // can round d₁ just below 0 or just above d.
    let d1 = (d_m / 2.0 * (1.0 + b)).clamp(0.0, d_m);
    // When one antenna is far lower than the other, b is within rounding of
    // ±1 and the short segment, towards the lower antenna, keeps few correct
    // digits. The loss is steep in that segment as the lower antenna's height
    // goes to 0, so polish it.
    let (d1, d2) = if d1 <= d_m - d1 {
        let short = polished_short_segment(d_m, h1_m, h2_m, radius_m, d1);
        (short, d_m - short)
    } else {
        let short = polished_short_segment(d_m, h2_m, h1_m, radius_m, d_m - d1);
        (d_m - short, short)
    };
    let two_a = 2.0 * radius_m;
    let clearance = ((h1_m - d1 * d1 / two_a) * d2 + (h2_m - d2 * d2 / two_a) * d1) / d_m;
    (d1, d2, clearance)
}

/// The reflection point's distance `estimate_m` from the antenna at
/// `h_short_m`, the end of the shorter segment, polished on the condition
/// ITU-R P.526-16 § 3.2 eq. 22c solves: the rays from both antennas meet the
/// Earth at the same grazing angle, h_s/d_s − d_s/2a = h_l/d_l − d_l/2a with
/// d_l = d − d_s.
///
/// Rearranged as d_s = g(d_s) = h_s / (h_l/d_l − d_l/2a + d_s/2a), the
/// iteration contracts fastest where eq. 22c cancels worst, with the lower
/// antenna by far the lower, and not where the heights are alike. A step is kept
/// only if it stays on the near half of the path and g contracts by at least
/// half where it lands, so eq. 22c's value stands wherever it is well
/// conditioned.
fn polished_short_segment(
    d_m: f64,
    h_short_m: f64,
    h_long_m: f64,
    radius_m: f64,
    estimate_m: f64,
) -> f64 {
    let two_a = 2.0 * radius_m;
    // |g′(x)| = (g(x)²/h_s)(h_l/(d − x)² + 1/a), taken at the fixed point.
    let contracts = |x: f64| {
        let d_l = d_m - x;
        x * x * (h_long_m / (d_l * d_l) + 2.0 / two_a) < 0.5 * h_short_m
    };
    let mut d_s = estimate_m;
    for _ in 0..8 {
        let d_l = d_m - d_s;
        let next = h_short_m / (h_long_m / d_l - d_l / two_a + d_s / two_a);
        if next == d_s || !(next >= 0.0 && next <= d_m / 2.0 && contracts(next)) {
            break;
        }
        d_s = next;
    }
    d_s
}

/// Clearance needed for zero diffraction loss, h_req, eq. 23 (m).
pub(crate) fn required_clearance_m(d1_m: f64, d2_m: f64, d_m: f64, wavelength_m: f64) -> f64 {
    0.552 * (d1_m * d2_m * wavelength_m / d_m).sqrt()
}

/// ITU-R P.526-16 § 3.2 (eqs. 21–25) in self-consistent units, with the
/// § 3.1.1 first-term loss supplied by `first_term_loss_at`, which takes the
/// effective radius to evaluate it at (a_e, or the modified a_em).
///
/// The caller has checked the inputs: d > 0, h₁, h₂ ≥ 0, radius > 0.
pub(crate) fn smooth_earth_loss(
    d_m: f64,
    h1_m: f64,
    h2_m: f64,
    radius_m: f64,
    wavelength_m: f64,
    first_term_loss_at: impl Fn(f64) -> f64,
) -> SmoothEarthLoss {
    let root_sum = h1_m.sqrt() + h2_m.sqrt();
    let d_los = (2.0 * radius_m).sqrt() * root_sum; // eq. 21
    if d_m >= d_los {
        return SmoothEarthLoss {
            loss_db: first_term_loss_at(radius_m),
            beyond_horizon: true,
        };
    }
    let inside = |loss_db| SmoothEarthLoss {
        loss_db,
        beyond_horizon: false,
    };
    let (d1, d2, clearance) = closest_approach(d_m, h1_m, h2_m, radius_m);
    let h_req = required_clearance_m(d1, d2, d_m, wavelength_m);
    // h/h_req of eq. 25. With an antenna on the ground both are 0; as that
    // antenna's height goes to 0 the ratio does too, so take its limit.
    let ratio = if h_req > 0.0 { clearance / h_req } else { 0.0 };
    if ratio > 1.0 {
        return inside(0.0); // h > h_req
    }
    let a_em = 0.5 * (d_m / root_sum).powi(2); // eq. 24
    let a_h = first_term_loss_at(a_em);
    // Zero for a negative A_h, as § 3.2 prescribes; an overflow to −∞ stays
    // non-finite for the caller's final check.
    if a_h < 0.0 && a_h.is_finite() {
        return inside(0.0);
    }
    inside((1.0 - ratio) * a_h) // eq. 25
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::p526::{FALLBACK_EFFECTIVE_RADIUS, diffraction_parameter};
    use crate::units::{gigahertz, megahertz};
    use approx::{assert_abs_diff_eq, assert_relative_eq};

    const A_E_M: f64 = 8_500_000.0;

    fn sea() -> GroundConstants {
        GroundConstants::new(80.0, 5.0).unwrap()
    }

    /// The land curves of P.526-16 Fig. 2: wet, medium and dry ground.
    fn lands() -> [GroundConstants; 3] {
        [
            GroundConstants::new(30.0, 1e-2).unwrap(),
            GroundConstants::new(15.0, 1e-3).unwrap(),
            GroundConstants::new(3.0, 1e-4).unwrap(),
        ]
    }

    fn wavelength(f: Frequency) -> f64 {
        SPEED_OF_LIGHT_M_PER_S / f.get::<hertz>()
    }

    fn k(f: Frequency, ground: GroundConstants, pol: HvPolarisation) -> f64 {
        surface_admittance(wavelength(f), A_E_M, ground, pol)
    }

    fn loss(earth: SphericalEarth, f: Frequency, d_m: f64, h1_m: f64, h2_m: f64) -> Option<f64> {
        earth
            .smooth_path_loss(f, d_m, h1_m, h2_m)
            .map(Decibel::value)
    }

    fn d_los(h1_m: f64, h2_m: f64) -> f64 {
        (2.0 * A_E_M).sqrt() * (h1_m.sqrt() + h2_m.sqrt())
    }

    /// K crosses 1 where § 3.1.1.1 says it does: in vertical polarisation
    /// between 5 and 10 MHz over sea (ε 80, σ 5) and between 150 and 200 kHz
    /// over the wettest land of Fig. 2 (ε 30, σ 0.01); horizontal K is far
    /// smaller.
    ///
    /// **Why:** the text states where K exceeds 1. A wrong exponent in
    /// eq. 11, or a 60·σ/λ in place of 60·λ·σ, moves those crossings by far
    /// more than a factor of 2.
    #[test]
    fn surface_admittance_crosses_one_where_the_text_says() {
        let v = HvPolarisation::Vertical;
        assert!(k(Frequency::new::<megahertz>(10.0), sea(), v) < 1.0);
        assert!(k(Frequency::new::<megahertz>(5.0), sea(), v) > 1.0);
        let wet = lands()[0];
        assert!(k(Frequency::new::<hertz>(200e3), wet, v) < 1.0);
        assert!(k(Frequency::new::<hertz>(150e3), wet, v) > 1.0);
        let f = Frequency::new::<megahertz>(10.0);
        assert!(k(f, sea(), HvPolarisation::Horizontal) < 1e-3 * k(f, sea(), v));
    }

    /// The SI forms used here agree with the printed practical forms,
    /// eqs. 11a, 14a and 15a (f in MHz, a and d in km, h in m), to within
    /// the rounding of their printed constants, over three frequencies and
    /// three radii.
    ///
    /// **Why:** the practical forms are the Recommendation's own check of
    /// the SI ones. Agreement across f and a pins every exponent in
    /// eqs. 11, 14 and 15, and the unit conversions between the two.
    #[test]
    fn si_forms_match_the_practical_forms() {
        let ground = lands()[1];
        for f_mhz in [30.0, 1_000.0, 10_000.0] {
            for a_km in [6_371.0, 8_500.0, 25_000.0] {
                let lambda = SPEED_OF_LIGHT_M_PER_S / (f_mhz * 1e6);
                let a_m = a_km * 1e3;
                let (d_km, h_m) = (40.0, 25.0);

                let k_si = surface_admittance(lambda, a_m, ground, HvPolarisation::Horizontal);
                let eps = ground.relative_permittivity();
                let s = 18_000.0 * ground.conductivity_s_per_m() / f_mhz;
                let k_practical = 0.36
                    * (a_km * f_mhz).powf(-1.0 / 3.0)
                    * ((eps - 1.0).powi(2) + s * s).powf(-0.25);
                // 0.36 rounds (2π·10⁹/c)^(−1/3) = 0.3627 (a in km, f in MHz): 0.7 % apart.
                assert_relative_eq!(k_si, k_practical, max_relative = 1e-2);

                let x_si = normalised_distance(1.0, lambda, a_m, d_km * 1e3);
                let x_practical = 2.188 * f_mhz.cbrt() * a_km.powf(-2.0 / 3.0) * d_km;
                assert_relative_eq!(x_si, x_practical, max_relative = 2e-4);

                let y_si = normalised_height(1.0, lambda, a_m, h_m);
                let y_practical = 9.575e-3 * f_mhz.powf(2.0 / 3.0) * a_km.powf(-1.0 / 3.0) * h_m;
                assert_relative_eq!(y_si, y_practical, max_relative = 3e-4);
            }
        }
    }

    /// β is 1 at K = 0, tends to 0.67/1.53 as K grows, and is within 1 % of
    /// 1 wherever § 3.1.1.2 says it "may be taken as equal to 1": vertical
    /// polarisation at 20 MHz over each Fig. 2 land and at 300 MHz over sea,
    /// and horizontal polarisation.
    ///
    /// **Why:** pins eq. 16 against the text's own statement of where β ≈ 1.
    /// A swapped numerator and denominator, or a mistyped K⁴ coefficient
    /// (0.67, 1.53), breaks one of the limits; the K² coefficients are pinned
    /// by the absolute values further down, since K stays small here.
    #[test]
    fn beta_matches_its_limits() {
        assert_eq!(beta(0.0), 1.0);
        assert_relative_eq!(beta(1e6), 0.67 / 1.53, max_relative = 1e-9);
        let v = HvPolarisation::Vertical;
        for land in lands() {
            assert!(beta(k(Frequency::new::<megahertz>(20.0), land, v)) > 0.99);
        }
        assert!(beta(k(Frequency::new::<megahertz>(300.0), sea(), v)) > 0.99);
        let h = HvPolarisation::Horizontal;
        assert!(beta(k(Frequency::new::<megahertz>(10.0), sea(), h)) > 0.99);
    }

    /// F(X) is continuous at X = 1.6 (within 1e-4 dB) and G at B = 2 (within
    /// 0.02 dB), where their two printed branches meet.
    ///
    /// **Why:** each pair of branches was fitted to join; a mistyped
    /// constant in eq. 17a/b (11, 17.6, 5.6488, 1.425) or eq. 18/18a (17.6,
    /// 1.1, 5, 8, 0.1) opens a step of 0.07 dB or more at the joint, far
    /// above these tolerances.
    #[test]
    fn terms_join_at_their_branch_points() {
        let step_f = distance_term_db(1.6 - 1e-12) - distance_term_db(1.6);
        assert!(step_f.abs() < 1e-4, "F(X) steps by {step_f} dB at X = 1.6");
        let step_g = height_gain_db(2.0, 1e-3) - height_gain_db(2.0 + 1e-12, 1e-3);
        assert!(step_g.abs() < 0.02, "G steps by {step_g} dB at B = 2");
    }

    /// An antenna on the ground (h = 0) gets the height-gain floor
    /// 2 + 20·log₁₀ K, not −∞, and the path loss stays finite.
    ///
    /// **Why:** eq. 18a gives 20·log₁₀ 0 = −∞ at B = 0. Without the floor the
    /// loss would be +∞ for every antenna at ground level.
    #[test]
    fn ground_level_antennas_get_the_height_gain_floor() {
        let k = 0.01;
        assert_eq!(height_gain_db(0.0, k), 2.0 + 20.0 * k.log10());
        let earth = SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, lands()[1]);
        let l = loss(
            earth,
            Frequency::new::<megahertz>(100.0),
            10_000.0,
            0.0,
            0.0,
        )
        .unwrap();
        assert!(l.is_finite() && l > 0.0);
    }

    /// The clearance h_req of eq. 23 is the one at which the knife-edge
    /// parameter of eq. 26 is −0.552·√2 = −0.7806, next to the −0.78 where
    /// eq. 31 reaches zero loss.
    ///
    /// **Why:** zero loss from h_req on is meant to match the knife-edge
    /// result. A mistyped 0.552 would move the clearance away from eq. 31's
    /// zero, and the two methods would disagree on when a path is clear.
    #[test]
    fn required_clearance_is_where_the_knife_edge_loss_vanishes() {
        let f = Frequency::new::<gigahertz>(1.0);
        let (d1, d2) = (3_000.0, 7_000.0);
        let h_req = required_clearance_m(d1, d2, d1 + d2, wavelength(f));
        let nu = diffraction_parameter(f, -h_req, d1, d2).unwrap();
        assert_relative_eq!(nu, -0.552 * 2.0_f64.sqrt(), max_relative = 1e-12);
        assert!((nu + 0.78).abs() < 1e-3);
    }

    /// At the point eqs. 22a–22e find, the ray from each antenna meets the
    /// curved Earth at the same grazing angle, h₁/d₁ − d₁/2a = h₂/d₂ − d₂/2a,
    /// so it is the reflection point, for unequal heights and several path
    /// lengths.
    ///
    /// The clearance of eq. 22 is then the ray's height at d₁ less the
    /// Earth's bulge there.
    ///
    /// It holds for an antenna a nanometre up, too, where eq. 22c alone
    /// leaves the short segment with few correct digits.
    ///
    /// **Why:** eq. 22c is the root of a cubic, easy to transcribe wrongly
    /// (the π/3, the 3c/2, the (m + 1)³). The reflection condition is what
    /// that root must satisfy, whatever form it is written in. Eq. 22 pairs
    /// each height with the other antenna's distance, which a symmetric
    /// test of the loss cannot see. The nanometre cases pin the polish of
    /// the short segment, on either side. With heights of 12 m and 20 m over
    /// 10 km, eq. 22c is well conditioned and the rearranged condition
    /// contracts by only about 0.8 per step; there the polish must leave an
    /// estimate alone, even one a metre off the root.
    #[test]
    fn closest_approach_is_the_reflection_point() {
        for (h1, h2, d) in [
            (50.0, 10.0, 20_000.0),
            (10.0, 50.0, 20_000.0),
            (300.0, 5.0, 60_000.0),
            (20.0, 20.0, 1_000.0),
            (300.0, 1e-9, 100.0),
            (1e-9, 300.0, 100.0),
        ] {
            let (d1, d2, clearance) = closest_approach(d, h1, h2, A_E_M);
            let psi1 = h1 / d1 - d1 / (2.0 * A_E_M);
            let psi2 = h2 / d2 - d2 / (2.0 * A_E_M);
            assert_relative_eq!(psi1, psi2, max_relative = 1e-9);
            assert_relative_eq!(d1 + d2, d, max_relative = 1e-15);
            // Eq. 22's clearance is the ray's height at d₁ less the Earth's
            // bulge there, d₁·d₂/2a: this pins which bracket takes which d.
            // Interpolated from the nearer end, which keeps the nanometre
            // cases free of cancellation.
            let ray = if d1 <= d2 {
                h1 + (h2 - h1) * d1 / d
            } else {
                h2 + (h1 - h2) * d2 / d
            };
            assert_relative_eq!(
                clearance,
                ray - d1 * d2 / (2.0 * A_E_M),
                epsilon = 1e-15,
                max_relative = 1e-9
            );
        }
        let off_root = closest_approach(10_000.0, 12.0, 20.0, A_E_M).0 - 1.0;
        assert_eq!(
            polished_short_segment(10_000.0, 12.0, 20.0, A_E_M, off_root),
            off_root
        );
    }

    /// The loss is continuous across the radio horizon d_los (eq. 21): one
    /// part in 10⁹ either side gives the same loss to 1e-4 dB.
    ///
    /// The branch changes exactly there.
    ///
    /// **Why:** at d_los the interpolation of eq. 25 must hand over to the
    /// first term exactly (clearance 0, a_em = a_e). A wrong a_em leaves a
    /// step there, and a wrong eq. 21 moves the branch change off d_los.
    #[test]
    fn continuous_across_the_radio_horizon() {
        for (earth, f) in [
            (
                SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, lands()[1]),
                Frequency::new::<gigahertz>(1.0),
            ),
            (
                SphericalEarth::vertical(FALLBACK_EFFECTIVE_RADIUS, lands()[0]),
                Frequency::new::<megahertz>(300.0),
            ),
        ] {
            let horizon = d_los(30.0, 10.0);
            let lambda = wavelength(f);
            let branch = |d| earth.smooth_loss(lambda, d, 30.0, 10.0).beyond_horizon;
            assert!(!branch(horizon * (1.0 - 1e-9)) && branch(horizon * (1.0 + 1e-9)));
            let before = loss(earth, f, horizon * (1.0 - 1e-9), 30.0, 10.0).unwrap();
            let after = loss(earth, f, horizon * (1.0 + 1e-9), 30.0, 10.0).unwrap();
            assert!(
                (before - after).abs() < 1e-4,
                "{before} dB before, {after} dB after"
            );
            assert!(before > 0.0);
        }
    }

    /// Swapping the two antenna heights leaves the loss unchanged (to
    /// 1e-9 dB) inside the horizon, beyond it, and on a clear path.
    ///
    /// **Why:** the path is the same seen from either end. An asymmetry in
    /// eqs. 13 or 22 — one height-gain term counted twice, say, or d₁² in
    /// the h₂ bracket — breaks this only when the heights differ.
    #[test]
    fn reciprocal_in_the_antenna_heights() {
        let earth = SphericalEarth::vertical(FALLBACK_EFFECTIVE_RADIUS, lands()[1]);
        let f = Frequency::new::<megahertz>(300.0);
        for d in [5_000.0, 30_000.0, 60_000.0] {
            let there = loss(earth, f, d, 50.0, 10.0).unwrap();
            let back = loss(earth, f, d, 10.0, 50.0).unwrap();
            assert!((there - back).abs() < 1e-9, "{d} m: {there} vs {back} dB");
        }
    }

    /// A short path between high antennas clears the Earth by more than
    /// h_req and has exactly 0 dB loss.
    ///
    /// **Why:** pins the eq. 23 test and its direction (h > h_req → zero).
    #[test]
    fn clear_path_has_zero_loss() {
        let earth = SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, lands()[1]);
        assert_eq!(
            loss(earth, Frequency::new::<gigahertz>(1.0), 5_000.0, 50.0, 50.0),
            Some(0.0)
        );
    }

    /// Beyond the horizon the loss grows with distance.
    ///
    /// **Why:** F(X) falls with X in both branches of eq. 17, so a longer path
    /// always loses more. A sign error in eq. 13 or 17 reverses that.
    #[test]
    fn loss_grows_with_distance_beyond_the_horizon() {
        let earth = SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, lands()[1]);
        let f = Frequency::new::<gigahertz>(1.0);
        let horizon = d_los(30.0, 10.0);
        let mut previous = loss(earth, f, horizon, 30.0, 10.0).unwrap();
        for i in 1..=100 {
            let d = horizon * (1.0 + f64::from(i) * 0.04);
            let next = loss(earth, f, d, 30.0, 10.0).unwrap();
            assert!(next > previous, "{d} m: {next} ≤ {previous} dB");
            previous = next;
        }
    }

    /// In the interpolation zone K and β are recomputed at the modified
    /// radius a_em. Vertical polarisation over sea at 30 MHz, 20 km, 20 m
    /// antennas: recomputing gives 4.4505 dB, where holding K at a_e would
    /// give 12.6 dB. The 4.4505 dB comes from a second, unpublished
    /// implementation of the SI equations, used to check this one: this
    /// crate's own number, not an ITU figure.
    ///
    /// **Why:** § 3.2 says to use a_em "in place of" a_e in § 3.1.1, and K
    /// depends on the radius. This pins the reading that recomputes K, and
    /// catches K or β held at a_e. (ITU-R P.1812-8 § 4.3.2–4.3.3 makes the
    /// same reading explicit in its own version of the method; it is named
    /// only as a pointer, and nothing is taken from it.) β is about 0.67 at
    /// a_em here (0.80 at a_e), and both height-gain terms sit on their
    /// floor, so the value pins K, β and the floor at a_em.
    #[test]
    fn k_is_recomputed_at_the_modified_radius() {
        let earth = SphericalEarth::vertical(FALLBACK_EFFECTIVE_RADIUS, sea());
        let f = Frequency::new::<megahertz>(30.0);
        let l = loss(earth, f, 20_000.0, 20.0, 20.0).unwrap();
        assert!((l - 4.4505).abs() < 0.001, "{l} dB");
    }

    /// Beyond the horizon, vertical polarisation over sea at 100 MHz, 80 km,
    /// 30 m and 10 m antennas: 47.065 dB, from the same second implementation
    /// (this crate's own number, not an ITU figure).
    ///
    /// **Why:** the structural tests pin shapes, joints and symmetries; this
    /// pins an absolute first-term value where X ≥ 1.6 (eq. 17a), β is 0.96,
    /// B = βY enters eq. 18a, and one height-gain term is on its floor.
    #[test]
    fn beyond_horizon_value() {
        let earth = SphericalEarth::vertical(FALLBACK_EFFECTIVE_RADIUS, sea());
        let f = Frequency::new::<megahertz>(100.0);
        let l = loss(earth, f, 80_000.0, 30.0, 10.0).unwrap();
        assert!((l - 47.065).abs() < 0.001, "{l} dB");
    }

    /// Beyond the horizon with both height-gain terms on eq. 18 (B = 4.69 and
    /// 2.35): horizontal polarisation over medium land (ε 15, σ 1e-3) at
    /// 1 GHz, 100 km, 100 m and 50 m antennas, 40.512 dB, from the same second
    /// implementation (this crate's own number, not an ITU figure).
    ///
    /// **Why:** the other absolute values have B ≤ 2, so eq. 18's constants
    /// (17.6, 1.1, 5, 8) are otherwise held only by continuity at B = 2.
    #[test]
    fn beyond_horizon_value_with_high_antennas() {
        let earth = SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, lands()[1]);
        let f = Frequency::new::<gigahertz>(1.0);
        let l = loss(earth, f, 100_000.0, 100.0, 50.0).unwrap();
        assert!((l - 40.512).abs() < 0.001, "{l} dB");
    }

    /// Only K at the caller's effective radius is checked against 1. On a
    /// 1 km sea path at 100 MHz, vertical polarisation, antennas 30 m and 5 m
    /// high, K is 0.115 at 8 500 km, but the a_em of eq. 24 is only 8.4 km,
    /// and K there is 1.155. The path still gets its loss, 0.130 dB.
    ///
    /// **Why:** catches the K check moved to a_em, or repeated there. Eq. 24
    /// picks a_em only so that the path sits exactly on the radio horizon,
    /// and § 3.1.1.1 expects K above 1 only below 10 MHz over sea (200 kHz
    /// over land), so a 100 MHz sea path must not come back as `None`.
    #[test]
    fn k_guard_uses_the_callers_radius() {
        let earth = SphericalEarth::vertical(FALLBACK_EFFECTIVE_RADIUS, sea());
        let f = Frequency::new::<megahertz>(100.0);
        let a_em = 0.5 * (1_000.0 / (30.0_f64.sqrt() + 5.0_f64.sqrt())).powi(2);
        assert!(surface_admittance(wavelength(f), a_em, sea(), HvPolarisation::Vertical) > 1.0);
        let l = loss(earth, f, 1_000.0, 30.0, 5.0).unwrap();
        assert!((0.0..1.0).contains(&l), "{l} dB");
    }

    /// The guard sits at K = 1: over ground with ε = 80 and σ = 8.15 S/m, K is
    /// 0.9988 at 10 MHz and a clear path gets its 0 dB; with σ = 8.19 S/m, K
    /// is 1.0012 and the same path gets `None`.
    ///
    /// **Why:** the ε = 1, σ = 0 case below has K = ∞, which any threshold
    /// catches. This pins the threshold to within about 0.1 %; whether it is
    /// strict at exactly K = 1 cannot be told apart in `f64` inputs.
    #[test]
    fn k_guard_is_at_one() {
        let f = Frequency::new::<megahertz>(10.0);
        let v = HvPolarisation::Vertical;
        let below = GroundConstants::new(80.0, 8.15).unwrap();
        let above = GroundConstants::new(80.0, 8.19).unwrap();
        assert!((0.998..1.0).contains(&k(f, below, v)));
        assert!((1.0..1.002).contains(&k(f, above, v)));
        let at = |g| {
            loss(
                SphericalEarth::vertical(FALLBACK_EFFECTIVE_RADIUS, g),
                f,
                500.0,
                50.0,
                50.0,
            )
        };
        assert_eq!(at(below), Some(0.0));
        assert_eq!(at(above), None);
    }

    /// The first term is evaluated at the caller's radius beyond the horizon,
    /// at the modified radius a_em inside it, and not at all on a clear path.
    /// a_em is the radius that puts the path exactly on the radio horizon:
    /// √(2·a_em)·(√h₁ + √h₂) = d (eq. 24 with eq. 21).
    ///
    /// **Why:** evaluating at a_e inside the horizon would still be continuous
    /// at the horizon and give a plausible loss; this pins the radius
    /// directly, by recording what the core asks for.
    #[test]
    fn first_term_is_evaluated_at_the_right_radius() {
        let radii = |d: f64, h1: f64, h2: f64| {
            let asked = std::cell::RefCell::new(Vec::new());
            let lambda = wavelength(Frequency::new::<megahertz>(300.0));
            smooth_earth_loss(d, h1, h2, A_E_M, lambda, |a| {
                asked.borrow_mut().push(a);
                10.0
            });
            asked.into_inner()
        };
        assert_eq!(radii(1.5 * d_los(40.0, 10.0), 40.0, 10.0), vec![A_E_M]);

        let d = 0.9 * d_los(40.0, 10.0);
        let asked = radii(d, 40.0, 10.0);
        assert_eq!(asked.len(), 1);
        let horizon = (2.0 * asked[0]).sqrt() * (40.0_f64.sqrt() + 10.0_f64.sqrt());
        assert_relative_eq!(horizon, d, max_relative = 1e-12);

        assert!(radii(5_000.0, 50.0, 50.0).is_empty());
    }

    /// Inside the horizon the loss falls to zero continuously where the
    /// clearance reaches h_req: just short of that distance the path is
    /// clear (0 dB), just past it the interpolated loss is within 0.01 dB of
    /// zero.
    ///
    /// **Why:** the factor (1 − h/h_req) of eq. 25 is what makes the
    /// interpolation meet the clear-path zero. Without it the loss would jump
    /// from 0 to the full first-term value at that distance.
    #[test]
    fn loss_reaches_zero_continuously_at_the_required_clearance() {
        let earth = SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, lands()[1]);
        let f = Frequency::new::<megahertz>(300.0);
        let (h1, h2) = (40.0, 10.0);
        let margin = |d: f64| {
            let (d1, d2, clearance) = closest_approach(d, h1, h2, A_E_M);
            clearance - required_clearance_m(d1, d2, d, wavelength(f))
        };
        // The margin falls from positive (short path) to negative (horizon).
        let (mut clear, mut obstructed) = (1_000.0, d_los(h1, h2) * 0.999);
        assert!(margin(clear) > 0.0 && margin(obstructed) < 0.0);
        for _ in 0..200 {
            let mid = 0.5 * (clear + obstructed);
            if margin(mid) > 0.0 {
                clear = mid
            } else {
                obstructed = mid
            }
        }
        assert_eq!(loss(earth, f, clear, h1, h2), Some(0.0));
        let just_past = loss(earth, f, obstructed, h1, h2).unwrap();
        assert!(
            (0.0..0.01).contains(&just_past),
            "{just_past} dB just past h_req"
        );
    }

    /// One antenna on the ground (0 m) and the other 10 m up, at 100 MHz over
    /// land, every 500 m out to 13 km (just inside the 13.04 km horizon):
    /// every distance gets a loss, the same from either end, and within
    /// 0.01 dB of the loss with that antenna 1 nm up (the difference shrinks
    /// like the square root of that height).
    ///
    /// **Why:** with a zero height eq. 22c puts the reflection point at the
    /// antenna only through cancellation, and eq. 25 becomes 0/0. Rounding
    /// then turned about three distances in four into `None`, and which ones
    /// depended on the order of the two heights. This pins the limit taken
    /// instead: the reflection point at the antenna, h/h_req = 0.
    #[test]
    fn antenna_on_the_ground_inside_the_horizon() {
        let f = Frequency::new::<megahertz>(100.0);
        for earth in [
            SphericalEarth::vertical(FALLBACK_EFFECTIVE_RADIUS, lands()[1]),
            SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, lands()[1]),
        ] {
            assert!(d_los(0.0, 10.0) > 13_000.0);
            for i in 1..=26 {
                let d = f64::from(i) * 500.0;
                let ground_first = loss(earth, f, d, 0.0, 10.0).unwrap();
                let ground_last = loss(earth, f, d, 10.0, 0.0).unwrap();
                let raised = loss(earth, f, d, 1e-9, 10.0).unwrap();
                assert!((ground_first - ground_last).abs() < 1e-9, "{d} m");
                assert!(
                    (ground_first - raised).abs() < 0.01,
                    "{d} m: {ground_first} vs {raised} dB"
                );
            }
        }
    }

    /// As one antenna's height falls from 1 µm to 1e-300 m (antennas 300 m
    /// and that height, 100 m apart, 10 GHz), the loss rises steadily to the
    /// value at exactly 0 m, 30.2163 dB, and is within 1e-9 dB of it from
    /// 1e-30 m down. The approach goes like the square root of the height:
    /// 1e-3 dB short at 1e-12 m.
    ///
    /// **Why:** when one antenna is by far the lower, eq. 22c leaves the short
    /// segment with few correct digits, and the loss is steep in that
    /// segment. Without the polish, every height below about 1e-15 m got the
    /// same loss 0.004 dB short of the limit, a step at 0 that also made the
    /// general-path method depend on the direction of the path.
    #[test]
    fn loss_is_continuous_as_a_height_goes_to_zero() {
        let earth = SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, lands()[1]);
        let f = Frequency::new::<gigahertz>(10.0);
        let at = |h2_m: f64| loss(earth, f, 100.0, 300.0, h2_m).unwrap();
        let limit = at(0.0);
        assert_abs_diff_eq!(limit, 30.2163, epsilon = 1e-4);
        let mut previous = at(1e-6);
        for h2_m in [1e-9, 1e-12, 1e-15, 1e-30, 1e-100, 1e-300] {
            let here = at(h2_m);
            assert!(here >= previous && here <= limit, "{h2_m} m: {here} dB");
            previous = here;
        }
        assert_abs_diff_eq!(at(1e-30), limit, epsilon = 1e-9);
        assert_abs_diff_eq!(at(1e-300), limit, epsilon = 1e-9);
        assert_abs_diff_eq!(limit - at(1e-12), 1e-3, epsilon = 2e-4);
    }

    /// Inside the horizon a negative first-term loss A_h makes the loss 0 dB,
    /// as § 3.2 prescribes, but a first term that overflowed to −∞ stays
    /// non-finite.
    ///
    /// **Why:** `a_h < 0` alone would also send −∞ to 0 dB, and the public
    /// methods would then report a plausible loss where the arithmetic
    /// failed; their final check only sees what the core lets through.
    #[test]
    fn an_overflowed_first_term_stays_non_finite() {
        let lambda = wavelength(Frequency::new::<megahertz>(300.0));
        let d = 0.9 * d_los(40.0, 10.0);
        let with = |a_h: f64| smooth_earth_loss(d, 40.0, 10.0, A_E_M, lambda, |_| a_h).loss_db;
        assert_eq!(with(-5.0), 0.0);
        assert!(!with(f64::NEG_INFINITY).is_finite());
    }

    /// K > 1 at the effective radius gives `None`, even on a path that clears
    /// the Earth; ε = 1 with σ = 0 (K = ∞) does too.
    ///
    /// **Why:** pins the guard and its order: it runs before the clear-path
    /// shortcut, so an Earth outside the method never reports "0 dB".
    #[test]
    fn k_above_one_gives_none() {
        let vacuum = GroundConstants::new(1.0, 0.0).unwrap();
        let earth = SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, vacuum);
        let f = Frequency::new::<gigahertz>(1.0);
        assert_eq!(loss(earth, f, 5_000.0, 50.0, 50.0), None);
        assert_eq!(loss(earth, f, 100_000.0, 10.0, 10.0), None);
    }

    /// Vertical polarisation over sea at 10 MHz with 10 m antennas: beyond
    /// the horizon (30 km; d_los ≈ 26 km) the first term gives a field above
    /// free space, and the result is `None`; inside it (20 km) the negative
    /// intermediate loss becomes 0 dB, as § 3.2 prescribes.
    ///
    /// **Why:** pins both halves of the negative-loss rule: `None` beyond
    /// the horizon, where the method is invalid, and zero inside it.
    #[test]
    fn negative_loss_is_none_beyond_and_zero_inside_the_horizon() {
        let earth = SphericalEarth::vertical(FALLBACK_EFFECTIVE_RADIUS, sea());
        let f = Frequency::new::<megahertz>(10.0);
        assert!(d_los(10.0, 10.0) < 30_000.0);
        assert_eq!(loss(earth, f, 30_000.0, 10.0, 10.0), None);
        assert_eq!(loss(earth, f, 20_000.0, 10.0, 10.0), Some(0.0));
        // Horizontal polarisation over the same path is an ordinary loss.
        let h = SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, sea());
        assert!(loss(h, f, 30_000.0, 10.0, 10.0).unwrap() > 0.0);
    }

    /// 10 MHz is accepted; anything below is `None`.
    ///
    /// **Why:** pins § 3's lower limit and that it is inclusive.
    #[test]
    fn range_starts_at_10_mhz() {
        let earth = SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, lands()[1]);
        let at = |f_hz| loss(earth, Frequency::new::<hertz>(f_hz), 50_000.0, 10.0, 10.0);
        assert!(at(10e6).is_some());
        assert_eq!(at(9.99e6), None);
    }

    /// A distance ≤ 0, a negative height, and non-finite inputs give `None`;
    /// antennas on the ground (0 m) are accepted.
    ///
    /// **Why:** eqs. 21 and 24 take square roots of the heights and eq. 22
    /// divides by d; out-of-range inputs would come back as NaN.
    #[test]
    fn rejects_bad_geometry() {
        let earth = SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, lands()[1]);
        let f = Frequency::new::<megahertz>(100.0);
        assert_eq!(loss(earth, f, 0.0, 10.0, 10.0), None);
        assert_eq!(loss(earth, f, -1.0, 10.0, 10.0), None);
        assert_eq!(loss(earth, f, 10_000.0, -0.1, 10.0), None);
        assert_eq!(loss(earth, f, 10_000.0, 10.0, f64::NAN), None);
        assert_eq!(loss(earth, f, f64::INFINITY, 10.0, 10.0), None);
        assert_eq!(
            loss(earth, Frequency::new::<hertz>(f64::NAN), 1e4, 10.0, 10.0),
            None
        );
        assert!(loss(earth, f, 10_000.0, 0.0, 0.0).is_some());
    }

    /// The constructors fix the polarisation, and the getter reports it as
    /// the crate's `Polarisation`.
    ///
    /// **Why:** callers pass this Earth's polarisation on to the link budget's
    /// polarisation mismatch; `horizontal` must not come back as `Vertical`.
    #[test]
    fn constructors_fix_the_polarisation() {
        let g = lands()[0];
        let r = FALLBACK_EFFECTIVE_RADIUS;
        assert_eq!(
            SphericalEarth::horizontal(r, g).polarisation(),
            Polarisation::Horizontal
        );
        assert_eq!(
            SphericalEarth::vertical(r, g).polarisation(),
            Polarisation::Vertical
        );
        assert_eq!(SphericalEarth::vertical(r, g).radius(), r);
        assert_eq!(SphericalEarth::vertical(r, g).ground(), g);
    }
}
