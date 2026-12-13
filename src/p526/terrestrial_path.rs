//! ITU-R P.526-16 § 4.5: diffraction over a general terrestrial path.
//!
//! § 4.5.1 is the Bullington construction with a tapered correction. § 4.5.2
//! runs it twice, over the actual terrain and over a smooth surface fitted to
//! it, and adds whatever the smooth-Earth loss of § 3.2 for that surface
//! exceeds the second run by (eq. 66). The core functions here never return
//! `None`; the public methods on [`SphericalEarth`] hold every guard.
//!
//! § 4.5.1 prints distances in km, heights in m and slopes in m/km. This
//! module keeps every length in metres. The metre forms are the same
//! equations, not approximations of them:
//!
//! - 500·C_e·dᵢ(d − dᵢ), with C_e = 1/a_e in km⁻¹, is dᵢ(d − dᵢ)/(2a_e);
//! - 0.002·d/(λ·dᵢ(d − dᵢ)) is 2d/(λ·dᵢ(d − dᵢ));
//! - the 0.02·d of eq. 57 takes d in km.

use super::j31_db;
use super::smooth_earth::SphericalEarth;
use crate::earth::HeightSamples;
use crate::units::{Decibel, Frequency};

/// The loss and intermediate values of the general-path method, ITU-R
/// P.526-16 § 4.5.2, from [`SphericalEarth::general_path_breakdown`].
///
/// All losses are in excess of free space.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct GeneralPathBreakdown {
    /// L, eq. 66: L_ba + max(L_sph − L_bs, 0). The value
    /// [`SphericalEarth::general_path_loss`] returns. Never negative.
    pub loss: Decibel,
    /// L_ba: the Bullington loss (eq. 57) over the actual terrain.
    pub bullington_loss: Decibel,
    /// L_bs: the Bullington loss (eq. 57) over the smooth surface, with every
    /// height set to zero and the antennas at their effective heights.
    ///
    /// It depends on where the path is sampled: the Earth's bulge enters
    /// only at the samples, so sparse samples read it low.
    pub smooth_bullington_loss: Decibel,
    /// L_sph: the smooth-Earth loss of § 3.2 for the effective heights, as
    /// that procedure gives it. § 4.5.2 asks for "A as given by equation
    /// (25)"; beyond the horizon, where § 3.2 does not reach eq. 25, that is
    /// the first-term loss itself.
    ///
    /// Beyond the smooth surface's radio horizon it can be negative, a field
    /// above free space, where [`SphericalEarth::smooth_path_loss`] returns
    /// `None`. Eq. 66 then takes nothing from it, because L_bs is never
    /// negative.
    pub spherical_earth_loss: Decibel,
    /// ν of the Bullington point over the actual terrain: ν_max of eq. 51 on
    /// a line-of-sight path, ν_b of eq. 55 on a trans-horizon one.
    pub nu: f64,
    /// Whether the terrain leaves the line between the two antennas clear:
    /// Case 1 of § 4.5.1 (S_tim < S_tr, eqs. 49 and 50). `false` is Case 2,
    /// a trans-horizon path.
    pub line_of_sight: bool,
    /// h′_ts, eq. 64a: the first antenna's height above the smooth surface
    /// fitted to the terrain (m). Never less than its height above the
    /// ground.
    pub first_effective_height_m: f64,
    /// h′_rs, eq. 64b: the same for the last antenna (m).
    pub last_effective_height_m: f64,
}

impl GeneralPathBreakdown {
    fn is_finite(&self) -> bool {
        [
            self.loss.value(),
            self.bullington_loss.value(),
            self.smooth_bullington_loss.value(),
            self.spherical_earth_loss.value(),
            self.nu,
            self.first_effective_height_m,
            self.last_effective_height_m,
        ]
        .iter()
        .all(|x| x.is_finite())
    }
}

impl SphericalEarth {
    /// Diffraction loss in excess of free space over a path given by terrain
    /// height samples, ITU-R P.526-16 § 4.5, for line-of-sight and
    /// trans-horizon paths over rough or smooth terrain.
    ///
    /// - `samples`: terrain heights above sea level along the path, from the
    ///   ground under the first antenna to the ground under the last. § 4.5
    ///   suggests adding a representative clutter height to the samples in
    ///   wooded or built-up areas, but not to the two end samples, and with
    ///   care near the ends, where added clutter can steepen the horizon an
    ///   antenna sees. For an antenna below the clutter, it suggests raising
    ///   it to the clutter height for this method and correcting for the
    ///   difference separately.
    /// - `first_antenna_height_m`, `last_antenna_height_m`: the antennas'
    ///   heights above the ground at the first and last sample (m), ≥ 0.
    ///
    /// This is the `loss` of
    /// [`general_path_breakdown`](Self::general_path_breakdown), which lists
    /// when the result is `None` and returns the intermediate values too.
    ///
    /// ```
    /// use itu_rf::earth::{GroundConstants, HeightSamples};
    /// use itu_rf::p526::{FALLBACK_EFFECTIVE_RADIUS, SphericalEarth};
    /// use itu_rf::units::{Frequency, megahertz};
    ///
    /// // A 20 km path over a ridge, sampled every 2 km (m above sea level).
    /// let samples = HeightSamples::new(
    ///     (0..=10).map(|i| f64::from(i) * 2_000.0).collect(),
    ///     vec![80.0, 95.0, 120.0, 180.0, 240.0, 210.0, 150.0, 110.0, 90.0, 70.0, 60.0],
    /// )
    /// .unwrap();
    /// let earth = SphericalEarth::horizontal(
    ///     FALLBACK_EFFECTIVE_RADIUS,
    ///     GroundConstants::new(15.0, 0.005).unwrap(),
    /// );
    /// // Antennas 30 m and 10 m above the ground at the two ends.
    /// match earth.general_path_loss(Frequency::new::<megahertz>(600.0), &samples, 30.0, 10.0) {
    ///     Some(loss) => assert!(loss.value() > 10.0), // the ridge blocks the path
    ///     None => unreachable!("600 MHz over ordinary ground is inside § 4.5's range"),
    /// }
    /// ```
    pub fn general_path_loss(
        &self,
        frequency: Frequency,
        samples: &HeightSamples,
        first_antenna_height_m: f64,
        last_antenna_height_m: f64,
    ) -> Option<Decibel> {
        self.general_path_breakdown(
            frequency,
            samples,
            first_antenna_height_m,
            last_antenna_height_m,
        )
        .map(|breakdown| breakdown.loss)
    }

    /// The general-path method of ITU-R P.526-16 § 4.5, with its
    /// intermediate values. The arguments are those of
    /// [`general_path_loss`](Self::general_path_loss).
    ///
    /// Returns `None`:
    /// - below 10 MHz or for a frequency that is not finite, and when the
    ///   normalised surface admittance K exceeds 1 at the effective radius,
    ///   as for [`smooth_path_loss`](Self::smooth_path_loss): § 4.5.2 uses the
    ///   smooth-Earth method of § 3.2;
    /// - for an antenna height that is negative or not finite;
    /// - when a result is not finite (finite but extreme inputs can
    ///   overflow).
    ///
    /// § 4 says its methods apply mainly above 30 MHz. That is not checked:
    /// 10 MHz is the limit of § 3, which § 4.5.2 inherits through § 3.2.
    ///
    /// Unlike `smooth_path_loss`, a negative smooth-Earth loss beyond the
    /// horizon is not `None` here; see
    /// [`GeneralPathBreakdown::spherical_earth_loss`].
    pub fn general_path_breakdown(
        &self,
        frequency: Frequency,
        samples: &HeightSamples,
        first_antenna_height_m: f64,
        last_antenna_height_m: f64,
    ) -> Option<GeneralPathBreakdown> {
        let wavelength_m = self.applicable_wavelength_m(frequency)?;
        let non_negative = |x: f64| x.is_finite() && x >= 0.0;
        if !(non_negative(first_antenna_height_m) && non_negative(last_antenna_height_m)) {
            return None;
        }
        let d_m = samples.path_length_m();
        let breakdown = general_path(
            samples.distances_m(),
            samples.heights_m(),
            first_antenna_height_m,
            last_antenna_height_m,
            wavelength_m,
            self.radius().radius_m(),
            |h1_m, h2_m| self.smooth_loss(wavelength_m, d_m, h1_m, h2_m).loss_db,
        );
        breakdown.is_finite().then_some(breakdown)
    }
}

/// The largest value, or NaN if any value is NaN. `f64::max` would skip a
/// NaN, and an overflow must reach the final finiteness check instead.
fn max_of(values: impl Iterator<Item = f64>) -> f64 {
    values.fold(f64::NEG_INFINITY, |max, x| {
        if x > max || x.is_nan() { x } else { max }
    })
}

/// J(ν) as ITU-R P.526-16 § 4.5.1 uses it: eq. 31 for ν > −0.78, and zero at
/// and below −0.78 (the text below eq. 52, which prints ν_b there for Case 1's
/// ν_max). A NaN stays NaN.
pub(crate) fn bullington_j_db(nu: f64) -> f64 {
    if nu <= -0.78 { 0.0 } else { j31_db(nu) }
}

/// ITU-R P.526-16 § 4.5.1 eq. 57: the Bullington loss L_b from the knife-edge
/// loss L_uc, over a path of length `d_m` (m).
pub(crate) fn tapered_loss_db(uncorrected_db: f64, d_m: f64) -> f64 {
    uncorrected_db + (1.0 - (-uncorrected_db / 6.0).exp()) * (10.0 + 0.02 * d_m / 1_000.0)
}

/// One pass of the Bullington construction, § 4.5.1.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Bullington {
    /// L_uc, eqs. 52 and 56 (dB).
    pub(crate) uncorrected_db: f64,
    /// L_b, eq. 57 (dB).
    pub(crate) loss_db: f64,
    /// ν_max (eq. 51) or ν_b (eq. 55).
    pub(crate) nu: f64,
    /// Case 1: S_tim < S_tr.
    pub(crate) line_of_sight: bool,
}

/// ITU-R P.526-16 § 4.5.1 (eqs. 49–57), in metres. `height_m(i)` is sample
/// i's height above sea level; `hts_m` and `hrs_m` are the antennas' heights
/// above sea level.
///
/// The caller has checked the distances: at least 3, the first 0, strictly
/// increasing both as given and measured from the far end.
pub(crate) fn bullington(
    distances_m: &[f64],
    height_m: impl Fn(usize) -> f64,
    hts_m: f64,
    hrs_m: f64,
    wavelength_m: f64,
    radius_m: f64,
) -> Bullington {
    let n = distances_m.len();
    let d = distances_m[n - 1];
    // hᵢ + 500·C_e·dᵢ(d − dᵢ): the sample raised by the Earth's bulge.
    let raised = |i: usize| {
        let di = distances_m[i];
        height_m(i) + di * (d - di) / (2.0 * radius_m)
    };
    let s_tim = max_of((1..n - 1).map(|i| (raised(i) - hts_m) / distances_m[i])); // eq. 49
    let s_tr = (hrs_m - hts_m) / d; // eq. 50

    let (nu, line_of_sight) = if s_tim < s_tr {
        let nu_max = max_of((1..n - 1).map(|i| {
            let di = distances_m[i];
            let above_line = raised(i) - (hts_m * (d - di) + hrs_m * di) / d;
            above_line * (2.0 * d / (wavelength_m * di * (d - di))).sqrt()
        })); // eq. 51
        (nu_max, true)
    } else {
        let s_rim = max_of((1..n - 1).map(|i| (raised(i) - hrs_m) / (d - distances_m[i]))); // eq. 53
        // Seen from each end, the line to the Bullington point is steeper
        // than the line between the antennas by the slope differences α_t
        // and α_r. Eq. 54 is then d_b = d·α_r/(α_t + α_r), and substituting
        // it into eq. 55 gives exactly ν_b = √(2d·α_t·α_r/λ): the form of
        // eq. 29, with slopes for its angles. Eq. 54 is 0/0 at exact grazing
        // (S_tim = S_tr), and rounding near it can put d_b off the path; this
        // form stays finite, with ν_b → 0.
        let alpha_t = s_tim - s_tr;
        // α_r ≥ 0 whenever α_t ≥ 0; only rounding at grazing makes it
        // negative. Written so that a NaN stays NaN.
        let alpha_r = s_rim + s_tr;
        let alpha_r = if alpha_r < 0.0 { 0.0 } else { alpha_r };
        ((2.0 * d * alpha_t * alpha_r / wavelength_m).sqrt(), false)
    };
    let uncorrected_db = bullington_j_db(nu); // eqs. 52 and 56
    Bullington {
        uncorrected_db,
        loss_db: tapered_loss_db(uncorrected_db, d),
        nu,
        line_of_sight,
    }
}

/// Heights above sea level of the smooth surface fitted to the terrain, at
/// the path's two ends: h_st and h_sr, ITU-R P.526-16 § 4.5.2 eqs. 58–63 (m).
pub(crate) fn smooth_surface_ends(
    distances_m: &[f64],
    heights_m: &[f64],
    hts_m: f64,
    hrs_m: f64,
) -> (f64, f64) {
    let n = distances_m.len();
    let d = distances_m[n - 1];
    let (h_first, h_last) = (heights_m[0], heights_m[n - 1]);
    // Eqs. 58–60 fit a straight line, and reproduce one exactly. So they are
    // applied to the heights less the chord between the two end samples, and
    // the chord is added back: the same fit, but the sums see only the
    // relief. A plateau or a lake at any altitude then fits exactly, where
    // sums of the raw heights would leave a rounding residue that an antenna
    // 0 m above it would take for its height.
    let relief = |i: usize| {
        if i == 0 || i == n - 1 {
            0.0
        } else {
            heights_m[i] - (h_first + (h_last - h_first) * (distances_m[i] / d))
        }
    };
    let (mut v1, mut v2) = (0.0, 0.0);
    for i in 1..n {
        let (d_prev, d_i) = (distances_m[i - 1], distances_m[i]);
        let (h_prev, h_i) = (relief(i - 1), relief(i));
        v1 += (d_i - d_prev) * (h_i + h_prev); // eq. 58
        v2 += (d_i - d_prev) * (h_i * (2.0 * d_i + d_prev) + h_prev * (d_i + 2.0 * d_prev)); // eq. 59
    }
    let hstip = h_first + (2.0 * v1 * d - v2) / (d * d); // eq. 60a
    let hsrip = h_last + (v2 - v1 * d) / (d * d); // eq. 60b

    // Eq. 61d: height above the straight line between the antennas, on a flat
    // Earth. Eqs. 61b–c divide it by the distances to form the horizon angles;
    // eq. 62 uses only their ratio, so they stay slopes here.
    let above_line = |i: usize| {
        let di = distances_m[i];
        heights_m[i] - (hts_m * (d - di) + hrs_m * di) / d
    };
    let hobs = max_of((1..n - 1).map(above_line)); // eq. 61a
    let (hstp, hsrp) = if hobs <= 0.0 {
        (hstip, hsrip) // eqs. 62a–b
    } else {
        let alpha_obt = max_of((1..n - 1).map(|i| above_line(i) / distances_m[i])); // eq. 61b
        let alpha_obr = max_of((1..n - 1).map(|i| above_line(i) / (d - distances_m[i]))); // eq. 61c
        let gt = alpha_obt / (alpha_obt + alpha_obr); // eq. 62e
        let gr = alpha_obr / (alpha_obt + alpha_obr); // eq. 62f
        (hstip - hobs * gt, hsrip - hobs * gr) // eqs. 62c–d
    };
    // An infinite provisional height means the sums overflowed. Eq. 63 would
    // clamp +∞ to the ground and pass it on as a plausible surface.
    let overflowed = |x: f64| if x.is_finite() { x } else { f64::NAN };
    let (hstp, hsrp) = (overflowed(hstp), overflowed(hsrp));
    let hst = if hstp > h_first { h_first } else { hstp }; // eqs. 63a–b
    let hsr = if hsrp > h_last { h_last } else { hsrp }; // eqs. 63c–d
    (hst, hsr)
}

/// ITU-R P.526-16 § 4.5.2 (eqs. 58–66), in metres, over one terrain
/// profile. The antenna heights are above the ground at the first and last
/// sample; `spherical_loss_db(h1_m, h2_m)` is the § 3.2 loss for antennas at
/// those heights above the smooth surface.
///
/// The caller has checked the inputs: valid samples, antenna heights ≥ 0.
pub(crate) fn general_path(
    distances_m: &[f64],
    heights_m: &[f64],
    first_antenna_m: f64,
    last_antenna_m: f64,
    wavelength_m: f64,
    radius_m: f64,
    spherical_loss_db: impl Fn(f64, f64) -> f64,
) -> GeneralPathBreakdown {
    let (h_first, h_last) = (heights_m[0], heights_m[heights_m.len() - 1]);
    let (hts_m, hrs_m) = (h_first + first_antenna_m, h_last + last_antenna_m);
    let actual = bullington(
        distances_m,
        |i| heights_m[i],
        hts_m,
        hrs_m,
        wavelength_m,
        radius_m,
    );
    let (hst, hsr) = smooth_surface_ends(distances_m, heights_m, hts_m, hrs_m);
    // Eqs. 64a–b, h′ = h_ts − h_st, grouped as (h₁ − h_st) + the antenna's
    // height above the ground. Eq. 63 keeps h_st ≤ h₁, so this is never below
    // the antenna height, not even by rounding, and equals it exactly where
    // eq. 63 puts the surface on the ground.
    let h1_m = (h_first - hst) + first_antenna_m;
    let h2_m = (h_last - hsr) + last_antenna_m;
    let smooth = bullington(distances_m, |_| 0.0, h1_m, h2_m, wavelength_m, radius_m);
    let spherical_db = spherical_loss_db(h1_m, h2_m); // eqs. 65a–b
    // Eq. 66, written so that a NaN stays NaN.
    let excess_db = spherical_db - smooth.loss_db;
    let loss_db = actual.loss_db + if excess_db < 0.0 { 0.0 } else { excess_db };
    GeneralPathBreakdown {
        loss: Decibel(loss_db),
        bullington_loss: Decibel(actual.loss_db),
        smooth_bullington_loss: Decibel(smooth.loss_db),
        spherical_earth_loss: Decibel(spherical_db),
        nu: actual.nu,
        line_of_sight: actual.line_of_sight,
        first_effective_height_m: h1_m,
        last_effective_height_m: h2_m,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::earth::{EffectiveRadius, GroundConstants};
    use crate::p526::{FALLBACK_EFFECTIVE_RADIUS, diffraction_parameter, fresnel_kirchhoff_loss};
    use crate::units::{SPEED_OF_LIGHT_M_PER_S, gigahertz, hertz, megahertz};
    use approx::{assert_abs_diff_eq, assert_relative_eq};

    const A_E_M: f64 = 8_500_000.0;

    /// Medium land of P.526-16 Fig. 2.
    fn land() -> GroundConstants {
        GroundConstants::new(15.0, 1e-3).unwrap()
    }

    fn sea() -> GroundConstants {
        GroundConstants::new(80.0, 5.0).unwrap()
    }

    fn wavelength(f: Frequency) -> f64 {
        SPEED_OF_LIGHT_M_PER_S / f.get::<hertz>()
    }

    /// `heights` at even spacing over `d_m`.
    fn even(d_m: f64, heights: Vec<f64>) -> HeightSamples {
        let n = heights.len() - 1;
        let distances = (0..=n).map(|i| d_m * i as f64 / n as f64).collect();
        HeightSamples::new(distances, heights).unwrap()
    }

    /// A sea-level smooth profile over `d_m`, sampled every `step_m`.
    fn flat(d_m: f64, step_m: f64) -> HeightSamples {
        even(d_m, vec![0.0; (d_m / step_m).round() as usize + 1])
    }

    fn breakdown(
        earth: SphericalEarth,
        f: Frequency,
        samples: &HeightSamples,
        first_m: f64,
        last_m: f64,
    ) -> GeneralPathBreakdown {
        earth
            .general_path_breakdown(f, samples, first_m, last_m)
            .unwrap()
    }

    /// The four losses of a breakdown, for comparing two of them.
    fn losses(b: &GeneralPathBreakdown) -> [f64; 4] {
        [
            b.loss.value(),
            b.bullington_loss.value(),
            b.smooth_bullington_loss.value(),
            b.spherical_earth_loss.value(),
        ]
    }

    /// Pseudo-random numbers in [0, 1) for the property tests: a 64-bit
    /// linear congruential generator (Knuth's MMIX constants), so every run
    /// sees the same profiles.
    struct Lcg(u64);

    impl Lcg {
        fn next(&mut self) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (self.0 >> 11) as f64 / (1_u64 << 53) as f64
        }

        fn between(&mut self, low: f64, high: f64) -> f64 {
            low + (high - low) * self.next()
        }
    }

    /// A rough profile of 3 to 60 unevenly spaced samples over 2 to 100 km,
    /// with antenna heights of 0 to 100 m.
    fn random_path(rng: &mut Lcg) -> (HeightSamples, f64, f64) {
        let n = 3 + (rng.next() * 58.0) as usize;
        let mut distances = vec![0.0];
        for _ in 1..n {
            let last = distances[distances.len() - 1];
            distances.push(last + rng.between(0.2, 1.8));
        }
        let scale = rng.between(2_000.0, 100_000.0) / distances[n - 1];
        let distances: Vec<f64> = distances.iter().map(|d| d * scale).collect();
        let base = rng.between(-20.0, 800.0);
        let relief = rng.between(0.0, 400.0);
        let heights = (0..n).map(|_| base + relief * rng.next()).collect();
        let samples = HeightSamples::new(distances, heights).unwrap();
        (samples, rng.between(0.0, 100.0), rng.between(0.0, 100.0))
    }

    /// ν_b as § 4.5.1 prints it, through the Bullington point's distance
    /// d_b (eqs. 49, 50, 53, 54, 55), in metres. `NaN` where eq. 54 is 0/0
    /// or puts d_b off the path.
    fn printed_nu_b(
        distances_m: &[f64],
        heights_m: &[f64],
        hts_m: f64,
        hrs_m: f64,
        wavelength_m: f64,
        radius_m: f64,
    ) -> f64 {
        let n = distances_m.len();
        let d = distances_m[n - 1];
        let raised =
            |i: usize| heights_m[i] + distances_m[i] * (d - distances_m[i]) / (2.0 * radius_m);
        let fold = |f: &dyn Fn(usize) -> f64| (1..n - 1).map(f).fold(f64::NEG_INFINITY, f64::max);
        let s_tim = fold(&|i| (raised(i) - hts_m) / distances_m[i]);
        let s_rim = fold(&|i| (raised(i) - hrs_m) / (d - distances_m[i]));
        let d_b = (hrs_m - hts_m + s_rim * d) / (s_tim + s_rim);
        let h_b = hts_m + s_tim * d_b - (hts_m * (d - d_b) + hrs_m * d_b) / d;
        h_b * (2.0 * d / (wavelength_m * d_b * (d - d_b))).sqrt()
    }

    /// At exact grazing, where the top of the terrain touches the line
    /// between the antennas, eq. 54 is 0/0; the Bullington loss is still
    /// J(0) plus the eq. 57 taper, 12.500971 dB over 10 km, and one nanometre
    /// either side gives the same loss to 1e-6 dB, with the case switching.
    /// Through the public method, the breakdown reports the same ν = 0 and
    /// the trans-horizon case.
    ///
    /// a_e = 8 000 km makes the Earth's bulge at mid-path exactly 1.5625 m,
    /// so the grazing is exact: S_tim = S_tr = 0.
    ///
    /// **Why:** eq. 54 as printed gives NaN here, which the eq. 52 rule
    /// would turn into no loss at all (or `None`) on a path where the terrain
    /// just touches the line. This pins the finite limit, ν_b = 0, and its
    /// continuity with Case 1 across the switch. At the caller's 8 000 km
    /// the grazing is exact only if the public method passes that radius on,
    /// and reports ν as it is.
    #[test]
    fn grazing_gives_j_of_zero_plus_the_taper() {
        let a_m = 8_000_000.0;
        let distances = [0.0, 5_000.0, 10_000.0];
        let top = 100.0 - 1.5625;
        let f = Frequency::new::<gigahertz>(1.0);
        let lambda = wavelength(f);
        assert!(printed_nu_b(&distances, &[0.0, top, 0.0], 100.0, 100.0, lambda, a_m).is_nan());

        let at = |top_m: f64| {
            let heights = [0.0, top_m, 0.0];
            bullington(&distances, |i| heights[i], 100.0, 100.0, lambda, a_m)
        };
        let grazing = at(top);
        assert!(!grazing.line_of_sight);
        assert_eq!(grazing.nu, 0.0);
        assert_abs_diff_eq!(grazing.loss_db, 12.500_971, epsilon = 1e-6);
        for (offset_m, line_of_sight) in [(-1e-9, true), (1e-9, false)] {
            let near = at(top + offset_m);
            assert_eq!(near.line_of_sight, line_of_sight);
            assert_abs_diff_eq!(near.loss_db, grazing.loss_db, epsilon = 1e-6);
        }

        let radius = EffectiveRadius::from_kilometres(8_000.0).unwrap();
        let earth = SphericalEarth::horizontal(radius, land());
        let samples = HeightSamples::new(distances.to_vec(), vec![0.0, top, 0.0]).unwrap();
        let b = breakdown(earth, f, &samples, 100.0, 100.0);
        assert!(!b.line_of_sight);
        assert_eq!(b.nu, 0.0);
        assert_eq!(b.bullington_loss.value(), grazing.loss_db);
    }

    /// Terrain within a few tenths of a picometre of the line between the
    /// antennas, at 5 points along 3 paths with level and sloping lines
    /// (a_e = 8 500 km, where the bulge is not exact in binary): every loss is
    /// finite and within 1e-6 dB of the grazing value J(0) plus the taper.
    ///
    /// **Why:** away from exact grazing, rounding in eq. 54 can put d_b off
    /// the path, and eq. 55 then takes the square root of a negative number.
    /// The printed form fails on some of these points (checked below), so
    /// this pins that the form used here does not.
    #[test]
    fn near_grazing_stays_finite_and_continuous() {
        let lambda = wavelength(Frequency::new::<megahertz>(600.0));
        let mut printed_failures = 0;
        for d in [3_000.0, 10_000.0, 47_000.0] {
            let grazing_db = tapered_loss_db(j31_db(0.0), d);
            for (hts, hrs) in [(100.0, 100.0), (30.0, 170.0), (250.0, 12.0)] {
                for fraction in [0.1, 0.33, 0.5, 0.71, 0.9] {
                    let di = d * fraction;
                    let line = (hts * (d - di) + hrs * di) / d;
                    let bulge = di * (d - di) / (2.0 * A_E_M);
                    for k in -8..=8 {
                        let top = line - bulge + f64::from(k) * 1e-13;
                        let (distances, heights) = ([0.0, di, d], [0.0, top, 0.0]);
                        let b = bullington(&distances, |i| heights[i], hts, hrs, lambda, A_E_M);
                        assert_abs_diff_eq!(b.loss_db, grazing_db, epsilon = 1e-6);
                        if !b.line_of_sight
                            && !printed_nu_b(&distances, &heights, hts, hrs, lambda, A_E_M)
                                .is_finite()
                        {
                            printed_failures += 1;
                        }
                    }
                }
            }
        }
        assert!(
            printed_failures > 0,
            "no case exercised the printed form's 0/0"
        );
    }

    /// On trans-horizon paths well away from grazing, ν_b here equals ν_b
    /// through the printed eqs. 54 and 55 to 1e-9, over 300 random profiles.
    ///
    /// **Why:** ν_b is computed in the eq. 29 form, √(2d·α_t·α_r/λ), which
    /// is exact algebra on eqs. 54–55 but does not look like them. A slip in
    /// the rewrite (a factor 2, the sign of S_tr in α_r) would break this.
    #[test]
    fn bullington_point_matches_the_printed_eqs_54_and_55() {
        let mut rng = Lcg(54);
        let lambda = wavelength(Frequency::new::<megahertz>(900.0));
        let mut checked = 0;
        for _ in 0..300 {
            let (samples, h1, h2) = random_path(&mut rng);
            let (distances, heights) = (samples.distances_m(), samples.heights_m());
            let (hts, hrs) = (heights[0] + h1, heights[heights.len() - 1] + h2);
            let b = bullington(distances, |i| heights[i], hts, hrs, lambda, A_E_M);
            if b.line_of_sight || b.nu < 1e-3 {
                continue;
            }
            let printed = printed_nu_b(distances, heights, hts, hrs, lambda, A_E_M);
            assert_relative_eq!(b.nu, printed, max_relative = 1e-9);
            checked += 1;
        }
        assert!(checked > 100, "only {checked} trans-horizon profiles");
    }

    /// With one sample between the antennas, ν (eq. 51 on a line-of-sight
    /// path, eqs. 53–55 on a trans-horizon one) is the knife-edge ν of
    /// eq. 26 for that sample's height above the line, Earth's bulge
    /// included; L_uc is then J(ν) from eq. 31, or 0 from −0.78 down (the
    /// sample 60 m below the line, ν ≈ −1.1).
    ///
    /// The test adds the bulge in the Recommendation's printed units,
    /// 500·C_e·dᵢ(d − dᵢ) with distances in km.
    ///
    /// **Why:** a single obstacle is § 4.1's own case. This pins the
    /// Bullington geometry against eq. 26 on both sides of the case switch,
    /// and the km-to-m conversion of the bulge and of eq. 51's 0.002.
    #[test]
    fn single_obstacle_is_the_knife_edge_of_eq_26() {
        let f = Frequency::new::<megahertz>(450.0);
        let (d, di, hts, hrs) = (40_000.0, 12_000.0, 50.0, 20.0);
        let line = (hts * (d - di) + hrs * di) / d;
        let bulge = 500.0 / (A_E_M / 1_000.0) * (di / 1_000.0) * ((d - di) / 1_000.0);
        for (above_m, line_of_sight) in [
            (30.0, false),
            (2.0, false),
            (-3.0, true),
            (-20.0, true),
            (-60.0, true),
        ] {
            let heights = [0.0, line + above_m - bulge, 0.0];
            let b = bullington(
                &[0.0, di, d],
                |i| heights[i],
                hts,
                hrs,
                wavelength(f),
                A_E_M,
            );
            let nu = diffraction_parameter(f, above_m, di, d - di).unwrap();
            assert_eq!(b.line_of_sight, line_of_sight, "{above_m} m");
            assert_relative_eq!(b.nu, nu, max_relative = 1e-9);
            let j = fresnel_kirchhoff_loss(nu).map_or(0.0, Decibel::value);
            assert_relative_eq!(b.uncorrected_db, j, max_relative = 1e-9);
        }
        assert!(diffraction_parameter(f, -60.0, di, d - di).unwrap() < -0.78);
    }

    /// Eq. 57: no knife-edge loss gives no Bullington loss; L_uc = 6·ln 2
    /// takes half the taper; a large L_uc takes all of it, 10 + 0.02·d with
    /// d in km (11 dB over 50 km).
    ///
    /// **Why:** pins each constant of the taper (6, 10, 0.02) and the
    /// kilometres in 0.02·d: in metres it would add 1 000 dB over 50 km.
    #[test]
    fn taper_of_eq_57() {
        let d = 50_000.0;
        assert_eq!(tapered_loss_db(0.0, d), 0.0);
        let half = 6.0 * 2.0_f64.ln();
        assert_relative_eq!(tapered_loss_db(half, d), half + 5.5, max_relative = 1e-12);
        assert_relative_eq!(tapered_loss_db(400.0, d), 411.0, max_relative = 1e-12);
    }

    /// J(ν) in § 4.5.1 is 0 dB at and below −0.78, where
    /// `fresnel_kirchhoff_loss` returns `None`, and equals it above; a NaN
    /// stays NaN, and so does a NaN among the values `max_of` compares.
    ///
    /// **Why:** the text below eq. 52 defines J as zero there, so a clear
    /// line-of-sight path gets 0 dB rather than no result. A NaN from an
    /// overflow must still reach the final check: `f64::max` and a
    /// `ν > −0.78` test would both turn it into a plausible loss.
    #[test]
    fn j_is_zero_from_minus_0_78_down() {
        assert_eq!(bullington_j_db(-0.78), 0.0);
        assert_eq!(bullington_j_db(-10.0), 0.0);
        for nu in [-0.7799, 0.0, 1.3, 12.0] {
            let j = fresnel_kirchhoff_loss(nu).unwrap().value();
            assert_eq!(bullington_j_db(nu), j);
        }
        assert!(bullington_j_db(f64::NAN).is_nan());
        assert!(max_of([1.0, f64::NAN, 3.0].into_iter()).is_nan());
        assert_eq!(max_of([1.0, 3.0, 2.0].into_iter()), 3.0);
    }

    /// Over a smooth sea-level profile the Bullington losses of the actual
    /// and the smooth path are the same, the effective heights are the
    /// antenna heights, and eq. 66 reduces to L = max(L_sph, L_bs). On these
    /// paths, inside and beyond the horizon, with equal and unequal heights,
    /// L_sph is the larger, and the loss is the same as
    /// [`SphericalEarth::smooth_path_loss`] to 1e-9 dB.
    ///
    /// **Why:** § 4.5 says the combination is built so that "for a
    /// completely smooth path, the result will be the same as the spherical
    /// Earth model". Where L_sph ≥ L_bs that holds only if eq. 66 subtracts
    /// L_bs from L_sph and adds L_ba, and if the fitted surface of a flat
    /// profile is the profile. Where L_bs is the larger it does not hold;
    /// see `smooth_sea_path_can_exceed_the_spherical_earth_result`.
    #[test]
    fn smooth_profile_gives_the_spherical_earth_result() {
        let cases = [
            (Frequency::new::<megahertz>(300.0), true),
            (Frequency::new::<megahertz>(100.0), false),
            (Frequency::new::<gigahertz>(1.0), true),
        ];
        for (f, horizontal) in cases {
            let earth = if horizontal {
                SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, land())
            } else {
                SphericalEarth::vertical(FALLBACK_EFFECTIVE_RADIUS, sea())
            };
            for (d, h1, h2) in [
                (60_000.0, 20.0, 20.0),
                (25_000.0, 20.0, 20.0),
                (30_000.0, 30.0, 10.0),
                (12_000.0, 50.0, 5.0),
                (45_000.0, 30.0, 10.0),
            ] {
                let b = breakdown(earth, f, &flat(d, 100.0), h1, h2);
                assert_eq!(b.bullington_loss, b.smooth_bullington_loss);
                assert_eq!(
                    (b.first_effective_height_m, b.last_effective_height_m),
                    (h1, h2)
                );
                let [loss, _, l_bs, l_sph] = losses(&b);
                assert_abs_diff_eq!(loss, l_sph.max(l_bs), epsilon = 1e-9);
                let smooth = earth.smooth_path_loss(f, d, h1, h2).unwrap().value();
                assert_abs_diff_eq!(loss, smooth, epsilon = 1e-9);
            }
        }
    }

    /// Vertical polarisation over sea at 30 MHz, 12 km of flat sea, 5 m
    /// antennas: § 3.2 gives 0 dB (its A_h is negative), but L_bs is about
    /// 12.2 dB, so the loss is L_bs, not the smooth-Earth result.
    ///
    /// **Why:** on a smooth path eq. 66 is max(L_sph, L_bs), whatever § 4.5
    /// says about matching the spherical-Earth model. This pins that the
    /// crate follows the equation: returning `smooth_path_loss` for a smooth
    /// profile, or dropping L_ba when the terrain is flat, would fail it.
    #[test]
    fn smooth_sea_path_can_exceed_the_spherical_earth_result() {
        let earth = SphericalEarth::vertical(FALLBACK_EFFECTIVE_RADIUS, sea());
        let f = Frequency::new::<megahertz>(30.0);
        let b = breakdown(earth, f, &flat(12_000.0, 100.0), 5.0, 5.0);
        let [loss, l_ba, l_bs, l_sph] = losses(&b);
        assert_eq!(l_sph, 0.0);
        assert_eq!(
            earth.smooth_path_loss(f, 12_000.0, 5.0, 5.0),
            Some(Decibel(0.0))
        );
        assert_eq!((loss, l_ba), (l_bs, l_bs));
        assert_abs_diff_eq!(l_bs, 12.19, epsilon = 0.01);
    }

    /// Seen from the other end — samples reversed, antenna heights swapped —
    /// every loss is the same to 1e-9 dB and the effective heights swap, over
    /// 300 random profiles. The loss is also never below L_ba.
    ///
    /// **Why:** the path is the same from either end. An asymmetry in the
    /// slopes of eqs. 49 and 53, or a fit of eqs. 58–63 that treats the two
    /// ends differently, breaks this on unequal profiles. A swap that is
    /// itself symmetric, such as α_obt and α_obr exchanged in both eqs. 62e
    /// and 62f, keeps it; `ridge_path_values` pins which is which.
    #[test]
    fn reciprocal() {
        let mut rng = Lcg(1);
        let earth = SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, land());
        let f = Frequency::new::<megahertz>(600.0);
        for _ in 0..300 {
            let (samples, h1, h2) = random_path(&mut rng);
            let there = breakdown(earth, f, &samples, h1, h2);
            let back = breakdown(earth, f, &samples.reversed(), h2, h1);
            for (a, b) in losses(&there).into_iter().zip(losses(&back)) {
                assert_abs_diff_eq!(a, b, epsilon = 1e-9);
            }
            assert_abs_diff_eq!(
                there.first_effective_height_m,
                back.last_effective_height_m,
                epsilon = 1e-9
            );
            assert_abs_diff_eq!(
                there.last_effective_height_m,
                back.first_effective_height_m,
                epsilon = 1e-9
            );
            assert_eq!(there.line_of_sight, back.line_of_sight);
            assert!(there.loss.value() >= there.bullington_loss.value());
        }
    }

    /// Tilting the terrain — every height shifted by a + b·dᵢ, with the
    /// antennas still at the same heights above the ground — changes no loss
    /// and no effective height, over 300 random profiles.
    ///
    /// **Why:** every step of § 4.5 works relative to the line between the
    /// antennas or to a straight-line fit, so a tilted datum must drop out.
    /// A mistyped weight in the least-squares sums of eqs. 58–60, or an
    /// absolute height where a relative one belongs, breaks this.
    #[test]
    fn tilting_the_terrain_changes_nothing() {
        let mut rng = Lcg(2);
        let earth = SphericalEarth::vertical(FALLBACK_EFFECTIVE_RADIUS, land());
        let f = Frequency::new::<megahertz>(200.0);
        for _ in 0..300 {
            let (samples, h1, h2) = random_path(&mut rng);
            let (a, slope) = (rng.between(-300.0, 300.0), rng.between(-0.01, 0.01));
            let tilted = HeightSamples::new(
                samples.distances_m().to_vec(),
                samples
                    .distances_m()
                    .iter()
                    .zip(samples.heights_m())
                    .map(|(d, h)| h + a + slope * d)
                    .collect(),
            )
            .unwrap();
            let before = breakdown(earth, f, &samples, h1, h2);
            let after = breakdown(earth, f, &tilted, h1, h2);
            for (x, y) in losses(&before).into_iter().zip(losses(&after)) {
                assert_abs_diff_eq!(x, y, epsilon = 1e-8);
            }
            assert_abs_diff_eq!(
                before.first_effective_height_m,
                after.first_effective_height_m,
                epsilon = 1e-8
            );
            assert_abs_diff_eq!(
                before.last_effective_height_m,
                after.last_effective_height_m,
                epsilon = 1e-8
            );
        }
    }

    /// Raising one terrain sample never lowers L_ba, over 300 random
    /// profiles, each with one interior sample raised by up to 50 m. The
    /// total loss L has no such property; see
    /// `raising_a_sample_can_lower_the_total_loss`.
    ///
    /// **Why:** every slope and ν in eqs. 49–56 takes a maximum over the
    /// samples, and J rises with ν, so a higher obstacle can only cost more.
    /// A sign slip in the slopes of eqs. 49 and 53, or in the height above
    /// the line in eq. 51, breaks this.
    #[test]
    fn raising_a_sample_never_lowers_the_actual_path_loss() {
        let mut rng = Lcg(3);
        let earth = SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, land());
        let f = Frequency::new::<gigahertz>(2.0);
        for _ in 0..300 {
            let (samples, h1, h2) = random_path(&mut rng);
            let n = samples.sample_count();
            let i = 1 + (rng.next() * (n - 2) as f64) as usize;
            let mut heights = samples.heights_m().to_vec();
            heights[i] += rng.between(0.0, 50.0);
            let raised = HeightSamples::new(samples.distances_m().to_vec(), heights).unwrap();
            let before = breakdown(earth, f, &samples, h1, h2).bullington_loss;
            let after = breakdown(earth, f, &raised, h1, h2).bullington_loss;
            assert!(
                after.value() >= before.value() - 1e-12,
                "{before:?} → {after:?}"
            );
        }
    }

    /// Raising the middle sample of a 40 km path (samples every 10 km at 0,
    /// 20, 40, 20 and 0 m; antennas 1 m up; 600 MHz) from 40 m to 60 m
    /// lowers the loss by more than 20 dB, from about 82.7 to 55.8 dB,
    /// while L_ba rises.
    ///
    /// **Why:** eq. 62 lowers the fitted surface at both ends by a share of
    /// h_obs, so a higher obstruction lifts both effective heights, and the
    /// smooth-Earth term falls faster than L_ba grows. That is the method as
    /// printed; a change that made L rise with every sample would not be.
    #[test]
    fn raising_a_sample_can_lower_the_total_loss() {
        let earth = SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, land());
        let f = Frequency::new::<megahertz>(600.0);
        let lower = breakdown(
            earth,
            f,
            &even(40_000.0, vec![0.0, 20.0, 40.0, 20.0, 0.0]),
            1.0,
            1.0,
        );
        let higher = breakdown(
            earth,
            f,
            &even(40_000.0, vec![0.0, 20.0, 60.0, 20.0, 0.0]),
            1.0,
            1.0,
        );
        assert!(higher.bullington_loss.value() > lower.bullington_loss.value());
        assert!(
            higher.loss.value() < lower.loss.value() - 20.0,
            "{lower:?}\n{higher:?}"
        );
    }

    /// The effective heights are never below the antenna heights above the
    /// ground, over 300 random profiles. At an end in a valley, where the
    /// fitted surface passes above the ground, the effective height is
    /// exactly the antenna height; at an end on a hilltop it is more.
    ///
    /// **Why:** eq. 63 keeps the fitted surface at or below the ground at
    /// each end. Without it, a valley end would get an effective height
    /// below its real height, even a negative one, which § 3.2 cannot take.
    #[test]
    fn effective_heights_are_at_least_the_antenna_heights() {
        let mut rng = Lcg(4);
        let earth = SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, land());
        let f = Frequency::new::<megahertz>(600.0);
        for _ in 0..300 {
            let (samples, h1, h2) = random_path(&mut rng);
            let b = breakdown(earth, f, &samples, h1, h2);
            assert!(b.first_effective_height_m >= h1, "{b:?}");
            assert!(b.last_effective_height_m >= h2, "{b:?}");
        }
        // First end in a valley, last end on a hilltop.
        let samples = even(10_000.0, vec![100.0, 180.0, 200.0, 190.0, 210.0]);
        let b = breakdown(earth, f, &samples, 10.0, 10.0);
        assert_eq!(b.first_effective_height_m, 10.0);
        assert!(b.last_effective_height_m > 10.0, "{b:?}");
    }

    /// Over a smooth path 25 km long (antennas 30 m and 10 m, 1 GHz), L_bs
    /// from 3 samples is at least 0.5 dB below L_bs from 1 001; from 1 001
    /// and 10 001 it agrees to 0.001 dB.
    ///
    /// **Why:** § 4.5.2 computes L_bs by running § 4.5.1 over the profile's
    /// own samples with every height set to zero, and gives no closed form
    /// for it, so L_bs sees the Earth's bulge only at the samples. That
    /// dependence is the method, not a bug; a closed-form L_bs would not
    /// depend on the sampling, and would fail this.
    #[test]
    fn smooth_bullington_loss_depends_on_the_sampling() {
        let earth = SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, land());
        let f = Frequency::new::<gigahertz>(1.0);
        let l_bs = |n: usize| {
            breakdown(earth, f, &even(25_000.0, vec![0.0; n]), 30.0, 10.0)
                .smooth_bullington_loss
                .value()
        };
        let (sparse, dense, denser) = (l_bs(3), l_bs(1_001), l_bs(10_001));
        assert!(dense - sparse > 0.5, "{sparse} vs {dense} dB");
        assert_abs_diff_eq!(dense, denser, epsilon = 1e-3);
    }

    /// Vertical polarisation over sea at 10 MHz, 10 m antennas, 30 km of flat
    /// sea: L_sph is negative (beyond the horizon, a field above free space),
    /// and the loss is exactly L_ba. The smooth-Earth method on its own gives
    /// `None` for the same path.
    ///
    /// **Why:** eq. 66 takes L_sph as § 3.2 gives it, and L_bs is never
    /// negative, so a negative L_sph adds nothing. Applying the smooth-path
    /// method's `None` rule here would refuse a path § 4.5 handles.
    #[test]
    fn negative_spherical_loss_adds_nothing() {
        let earth = SphericalEarth::vertical(FALLBACK_EFFECTIVE_RADIUS, sea());
        let f = Frequency::new::<megahertz>(10.0);
        let b = breakdown(earth, f, &flat(30_000.0, 100.0), 10.0, 10.0);
        assert!(b.spherical_earth_loss.value() < 0.0, "{b:?}");
        assert_eq!(b.loss, b.bullington_loss);
        assert_eq!(earth.smooth_path_loss(f, 30_000.0, 10.0, 10.0), None);
    }

    /// A ridge path, 20 km sampled every 2 km, 100 MHz, horizontal
    /// polarisation, ε = 15, σ = 0.005 S/m, a_e = 8 500 km, antennas 30 m and
    /// 10 m: L = 35.2405 dB, L_ba = 28.0395, L_bs = 8.6619, L_sph = 15.8629,
    /// effective heights 36.1 m and 22.9 m. These values come from a second,
    /// unpublished implementation of the same equations, used to check this
    /// one: this crate's own numbers, not ITU figures.
    ///
    /// **Why:** the property tests pin shapes and symmetries; this pins
    /// absolute values on a path where every term of eq. 66 contributes,
    /// the fitted surface lies below both ends, and the smooth-Earth loss
    /// adds 7.2 dB to L_ba.
    #[test]
    fn ridge_path_values() {
        let samples = even(
            20_000.0,
            vec![
                80.0, 95.0, 120.0, 180.0, 240.0, 210.0, 150.0, 110.0, 90.0, 70.0, 60.0,
            ],
        );
        let ground = GroundConstants::new(15.0, 0.005).unwrap();
        let earth = SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, ground);
        let b = breakdown(
            earth,
            Frequency::new::<megahertz>(100.0),
            &samples,
            30.0,
            10.0,
        );
        for (got, want) in losses(&b)
            .into_iter()
            .zip([35.2405, 28.0395, 8.6619, 15.8629])
        {
            assert_abs_diff_eq!(got, want, epsilon = 1e-3);
        }
        assert!(!b.line_of_sight);
        assert_abs_diff_eq!(b.first_effective_height_m, 36.1, epsilon = 1e-9);
        assert_abs_diff_eq!(b.last_effective_height_m, 22.9, epsilon = 1e-9);
    }

    /// A line-of-sight path across a valley, 20 km sampled at 9 uneven
    /// points, with both ends on higher ground and antennas 20 m up: no
    /// terrain rises above the line between the antennas (h_obs = −73 m), so
    /// eqs. 62a–b keep the fitted line as it is, 142.91875 m and 191.83125 m
    /// above sea level at the two ends. The effective heights are
    /// 177.08125 m and 108.16875 m, and all four losses are 0 dB.
    ///
    /// Eqs. 58–60 give the least-squares straight line through the profile;
    /// its end heights were checked separately by a numerical fit.
    ///
    /// **Why:** this is the one test with absolute values for a fit that
    /// eqs. 62a–b keep unchanged and eq. 63 leaves off the ground, so it pins
    /// that branch, and the fit itself, directly. The spacing is uneven
    /// because on even spacing a swap of eq. 59's two weights cancels out of
    /// the fit about the chord.
    #[test]
    fn valley_path_keeps_the_fitted_line() {
        let samples = HeightSamples::new(
            vec![
                0.0, 1_500.0, 4_000.0, 6_000.0, 9_000.0, 12_000.0, 13_500.0, 17_000.0, 20_000.0,
            ],
            vec![300.0, 240.0, 150.0, 100.0, 80.0, 110.0, 160.0, 230.0, 280.0],
        )
        .unwrap();
        let earth = SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, land());
        let b = breakdown(
            earth,
            Frequency::new::<megahertz>(600.0),
            &samples,
            20.0,
            20.0,
        );
        assert!(b.line_of_sight);
        assert_abs_diff_eq!(b.first_effective_height_m, 177.081_25, epsilon = 1e-9);
        assert_abs_diff_eq!(b.last_effective_height_m, 108.168_75, epsilon = 1e-9);
        assert_eq!(losses(&b), [0.0; 4]);
    }

    /// A NaN from the smooth-Earth step comes out of eq. 66 as NaN. A spike
    /// of 1e300 m in the middle of a 10 km path, below antennas 1e301 m up,
    /// overflows eq. 60a (2·v₁·d exceeds `f64::MAX`, while v₂ does not): the
    /// fitted surface at the first end is then NaN, not the ground. The
    /// public result for that path is `None`; other overflows along the way
    /// would make it so too, so the direct check is the one that pins eq. 63.
    ///
    /// **Why:** eq. 66 is a maximum, and `f64::max` would turn a NaN L_sph
    /// into zero and so into a plausible loss. Eq. 63 would likewise clamp an
    /// overflowed surface height of +∞ to the ground and pass it on; the
    /// final finiteness check only sees what these let through.
    #[test]
    fn overflow_reaches_the_final_check() {
        let samples = even(20_000.0, vec![10.0, 40.0, 25.0, 30.0, 15.0]);
        let (distances, heights) = (samples.distances_m(), samples.heights_m());
        let lambda = wavelength(Frequency::new::<megahertz>(300.0));
        let b = general_path(distances, heights, 10.0, 10.0, lambda, A_E_M, |_, _| {
            f64::NAN
        });
        assert!(b.loss.value().is_nan(), "{b:?}");

        let spike = even(10_000.0, vec![0.0, 1e300, 0.0]);
        let (hst, hsr) = smooth_surface_ends(spike.distances_m(), spike.heights_m(), 1e301, 1e301);
        assert!(hst.is_nan() && hsr.is_finite(), "{hst}, {hsr}");
        let earth = SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, land());
        let f = Frequency::new::<megahertz>(300.0);
        assert_eq!(earth.general_path_breakdown(f, &spike, 1e301, 1e301), None);
    }

    /// An antenna on the ground (0 m) at an end where the fitted surface
    /// passes above the ground has an effective height of exactly 0 m; the
    /// loss is finite, the same from the other end, and within 0.001 dB of
    /// the loss with that antenna 1 nm up.
    ///
    /// **Why:** § 3.2 then sees a zero antenna height, where its eq. 25 is
    /// 0/0 and the smooth-Earth code takes the limit instead. This pins that
    /// the general path reaches that limit and does not turn it into `None`.
    #[test]
    fn antenna_on_the_ground_in_a_valley() {
        let earth = SphericalEarth::vertical(FALLBACK_EFFECTIVE_RADIUS, land());
        let f = Frequency::new::<megahertz>(150.0);
        let samples = even(
            8_000.0,
            vec![20.0, 45.0, 60.0, 55.0, 50.0, 48.0, 40.0, 35.0, 30.0],
        );
        let b = breakdown(earth, f, &samples, 0.0, 15.0);
        assert_eq!(b.first_effective_height_m, 0.0);
        let back = breakdown(earth, f, &samples.reversed(), 15.0, 0.0);
        let raised = breakdown(earth, f, &samples, 1e-9, 15.0);
        assert_abs_diff_eq!(b.loss.value(), back.loss.value(), epsilon = 1e-9);
        assert_abs_diff_eq!(b.loss.value(), raised.loss.value(), epsilon = 1e-3);
    }

    /// A plateau 587.3 m above sea level, 2 km long in 501 samples, with
    /// antennas 50 m and 0 m up, at 28 GHz: the 0 m antenna's effective
    /// height is exactly 0 m from either end, and the loss is the same from
    /// either end and the same as over a sea-level profile, to 1e-9 dB.
    ///
    /// **Why:** fitted to the raw heights, eqs. 58–60 put the surface a
    /// rounding residue above or below a high plateau, depending on the
    /// direction. The 0 m antenna then got either 0 m or about 1e-11 m, and
    /// § 3.2 is steep enough in a height near 0 to turn that into about
    /// 0.001 dB between the two directions. Fitting the relief about the
    /// chord between the ends removes the residue.
    #[test]
    fn antenna_on_the_ground_of_a_plateau() {
        let earth = SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, land());
        let f = Frequency::new::<gigahertz>(28.0);
        let plateau = even(2_000.0, vec![587.3; 501]);
        let there = breakdown(earth, f, &plateau, 50.0, 0.0);
        let back = breakdown(earth, f, &plateau.reversed(), 0.0, 50.0);
        let sea_level = breakdown(earth, f, &even(2_000.0, vec![0.0; 501]), 50.0, 0.0);
        assert_eq!(there.last_effective_height_m, 0.0);
        assert_eq!(back.first_effective_height_m, 0.0);
        assert_abs_diff_eq!(there.loss.value(), back.loss.value(), epsilon = 1e-9);
        assert_abs_diff_eq!(there.loss.value(), sea_level.loss.value(), epsilon = 1e-9);
    }

    /// `None` below 10 MHz (10 MHz itself is accepted) and for a frequency
    /// that is not finite, when K > 1 at the effective radius (ε = 1, σ = 0:
    /// K = ∞), and for an antenna height that is negative or not finite; 0 m
    /// is accepted. Where there is a result, `general_path_loss` is the
    /// breakdown's `loss`.
    ///
    /// **Why:** § 4.5.2 runs § 3.2, so § 3's range and the K ≤ 1 condition
    /// carry over, before any clear-path shortcut. An antenna below the
    /// ground is outside the method, and at a valley end it would reach
    /// § 3.2 as a negative height.
    #[test]
    fn rejects_out_of_range_inputs() {
        let samples = even(20_000.0, vec![10.0, 40.0, 25.0, 30.0, 15.0]);
        let earth = SphericalEarth::horizontal(FALLBACK_EFFECTIVE_RADIUS, land());
        let at = |f_hz: f64, h1: f64, h2: f64| {
            earth.general_path_breakdown(Frequency::new::<hertz>(f_hz), &samples, h1, h2)
        };
        let b = at(10e6, 10.0, 10.0).unwrap();
        assert_eq!(
            earth.general_path_loss(Frequency::new::<hertz>(10e6), &samples, 10.0, 10.0),
            Some(b.loss)
        );
        assert_eq!(at(9.99e6, 10.0, 10.0), None);
        assert_eq!(at(f64::NAN, 10.0, 10.0), None);
        assert!(at(100e6, 0.0, 0.0).is_some());
        for bad in [-0.1, f64::NAN, f64::INFINITY] {
            assert_eq!(at(100e6, bad, 10.0), None);
            assert_eq!(at(100e6, 10.0, bad), None);
        }
        let vacuum = GroundConstants::new(1.0, 0.0).unwrap();
        let radius = EffectiveRadius::from_kilometres(8_500.0).unwrap();
        let outside = SphericalEarth::horizontal(radius, vacuum);
        let f = Frequency::new::<megahertz>(100.0);
        assert_eq!(outside.general_path_loss(f, &samples, 10.0, 10.0), None);
    }
}
