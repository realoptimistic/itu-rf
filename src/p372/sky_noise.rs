//! Sky noise temperature from external sky sources (ITU-R P.372-16).
//!
//! [`sky_noise_temperature`] combines two contributions:
//!
//! - **Galactic background** (§4.1, eq. 13) — the Recommendation's median
//!   galactic noise figure `F_am = 52 − 23·log₁₀(f_MHz)`, converted to a
//!   temperature. Eq. 13 is stated for frequencies up to about 100 MHz;
//!   above that the crate extrapolates it, and the extrapolated value falls
//!   below the 2.7 K cosmic background at about 1.4 GHz and to 0.029 K at
//!   10 GHz.
//! - **Atmospheric emission + cosmic background** (§3.1, eq. 10) —
//!   thermal emission from the atmosphere as a function of the absorption
//!   the caller passes in, plus the 2.7 K cosmic microwave background
//!   attenuated by that absorption. §3.1 states eq. 10 for 2–30 GHz,
//!   looking along an Earth-space path; the crate evaluates it for any
//!   frequency and any loss value it receives (see [`sky_noise_temperature`]).
//!
//! The result is a [`SkyNoiseTemperature`] struct.  Pass `.total_k` as the
//! `noise_temperature_k` argument to
//! [`SnrService::compute`][crate::link::SnrService::compute].

use crate::atmosphere::AtmosphericConditions;
use crate::units::{Decibel, Frequency, megahertz};

/// Sky noise temperature components from ITU-R P.372-16.
///
/// Pass [`total_k`][SkyNoiseTemperature::total_k] as `noise_temperature_k`
/// to [`SnrService::compute`][crate::link::SnrService::compute].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SkyNoiseTemperature {
    /// Galactic background temperature (K).
    ///
    /// Median galactic noise per P.372-16 §4.1, eq. 13:
    /// `290 · 10^((52 − 23·log₁₀(f_MHz))/10)`, equivalently
    /// `5.79 · f_GHz^−2.3`.  ≈ 1 150 K at 100 MHz, ≈ 5.8 K at 1 GHz —
    /// the sky is hotter than the 290 K reference below ~180 MHz.
    /// Drops below 0.03 K above 10 GHz. Eq. 13 is stated up to about
    /// 100 MHz, so every value above that is the crate's extrapolation.
    pub galactic_k: f64,
    /// Atmospheric brightness temperature (K), including the 2.7 K cosmic
    /// microwave background attenuated through the atmosphere.
    ///
    /// Equals **2.7 K** when `atmospheric_loss = 0 dB` (transparent sky —
    /// the cosmic floor is always present).  Approaches the mean radiating
    /// temperature `T_mr` as the atmosphere becomes opaque.
    pub atmospheric_k: f64,
    /// Total sky noise temperature (K): `galactic_k + atmospheric_k`.
    pub total_k: f64,
}

/// Compute the sky noise temperature from ITU-R P.372-16 sources.
///
/// Combines the galactic background and atmospheric brightness temperature.
/// Pass `budget.atmospheric_loss` for `atmospheric_loss` — the path loss is
/// already integrated by the atmosphere provider, so no separate elevation
/// argument is needed. Leave `budget.diffraction_loss` out: eq. 10 treats
/// the loss as absorption by air radiating at T_mr, which diffraction is not.
///
/// Returns `None` when `frequency` is not positive, `NaN` included, as
/// [`ManMadeNoise::for_environment`](crate::p372::ManMadeNoise::for_environment)
/// does: the `log₁₀(f_MHz)` term in eq. 13 is undefined there.
///
/// ## Formulas
///
/// ```text
/// F_gal = 52 − 23·log₁₀(f_MHz)                                [dB]  (eq. 13)
/// T_gal = 290 · 10^(F_gal/10)   (= 5.79 · f_GHz^−2.3)         [K]
/// T_mr  = 37.34 + 0.81 · T_s      (T_s = temperature_c + 273.15)  (eq. 11)
/// T_atm = T_mr · (1 − 10^(−A/10)) + 2.7 · 10^(−A/10)         [K]   (eq. 10)
/// T_sky = T_gal + T_atm                                        [K]
/// ```
///
/// ## Scope
///
/// - **Eq. 13** is the Recommendation's median galactic noise figure
///   (decile deviations 2 dB), stated for frequencies up to about 100 MHz.
///   Above that the crate extrapolates the same 23 dB/decade slope; that
///   extrapolation is the crate's own, not part of P.372-16. §4.1 also
///   says galactic noise is not observed below foF2 and is reduced up to
///   about three times foF2. Ionospheric shielding is not modelled (eq. 13
///   itself is stated "neglecting ionospheric shielding"), so the value is
///   an upper bound there.
/// - **Eq. 10** is presented in §3.1 as an estimate for 2–30 GHz, taken in
///   the direction of an Earth-space path from a receiver near the ground,
///   where `A` is the total atmospheric attenuation on that path. This
///   function evaluates it for every frequency and every loss value; away
///   from those conditions the number is this crate's extension of eq. 10,
///   not a P.372-16 result. On a terrestrial link the loss usually ends at
///   the far station, while the antenna also receives emission from the
///   air behind that station, so `atmospheric_k` comes out low.
/// - **Eq. 11** is given "for clear and cloudy weather"; for "clear and
///   rainy weather" §3.1 suggests 275 K when local data are missing. This
///   function always takes eq. 11 with `temperature_c`, rain or not.
///
/// ## Example
///
/// ```rust
/// use itu_rf::prelude::{sky_noise_temperature, AtmosphericConditions};
/// use itu_rf::units::{Decibel, Frequency, gigahertz};
///
/// // Transparent clear sky at 1 GHz — galactic background dominates.
/// let sky = sky_noise_temperature(
///     Frequency::new::<gigahertz>(1.0),
///     Decibel(0.0),                          // transparent atmosphere
///     &AtmosphericConditions::default(),
/// )
/// .expect("positive frequency");
/// // T_gal ≈ 5.8 K (eq. 13, extrapolated), T_atm = 2.7 K (cosmic floor),
/// // total ≈ 8.5 K.
/// assert!((sky.total_k - 8.5).abs() < 0.1);
/// ```
pub fn sky_noise_temperature(
    frequency: Frequency,
    atmospheric_loss: Decibel,
    conditions: &AtmosphericConditions,
) -> Option<SkyNoiseTemperature> {
    let f_mhz = frequency.get::<megahertz>();
    // `!(f_mhz > 0.0)` rejects both `<= 0.0` and `NaN`, as in
    // `ManMadeNoise::for_environment`: log₁₀ of zero is −∞, which would
    // give an infinite galactic temperature, and log₁₀ of a negative or
    // `NaN` value is `NaN`. A `<= 0.0` guard would let `NaN` through.
    #[allow(clippy::neg_cmp_op_on_partial_ord)]
    if !(f_mhz > 0.0) {
        return None;
    }

    // Galactic background: median noise figure from P.372-16 §4.1, eq. 13,
    // converted to an equivalent temperature.  §7.1 prescribes exactly this
    // median when combining galactic noise with other sources, so
    // `NoiseCombinationInput::from_sky_noise` (which derives its median from
    // this field) follows §7.1 by construction.
    let galactic_k = 290.0 * 10_f64.powf((52.0 - 23.0 * f_mhz.log10()) / 10.0);

    // Mean radiating temperature (P.372-16 §3.1, eq. 11).
    let t_s_k = conditions.temperature_c + 273.15;
    let t_mr = 37.34 + 0.81 * t_s_k;

    // Atmospheric emission + attenuated cosmic background (P.372-16 §3.1,
    // eq. 10).
    // When A = 0: T_atm = 2.7 K (cosmic floor).
    // When A → ∞: T_atm → T_mr (fully opaque atmosphere).
    let attenuation_linear = 10_f64.powf(-atmospheric_loss.0 / 10.0);
    let atmospheric_k = t_mr * (1.0 - attenuation_linear) + 2.7 * attenuation_linear;

    Some(SkyNoiseTemperature {
        galactic_k,
        atmospheric_k,
        total_k: galactic_k + atmospheric_k,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::units::{Frequency, gigahertz};
    use approx::assert_relative_eq;

    /// This crate's default conditions; only their 15 °C temperature is read.
    fn defaults() -> AtmosphericConditions {
        AtmosphericConditions::default()
    }

    /// 1 GHz, transparent sky: galactic dominates, T_atm = 2.7 K cosmic floor.
    ///
    /// **Why:** eq. 13 gives `F_gal(1 GHz) = 52 − 23·log₁₀(1000) = −17 dB`,
    /// so T_gal = 290·10^−1.7 = 5.79 K.  Converting F_gal with 10^(F/20)
    /// gives 40.9 K, taking log₁₀ of the frequency in GHz gives 4.6·10⁷ K,
    /// and dropping the 2.7 K term of eq. 10 leaves T_atm at 0 K; each fails
    /// here.
    #[test]
    fn transparent_sky_1ghz_galactic_dominates() {
        let sky =
            sky_noise_temperature(Frequency::new::<gigahertz>(1.0), Decibel(0.0), &defaults())
                .unwrap();
        assert_relative_eq!(sky.galactic_k, 5.79, epsilon = 0.02);
        assert_relative_eq!(sky.atmospheric_k, 2.7, epsilon = 1e-3);
        assert_relative_eq!(sky.total_k, 8.49, epsilon = 0.05);
    }

    /// 100 MHz: galactic_k matches eq. 13 exactly — `F_am = 52 − 23·2 =
    /// 6 dB → 290·10^0.6 ≈ 1 154 K`.
    ///
    /// **Why:** anchors the implementation to the spec's own galactic median
    /// (Table 1 curve E / eq. 13) inside its stated validity range
    /// (≤ ~100 MHz).  §7.1 prescribes this exact median for noise
    /// combination, so a re-anchored coefficient would silently corrupt
    /// every combined VHF noise estimate.
    #[test]
    fn galactic_100mhz_matches_eq13() {
        let sky = sky_noise_temperature(
            Frequency::new::<crate::units::megahertz>(100.0),
            Decibel(0.0),
            &defaults(),
        )
        .unwrap();
        let expected = 290.0 * 10_f64.powf((52.0 - 23.0 * 2.0) / 10.0);
        assert_relative_eq!(sky.galactic_k, expected, epsilon = 0.5);
        assert_relative_eq!(sky.galactic_k, 1154.4, epsilon = 1.0);
    }

    /// 10 GHz, transparent sky: galactic < 0.05 K, T_sky ≈ 2.7 K.
    ///
    /// **Why:** eq. 13, extrapolated, falls to 0.029 K at 10 GHz, so the sky
    /// here is the cosmic floor alone.  A slope of 2.3 in place of 23 dB per
    /// decade, or the log of the frequency in GHz in place of MHz, leaves
    /// more than 10⁵ K of galactic noise, and a total that dropped or doubled
    /// the 2.7 K floor fails the last assertion.
    #[test]
    fn transparent_sky_10ghz_galactic_negligible() {
        let sky =
            sky_noise_temperature(Frequency::new::<gigahertz>(10.0), Decibel(0.0), &defaults())
                .unwrap();
        assert!(
            sky.galactic_k < 0.05,
            "T_gal should be < 0.05 K at 10 GHz, got {:.4} K",
            sky.galactic_k,
        );
        assert_relative_eq!(sky.atmospheric_k, 2.7, epsilon = 1e-3);
        assert_relative_eq!(sky.total_k, sky.galactic_k + 2.7, epsilon = 1e-4);
    }

    /// A = 0 dB (transparent atmosphere) → T_atm = 2.7 K at any frequency.
    ///
    /// **Why:** the cosmic-floor identity is the only non-zero contribution
    /// when the atmosphere is modelled as transparent.  Dropping the 2.7 K
    /// term of eq. 10 gives 0 K here, and swapping its two weights gives
    /// T_mr, about 271 K.
    #[test]
    fn transparent_atmosphere_always_gives_cosmic_floor() {
        for &f_ghz in &[0.5_f64, 1.0, 10.0, 30.0] {
            let sky = sky_noise_temperature(
                Frequency::new::<gigahertz>(f_ghz),
                Decibel(0.0),
                &defaults(),
            )
            .unwrap();
            assert_relative_eq!(sky.atmospheric_k, 2.7, epsilon = 1e-4);
        }
    }

    /// Non-zero atmospheric loss raises T_atm above the 2.7 K cosmic floor.
    ///
    /// **Why:** guards the sign and direction of the atmospheric term — any
    /// regression that inverts the formula would show T_atm decreasing with loss.
    #[test]
    fn atmospheric_loss_raises_sky_temperature() {
        let sky_clear =
            sky_noise_temperature(Frequency::new::<gigahertz>(1.0), Decibel(0.0), &defaults())
                .unwrap();
        let sky_lossy =
            sky_noise_temperature(Frequency::new::<gigahertz>(1.0), Decibel(1.0), &defaults())
                .unwrap();
        assert!(
            sky_lossy.atmospheric_k > sky_clear.atmospheric_k,
            "T_atm should increase with atmospheric loss",
        );
        assert!(sky_lossy.atmospheric_k > 2.7);
    }

    /// A = 30 dB (heavily attenuating path) → T_atm ≈ T_mr (atmosphere saturates).
    ///
    /// **Why:** verifies the saturation boundary — at high opacity the
    /// atmosphere radiates like a blackbody at T_mr.  At 15 °C:
    /// T_mr = 37.34 + 0.81 × 288.15 ≈ 270.7 K.  Swapped weights in eq. 10
    /// give about 3 K here, and T_s taken in °C in eq. 11 gives 49.5 K.
    #[test]
    fn opaque_atmosphere_saturates_at_t_mr() {
        let t_mr_expected = 37.34 + 0.81 * (15.0_f64 + 273.15);
        let sky = sky_noise_temperature(
            Frequency::new::<gigahertz>(10.0),
            Decibel(30.0),
            &defaults(),
        )
        .unwrap();
        assert_relative_eq!(sky.atmospheric_k, t_mr_expected, epsilon = 1.0);
    }

    /// Warmer surface (30 °C vs 0 °C) raises T_mr by 0.81 × 30 = 24.3 K.
    ///
    /// **Why:** confirms that `temperature_c` from `AtmosphericConditions` is
    /// actually propagated through eq. 11 into T_atm — a common mistake is to
    /// hard-code T_mr as a constant.
    #[test]
    fn surface_temperature_scales_t_mr() {
        let warm = AtmosphericConditions {
            temperature_c: 30.0,
            ..AtmosphericConditions::default()
        };
        let cold = AtmosphericConditions {
            temperature_c: 0.0,
            ..AtmosphericConditions::default()
        };

        // High loss makes T_atm ≈ T_mr so the ΔT_mr effect is clearly visible.
        let sky_warm =
            sky_noise_temperature(Frequency::new::<gigahertz>(10.0), Decibel(30.0), &warm).unwrap();
        let sky_cold =
            sky_noise_temperature(Frequency::new::<gigahertz>(10.0), Decibel(30.0), &cold).unwrap();

        let delta = sky_warm.atmospheric_k - sky_cold.atmospheric_k;
        assert_relative_eq!(delta, 0.81 * 30.0, epsilon = 0.5);
    }

    /// total_k == galactic_k + atmospheric_k always holds.
    ///
    /// **Why:** guards the struct construction — a field assignment typo or
    /// independent calculation would break downstream callers silently.
    #[test]
    fn total_is_sum_of_components() {
        let sky =
            sky_noise_temperature(Frequency::new::<gigahertz>(5.0), Decibel(2.0), &defaults())
                .unwrap();
        assert_relative_eq!(
            sky.total_k,
            sky.galactic_k + sky.atmospheric_k,
            epsilon = 1e-4
        );
    }

    /// A zero frequency returns `None`.
    ///
    /// **Why:** eq. 13 takes `log₁₀(f_MHz)`, which is −∞ at 0 Hz, so an
    /// unguarded function returns an infinite `galactic_k` and `total_k`,
    /// which `from_sky_noise` would pass on into §7.1. A guard written as
    /// `f_mhz < 0.0` misses this case.
    #[test]
    fn rejects_zero_frequency() {
        let sky =
            sky_noise_temperature(Frequency::new::<gigahertz>(0.0), Decibel(0.0), &defaults());
        assert_eq!(sky, None);
    }

    /// A negative frequency returns `None`.
    ///
    /// **Why:** `log₁₀` of a negative number is NaN, so an unguarded
    /// function returns a NaN temperature. A guard written as
    /// `f_mhz == 0.0` misses this case.
    #[test]
    fn rejects_negative_frequency() {
        let sky =
            sky_noise_temperature(Frequency::new::<gigahertz>(-1.0), Decibel(0.0), &defaults());
        assert_eq!(sky, None);
    }

    /// A NaN frequency returns `None`.
    ///
    /// **Why:** pins the `!(f_mhz > 0.0)` guard form. A guard written as
    /// `f_mhz <= 0.0` is false for NaN, so it would let NaN through into
    /// eq. 13 and every field of the result.
    #[test]
    fn rejects_nan_frequency() {
        let sky = sky_noise_temperature(
            Frequency::new::<gigahertz>(f64::NAN),
            Decibel(0.0),
            &defaults(),
        );
        assert_eq!(sky, None);
    }
}
