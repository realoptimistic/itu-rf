//! Signal-to-noise ratio.
//!
//! Computes the SNR at a receiver from a [`LinkBudget`] and the receiver's
//! noise parameters.
//!
//! ## Noise model
//!
//! The effective system noise temperature combines the physical input noise
//! temperature (antenna, sky) with the receiver's internally generated noise,
//! characterised by the noise figure:
//!
//! ```text
//! T_eff = T_ref · (10^(NF/10) − 1)          [K]
//! T_sys = noise_temperature_k + T_eff        [K]
//! N_dBm = 10·log₁₀(k·T_sys·B) + 30
//!       = −228.5992 + 10·log₁₀(T_sys) + 10·log₁₀(B_Hz) + 30
//! ```
//!
//! where:
//! - `T_ref` is the reference temperature at which NF is specified:
//!   T₀ = 290 K for any IEEE noise figure, the default of
//!   [`SnrService::reference_temperature_k`].
//! - `NF` is the receiver noise figure in dB.
//! - `noise_temperature_k` is the physical input noise temperature (antenna
//!   noise, sky noise, etc.) passed per-call.
//! - `k = 1.380649 × 10⁻²³ J/K` (Boltzmann constant), exact in the SI since
//!   its 2019 revision. `10·log₁₀(k)` is −228.5992 dBW/K/Hz to four
//!   decimals, often rounded to −228.6; the crate uses it to full `f64`
//!   precision.
//! - `+30` converts dBW → dBm.
//!
//! For an ideal receiver (`noise_figure_db = 0.0`), `T_eff = 0` and
//! `T_sys = noise_temperature_k`.
//!
//! ## SNR
//!
//! `SNR_dB = P_r_dBm − N_dBm`

use crate::units::{DecibelMilliwatt, Frequency, hertz};

use super::{LinkBudget, Snr};

/// Boltzmann constant in dBW per kelvin per hertz: `10·log₁₀(1.380649×10⁻²³)`,
/// the logarithm of the exact SI value rounded to the nearest `f64`.
const K_DBW_PER_K_HZ: f64 = -228.599_167_173_217_67;

/// Receiver noise parameters for computing SNR from a link budget.
///
/// Construct with explicit fields or use [`SnrService::default()`] for an
/// ideal (0 dB NF) receiver at the IEEE 290 K reference temperature.
///
/// ```rust
/// use itu_rf::prelude::SnrService;
///
/// // Ideal receiver.
/// let ideal = SnrService::default();
///
/// // Real receiver: 6 dB NF, specified at 290 K like any IEEE noise figure.
/// let real = SnrService { noise_figure_db: 6.0, ..SnrService::default() };
///
/// // Cooled receiver known by its equivalent input noise temperature, 35 K:
/// // express that as a noise figure at 290 K and keep the default reference.
/// let t_eff_k = 35.0_f64;
/// let cooled = SnrService {
///     noise_figure_db: 10.0 * (1.0 + t_eff_k / 290.0).log10(), // ≈ 0.49 dB
///     ..SnrService::default()
/// };
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SnrService {
    /// Receiver noise figure (dB).  `0.0` = ideal (no added noise).
    pub noise_figure_db: f64,
    /// Temperature at which [`noise_figure_db`](Self::noise_figure_db) is
    /// specified (K), used to convert it to the receiver's equivalent input
    /// noise temperature `T_eff = T_ref · (10^(NF/10) − 1)`.
    ///
    /// Keep the default **290 K** for any IEEE noise figure, datasheet
    /// values included: the IEEE definition specifies a noise figure at
    /// T₀ = 290 K. A cooled receiver has a lower noise figure, not a lower
    /// reference temperature. When its equivalent input noise temperature
    /// `T_eff` is what is known, pass `NF = 10·log₁₀(1 + T_eff / 290 K)`
    /// with the default reference. Change this field only for a noise
    /// figure that its source specifies at another reference temperature.
    pub reference_temperature_k: f64,
}

impl Default for SnrService {
    /// Ideal receiver: 0 dB noise figure, 290 K IEEE reference temperature.
    fn default() -> Self {
        Self {
            noise_figure_db: 0.0,
            reference_temperature_k: 290.0,
        }
    }
}

impl SnrService {
    /// Compute the SNR at the receiver.
    ///
    /// - `budget` — the assembled link budget for the path.
    /// - `bandwidth` — receiver noise bandwidth (typically the IF filter
    ///   bandwidth, not the RF bandwidth).
    /// - `noise_temperature_k` — physical input noise temperature in kelvin,
    ///   the noise arriving from outside the receiver (antenna noise: sky,
    ///   ground, man-made), not the system temperature. 290 K is the
    ///   conventional value when nothing better is known; ITU-R P.372-16
    ///   ([`crate::p372`]) gives sky and man-made noise temperatures to pass
    ///   here instead.
    pub fn compute(
        &self,
        budget: &LinkBudget,
        bandwidth: Frequency,
        noise_temperature_k: f64,
    ) -> Snr {
        let t_eff = self.reference_temperature_k * (10_f64.powf(self.noise_figure_db / 10.0) - 1.0);
        let t_sys = noise_temperature_k + t_eff;
        let p_r = budget.received_power();
        let noise_power = thermal_noise_dbm(bandwidth, t_sys);
        Snr {
            received_power: p_r,
            noise_power,
            snr: p_r - noise_power,
            system_noise_temperature_k: t_sys,
        }
    }
}

/// Thermal noise power in dBm: `k·T·B` in dBm.
fn thermal_noise_dbm(bandwidth: Frequency, noise_temp_k: f64) -> DecibelMilliwatt {
    let n_dbm = K_DBW_PER_K_HZ
        + 10.0 * noise_temp_k.log10()
        + 10.0 * bandwidth.get::<hertz>().log10()
        + 30.0; // dBW → dBm
    DecibelMilliwatt(n_dbm)
}

#[cfg(test)]
mod tests {
    use super::*;

    use crate::units::{Decibel, DecibelMilliwatt, Frequency, gigahertz, megahertz};
    use approx::{assert_abs_diff_eq, assert_relative_eq};

    use crate::link::{DopplerShift, GainOrigin, LinkBudget};

    fn budget() -> LinkBudget {
        LinkBudget {
            transmit_power: DecibelMilliwatt(30.0),
            transmit_gain: Decibel(0.0),
            free_space_path_loss: Decibel(110.0), // 30 − 110 = −80 dBm received
            receive_gain: Decibel(0.0),
            atmospheric_loss: Decibel(0.0),
            diffraction_loss: Decibel(0.0),
            polarisation_mismatch_loss: Decibel(0.0),
            tx_gain_origin: GainOrigin::MainBeam,
            rx_gain_origin: GainOrigin::MainBeam,
            doppler: DopplerShift::stationary(Frequency::new::<gigahertz>(1.0)),
        }
    }

    /// The Boltzmann term is `10·log₁₀(1.380649 × 10⁻²³)` to within 1e-9 dB.
    ///
    /// **Why:** the constant is a typed-in literal. The rounded −228.6 is
    /// 8·10⁻⁴ dB off, and a digit slipped anywhere in the first eight
    /// decimals shifts every noise floor the crate reports by at least
    /// 10⁻⁸ dB; both fail here, where no dB-level tolerance would see them.
    #[test]
    fn boltzmann_term_is_exact() {
        assert_abs_diff_eq!(
            K_DBW_PER_K_HZ,
            10.0 * 1.380649e-23_f64.log10(),
            epsilon = 1e-9
        );
    }

    /// At T = 290 K and B = 1 MHz the thermal noise floor is
    /// `10·log₁₀(k·T·B / 1 mW)` = −113.975 dBm, to within 1e-9 dB (the rule
    /// of thumb −174 dBm/Hz + 60 dB gives −114 dBm).
    ///
    /// **Why:** k·T·B is formed here as one product in watts, independently
    /// of the sum of logarithms in `thermal_noise_dbm`, so a Boltzmann term
    /// that is rounded or mistyped, a lost dBW → dBm `+30`, or a bandwidth
    /// read in the wrong unit all fail.
    #[test]
    fn noise_floor_290k_1mhz() {
        let n = thermal_noise_dbm(Frequency::new::<megahertz>(1.0), 290.0);
        let k_t_b_w = 1.380649e-23_f64 * 290.0 * 1e6;
        assert_abs_diff_eq!(n.value(), 10.0 * (k_t_b_w / 1e-3).log10(), epsilon = 1e-9);
    }

    /// Doubling the bandwidth raises the noise floor by 3 dB.
    ///
    /// **Why:** pins the bandwidth term 10·log₁₀(B): 20·log₁₀(B) would give
    /// 6.02 dB, and a floor that left B out 0 dB.
    #[test]
    fn doubling_bandwidth_raises_noise_3db() {
        let n1 = thermal_noise_dbm(Frequency::new::<megahertz>(1.0), 290.0);
        let n2 = thermal_noise_dbm(Frequency::new::<megahertz>(2.0), 290.0);
        let diff: Decibel = n2 - n1;
        assert_relative_eq!(diff.value(), 3.01, epsilon = 0.05);
    }

    /// SNR = P_r − N.  Verify the identity holds for the default receiver.
    ///
    /// **Why:** guards the fundamental SNR algebra — any regression that breaks
    /// the `snr = received_power − noise_power` identity, such as the operands
    /// swapped (−SNR), would silently corrupt every SNR the crate reports.
    #[test]
    fn snr_is_received_minus_noise() {
        let result =
            SnrService::default().compute(&budget(), Frequency::new::<megahertz>(1.0), 290.0);
        let expected = result.received_power - result.noise_power;
        assert_relative_eq!(result.snr.value(), expected.value(), epsilon = 1e-4);
    }

    /// NF = 0 dB → `system_noise_temperature_k` equals `noise_temperature_k`
    /// and no noise-figure correction is applied.
    ///
    /// **Why:** pins the ideal-receiver case — with no added receiver noise the
    /// floor must be exactly the plain thermal floor at the physical temperature.
    /// A T_eff without the −1 of T_ref·(10^(NF/10) − 1) would add 290 K even
    /// at 0 dB and double T_sys.
    #[test]
    fn nf_zero_is_ideal_receiver() {
        let receiver = SnrService::default(); // NF = 0, T_ref = 290
        let result = receiver.compute(&budget(), Frequency::new::<megahertz>(1.0), 290.0);
        assert_relative_eq!(result.system_noise_temperature_k, 290.0, epsilon = 1e-3);
        // Noise floor must match the plain thermal_noise_dbm at 290 K.
        let expected_noise = thermal_noise_dbm(Frequency::new::<megahertz>(1.0), 290.0);
        assert_relative_eq!(
            result.noise_power.value(),
            expected_noise.value(),
            epsilon = 1e-4
        );
    }

    /// NF = 3 dB raises the noise floor by 3 dB and lowers SNR by 3 dB.
    ///
    /// **Why:** with a 290 K input and T_ref = 290 K the floor rises by the
    /// noise figure itself, 10·log₁₀(10^0.3) = 3 dB.  Dropping the −1 from
    /// T_eff = T_ref·(10^(NF/10) − 1) gives 1.75 dB (the NF = 0 dB floor
    /// gains 290 K as well), and reading NF as an amplitude ratio
    /// (10^(NF/20)) gives 1.50 dB.
    #[test]
    fn nf_3db_raises_noise_floor_3db() {
        let bandwidth = Frequency::new::<megahertz>(1.0);
        let t_phys = 290.0_f64;

        let ideal = SnrService::default().compute(&budget(), bandwidth, t_phys);
        let real = SnrService {
            noise_figure_db: 3.0,
            ..SnrService::default()
        }
        .compute(&budget(), bandwidth, t_phys);

        let noise_delta: Decibel = real.noise_power - ideal.noise_power;
        assert_relative_eq!(noise_delta.value(), 3.0, epsilon = 0.02);

        let snr_delta: Decibel = ideal.snr - real.snr;
        assert_relative_eq!(snr_delta.value(), 3.0, epsilon = 0.02);
    }

    /// NF = 10 dB with T_ref = 290 K → T_eff ≈ 2 610 K.
    ///
    /// **Why:** verifies the `T_eff = T_ref·(10^(NF/10) − 1)` formula with a
    /// round number that is easy to check by hand: 10^1 − 1 = 9, 9×290 = 2 610.
    /// Without the −1 it gives 2 900 K, and with NF read as an amplitude ratio
    /// (10^(NF/20) − 1) 627 K.
    #[test]
    fn nf_10db_gives_t_eff_2610k() {
        let receiver = SnrService {
            noise_figure_db: 10.0,
            ..SnrService::default()
        };
        let result = receiver.compute(&budget(), Frequency::new::<megahertz>(1.0), 0.0);
        // With T_phys = 0 K, T_sys = T_eff = 290 · (10 − 1) = 2 610 K.
        assert_relative_eq!(result.system_noise_temperature_k, 2610.0, epsilon = 1.0);
    }

    /// A reference temperature other than 290 K scales T_eff in proportion.
    ///
    /// **Why:** confirms the reference temperature field is actually used in
    /// the formula and not shadowed by a hardcoded 290 K constant, which
    /// would give 2 610 K here. The field serves a noise figure that its
    /// source specifies at another reference; an IEEE noise figure is always
    /// specified at 290 K, cooled receiver or not.
    #[test]
    fn custom_reference_temperature_scales_t_eff() {
        // T_ref = 100 K, NF = 10 dB → T_eff = 100 · (10 − 1) = 900 K.
        let receiver = SnrService {
            noise_figure_db: 10.0,
            reference_temperature_k: 100.0,
        };
        let result = receiver.compute(&budget(), Frequency::new::<megahertz>(1.0), 0.0);
        assert_relative_eq!(result.system_noise_temperature_k, 900.0, epsilon = 0.5);
    }
}
