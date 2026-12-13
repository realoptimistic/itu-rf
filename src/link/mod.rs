//! Generic RF link algebra: free-space path loss, Doppler shift,
//! thermal-noise SNR, polarisation mismatch, and the link-budget breakdown
//! that ties them together.
//!
//! # Not ITU-R material
//!
//! Nothing in this module comes from an ITU-R Recommendation. It is textbook
//! radio engineering — the Friis transmission equation, the classical Doppler
//! relation, and Boltzmann/Nyquist thermal noise with the 290 K reference
//! convention. It lives here so a complete link budget can be assembled
//! without reaching for a second crate; the ITU-R models are in
//! [`crate::p676`] and [`crate::p838`] (the atmospheric loss),
//! [`crate::p526`] (the diffraction loss) and [`crate::p372`] (the noise
//! temperature passed to [`SnrService::compute`]).
//!
//! The algebra of a radio link is expressed entirely in decibels: gains and
//! losses add or subtract rather than multiply or divide.  [`LinkBudget`]
//! holds every component separately so callers can inspect the breakdown, and
//! [`Snr`] captures the noise floor alongside the received power.
//!
//! All quantities use the typed [`Decibel`] / [`DecibelMilliwatt`] newtypes
//! from [`crate::units`].  The type-level `Add` / `Sub` impls on those types
//! enforce the rules (you cannot add two dBm values, for example).
//!
//! ## Types
//!
//! | Type | Description |
//! |---|---|
//! | [`LinkBudget`] | Complete one-way link budget breakdown; call `.received_power()` for P_r |
//! | [`Snr`] | Received power, noise floor, SNR, and effective system noise temperature |
//! | [`DopplerShift`] | Signed Doppler shift and resulting received carrier frequency |
//! | [`GainOrigin`] | Tag on Tx/Rx gains: `MainBeam`, `SideLobe`, or `Fallback` (placeholder gain) |
//!
//! Wave polarisation states live in [`crate::polarisation`], since the
//! P.838-3 rain model needs them too.

pub mod doppler;
pub mod fspl;
pub mod polarisation_loss;
pub mod snr;

pub use doppler::doppler_shift;
pub use fspl::free_space_path_loss;
pub use polarisation_loss::polarisation_mismatch_loss;
pub use snr::SnrService;

use crate::units::{Decibel, DecibelMilliwatt, Frequency, hertz};

/// Doppler frequency shift on a one-way RF path.
///
/// ## Sign convention
///
/// Follows the standard Doppler formula `f_d = −f_c · v_r / c`, where `v_r`
/// is the radial velocity with **positive = receding**.  Endpoints moving
/// apart produce a negative (red) shift; endpoints closing produce a positive
/// (blue) shift.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DopplerShift {
    /// Signed frequency shift `f_d` (Hz).  Negative when the endpoints are
    /// moving apart, positive when they are closing.
    pub shift: Frequency,
    /// Carrier frequency as it will be received: `f_c + f_d`.
    pub received_frequency: Frequency,
}

impl DopplerShift {
    /// Zero-shift value, for endpoints at rest relative to each other or for
    /// a budget that leaves Doppler out.  `received_frequency` equals
    /// `carrier`.
    pub fn stationary(carrier: Frequency) -> Self {
        Self {
            shift: Frequency::new::<hertz>(0.0),
            received_frequency: carrier,
        }
    }
}

/// Provenance of an antenna gain in a [`LinkBudget`].
///
/// This crate computes propagation, not antenna patterns: the caller supplies
/// both the gain and its origin, and the crate never sets either. `MainBeam`
/// and `SideLobe` record that the gain came from a pattern evaluation;
/// `Fallback` marks one that did not: a placeholder of the caller's
/// choosing, such as 0 dBi.
///
/// The tag is for the caller's own bookkeeping, for example to flag budgets
/// that rest on a placeholder gain. [`LinkBudget::received_power`] reads the
/// gain values only and ignores it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GainOrigin {
    /// Pattern evaluation; the other endpoint lies inside the antenna's −3 dB envelope.
    MainBeam,
    /// Pattern evaluation; gain came from a side lobe or roll-off region.
    SideLobe,
    /// Not from a pattern; a placeholder gain of the caller's choosing, such as 0 dBi.
    Fallback,
}

/// All components of a one-way RF link budget.
///
/// ## Sign convention for losses
///
/// `free_space_path_loss`, `atmospheric_loss`, `diffraction_loss` and
/// `polarisation_mismatch_loss` are stored as **positive** values
/// representing the magnitude of the loss.  [`received_power`](Self::received_power)
/// subtracts them.  This matches standard link-budget tabulation where
/// losses appear as positive numbers in a "minus" column.
///
/// ## Computing received power
///
/// ```text
/// P_r = P_t + G_t − FSPL + G_r − L_atm − L_diff − L_pol
/// ```
///
/// Call [`LinkBudget::received_power`] rather than recomputing this manually.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LinkBudget {
    /// Transmit power (dBm).
    pub transmit_power: DecibelMilliwatt,
    /// Transmit antenna gain toward the receiver (dBi → stored as `Decibel`).
    pub transmit_gain: Decibel,
    /// Free-space path loss (positive dB).
    pub free_space_path_loss: Decibel,
    /// Receive antenna gain in the direction of the transmitter (dBi).
    pub receive_gain: Decibel,
    /// Absorption by atmospheric gases and rain along the path (positive
    /// dB), as an [`RfAtmosphereProvider`](crate::atmosphere::RfAtmosphereProvider)
    /// returns it.
    ///
    /// [`sky_noise_temperature`](crate::p372::sky_noise_temperature) treats
    /// this value as the absorption that makes the air radiate noise, so it
    /// must hold absorption only. Diffraction goes in
    /// [`diffraction_loss`](Self::diffraction_loss).
    pub atmospheric_loss: Decibel,
    /// Diffraction loss by terrain or other obstacles, in excess of free space
    /// (positive dB), as ITU-R P.526-16 ([`crate::p526`]) gives it.
    ///
    /// It adds to [`free_space_path_loss`](Self::free_space_path_loss) and
    /// never replaces it: a total that already includes the free-space loss,
    /// such as a basic transmission loss, does not belong here.
    pub diffraction_loss: Decibel,
    /// Polarisation mismatch loss between Tx and Rx antennas (positive dB).
    ///
    /// Zero for matched polarisations; `Decibel(f64::INFINITY)` for
    /// fully orthogonal pairs (subtracting yields `-∞ dBm`, which is
    /// the physically correct representation of "no power received").
    pub polarisation_mismatch_loss: Decibel,
    /// Provenance of [`transmit_gain`](Self::transmit_gain): main beam,
    /// side lobe, or a placeholder.
    pub tx_gain_origin: GainOrigin,
    /// Provenance of [`receive_gain`](Self::receive_gain).
    pub rx_gain_origin: GainOrigin,
    /// Doppler shift on this path, from [`doppler_shift`], or
    /// [`DopplerShift::stationary`] (zero shift) for endpoints at rest
    /// relative to each other or a budget that leaves Doppler out.
    pub doppler: DopplerShift,
}

impl LinkBudget {
    /// Compute the received power from all budget components.
    ///
    /// `P_r = P_t + G_t − FSPL + G_r − L_atm − L_diff − L_pol`
    pub fn received_power(&self) -> DecibelMilliwatt {
        self.transmit_power + self.transmit_gain - self.free_space_path_loss + self.receive_gain
            - self.atmospheric_loss
            - self.diffraction_loss
            - self.polarisation_mismatch_loss
    }
}

/// Signal-to-noise ratio at the receiver.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Snr {
    /// Received signal power (dBm).
    pub received_power: DecibelMilliwatt,
    /// Thermal noise power `k·T_sys·B` at the receiver (dBm).
    pub noise_power: DecibelMilliwatt,
    /// `SNR = P_r − N` (dB).
    pub snr: Decibel,
    /// Effective system noise temperature
    /// `T_sys = noise_temperature_k + T_eff` (K).
    ///
    /// `T_eff = T_ref · (10^(NF/10) − 1)` is the noise contribution from
    /// the receiver's noise figure, referred to the input.  For an ideal
    /// receiver (NF = 0 dB), `T_sys` equals `noise_temperature_k` exactly.
    pub system_noise_temperature_k: f64,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::units::gigahertz;

    /// A budget whose terms are distinct powers of two, so every sum below is
    /// exact in `f64`, and no combination of sign errors can cancel out.
    fn budget() -> LinkBudget {
        LinkBudget {
            transmit_power: DecibelMilliwatt(32.0),
            transmit_gain: Decibel(8.0),
            free_space_path_loss: Decibel(128.0),
            receive_gain: Decibel(4.0),
            atmospheric_loss: Decibel(2.0),
            diffraction_loss: Decibel(1.0),
            polarisation_mismatch_loss: Decibel(0.5),
            tx_gain_origin: GainOrigin::MainBeam,
            rx_gain_origin: GainOrigin::MainBeam,
            doppler: DopplerShift::stationary(Frequency::new::<gigahertz>(10.0)),
        }
    }

    /// `received_power` adds both gains and subtracts every loss:
    /// 32 + 8 − 128 + 4 − 2 − 1 − 0.5 = −87.5 dBm, exactly.
    ///
    /// **Why:** nothing else checks the dBm value `received_power` returns;
    /// the SNR tests only compare it with itself. Because each term is a
    /// different power of two, one flipped sign, a dropped term or a term
    /// counted twice all change the sum, and no two such errors can cancel.
    #[test]
    fn received_power_adds_gains_and_subtracts_losses() {
        assert_eq!(budget().received_power(), DecibelMilliwatt(-87.5));
    }

    /// Every pairing of Tx and Rx gain origins gives the same −87.5 dBm.
    ///
    /// **Why:** `GainOrigin` is documented as a tag that `received_power`
    /// ignores, and the other budget tests use `MainBeam` at both ends. Both
    /// gains here are nonzero, so a `received_power` that dropped a
    /// `Fallback` or `SideLobe` gain, or read the tag in any other way, would
    /// move the result.
    #[test]
    fn gain_origin_does_not_change_received_power() {
        let origins = [
            GainOrigin::MainBeam,
            GainOrigin::SideLobe,
            GainOrigin::Fallback,
        ];
        for tx_gain_origin in origins {
            for rx_gain_origin in origins {
                let budget = LinkBudget {
                    tx_gain_origin,
                    rx_gain_origin,
                    ..budget()
                };
                assert_eq!(
                    budget.received_power(),
                    DecibelMilliwatt(-87.5),
                    "{tx_gain_origin:?} / {rx_gain_origin:?}"
                );
            }
        }
    }

    /// An infinite polarisation mismatch (orthogonal antennas) gives −∞ dBm.
    ///
    /// **Why:** the field doc promises −∞ dBm as the representation of "no
    /// power received". An implementation that clamped the loss, or that
    /// subtracted it from a finite floor, would return a finite level instead.
    #[test]
    fn orthogonal_polarisation_receives_minus_infinity() {
        let budget = LinkBudget {
            polarisation_mismatch_loss: Decibel(f64::INFINITY),
            ..budget()
        };
        assert_eq!(budget.received_power(), DecibelMilliwatt(f64::NEG_INFINITY));
    }
}
