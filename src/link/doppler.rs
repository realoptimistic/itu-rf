//! Doppler frequency shift computation.
//!
//! Generic RF physics, not an ITU-R Recommendation: it lives here so that a
//! link budget can carry a Doppler term without reaching for a second crate.
//!
//! The non-relativistic Doppler formula is:
//!
//! ```text
//! f_d = −f_c · v_r / c
//! ```
//!
//! where `v_r` is the radial velocity supplied by the caller (positive =
//! receding) and `c` is the speed of light in vacuum.  The approximation is
//! valid for `v/c < 0.01` (speeds below ~3 000 km/s), which covers all
//! terrestrial and satellite links.

use crate::units::{Frequency, SPEED_OF_LIGHT_M_PER_S, Velocity, hertz, meter_per_second};

use crate::link::DopplerShift;

/// Compute the Doppler shift for a one-way RF path.
///
/// - `carrier`  — transmitted centre frequency.
/// - `radial_velocity` — component of relative velocity along the
///   transmitter-to-receiver line of sight, supplied by the caller.
///   Positive means the endpoints are moving apart (red-shift); negative
///   means they are closing (blue-shift).
///
/// Returns a [`DopplerShift`] whose `shift` is zero when `radial_velocity`
/// is zero.
pub fn doppler_shift(carrier: Frequency, radial_velocity: Velocity) -> DopplerShift {
    let v_r = radial_velocity.get::<meter_per_second>();
    let f_c = carrier.get::<hertz>();
    let f_d = Frequency::new::<hertz>(-f_c * v_r / SPEED_OF_LIGHT_M_PER_S);
    DopplerShift {
        shift: f_d,
        received_frequency: carrier + f_d,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::units::{gigahertz, hertz};
    use approx::assert_relative_eq;

    /// Closing at 300 m/s on a 10 GHz carrier produces a blue shift of
    /// 10 GHz × 300 m/s / c = +10 006.922 856 Hz, to a relative 1e-9.
    ///
    /// **Why:** verifies the sign convention for a closing link
    /// (v_r < 0 → f_d > 0), and the tight bound pins the crate's one speed
    /// of light, which the P.526-16 wavelengths use too. A change of one in
    /// the last digit of c moves the shift by 3·10⁻⁹ of itself, and a
    /// transposition such as 299 792 485 for 299 792 458 by 9·10⁻⁸; both
    /// fail here, where a 1 Hz tolerance would pass them.
    #[test]
    fn closing_300ms_10ghz_gives_positive_10khz() {
        let shift = doppler_shift(
            Frequency::new::<gigahertz>(10.0),
            Velocity::new::<meter_per_second>(-300.0), // closing
        );
        // 1e10 Hz × 300 m/s / 299 792 458 m/s = 10 006.922 855 944 561 5… Hz
        assert_relative_eq!(
            shift.shift.get::<hertz>(),
            10_006.922_855_944_561,
            max_relative = 1e-9,
        );
    }

    /// Receding at 300 m/s on a 10 GHz carrier produces a red shift of
    /// approximately −10 kHz.
    ///
    /// **Why:** with the closing test, this pins the sign on both sides of
    /// zero.  A shift written f_c·|v_r|/c passes the closing test and fails
    /// here; a flipped sign fails both.
    #[test]
    fn receding_300ms_10ghz_gives_negative_10khz() {
        let shift = doppler_shift(
            Frequency::new::<gigahertz>(10.0),
            Velocity::new::<meter_per_second>(300.0), // receding
        );
        assert_relative_eq!(shift.shift.get::<hertz>(), -10_007.0, epsilon = 1.0,);
    }

    /// Stationary endpoints (v_r = 0) produce a shift of exactly 0 Hz.
    ///
    /// **Why:** pins the zero point of the formula — a sign or offset error
    /// would give stationary endpoints a spurious frequency offset.
    #[test]
    fn stationary_gives_zero_shift() {
        let carrier = Frequency::new::<gigahertz>(5.0);
        let shift = doppler_shift(carrier, Velocity::new::<meter_per_second>(0.0));
        assert_relative_eq!(shift.shift.get::<hertz>(), 0.0, epsilon = 1e-3);
    }

    /// `received_frequency` equals `carrier + shift` exactly.
    ///
    /// **Why:** a caller that retunes a receiver to `received_frequency`
    /// relies on this identity holding to floating-point precision;
    /// any independent rounding in the two fields would silently break it.
    #[test]
    fn received_frequency_equals_carrier_plus_shift() {
        let carrier = Frequency::new::<gigahertz>(10.0);
        let shift = doppler_shift(carrier, Velocity::new::<meter_per_second>(-300.0));
        let expected = carrier + shift.shift;
        assert_relative_eq!(
            shift.received_frequency.get::<hertz>(),
            expected.get::<hertz>(),
            epsilon = 1e-3,
        );
    }
}
