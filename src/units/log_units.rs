//! Logarithmic unit newtypes: [`Decibel`] and [`DecibelMilliwatt`].
//!
//! Standard SI units (metres, seconds, …) compose by multiplication or
//! division, which uom handles through its type-level dimension algebra.
//! Decibels are different — they compose by **addition** on a logarithmic
//! scale.  uom does not model logarithmic units, so we use newtypes instead.
//!
//! ## Type-level arithmetic rules
//!
//! The `std::ops` and `Sum` impls encode the only additions and subtractions
//! that are physically meaningful:
//!
//! | Expression | Type | Meaning |
//! |---|---|---|
//! | `Decibel + Decibel` | `Decibel` | Cascade gains or losses |
//! | `Decibel - Decibel` | `Decibel` | Net gain / loss |
//! | `-Decibel` | `Decibel` | Convert gain to loss or vice versa |
//! | `Iterator<Item = Decibel>::sum` | `Decibel` | Cascade a chain of gains or losses |
//! | `DecibelMilliwatt + Decibel` | `DecibelMilliwatt` | Apply gain to power |
//! | `DecibelMilliwatt - Decibel` | `DecibelMilliwatt` | Apply loss to power |
//! | `DecibelMilliwatt - DecibelMilliwatt` | `Decibel` | Compute power ratio (e.g. SNR) |
//!
//! Nothing else is implemented: `dBm + dBm`, `dB + dBm`, `dB − dBm`, `−dBm`
//! and `Σ dBm` do not compile.  Adding two absolute power levels is not
//! meaningful in dBm arithmetic, and neither is negating or summing one.  To
//! add powers, go through [`DecibelMilliwatt::to_milliwatts`] and
//! [`DecibelMilliwatt::from_milliwatts`].
//!
//! Each line of this block compiles:
//!
//! ```
//! use itu_rf::units::{Decibel, DecibelMilliwatt};
//! let (p, g) = (DecibelMilliwatt(30.0), Decibel(3.0));
//! let _: Decibel = p - p; // dBm − dBm
//! let _: DecibelMilliwatt = p + g; // dBm + dB
//! let _: DecibelMilliwatt = p - g; // dBm − dB
//! let _: Decibel = -g; // −dB
//! let _: Decibel = [g, g].into_iter().sum(); // Σ dB
//! ```
//!
//! and none of the following does; each differs from one of those lines in
//! its operands or operator, and the result type:
//!
//! ```compile_fail
//! use itu_rf::units::{Decibel, DecibelMilliwatt};
//! let (p, g) = (DecibelMilliwatt(30.0), Decibel(3.0));
//! let _ = p + p; // dBm + dBm
//! ```
//!
//! ```compile_fail
//! use itu_rf::units::{Decibel, DecibelMilliwatt};
//! let (p, g) = (DecibelMilliwatt(30.0), Decibel(3.0));
//! let _ = g + p; // dB + dBm
//! ```
//!
//! ```compile_fail
//! use itu_rf::units::{Decibel, DecibelMilliwatt};
//! let (p, g) = (DecibelMilliwatt(30.0), Decibel(3.0));
//! let _ = g - p; // dB − dBm
//! ```
//!
//! ```compile_fail
//! use itu_rf::units::{Decibel, DecibelMilliwatt};
//! let (p, g) = (DecibelMilliwatt(30.0), Decibel(3.0));
//! let _ = -p; // −dBm
//! ```
//!
//! ```compile_fail
//! use itu_rf::units::{Decibel, DecibelMilliwatt};
//! let (p, g) = (DecibelMilliwatt(30.0), Decibel(3.0));
//! let _: DecibelMilliwatt = [p, p].into_iter().sum(); // Σ dBm
//! ```

use std::fmt;
use std::iter::Sum;
use std::ops::{Add, Neg, Sub};

/// A dimensionless ratio expressed on a decibel scale.
///
/// Used for gain (positive), loss (positive convention — subtract from
/// power), SNR, and any other ratio that is naturally expressed in dB.
///
/// # Construction
///
/// ```
/// use itu_rf::units::log_units::Decibel;
///
/// let gain = Decibel(3.0);                          // 3 dB
/// let fspl = Decibel(100.0);                        // 100 dB path loss
/// let from_ratio = Decibel::from_power_ratio(2.0);  // ≈ 3.01 dB
/// ```
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct Decibel(pub f64);

impl Decibel {
    /// Convert a linear power ratio to dB: `10 · log₁₀(ratio)`.
    ///
    /// Returns `−∞` for `linear = 0.0` and `NaN` for negative inputs.
    pub fn from_power_ratio(linear: f64) -> Self {
        Self(10.0 * linear.log10())
    }

    /// Convert a linear amplitude/voltage/field ratio to dB: `20 · log₁₀(ratio)`.
    ///
    /// Returns `−∞` for `linear = 0.0` and `NaN` for negative inputs.
    pub fn from_amplitude_ratio(linear: f64) -> Self {
        Self(20.0 * linear.log10())
    }

    /// Convert back to a linear power ratio: `10^(dB/10)`.
    pub fn to_power_ratio(self) -> f64 {
        10.0_f64.powf(self.0 / 10.0)
    }

    /// Convert back to a linear amplitude ratio: `10^(dB/20)`.
    pub fn to_amplitude_ratio(self) -> f64 {
        10.0_f64.powf(self.0 / 20.0)
    }

    /// The raw dB value.
    pub fn value(self) -> f64 {
        self.0
    }
}

impl Add for Decibel {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self(self.0 + rhs.0)
    }
}

impl Sub for Decibel {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self(self.0 - rhs.0)
    }
}

impl Neg for Decibel {
    type Output = Self;
    fn neg(self) -> Self {
        Self(-self.0)
    }
}

/// Cascade a chain of gains/losses: `Σ dB`.
impl Sum for Decibel {
    fn sum<I: Iterator<Item = Self>>(iter: I) -> Self {
        Self(iter.map(|d| d.0).sum())
    }
}

/// Formats as `<value> dB`, honouring width/precision flags
/// (`{:.1}` → `3.0 dB`).
impl fmt::Display for Decibel {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(&self.0, f)?;
        f.write_str(" dB")
    }
}

/// Absolute power level in dBm (decibels relative to 1 milliwatt).
///
/// # Construction
///
/// ```
/// use itu_rf::units::log_units::DecibelMilliwatt;
///
/// let tx_power = DecibelMilliwatt(30.0);             // 30 dBm = 1 W
/// let from_watts   = DecibelMilliwatt::from_watts(1.0);    // 30 dBm
/// let from_mw      = DecibelMilliwatt::from_milliwatts(1000.0); // 30 dBm
/// ```
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd)]
pub struct DecibelMilliwatt(pub f64);

impl DecibelMilliwatt {
    /// Convert milliwatts to dBm: `10 · log₁₀(mW)`.
    ///
    /// Returns `−∞` for `mw = 0.0` and `NaN` for negative inputs.
    pub fn from_milliwatts(mw: f64) -> Self {
        Self(10.0 * mw.log10())
    }

    /// Convert watts to dBm.
    pub fn from_watts(w: f64) -> Self {
        Self::from_milliwatts(w * 1_000.0)
    }

    /// Convert back to milliwatts: `10^(dBm/10)`.
    pub fn to_milliwatts(self) -> f64 {
        10.0_f64.powf(self.0 / 10.0)
    }

    /// Convert back to watts.
    pub fn to_watts(self) -> f64 {
        self.to_milliwatts() / 1_000.0
    }

    /// The raw dBm value.
    pub fn value(self) -> f64 {
        self.0
    }
}

/// Apply a gain (or subtract a loss) to an absolute power level.
impl Add<Decibel> for DecibelMilliwatt {
    type Output = Self;
    fn add(self, rhs: Decibel) -> Self {
        Self(self.0 + rhs.0)
    }
}

/// Subtract a loss from an absolute power level.
impl Sub<Decibel> for DecibelMilliwatt {
    type Output = Self;
    fn sub(self, rhs: Decibel) -> Self {
        Self(self.0 - rhs.0)
    }
}

/// Compute the power ratio between two absolute levels (e.g. SNR = P_r − N).
impl Sub for DecibelMilliwatt {
    type Output = Decibel;
    fn sub(self, rhs: Self) -> Decibel {
        Decibel(self.0 - rhs.0)
    }
}

/// Formats as `<value> dBm`, honouring width/precision flags
/// (`{:.1}` → `30.0 dBm`).
impl fmt::Display for DecibelMilliwatt {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        fmt::Display::fmt(&self.0, f)?;
        f.write_str(" dBm")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    /// 0 dBm = 1 mW and 30 dBm = 1 000 mW, converted in both directions.
    ///
    /// **Why:** pins the milliwatt reference and the factor 10.  A conversion
    /// from watts gives −30 dBm for 1 mW.  The amplitude factor 20 cannot show
    /// at 1 mW, where log₁₀ 1 = 0, so the 1 000 mW level carries it: 20 in
    /// `from_milliwatts` gives 60 dBm, and 20 in `to_milliwatts` gives
    /// 31.6 mW for 30 dBm.
    #[test]
    fn dbm_round_trip_milliwatts() {
        let p = DecibelMilliwatt::from_milliwatts(1.0);
        assert_relative_eq!(p.value(), 0.0, epsilon = 1e-4);
        assert_relative_eq!(p.to_milliwatts(), 1.0, epsilon = 1e-4);

        let p = DecibelMilliwatt::from_milliwatts(1_000.0);
        assert_relative_eq!(p.value(), 30.0, epsilon = 1e-9);
        assert_relative_eq!(
            DecibelMilliwatt(30.0).to_milliwatts(),
            1_000.0,
            max_relative = 1e-12
        );
    }

    /// 30 dBm = 1 W.
    ///
    /// **Why:** `from_watts` must scale by 1 000 before the logarithm; a
    /// missing factor gives 0 dBm and a division in its place −30 dBm.
    #[test]
    fn dbm_thirty_is_one_watt() {
        let p = DecibelMilliwatt::from_watts(1.0);
        assert_relative_eq!(p.value(), 30.0, epsilon = 1e-3);
    }

    /// 3 dB gain doubles power (within rounding).
    ///
    /// **Why:** `to_power_ratio` divides by 10; the amplitude form, dividing
    /// by 20, would give 1.41 for 3 dB.
    #[test]
    fn three_db_doubles_power_ratio() {
        let r = Decibel(3.0).to_power_ratio();
        assert_relative_eq!(r, 2.0, epsilon = 0.01);
    }

    /// Applying a 10 dB gain to 20 dBm gives 30 dBm.
    ///
    /// **Why:** `dBm + dB` must add the gain; an impl that subtracted it, or
    /// returned the level unchanged, gives 10 or 20 dBm.
    #[test]
    fn gain_adds_to_dbm() {
        let p = DecibelMilliwatt(20.0) + Decibel(10.0);
        assert_relative_eq!(p.value(), 30.0, epsilon = 1e-4);
    }

    /// Subtracting 10 dB loss from 30 dBm gives 20 dBm.
    ///
    /// **Why:** `dBm − dB` must subtract; an impl that added would turn every
    /// loss in a budget into a gain (40 dBm here).
    #[test]
    fn loss_subtracts_from_dbm() {
        let p = DecibelMilliwatt(30.0) - Decibel(10.0);
        assert_relative_eq!(p.value(), 20.0, epsilon = 1e-4);
    }

    /// P_r − N_floor = SNR in dB.
    ///
    /// **Why:** `dBm − dBm` must be `self − rhs`, the order `SnrService`
    /// relies on; swapped operands give −20 dB.
    #[test]
    fn snr_is_dbm_difference() {
        let pr = DecibelMilliwatt(-80.0);
        let n = DecibelMilliwatt(-100.0);
        let snr: Decibel = pr - n;
        assert_relative_eq!(snr.value(), 20.0, epsilon = 1e-4);
    }

    /// from_power_ratio(0) → −∞; from_power_ratio(negative) → NaN.
    ///
    /// **Why:** the doc promises these values, which a caller can test for.
    /// Clamping to a finite floor, or taking the absolute value of a negative
    /// ratio, would hand back a plausible number instead.
    #[test]
    fn power_ratio_degenerate_inputs() {
        assert!(Decibel::from_power_ratio(0.0).value().is_infinite());
        assert!(Decibel::from_power_ratio(0.0).value() < 0.0);
        assert!(Decibel::from_power_ratio(-1.0).value().is_nan());
    }

    /// from_milliwatts(0) → −∞; from_milliwatts(negative) → NaN.
    ///
    /// **Why:** the same promise as for `from_power_ratio`, for absolute
    /// levels: a clamp or an absolute value would make zero or negative
    /// power look like a real level.
    #[test]
    fn milliwatts_degenerate_inputs() {
        assert!(DecibelMilliwatt::from_milliwatts(0.0).value().is_infinite());
        assert!(DecibelMilliwatt::from_milliwatts(0.0).value() < 0.0);
        assert!(DecibelMilliwatt::from_milliwatts(-1.0).value().is_nan());
    }

    /// Sum cascades a gain chain: 3 + 2 − 1 = 4 dB.
    ///
    /// **Why:** `Σ dB` must add every term from 0 dB; a fold that counted the
    /// first term twice, or dropped the negative one, gives 7 or 5 dB.
    #[test]
    fn sum_cascades_gains() {
        let net: Decibel = [Decibel(3.0), Decibel(2.0), Decibel(-1.0)]
            .into_iter()
            .sum();
        assert_relative_eq!(net.value(), 4.0, epsilon = 1e-9);
    }

    /// Display renders the unit suffix and honours precision flags.
    ///
    /// **Why:** a Display that ignored the flags would print `3.014 dB`, and
    /// swapped suffixes would label a power as a ratio.
    #[test]
    fn display_formats_with_units() {
        assert_eq!(format!("{:.1}", Decibel(3.014)), "3.0 dB");
        assert_eq!(format!("{:.1}", DecibelMilliwatt(30.0)), "30.0 dBm");
    }

    /// Amplitude ratio round-trip: 10 V/V → 20 dB → 10 V/V.
    ///
    /// **Why:** amplitude ratios take 20·log₁₀; the power factor 10 would
    /// give 10 dB for a tenfold voltage, and a round trip mixing the two
    /// would not return 10.
    #[test]
    fn amplitude_ratio_round_trip() {
        let db = Decibel::from_amplitude_ratio(10.0);
        assert_relative_eq!(db.value(), 20.0, epsilon = 1e-3);
        assert_relative_eq!(db.to_amplitude_ratio(), 10.0, epsilon = 1e-3);
    }
}
