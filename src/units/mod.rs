//! Typed quantities used across the crate.
//!
//! SI quantities are [`uom`] `f64` aliases, re-exported here so that call
//! sites never name `uom` directly. Decibels are not SI and uom does not model
//! logarithmic units, so [`log_units`] defines them as newtypes with
//! type-level arithmetic rules.
//!
//! ```
//! use itu_rf::units::{Frequency, gigahertz};
//!
//! let carrier = Frequency::new::<gigahertz>(12.0);
//! assert_eq!(carrier.get::<gigahertz>(), 12.0);
//! ```

pub mod log_units;

pub use log_units::{Decibel, DecibelMilliwatt};

pub use uom::si::angle::{degree, radian};
pub use uom::si::f64::{Angle, Frequency, Length, Velocity};
pub use uom::si::frequency::{gigahertz, hertz, megahertz};
pub use uom::si::length::meter;
pub use uom::si::velocity::meter_per_second;

/// Speed of light in vacuum (m/s): exact, because the SI metre has been
/// defined from it since the 17th CGPM (1983). Not an ITU-R constant.
pub(crate) const SPEED_OF_LIGHT_M_PER_S: f64 = 299_792_458.0;
