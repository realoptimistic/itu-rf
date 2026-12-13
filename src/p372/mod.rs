//! ITU-R P.372-16 — Radio noise.
//!
//! | Submodule | Recommendation section | Computes |
//! |---|---|---|
//! | [`sky_noise`] | § 3.1 eqs. 10–11, § 4.1 eq. 13 | Sky noise temperature from the galactic background and atmospheric emission |
//! | [`man_made_noise`] | § 6.1 Tables 1–2, eq. 15 | Man-made noise figure and temperature by environment category; stated for 0.3–250 MHz (City, Residential, Rural) and 0.3–30 MHz (Quiet rural, § 6.1.1 and Fig. 39), extrapolated outside |
//! | [`combination`] | § 7.1 eqs. 16–24 | Lognormal combination of concurrent noise sources into a median and decile spread |
//!
//! # Attribution
//!
//! The coefficients in these submodules are published by the International
//! Telecommunication Union in Recommendation ITU-R P.372-16 (08/2022) and are
//! reproduced with attribution for the sole purpose of implementing that
//! Recommendation. See the `NOTICE` file at the repository root. Later
//! revisions of P.372 exist; this crate implements revision 16.

pub mod combination;
pub mod man_made_noise;
pub mod sky_noise;

pub use combination::{
    AtmosphericOffsetK, CombinedNoise, NoiseCombinationInput, combine_noise_figures,
};
pub use man_made_noise::{ManMadeNoise, ManMadeNoiseDeviations, NoiseEnvironment};
pub use sky_noise::{SkyNoiseTemperature, sky_noise_temperature};
