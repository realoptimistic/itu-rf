//! Radio propagation and radio-noise models from the ITU-R P-series
//! Recommendations.
//!
//! This is an independent implementation. It is not affiliated with or
//! endorsed by the International Telecommunication Union, and the
//! Recommendations themselves are authoritative. See `NOTICE`.
//!
//! # Recommendations implemented
//!
//! | Module | Recommendation | Covers |
//! |---|---|---|
//! | [`p676`] | ITU-R P.676-13 (08/2022) | Clear-air attenuation by atmospheric gases, 1–350 GHz; the Annex 1 specific attenuation on its own from 1 to 1 000 GHz; the Annex 1 § 2.2 layered slant path from an apparent elevation angle or from two endpoints and a range (the elevation solved by this crate), with bending and excess path length, 1–1 000 GHz, through a P.835-7 reference atmosphere or a caller's table of levels (Annex 1 § 5, whose rules this crate applies to any table) |
//! | [`p838`] | ITU-R P.838-3 (03/2005) | Specific attenuation due to rain |
//! | [`p372`] | ITU-R P.372-16 (08/2022) | Sky noise, man-made noise, and noise combination |
//! | [`p526`] | ITU-R P.526-16 (11/2025) | Diffraction: a single knife-edge obstacle, and paths over a smooth Earth or sampled terrain from 10 MHz |
//! | [`p835`] | ITU-R P.835-7 (08/2024) | Reference atmospheres: temperature, pressure and water-vapour profiles from 0 to 100 km (Annexes 1 and 2), which the P.676-13 layered slant path reads |
//! | [`p453`] | ITU-R P.453-14 (08/2019) | The radio refractive index and refractivity from the dry-air pressure, the water-vapour pressure and the temperature (§ 1 eqs. 1 and 2) |
//!
//! # Supporting modules
//!
//! | Module | Contents |
//! |---|---|
//! | [`atmosphere`] | The [`RfAtmosphereProvider`](atmosphere::RfAtmosphereProvider) trait and validated [`AtmosphericConditions`](atmosphere::AtmosphericConditions); the [`VerticalProfile`](atmosphere::VerticalProfile) trait for height profiles of the atmosphere |
//! | [`earth`] | Validated inputs for paths over a curved Earth: [`EffectiveRadius`](earth::EffectiveRadius), [`GroundConstants`](earth::GroundConstants) and terrain [`HeightSamples`](earth::HeightSamples) |
//! | [`polarisation`] | Wave polarisation states, used by the P.838-3 H/V combination and by [`link::polarisation_mismatch_loss`] |
//! | [`link`] | Generic RF link algebra — free-space path loss, Doppler shift, thermal-noise SNR, polarisation mismatch. **Not ITU-R material**; included so a link budget can be assembled without a second crate. |
//! | [`units`] | Typed quantities: uom SI aliases plus decibel newtypes |

// docs.rs builds the documentation on nightly with `--cfg docsrs` (see
// Cargo.toml); this labels each feature-gated item with the feature it needs.
#![cfg_attr(docsrs, feature(doc_cfg))]

pub mod atmosphere;
pub mod earth;
pub mod link;
pub mod p372;
pub mod p453;
pub mod p526;
pub mod p676;
pub mod p835;
pub mod p838;
pub mod polarisation;
pub mod prelude;
pub mod units;

/// Compiles the code blocks in `README.md` as doctests, so the examples in it
/// cannot drift from the API. Not part of the public surface.
#[cfg(doctest)]
#[doc = include_str!("../README.md")]
struct ReadmeDoctests;
