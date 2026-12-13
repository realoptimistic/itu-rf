# Changelog

All notable changes to this project are documented here, following
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - 2026-12-13

### Added

One module per Recommendation, named for its number. The documentation of each item states its
ranges, its guards and what it returns outside them.

- **`p676`: ITU-R P.676-13, attenuation by atmospheric gases.**
  - `specific_attenuation`: the Annex 1 § 1 specific attenuations due to dry air and to water
    vapour, line by line over the 44 oxygen and 35 water-vapour lines with the dry-air continuum,
    from 1 to 1 000 GHz.
  - `ClearAirAtmosphere`: a single-layer model from 1 to 350 GHz. A horizontal path takes the
    specific attenuation over its range. A slant path takes the Annex 2 equivalent heights: the
    water-vapour one in closed form (eq. 37), the oxygen one from the caller, as a constant or from
    the Annex 2 Part 1 data file. Without either, a slant path is `None`.
  - The optional `p676-annex2` feature: a parser for the caller's own copy of that data file, and
    `ClearAirAtmosphere::with_annex2_data`, which reads it.
  - `CachingClearAirAtmosphere`: that model with its line-by-line step memoised for altitude bands
    of 10 m. It holds at most 65 536 entries by default and empties itself when full. `Clone` starts
    an empty cache, so that each thread can have its own.
  - `LayeredAtmosphere`: the Annex 1 § 2.2 slant path through a vertical profile, from 1 to
    1 000 GHz, with the attenuation, the bending and the excess path length. `slant_path` and
    `earth_space` take the apparent elevation at the lower endpoint, the negative elevations of
    § 2.2.2 included. `between` takes two altitudes and the straight-line range and solves for the
    ray that joins them, this crate's own step; through it the model is an `RfAtmosphereProvider`.
    All three evaluate the integral of eq. 11 numerically, and `None` means that no ray of the
    method joins the endpoints, as beyond the radio horizon. `slant_path_layer_sum` and
    `earth_space_layer_sum` give the printed layer sum of eq. 13 for elevations of 0° and above.
  - `CachingLayeredAtmosphere`: the same rays, bit for bit, for many calls through one profile, with
    the specific attenuation from a table per frequency. It states a bound of 5 × 10⁻⁷ of the exact
    attenuation and keeps 64 tables by default.
  - `TabulatedProfile`: a caller's table of levels as the profile, read between the levels by the
    rules of Annex 1 § 5 item 6, which this crate applies to any table. The lowest level is the
    ground, and nothing is extrapolated below it.
- **`p838`: ITU-R P.838-3, specific attenuation due to rain.** `RainAtmosphere` adds it, with the
  elevation and polarisation correction of eqs. 4 and 5, to the loss of any inner
  `RfAtmosphereProvider`. The caller supplies the rain height; there is no default. The path through
  the rain is this crate's approximation: a uniform layer, with no path-reduction factor.
- **`p372`: ITU-R P.372-16, radio noise.** `sky_noise_temperature` (§ 3.1 and § 4.1), `ManMadeNoise`
  by environment category (§ 6.1), and `combine_noise_figures`, the lognormal combination of § 7.1.
- **`p526`: ITU-R P.526-16, diffraction.**
  - A single knife-edge obstacle (§ 4.1): `diffraction_parameter` (eq. 26) and
    `fresnel_kirchhoff_loss` (eq. 31), which is `None` outside eq. 31's range (ν ≤ −0.78).
  - A smooth spherical Earth (§ 3.1.1 and § 3.2), from 10 MHz: `SphericalEarth::smooth_path_loss`,
    with the ground constants and the polarisation fixed by the constructor.
  - A general terrestrial path (§ 4.5), from terrain height samples and the antenna heights at the
    two ends, from 10 MHz: `SphericalEarth::general_path_loss`, and `general_path_breakdown` with
    the Bullington and smooth-Earth terms behind the result. § 4 says that its methods apply mainly
    above 30 MHz; that is not checked.
  - `FALLBACK_EFFECTIVE_RADIUS`, the 8 500 km that § 1 offers when nothing better is known. Nothing
    applies it by default.
- **`p835`: ITU-R P.835-7, reference atmospheres.** `ReferenceAtmosphere::global` (Annex 1, also the
  `Default`) and `seasonal` (Annex 2, for a latitude and a `Season`) give the temperature, the total
  pressure and the water-vapour density from mean sea level to 100 km. The layered P.676-13 models
  read them. The Annex 3 profile maps are not included.
- **`p453`: ITU-R P.453-14, the radio refractive index.** `radio_refractivity` (§ 1 eq. 2) and
  `refractive_index` (eq. 1). § 2 onwards, with its refractivity maps, is not included.

Supporting modules:

- `atmosphere`: two traits. Every atmospheric-loss model implements `RfAtmosphereProvider`, the
  one-way loss of a path given by two altitudes and a range, for an `AtmosphericConditions`;
  `TransparentAtmosphere` is the zero-loss provider. The layered models read a profile through
  `VerticalProfile`, with `ProfilePoint`. `&P`, `Box<P>` and `Arc<P>` implement either trait
  wherever `P` does, trait objects included.
- `earth`: validated inputs for paths over a curved Earth: `EffectiveRadius`, `GroundConstants` and
  `HeightSamples`.
- `link`: generic RF algebra (free-space path loss, Doppler shift, thermal-noise SNR, polarisation
  mismatch loss) and the `LinkBudget` that composes it. Not ITU-R material; included so that a
  complete budget needs no second crate.
- `polarisation`: `Polarisation`, which the P.838-3 correction and the mismatch loss read.
- `units`: `Frequency` and the other typed quantities of the API, and the `Decibel` and
  `DecibelMilliwatt` newtypes whose arithmetic encodes the dB rules.
- `prelude`: what most callers need, in one import. It holds no `uom` type (those come from `units`)
  and nothing behind a feature.

### Notes

- `None` means that a model does not apply to the call. It never stands for 0 dB.
- The oxygen equivalent height, the rain height, the effective Earth radius and the ground constants
  have no default: the caller supplies them.
- Every public error enum is `#[non_exhaustive]`, and so are its variants with named fields and the
  types `LayeredPathBreakdown`, `GeneralPathBreakdown`, `SpecificAttenuation` and `ProfilePoint`: a
  variant or a field can be added without a breaking change.
- The ITU-R P.676-13 Annex 2 Part 1 coefficient data file is **not** distributed with this crate.
  See `NOTICE`.
- The minimum supported Rust version is 1.85.
- `uom` is pinned to 0.36, although later versions exist, because its types appear in the public
  API. The bump will be a separate, separately-verified change before 1.0.

[0.1.0]: https://github.com/realoptimistic/itu-rf/releases/tag/v0.1.0
