# itu-rf

Radio propagation and radio-noise models from the ITU-R P-series Recommendations, in Rust.

> **Independent implementation.** This crate is not affiliated with, endorsed by, or approved by the
> International Telecommunication Union. The Recommendations themselves are authoritative — where
> this crate and a Recommendation disagree, the Recommendation is right and this crate has a bug.
> Obtain them from <https://www.itu.int/>. See [`NOTICE`](NOTICE).

## Recommendations implemented

| Module | Recommendation | Covers |
|---|---|---|
| `p676` | ITU-R P.676-13 (08/2022) | Attenuation by atmospheric gases, line by line (Annex 1: 44 O₂ and 35 H₂O lines). A single-layer model for 1–350 GHz; for 1–1 000 GHz, the specific attenuation on its own and the Annex 1 § 2.2 slant path through a vertical profile, with ray bending and excess path length |
| `p838` | ITU-R P.838-3 (03/2005) | Specific attenuation due to rain, with the elevation/polarisation correction |
| `p372` | ITU-R P.372-16 (08/2022) | Sky noise, man-made noise by environment, and lognormal noise combination |
| `p526` | ITU-R P.526-16 (11/2025) | Diffraction: a single knife-edge obstacle, and paths over a smooth Earth or sampled terrain from 10 MHz |
| `p835` | ITU-R P.835-7 (08/2024) | Reference atmospheres: temperature, pressure and water-vapour profiles from 0 to 100 km above mean sea level (Annexes 1 and 2), which the P.676-13 layered slant path reads |
| `p453` | ITU-R P.453-14 (08/2019) | The radio refractive index and refractivity from the dry-air pressure, the water-vapour pressure and the temperature (§ 1); the refractivity maps are not implemented |

This crate tracks those revisions and no others. In December 2026 five of them were the editions in
force; P.372-16 had been superseded, by P.372-17 (08/2024) and then by P.372-18 (09/2026).

A `link` module carries the generic RF algebra needed to assemble a budget — free-space path loss,
Doppler shift, thermal-noise SNR, polarisation mismatch. **That module is not ITU-R material**; it is
textbook radio engineering, included so you don't need a second crate for a complete link budget.

## Usage

```text
cargo add itu-rf
```

The crate needs Rust 1.85 or later. It has one dependency, [`uom`](https://docs.rs/uom), and one
optional feature, `p676-annex2`, which is off by default and described further down.

```rust
use itu_rf::prelude::*;
use itu_rf::units::{Frequency, gigahertz};

let conditions = AtmosphericConditions::default(); // 1 013.25 hPa, 15 °C, 60 % RH, no rain
let atmosphere = ClearAirAtmosphere::new();

// 30 GHz, 10 km horizontal path at sea level.
let loss = atmosphere.one_way_loss(
    Frequency::new::<gigahertz>(30.0),
    0.0, 0.0, 10_000.0,
    &conditions,
);
assert!(loss.is_some());
```

Rain layers on top of any `RfAtmosphereProvider`, such as the clear-air model:

```rust
use itu_rf::prelude::*;

let wet = RainAtmosphere {
    inner:          ClearAirAtmosphere::new(),
    // Top of the rain layer at this site (km above sea level). There is no
    // default: the rain height belongs to the site.
    rain_height_km: 3.5,
    polarisation:   Polarisation::Horizontal,
};
```

A slant path through the layers of a vertical profile (P.676-13 Annex 1 § 2.2) starts from the
apparent elevation angle at its lower end, and gives the ray's bending and excess path length with
the attenuation:

```rust
use itu_rf::prelude::*;
use itu_rf::units::{Frequency, gigahertz};

// A station 100 m above mean sea level, 15° above the horizon, to space,
// through the ITU-R P.835-7 reference atmosphere.
let path = LayeredAtmosphere::default()
    .earth_space(Frequency::new::<gigahertz>(20.0), 100.0, 15.0)
    .expect("a ray the method covers");
println!("{:.2} dB, bending {:.2} mrad", path.attenuation.value(), path.bending_rad * 1e3);
```

Given two altitudes and the straight-line range instead, the crate solves for the refracted ray that
joins the endpoints (its own step, not part of P.676-13), so the layered model is an
`RfAtmosphereProvider` too. It takes the atmosphere from its profile and reads nothing from the
conditions; rain can be layered on top:

```rust
use itu_rf::prelude::*;
use itu_rf::units::{Frequency, gigahertz};

let wet = RainAtmosphere {
    inner:          LayeredAtmosphere::default(),
    rain_height_km: 3.5,
    polarisation:   Polarisation::RightCircular,
};
let rain = AtmosphericConditions { rain_rate_mm_hr: 10.0, ..Default::default() };

// A ground station at 50 m and an aircraft at 9 km, 120 km apart.
let loss = wet.one_way_loss(Frequency::new::<gigahertz>(20.0), 50.0, 9_000.0, 120_000.0, &rain);
assert!(loss.is_some());
// Beyond the radio horizon no ray joins the endpoints: `None`, not 0 dB.
assert!(wet.one_way_loss(Frequency::new::<gigahertz>(20.0), 0.0, 0.0, 30_000.0, &rain).is_none());
```

Your own profile, such as a radiosonde sounding, goes in as a `TabulatedProfile`: heights above mean
sea level with the temperature, the total pressure and the water-vapour density at each. It is read
between the levels by the rules of P.676-13 Annex 1 § 5, which this crate applies to any table, and
its lowest level is the ground. For many paths through one profile, `CachingLayeredAtmosphere`
traces the same rays as `LayeredAtmosphere` and takes the specific attenuation from a table it
builds once per frequency:

```rust
use itu_rf::prelude::*;
use itu_rf::units::{Frequency, gigahertz};

// A sounding from a station 1.2 km above mean sea level: height (km), and
// temperature (K), total pressure (hPa) and water-vapour density (g/m³).
let sounding = TabulatedProfile::new(
    vec![1.2, 2.0, 3.0, 5.0, 10.0, 20.0, 30.0],
    vec![
        ProfilePoint::new(284.0, 878.0, 8.0),
        ProfilePoint::new(279.0, 795.0, 6.0),
        ProfilePoint::new(273.0, 701.0, 4.0),
        ProfilePoint::new(260.0, 540.0, 1.5),
        ProfilePoint::new(228.0, 265.0, 0.1),
        ProfilePoint::new(217.0, 55.0, 0.0),
        ProfilePoint::new(227.0, 12.0, 0.0),
    ],
)
.expect("heights increasing, values valid");
let atmosphere = CachingLayeredAtmosphere::new(sounding);
let f = Frequency::new::<gigahertz>(22.235);

// From the station to an aircraft at 8 km, 100 km away.
let link = atmosphere.between(f, 1_200.0, 8_000.0, 100_000.0);
// From the station, 5° above the horizon, up to 12 km.
let climb = atmosphere.slant_path(f, 1_200.0, 12_000.0, 5.0);
assert!(link.is_some() && climb.is_some());
assert_eq!(atmosphere.len(), 1); // one table of γ, for 22.235 GHz

// `None` means that no ray of the method joins the endpoints, as beyond the
// radio horizon or where only a ducted ray would: the model does not apply,
// which is never 0 dB. Two stations on the ground have no ray between them.
assert!(atmosphere.between(f, 1_200.0, 1_200.0, 30_000.0).is_none());
```

Diffraction over terrain (P.526-16 § 4.5) takes terrain heights that you supply; the crate bundles
no terrain data. Here too `None` means that the method does not apply, and the caller decides what
that means for the link:

```rust
use itu_rf::prelude::*;
use itu_rf::p526::FALLBACK_EFFECTIVE_RADIUS;
use itu_rf::units::{Frequency, megahertz};

// Terrain heights (m above sea level) every 2 km along a 20 km path.
let samples = HeightSamples::new(
    (0..=10).map(|i| f64::from(i) * 2_000.0).collect(),
    vec![80.0, 95.0, 120.0, 180.0, 240.0, 210.0, 150.0, 110.0, 90.0, 70.0, 60.0],
)
.expect("distances start at 0 m and increase");
let earth = SphericalEarth::horizontal(
    FALLBACK_EFFECTIVE_RADIUS, // 8 500 km, when nothing better is known for the path
    GroundConstants::new(15.0, 0.005).expect("valid ground constants"),
);

// Antennas 30 m and 10 m above the ground at the two ends.
match earth.general_path_loss(Frequency::new::<megahertz>(600.0), &samples, 30.0, 10.0) {
    // Loss in excess of free space: it goes in `LinkBudget::diffraction_loss`.
    Some(loss) => println!("diffraction loss {:.1} dB", loss.value()),
    // Below 10 MHz, or ground for which the Recommendation's K exceeds 1.
    None => println!("P.526-16 § 4.5 does not apply to this path"),
}
```

## Choosing a clear-air model

Two models implement `RfAtmosphereProvider` for clear air. They take the same call and assume
different things:

| | `ClearAirAtmosphere` | `LayeredAtmosphere` |
|---|---|---|
| Method | One layer: the specific attenuation at the lower endpoint, over the range on a horizontal path and over the P.676-13 Annex 2 equivalent heights on a slant path | P.676-13 Annex 1 § 2.2: the refracted ray through a vertical profile, over a spherical Earth |
| Frequency | 1–350 GHz | 1–1 000 GHz |
| Atmosphere | The `AtmosphericConditions` of each call: sea-level pressure, surface temperature and humidity | Its profile, a P.835-7 reference atmosphere or your table of levels; the conditions are not read |
| Slant paths | Need an oxygen equivalent height: a constant you choose, or the Annex 2 data file (see below) | Need nothing more |
| With a cache | `CachingClearAirAtmosphere` | `CachingLayeredAtmosphere` |

The single-layer model is the quicker one. It rests on approximations that are this crate's own, not
the Recommendation's:

- the Magnus formula for the saturation vapour pressure, and a fixed 8.5 km pressure scale height;
- a straight path over a flat Earth;
- the surface temperature and water-vapour pressure at every altitude. This overstates the
  water-vapour loss once the lower endpoint is raised: at 22.235 GHz, 2.7 times with that endpoint
  at 2 km and 132 times at 10 km, against the same calculation with the vapour thinned by a 2 km
  scale height. Take the layered model for a raised lower endpoint.

Two more approximations are this crate's own. `RainAtmosphere` takes uniform rain from 0 m up to the
rain height and a straight path through it, with no path-reduction factor. The P.372-16 noise
formulas are evaluated at any positive frequency, outside the ranges the Recommendation states them
for too.

The design notes under `docs/` in the source repository describe each model and its limits;
`ROADMAP.md` there lists the known gaps.

## `None`, and 0 dB

`None` means that a method does not apply to the call: above its frequency range, beyond the radio
horizon, on a slant path without the equivalent height it needs. It never stands for 0 dB.

Two limits give 0 dB instead of `None`: the clear-air models below 1 GHz, where P.676-13 starts, and
the rain term of `RainAtmosphere` outside the 1–1 000 GHz of P.838-3. Neither zero says that there
is no loss there.

## The Annex 2 slant-path method needs a data file you supply

The single-layer model of P.676-13 (`ClearAirAtmosphere`, `CachingClearAirAtmosphere`) needs the
oxygen equivalent height `h_o` for its **slant** paths. Annex 2 of the Recommendation takes it from
a coefficient table in a separate data file. Annex 2 § 1.1 calls that file *"an integral part of
this Recommendation"*, and no part of the Recommendation may be reproduced without written
permission of the ITU, so **this crate does not ship it**. A slant path returns `None` until you
supply `h_o` in one of the two ways below.

Everything else is unaffected: the Annex 1 line-by-line specific attenuations, the closed-form water
vapour equivalent height (Annex 2 eq. 37), horizontal path integration and the layered slant path of
Annex 1 § 2.2 (`LayeredAtmosphere`, `CachingLayeredAtmosphere`, above) need no data file.

For slant paths through the single-layer model, pick one (or take the layered model, which needs
neither):

```rust
use itu_rf::prelude::*;

// 1. Supply a representative equivalent height (km) for your band directly.
let atmosphere = ClearAirAtmosphere::with_oxygen_equivalent_height(5.0);
```

```text
# 2. Or enable the `p676-annex2` feature and supply the ITU's own data file.
#    Download R11010000020001TXTM.txt from the address that P.676-13 Annex 2
#    § 1.1 gives for the data files: https://www.itu.int/oth/R1101000002/en
cargo add itu-rf --features p676-annex2
```

```rust,ignore
let file = std::fs::File::open("R11010000020001TXTM.txt")?;
let atmosphere = ClearAirAtmosphere::with_annex2_data(std::io::BufReader::new(file))?;
```

The parser is this crate's own code and ships with the feature; only the data is yours to obtain.

## Units

Frequencies are typed: `Frequency` is a [`uom`](https://docs.rs/uom) SI quantity, re-exported from
`itu_rf::units` with `hertz`, `megahertz` and `gigahertz`, so you never name `uom` directly. The
`link` module also takes a typed `Length` and `Velocity`, and a linear polarisation holds its tilt
as an `Angle`.

Apart from decibels, every other quantity is a bare `f64` whose parameter or field name gives the
unit: `slant_range_m`, `rain_height_km`, `pressure_hpa`. Two things to watch:

- Altitudes and ranges are in metres; profile heights, the rain height and the oxygen equivalent
  height are in kilometres.
- `relative_humidity` is a fraction from 0 to 1, not a percentage.

Decibels are not SI and uom does not model logarithmic units, so `Decibel` and `DecibelMilliwatt`
are newtypes whose arithmetic encodes the real rules — `dBm − dBm = dB`, and `dBm + dBm`
deliberately does not compile.

## Accuracy and conformance

This crate has not been reviewed or validated by the ITU, and its tests are **not** the official
ITU-R Study Group 3 validation examples. Nothing here is "ITU-compliant" or "conformant".

Some tests compare results with values printed in the Recommendations:

- **P.838-3:** the rain coefficients with rows of its Table 5, and specific attenuation with values
  worked out from those rows.
- **P.372-16:** the man-made noise coefficients and decile deviations with its Tables 1 and 2.
- **P.676-13:** one oxygen specific attenuation with its Fig. 1; the Annex 1 § 2.2.1 layer grid with
  the layer count and last layer printed there; and, as a loose bound, zenith attenuations with its
  Fig. 4.
- **P.835-7:** the profiles with the surface values and the temperature at 86 km that its equations
  print.
- **P.453-14:** eq. 2 with the 0.02 % that its § 1 states for eq. 7.
- **P.526-16** has no worked example: its tests pin the symmetries its equations must have and
  statements its text makes about ranges and limits.

A few absolute values in the P.526-16 tests, and in those of the P.372-16 noise combination, come
from a second, unpublished implementation of the same equations, used to check this one; they are
this crate's own numbers, not ITU figures. The other tests check values worked out from the
equations or kept from the crate's own output as regression values, and pin guards, invariants such
as reciprocity, and physical sanity bounds.

The crate is offered as-is, without warranty of any kind — including, expressly, any warranty that
results obtained from it will conform to the associated Recommendation.

## Licence

Dual-licensed under either of [Apache License 2.0](LICENSE-APACHE) or [MIT](LICENSE-MIT), at your
option. That grant covers this crate's own code, tests and documentation. It does not — and cannot —
license ITU-copyrighted material; see [`NOTICE`](NOTICE) for what is reproduced here, under what
attribution, and what is deliberately not.
