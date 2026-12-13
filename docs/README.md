# ITU-R model documentation

> **ITU-R attribution.** This document describes an independent implementation of a Recommendation
> published by the International Telecommunication Union. It is not affiliated with or endorsed by
> the ITU, and the Recommendation is authoritative. Constants quoted here are reproduced with
> attribution for the purpose of documenting that implementation. See the repository `NOTICE`.

One markdown file per ITU-R Recommendation implemented in `itu-rf`.
Each file documents the algorithm, the ITU-R constants the implementation reproduces —
and, for the P.676-13 Annex 2 coefficient file, the data this crate deliberately does not
ship — the design decisions, and the test references for that model. This index is the
map; keep it current when adding a doc.

## File-naming convention

```
p<number>-<version>[-<topic>].md
```

- `<number>-<version>` matches the Recommendation (e.g. `p676-13.md`, `p838-3.md`).
- Append a `-<topic>` suffix only when one Recommendation is split across several docs
  because it backs distinct entry points (P.372-16 below).
- Lowercase, hyphen-separated. The redundant `ITU_R_`/`ITU-R ` prefix is dropped — every
  doc in this folder is an ITU-R model.

## Implemented

| Recommendation | Doc | Backing source | Public API |
|---|---|---|---|
| [P.676-13](https://www.itu.int/rec/R-REC-P.676/en) (08/2022) — clear-air gas attenuation (1–350 GHz), the Annex 1 § 1 specific attenuation on its own (1–1 000 GHz), and the Annex 1 § 2.2 layered slant path from an apparent elevation angle or from two endpoints and a range, the elevation solved by this crate (1–1 000 GHz), exact or with γ from a table per frequency, through a P.835-7 reference atmosphere or a caller's table of levels (§ 5, whose rules this crate applies to any table) | [p676-13.md](p676-13.md) | `src/p676/mod.rs`, `src/p676/data.rs`, `src/p676/cache.rs`, `src/p676/layered.rs`, `src/p676/layered/integral.rs`, `src/p676/layered/tables.rs`, `src/p676/layered/caching.rs`, `src/p676/profile.rs`, `src/p676/annex2.rs` (feature `p676-annex2`) | `ClearAirAtmosphere`, `CachingClearAirAtmosphere`, `specific_attenuation`, `SpecificAttenuation`, `LayeredAtmosphere`, `CachingLayeredAtmosphere`, `LayeredPathBreakdown`, `TabulatedProfile`, `TabulatedProfileError`; `Annex2Coefficients`, `Annex2Error` (feature `p676-annex2`) |
| [P.838-3](https://www.itu.int/rec/R-REC-P.838/en) (03/2005) — specific rain attenuation | [p838-3.md](p838-3.md) | `src/p838/mod.rs`, `src/p838/data.rs` | `RainAtmosphere<A>` |
| [P.372-16](https://www.itu.int/rec/R-REC-P.372/en) (08/2022) — sky noise temperature | [p372-16-sky-noise.md](p372-16-sky-noise.md) | `src/p372/sky_noise.rs` | `sky_noise_temperature` |
| [P.372-16](https://www.itu.int/rec/R-REC-P.372/en) (08/2022) §6.1 — man-made noise (stated for 0.3–250 MHz, Quiet rural 0.3–30 MHz; extrapolated outside) | [p372-16-man-made-noise.md](p372-16-man-made-noise.md) | `src/p372/man_made_noise.rs` | `ManMadeNoise` |
| [P.372-16](https://www.itu.int/rec/R-REC-P.372/en) (08/2022) §7.1 — lognormal noise combination | [p372-16-noise-combination.md](p372-16-noise-combination.md) | `src/p372/combination.rs` | `combine_noise_figures` |
| [P.526-16](https://www.itu.int/rec/R-REC-P.526/en) (11/2025) § 4.1, § 3.2, § 4.5 — knife-edge, smooth-Earth and general-path diffraction | [p526-16.md](p526-16.md) | `src/p526/mod.rs`, `src/p526/smooth_earth.rs`, `src/p526/terrestrial_path.rs` | `diffraction_parameter`, `fresnel_kirchhoff_loss`, `SphericalEarth`, `GeneralPathBreakdown` |
| [P.835-7](https://www.itu.int/rec/R-REC-P.835/en) (08/2024) Annexes 1 and 2 — reference atmospheres, read by the P.676-13 layered slant path | [p835-7.md](p835-7.md) | `src/p835/mod.rs`, `src/p835/global.rs`, `src/p835/seasonal.rs`; the trait in `src/atmosphere.rs` | `ReferenceAtmosphere`, `ReferenceAtmosphereError`, `Season`, `VerticalProfile`, `ProfilePoint` |
| [P.453-14](https://www.itu.int/rec/R-REC-P.453/en) (08/2019) § 1 — the radio refractive index formula, used by the P.676-13 layered slant path | [p453-14.md](p453-14.md) | `src/p453/mod.rs` | `radio_refractivity`, `refractive_index` |

**P.676-13 Annex 2 is a parser, not a table.** The Annex 2 Part 1 oxygen equivalent-height
coefficient file (`R11010000020001TXTM.txt`) is called "an integral part of this
Recommendation" by P.676-13 Annex 2 § 1.1, and is **not** distributed with this crate.
`src/p676/annex2.rs` holds the crate's own parser, behind the optional
`p676-annex2` feature; you obtain the file from the ITU, at the address that Annex 2 § 1.1
gives for the data files (<https://www.itu.int/oth/R1101000002/en>), and supply it to
`ClearAirAtmosphere::with_annex2_data`. Without it, the single-layer model's slant paths need
an explicit `ClearAirAtmosphere::with_oxygen_equivalent_height` or return `None`. Annex 1 (the
line-by-line specific attenuations), the closed-form water vapour equivalent height h_w
(Annex 2 eq. 37), horizontal path integration and the layered slant path of Annex 1 § 2.2
(`LayeredAtmosphere`, `CachingLayeredAtmosphere`) need no data file. [p676-13.md](p676-13.md)
records the split in full.

## Planned

[../ROADMAP.md](../ROADMAP.md) lists the Recommendations planned next, grouped by what each one
depends on. When one lands, its doc is added here under **Implemented**, with its backing source
and public API.
