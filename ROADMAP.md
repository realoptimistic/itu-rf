# Roadmap

What is implemented, what is next, and what each addition would need.

Recommendations are grouped by **what they depend on**, because that — not the application — is
what determines the order they can realistically land in.

Only the Recommendations under Implemented, at the revisions listed there and in `NOTICE`, are a
source of anything in this crate. Every other Recommendation named below is a pointer: nothing is
taken from it until it is implemented and added to `NOTICE`.

## Implemented

| Recommendation | Module | Notes |
|---|---|---|
| P.676-13 — attenuation by atmospheric gases | `p676` | Annex 1: the specific attenuation line by line (§ 1, `specific_attenuation`, 1–1 000 GHz), and the slant path through a vertical profile (§ 2.2, `LayeredAtmosphere` and `CachingLayeredAtmosphere`, 1–1 000 GHz), with the bending and the excess path length, through a P.835-7 profile or a caller's table of levels (`TabulatedProfile`). The single-layer model (`ClearAirAtmosphere`, 1–350 GHz): terrestrial paths by Annex 1 § 2.1, and slant paths from the equivalent heights of the instantaneous methods of Annex 2 (§ 1.1 and § 2.1), with the oxygen one from the caller or from the data file behind the `p676-annex2` feature. What is missing is listed under Known gaps. |
| P.838-3 — specific attenuation due to rain | `p838` | Includes the eq. 4/5 elevation-and-polarisation correction. The caller supplies the rain height. |
| P.372-16 — radio noise | `p372` | § 3.1/§ 4.1 sky noise, § 6.1 man-made noise, § 7.1 lognormal combination. |
| P.526-16 — diffraction | `p526` | § 4.1 single knife-edge (eq. 31); § 3.2 smooth spherical Earth and § 4.5 general terrestrial path from a terrain profile, both accepted from 10 MHz. § 4, which holds § 4.1 and § 4.5, says its methods apply mainly above 30 MHz; that is not checked. |
| P.835-7 — reference atmospheres | `p835` | Annex 1 (the ITU-R reference atmosphere) and Annex 2 (the seasonal reference atmospheres, by latitude) as temperature, pressure and water-vapour profiles from 0 to 100 km. The P.676-13 Annex 1 § 2.2 layered slant path, `p676::LayeredAtmosphere` and `p676::CachingLayeredAtmosphere`, reads them. The Annex 3 profile maps are separately distributed data and are not implemented; a caller who has one of their profiles, or any other table of levels, passes it as a `p676::TabulatedProfile`. Its levels lie from 0 km (mean sea level) to 1 000 km, so a table for a site below mean sea level leaves out the levels below 0 km, or starts at 0 km. |
| P.453-14 — radio refractive index | `p453` | § 1 eqs. 1–2, the refractive index formula. § 2 onwards is not implemented; its refractivity statistics in §§ 2.2, 3.1 and 3.2 are digital maps in its supplement file (see below). The P.676-13 Annex 1 § 2.2 layered slant path uses it at each node of its integral and in each layer of its layer sum. |

## Self-contained — implementable today

These need no external data beyond what the Recommendation prints, so they can land without
solving any data-distribution question. Where a method needs a value that the Recommendation
leaves to the user, such as a terrain profile or a clutter type, the caller supplies it.

| Recommendation | Adds |
|---|---|
| P.525-4 — free-space attenuation (superseded; see Revisions below) | Re-bases the existing `link::fspl` on its ITU-R statement rather than the bare Friis form |
| P.840-9 — cloud and fog attenuation | Cloud and fog attenuation from 1 to 200 GHz, for a liquid water content the caller supplies. The liquid-water maps are separately distributed data. |
| P.1057-7 — probability distributions | Normal, log-normal and Rice distribution functions. P.528-5 and P.840-9 take the inverse complementary normal Q⁻¹ from it. |
| P.2108-1 — clutter loss (superseded; see Revisions below) | A terminal correction for a caller-given clutter type (§ 3.1), and statistical clutter loss for terrestrial and Earth–space paths (§ 3.2, § 3.3) |

## Blocked on an ITU digital data product

Each of these depends on a data file or digital map that the ITU distributes separately and that,
like the P.676-13 Annex 2 table, may be an "integral part" of its Recommendation. The pattern this
crate uses is fixed: **ship the parser, not the data** — an optional feature, with the user
supplying the file. See `NOTICE`.

| Recommendation | Needs |
|---|---|
| P.453-14 — refractivity statistics | The statistics of the surface refractivity and of the refractivity gradients (N_wet, ΔN, the gradient in the lowest 65 m) are digital maps in the Recommendation's supplement file. Its § 1 formula needs no data and is implemented (see above). |
| P.837-8 + P.839-4 — rain rate and rain height | Digital maps; would give the rain rate and the rain height for a location, which `p838` takes from the caller |
| P.528-5 — aeronautical propagation | The integral software and tabulated values in its supplement file, which P.528-5 recommends for generating its air-ground and air-air loss values. Its Annex 2 method also traces rays with P.676-12 Annex 1 through the P.835-6 reference atmosphere, revisions other than those implemented or planned here. |
| P.1546-6 — point-to-area, 30–4000 MHz | The field-strength tabulations distributed by the Radiocommunication Bureau, which P.1546-6 Annex 1 § 3 intends computer implementations to use in place of the printed curves |
| P.2145 — maps of surface pressure, temperature and water-vapour statistics | Digital maps; the P.676-13 Annex 2 statistical slant-path methods (§ 1.2, § 2.3, § 2.4) take their input statistics from long-term local data or from these maps. P.676-13 cites P.2145 without a revision; which revision to implement is still to be checked. |

## Terrain paths that also need ITU maps

These take a terrain profile along the path, which the caller supplies as for P.526-16, together
with per-point inputs such as radio-climatic zones and, for P.452-18 and P.1812-8, clutter along
the path. They also need digital maps from each Recommendation's supplement file, which follow the
parser-not-data pattern above.

| Recommendation | Adds |
|---|---|
| P.452-18 — surface-station interference | Interference prediction between stations on the Earth's surface |
| P.1812-8 — terrain-specific VHF/UHF, 30 MHz–6 GHz | Point-to-area field strength from the terrain profile, for given time and location percentages |
| P.2001-6 — general model, 30 MHz–50 GHz | Unified all-mechanism terrestrial prediction. The long-term target. |

## Known gaps in what is implemented

- **P.676-13 Annex 2 slant paths** need the Part 1 coefficient table, which this crate does not
  distribute. Available via the `p676-annex2` feature with a user-supplied file, or approximated
  with `ClearAirAtmosphere::with_oxygen_equivalent_height`. See the README.
- **P.676-13 Annex 2 § 2.2**, the water-vapour method through the coefficient K_V, is not
  implemented. It needs the integrated water vapour content beside the surface values, and the
  Part 2 data file, which P.676-13 also calls an integral part of the Recommendation.
- **P.676-13 Annex 2 statistical methods** (§ 1.2, § 2.3, § 2.4) are not implemented; the last row
  under Blocked on an ITU digital data product says what their input statistics need.
- **P.676-13 Annex 1 § 3 and § 4**, the dispersive effects and the downwelling and upwelling
  brightness temperatures, are not implemented. Nor is the conversion of § 2.2.3 (eqs. 21a and 21b)
  from the apparent elevation at a space station: the layered methods take the angle at the lower
  endpoint.
- **P.676-13 at a raised lower endpoint, single-layer model.** `ClearAirAtmosphere` uses the surface
  temperature and water-vapour pressure unchanged at the lower endpoint's altitude, this crate's
  approximation. It overstates the water-vapour loss once that endpoint is raised, on slant and
  horizontal paths alike: at 22.235 GHz 2.7 times with the lower endpoint at 2 km and 132 times at
  10 km, against the same calculation with the vapour reduced by a 2 km scale height.
  `LayeredAtmosphere` and `CachingLayeredAtmosphere` read their profile at each height along the
  ray, through the same `RfAtmosphereProvider` call. See [docs/p676-13.md](docs/p676-13.md).
- **P.676-13 layered path.** [docs/p676-13.md](docs/p676-13.md) and the documentation of
  `LayeredAtmosphere` describe each of these limits and give its measured extent.
  - *Which ray.* Where a duct, a layer of strong gradient or a step of the profile lets several rays
    join the two endpoints, `between` returns the one that leaves the lower endpoint at the greatest
    apparent elevation. That is a choice by geometry: which ray carries the most power depends on
    how each spreads, which the method does not follow. In three documented cases its scan of the
    dipping rays returns a lower ray, or `None`.
  - *The radio horizon* is that of the profile's own refraction: in the global profile 3.7 % beyond
    the 4/3-Earth horizon near the surface, and 1.1 % short of it between two endpoints at 10 km. A
    horizon worked out over an effective Earth radius can differ from it, and inside a surface duct
    a nearly level link has no ray at any range.
  - *Steps of the profile.* The seasonal P.835-7 profiles step at round heights (8.5, 10, 13, 15 and
    17 km), the global one by at most 4.6 mm, from 11.019 km up. Next to a step some ranges and some
    nearly level elevations have no ray, since the method's rays do not reflect at a step up and a
    step down acts as a duct of no thickness. An endpoint on a step reads the profile just above it
    for a climb and just below it for a dip, this crate's rule.
  - *Trapping layers.* Rays that pass the least n·r of a trapping layer nearly level reach ever
    farther, so neighbouring `f64` elevations reach ranges millimetres to kilometres apart. A range
    that none reaches within 1 mm is `None`: `Some` and `None` alternate over bands of range. The
    far end of such a ray is known only to the rounding of the profile's refractivities, millimetres
    as a rule and as much as 0.7 km for a 5 km link from 10 µm above the least value.
  - *Thin layers.* A layer of strong gradient, a trough or a duct thinner than about the spacing of
    the heights the integral checks, which is about 1 % of the height, is resolved only in part or
    goes unseen. Next to the sharp base of a trapping layer only metres thick, rays that turn or end
    there can be millimetres to metres off.
  - *Cost.* `LayeredAtmosphere` runs the line sums at every node of its integral, 224 times from the
    surface to a 100 km top. `CachingLayeredAtmosphere` traces the same rays, bit for bit, and takes
    γ from a table per frequency, within a stated bound of 5 × 10⁻⁷ of the attenuation. Above the
    global profile's 11.019 km step, next to the steps of the seasonal profiles and through ducts,
    `between` traces several times as many rays. The cost of both models grows with the height of
    the profile's top, which they read up to 1 000 km at most (`None` above).
  - *Tables of levels.* Every level of a `TabulatedProfile` is a listed breakpoint. That keeps the
    integral accurate, but a call costs more the more levels lie below the upper end of its path,
    and through 1 000 levels `between` can reach its cap of 1 000 traces. A dry level among moist
    ones slows the cached model; a trace of water vapour in place of 0 avoids that. A table resolves
    a layer only as finely as its levels do. One whose top lies well below 100 km ends in a step
    down of n·r there, above which rays that reach it nearly level have no path.
  - *The printed layer sum.* `slant_path_layer_sum` and `earth_space_layer_sum` evaluate eq. 13 as
    § 2.2.1 prints it, a discretisation of the integral that the other methods evaluate. At 1° and
    above it is off by about 10⁻⁵ of the attenuation from the surface of the global profile, and by
    up to 4 × 10⁻³ from a raised lower endpoint. Toward 0° it is off by far more: up to 14 % at 0°
    on a span within one printed layer. A layer that straddles a step of a seasonal profile takes
    one side's values for all of it, which can cost a path most of its attenuation. The two methods
    stop at 0°, with no dipping path of § 2.2.2.
- **P.838-3** takes the rain height from the caller instead of deriving it from the P.839-4
  0 °C isotherm map. The rain is uniform from 0 m up to that height, and the path through it is
  the straight chord with no path-reduction factor; both are this crate's approximation.
- **P.372-16**: atmospheric noise due to lightning (§ 5.1), the noise that space stations receive
  from the atmosphere and the Earth's surface (§ 3.2), the Sun, the Moon and the other discrete
  sources of § 4.1, and indoor man-made noise (§ 6.2) are not implemented. The galactic term is the
  median of eq. 13 alone, with no sky map and no shielding by the ionosphere. Eqs. 10, 13 and 15 are
  evaluated at any positive frequency, outside the ranges that P.372-16 states them for as well,
  which is this crate's extrapolation.
- **P.526-16**: eq. 30 (the exact Fresnel form), the nomograms of § 3.1.2, §§ 4.2–4.4, the
  Earth–space method of § 4.6, and §§ 5–6 are not implemented. Below 10 MHz, P.526-16 § 3 refers
  to a ground-wave program in Recommendation ITU-R P.368, from which this crate implements nothing.
- **Revisions.** On the ITU's lists in December 2026, P.372-16 had been superseded by P.372-17
  (08/2024) and then by P.372-18 (09/2026); the other five implemented revisions were the editions
  in force. Of the planned rows above, P.525-4 had been superseded by P.525-5 (11/2024) and P.2108-1
  by P.2108-2 (11/2026); those rows still describe the edition they name, and the section numbers of
  P.2108-1 may not hold in its successor. Check for a newer edition before implementing any row.
  Revision bumps are tracked separately from new Recommendations.

## Performance work

Two speed-ups of the P.676-13 layered path are possible and not scheduled; each would be a change
of its own, measured with `benches/p676.rs`.

- **A faster search for the grazing height of eq. 20.** The searches for the grazing heights of the
  dipping rays take a third to a half of a warm `CachingLayeredAtmosphere::between`. A faster root
  search would not be bit-identical: in this crate's measurement it moved the far end of about
  0.4 % of dips by up to 1.6 mm.
- **Stopping the scan of `between` sooner from about 11 to 25 km.** Above the global profile's
  11.019 km step the test that lets one bracket decide fails, and the scan traces about 18 rays per
  call in sight where one bracket traces about 7. A bound that each traced ray is checked against
  could end the scan after about 8.

## Validation

None of this crate's tests comes from the official ITU-R SG3 validation-example suite. The README
lists the values printed in the Recommendations that the tests compare results with. Running the SG3
examples and reporting the results would be a significant credibility improvement and is an open
invitation — see `CONTRIBUTING.md`.
