# Contributing

Bug reports, Recommendations you would like implemented, and validation results are all welcome.

## What would help most

1. **Validation against the official ITU-R SG3 examples.** None of this crate's tests come from
   SG3's validation-example suite; the README lists what they compare results with. Running those
   examples and reporting the results is the single biggest credibility improvement available.
2. **A new Recommendation.** See `ROADMAP.md` — the self-contained ones need no ITU data file and
   are the easiest to land.
3. **Disagreements with a Recommendation.** If this crate and the ITU text disagree, the text is
   right. Please open an issue with the section and equation number.

## Ground rules

- **Never commit ITU data products.** See `NOTICE`. Coefficients printed in a Recommendation's own
  tables are reproduced with attribution; separately-distributed data files are not redistributed at
  all. If a Recommendation you are implementing depends on such a file, follow the P.676-13 Annex 2
  pattern: ship the parser behind an optional feature, and have the user supply the file.
- **Cite the equation.** Every constant and every formula carries a doc-comment naming the
  Recommendation, revision, annex/section and equation number it came from. This is what makes the
  crate auditable against the spec, and it is not optional. A module whose own doc-comment names
  the Recommendation and revision, as `//! ITU-R P.526-16 § 4.5: …` does, covers the bare "eq. N"
  and "§ N" in the item docs inside it. The pin applies to its own Recommendation only: a citation
  of any other one names it, with its revision, where it appears.
- **Pin the revision.** Cite `P.676-13`, not `P.676`. Revisions change numbers.
- **Other Recommendations are pointers only.** Anything the crate takes a constant, formula or
  default from is listed in `NOTICE`. A Recommendation that is not listed there may be named only
  as a pointer that says nothing is taken from it, with the revision that was checked
  (`P.840-9`). Leave the revision out only where the text repeats an implemented Recommendation's
  own unversioned reference and says so, as in "the ground-wave program that P.526-16 § 3 refers
  to in Recommendation ITU-R P.368".
- **No conformance claims.** "Implements", "follows", "based on" — never "compliant", "conformant",
  "certified", or "validated by the ITU".

## Adding a Recommendation

The existing modules are the template. One module per Recommendation, named for its number
(`p676`, not `gases`) — the number is the stable identifier and what engineers search for.

1. `src/pNNN/mod.rs` — the model. `src/pNNN/data.rs` for coefficient tables printed in the
   Recommendation, with an attribution header.
2. Pick the entry point. An atmospheric-loss model implements `RfAtmosphereProvider`, so it
   composes with the others; `RainAtmosphere` shows the decorator pattern for a model that layers
   on top of another. A model whose inputs `one_way_loss` cannot carry, such as a terrain profile
   or ground constants, gets its own entry point instead of a widened trait. A source of the
   atmosphere's temperature, pressure and water-vapour density against height implements
   `VerticalProfile`, as `p835` does.
3. `docs/pNNN-R.md` — the algorithm, the provenance of every embedded constant, the design
   decisions, and what each test anchors against. It opens with the ITU-R attribution block that
   every file in `docs/` carries. Add its row under Implemented in `docs/README.md`.
4. Move its row in `ROADMAP.md` to Implemented.
5. Add the Recommendation, with its revision and date, to `NOTICE`, and list there any source file
   that reproduces one of its printed tables, whole or in part (test reference rows count), with an
   attribution note where the table appears. The design doc from step 3 may quote those tables
   under its attribution block and is not listed. Constants taken from its equations are not
   listed; their doc-comments cite them.
6. Add it to the tables in `README.md` and `src/lib.rs`, the `description` in `Cargo.toml`, and
   `CHANGELOG.md`. Re-export user-facing items from `src/prelude.rs`, which holds no uom types and
   nothing feature-gated. A free function whose bare name a glob import could shadow, or later
   collide with, stays out of the prelude and is called through its module, as
   `p453::radio_refractivity`, `p453::refractive_index` and `p676::specific_attenuation` are (with
   `p676::SpecificAttenuation`, the result type of the last).
7. Make a new public error enum `#[non_exhaustive]`, and likewise each of its variants with named
   fields and any result struct that may gain a field. Adding a variant or a field is then not a
   breaking change; the errors' docs say so. A field added later must have every trait the type
   derives, because dropping a derive breaks callers too: `SamplesError` and `TabulatedProfileError`
   are `Copy` and `Eq`, so a variant of theirs can take another index or count, but not an `f64` or
   a `String`.
8. If it needs a separately distributed ITU data file, follow the P.676-13 Annex 2 pattern above.
   Tests that read the file take its path from an environment variable (`ITU_P676_ANNEX2_DATA` for
   the Annex 2 table) and skip when it is unset.

## Test assertion style

- **dB / dBm quantities** — `assert_abs_diff_eq!(got, expected, epsilon = 0.1)`. dB values are
  already on a logarithmic scale; "± 0.1 dB" is how RF engineers talk about precision.
- **Linear quantities** (Hz, W, K, m/s, …) —
  `assert_relative_eq!(got, expected, max_relative = 1e-3)`. Relative tolerance scales with the
  magnitude of the expected value. In the `approx` macros `epsilon` is always an absolute bound,
  `assert_relative_eq!` included; use `max_relative` for a relative one.
- **Boundary conditions** (`Decibel(0.0)`, `None`, infinities, enum variants) — strict `assert_eq!`
  or `assert!(x.is_infinite())`. Drift from an exact boundary is a real regression, not rounding.
- Every test carries a doc-comment saying **what it pins and why** — which specific wrong
  implementation it would catch. A test whose failure message does not tell you what broke is not
  finished.

## Invariants — do not "fix" these

**Decibel sign convention.** `free_space_path_loss`, `atmospheric_loss`, `diffraction_loss` and
`polarisation_mismatch_loss` are stored as *positive* magnitudes; `LinkBudget::received_power()`
subtracts them. Do not negate these fields. Only `atmospheric_loss` feeds the sky-noise
calculation: it is absorption, and diffraction is not.

**Doppler sign convention.** `f_d = −f_c · v_r / c`, positive `v_r` = receding = negative (red)
shift. Closing gives a blue shift. Flipping this means updating every closing-vs-receding test.

**`None` means that a model does not apply, never zero loss.** Library code never turns a `None`
into 0 dB, and callers must not conflate the two.

- The single-layer P.676-13 models return `None` above 350 GHz, for a range that is not positive,
  for a slant path with no oxygen equivalent height, and for a frequency, range, temperature,
  pressure, relative humidity or result that is NaN or infinite. The guards on the inputs all come
  before the sub-1 GHz shortcut to `Some(0 dB)`, and `CachingClearAirAtmosphere` repeats them before
  its cache lookup.
- The layered P.676-13 models return `None` above 1 000 GHz, for a non-finite frequency, range,
  altitude or elevation, for a profile outside the ground and top rules below, for a path with no
  ray, and for a negative attenuation, which only a profile far outside the conditions of P.676-13
  Annex 1 gives and which a link budget would count as a gain. These models have no shortcut: below
  1 GHz they solve the geometry first, so a path with no ray is `None` at every frequency.
- `RainAtmosphere` creates no `None` of its own and passes on its inner model's. Outside 1–1 000 GHz
  its rain term is 0 dB (`frequency_guard_below_1ghz` pins the lower limit).

**The layered P.676-13 models return `None` where no ray of their method joins the endpoints.**
`slant_path` and `earth_space`, which take an elevation, return `None` for a ray that reaches the
profile's ground, for a ducted ray, and for a dip that meets a step up of the profile where it
cannot level off: the method's rays do not reflect.

The two-endpoint form of `LayeredAtmosphere` and `CachingLayeredAtmosphere` accepts a ray that ends
within 1 mm of the far endpoint, along the sphere through it; a range up to 1 mm shorter than the
height difference is the vertical path. It returns `None`:

- beyond the radio horizon of the profile's own refraction, which is not that of an effective Earth
  radius;
- where only a ray that reaches the ground, or a ducted ray, would join the endpoints;
- over some ranges next to a height where the profile steps down, and next to the least n·r of a
  trapping layer;
- where its scan of the dipping rays steps over the only pair of joining rays, or reaches its cap of
  1 000 traces before it finds a ray.

Do not fill such a `None` with the nearest ray, the solver's last guess or a reflected ray. Two
repairs that suggest themselves fail: a layer sum rebuilt from the grazing height gives `None`s
inside the horizon, and a ray allowed to level off across a step misses its endpoint. The docs of
`LayeredAtmosphere` list the cases and their measured extent.

**The layered models stand on the profile's ground.** `VerticalProfile::surface_km` (0 km in the
P.835-7 profiles, the lowest level of a `TabulatedProfile`) is the Earth's surface of the method. An
altitude below it counts as on it, and `between` then takes the range as the chord between the
endpoints so placed. A ray that reaches it has no path. The layers of P.676-13 eq. 14, the
boundaries of eq. 15 and the integral's panels count from it. Nothing is read or extrapolated below
it: a caller whose station lies below a table's lowest level adds a level there.

The trait's docs state the contract. A profile whose ground does not lie from 0 km up to below its
top, or whose top is not finite or lies above 1 000 km, gives `None` from every entry point of both
layered models, and `CachingLayeredAtmosphere::new` reads nothing from it. The 1 000 km ceiling is
this crate's: the work and the tables grow with the top, whatever the path. `TabulatedProfile::new`
refuses a level outside 0 km to 1 000 km.

**An endpoint on a step takes this crate's side rule.** Which side of a jump an endpoint on it takes
in P.676-13 eq. 12 is this crate's rule, not the Recommendation's. An endpoint within 4 units in the
last place of a listed breakpoint where the profile steps is moved onto it. Climbs from it start
from the profile just above the step; dips, and any path that ends there, from just below it. The
value the profile returns at the breakpoint itself is never used there: it can lie off both sides,
and rays that started from it would mostly have no path near the horizontal.

**The layered models take one method and return the highest ray.** `slant_path`, `earth_space` and
the two-endpoint form all evaluate the integral of P.676-13 eq. 11, so the two-endpoint form gives
exactly what `slant_path` gives at the elevation it finds, bit for bit. The printed layer sum is
kept to the methods whose names end in `_layer_sum`, which stop at 0°.

Where several rays join the two endpoints, the two-endpoint form returns the one that leaves the
lower endpoint at the greatest apparent elevation, not the nearest to a first guess nor the one its
first bracket happens to find. Where a test of the profile shows that no higher dipping ray can join
the endpoints, it returns the bracket's ray without scanning, which keeps the search as cheap as one
bracket there. Its scan can still return a lower ray, in three cases that the docs of
`LayeredAtmosphere` describe.

**The `p676` slant exponential is anchored at the lower endpoint.** It is this crate's own
approximation, extending the P.676-13 Annex 2 slant path to two elevated endpoints; the
Recommendation does not print it. `lbl_coefficients` evaluates γ at `h_low` with the barometric
correction, so `apply_path` uses the relative form `γ·h·(1 − exp(−Δh/h))/sin θ`. Restoring the
absolute form (`exp(−h_low/h) − exp(−h_high/h)`) double-counts the altitude decay and makes the
slant branch discontinuous with the horizontal one for elevated paths.
`elevated_path_branches_are_continuous` pins this.

**The single-layer P.676-13 providers' h_o is caller-configured, never guessed.**
`ClearAirAtmosphere` and `CachingClearAirAtmosphere` return `None` for a slant path with no
equivalent-height source. Do not add a default constant — an invented h_o behind an ITU-named API
produces silently wrong answers. `unconfigured_slant_path_returns_none` pins this for every such
provider built without one. `LayeredAtmosphere` needs no h_o: it follows the path through its
profile, layer by layer or by the integral.

**The P.838-3 rain height has no default either.** `RainAtmosphere` has no `Default`: the rain
height belongs to the site, and a built-in value would be wrong for most paths without saying so.
A path whose endpoints are less than 1 m apart in height counts as horizontal (sin θ = 0) for the
polarisation correction, but its rain path stays the in-rain share of the range, so the rain path
is continuous where such a path crosses the rain top.
`rain_path_is_continuous_across_the_1_m_threshold` and `near_level_threshold_is_one_metre` pin
both halves.

**`CachingClearAirAtmosphere` empties itself when full.** It holds at most 65 536 entries by
default (`with_max_entries` changes that); a new key beyond the limit empties the cache first. The
LBL coefficient function is pure, so emptying changes speed, never results. The altitude part of the
key is quantised to 10 m bins, so endpoint movement adds at most one entry per 10 m band, not one per
metre. `Clone` copies the configuration, not the entries: one clone per worker thread is the
intended way to scale, because a single shared lock does not.

**`CachingLayeredAtmosphere` differs from `LayeredAtmosphere` only in the attenuation.** It shares
the exact model's implementation and keeps the values the profile gives with the same arguments, so
every ray, and every output but the attenuation, is the exact model's bit for bit. Its table of γ
per frequency is a pure function of the profile and the frequency: the limit of 64 tables, emptying
and the order of the calls change speed, never results. The guards run before any lookup, and only a
call that integrates γ builds a table. The documented bound (5 × 10⁻⁷ of γ) is a measurement: a
change to the table's grid, its tolerances or the check of its nodes re-measures it
(`the_attenuation_stays_within_the_bound`, `the_table_follows_the_line_sums`,
`the_tables_of_the_reference_profiles_stay_small`).

**The P.838-3 coefficient memo is keyed on the frequency alone.** Each thread keeps k_H, k_V, α_H
and α_V for its last 8 frequencies, keyed on the exact bits of `f_ghz`, never a rounded value: the
memo is always on, so it must never change a result. That is correct only because those four
coefficients depend on the frequency and nothing else. A change that feeds anything else into them,
such as a second coefficient table, must add it to the key or remove the memo. Never memoise k or α
after the polarisation and elevation correction; they depend on τ and θ.

**Galactic noise is the P.372-16 eq. 13 median.** `sky_noise_temperature` derives `galactic_k` from
`F_am = 52 − 23·log₁₀(f_MHz)`, which is also the median § 7.1 prescribes for noise combination —
`NoiseCombinationInput::from_sky_noise` depends on this. Re-anchoring it means changing both. Eq. 13
is stated up to about 100 MHz; above that the crate extrapolates the same formula.

**P.372-16 noise terms extrapolate outside their stated ranges.** Man-made noise (eq. 15) is stated
for 0.3–250 MHz for City, Residential and Rural and for 0.3–30 MHz for Quiet rural (§ 6.1.1,
Fig. 39); eq. 10 is stated for 2–30 GHz on an Earth-space path. Both are evaluated at any positive
frequency, never clamped or refused; judging whether an extrapolated value fits a link is left to
the caller. `ManMadeNoise::for_environment` and `sky_noise_temperature` return `None` only for a
frequency that is not positive, NaN included (`!(f_mhz > 0.0)`).

**P.526-16 methods differ on purpose where they leave their range.** `fresnel_kirchhoff_loss`
returns `None` for ν ≤ −0.78, where eq. 31 is not offered, but the general-path method (§ 4.5.1)
uses 0 dB there, because the Recommendation defines J that way. `smooth_path_loss` returns `None`
beyond the radio horizon when the first term gives a field above free space; the general path takes
that negative L_sph into eq. 66 unchanged, where it adds nothing. Don't unify these rules.

**The P.526-16 K > 1 check uses the caller's effective radius.** The crate reads § 3.2 as
recomputing K and β at its modified radius a_em, and checks nothing there. Eq. 24,
`a_em = 0.5·(d/(√h₁ + √h₂))²`, is the radius that puts the path exactly on the radio horizon, and on
a short path it can be far smaller than a_e: 8.4 km for 1 km with antennas 30 m and 5 m high. K
there can pass 1 at VHF in vertical polarisation over sea, although § 3.1.1.1 expects K above 1
there only below 10 MHz. A check at a_em would return `None` for such paths.
`k_guard_uses_the_callers_radius` and `k_is_recomputed_at_the_modified_radius` pin both halves.

**The Bullington point's ν is computed in the form of P.526-16 eq. 29.** ν_b = √(2d·α_t·α_r/λ),
with α_t = S_tim − S_tr and α_r = S_rim + S_tr, is eqs. 54 and 55 with d_b substituted. Restoring
the printed eq. 54 brings back a 0/0 at exact grazing, and NaN from rounding near it
(`grazing_gives_j_of_zero_plus_the_taper`, `near_grazing_stays_finite_and_continuous`).

**The P.526-16 § 4.5 result follows eq. 66, even where that surprises.** L can fall when a sample
rises (`raising_a_sample_can_lower_the_total_loss`); only L_ba never does. On a smooth profile L is
max(L_sph, L_bs), which can exceed `smooth_path_loss` by several dB
(`smooth_sea_path_can_exceed_the_spherical_earth_result`). L_bs is computed from the samples, so it
depends on the sampling (`smooth_bullington_loss_depends_on_the_sampling`); § 4.5.2 gives no closed
form for it, so don't add one.

## Before opening a PR

```bash
cargo fmt --all --check
RUSTFLAGS="-D warnings" cargo clippy --all-targets --all-features
RUSTFLAGS="-D warnings" cargo test --all-features          # runs the doctests too
RUSTFLAGS="-D warnings" cargo test                         # default features
RUSTFLAGS="-D warnings" cargo +1.85 test --all-features    # minimum supported Rust
RUSTDOCFLAGS="-D warnings" cargo doc --no-deps --all-features
```

CI runs the tests with both feature sets on stable and on 1.85, and on stable also runs clippy
and rustdoc with default features and checks that `cargo package --locked --all-features`
succeeds.

If the change is meant to make something faster, measure it: run
`cargo bench -- --save-baseline before` on the commit you started from, then
`cargo bench -- --baseline before` on yours, and quote the result in the PR. `--bench p526`,
`--bench p676` or `--bench p838` limits the run to one Recommendation. Benchmarks don't run in CI;
shared runners are too noisy for timings.

## Licence

Contributions are dual-licensed under Apache-2.0 and MIT, matching the crate.
