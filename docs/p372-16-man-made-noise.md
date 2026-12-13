# ITU-R P.372-16 §6.1 — Man-made noise

> **ITU-R attribution.** This document describes an independent implementation of a Recommendation
> published by the International Telecommunication Union. It is not affiliated with or endorsed by
> the ITU, and the Recommendation is authoritative. Constants quoted here are reproduced with
> attribution for the purpose of documenting that implementation. See the repository `NOTICE`.

Implementation of **Recommendation ITU-R P.372-16** (August 2022), §6.1 in
`itu-rf`.  Provides the median outdoor man-made noise figure and temperature for
four environment categories, plus Table 2 decile deviations for stochastic and
margin-based analysis.

---

## Why this matters

In the HF and VHF bands (roughly 0.3–250 MHz), the dominant noise floor for
ground-based receivers is frequently not thermal, galactic, or atmospheric —
it is man-made noise, which P.372-16 §1.1 describes as aggregated unintended
radiation from electrical machinery, electrical and electronic equipment,
power lines, ISM equipment, engine ignition and similar sources.  The standard
engineering assumption of 290 K is wildly optimistic in a city, and optimistic
even in a quiet rural area over the 0.3–30 MHz where Fig. 39 draws that curve:
its lowest drawn value, 11.4 dB at 30 MHz, is still about 14 times 290 K.
Eq. 15 for Quiet rural reaches 0 dB (290 K) only near 75 MHz, well inside the
crate's extrapolation.

| Environment | F_am at 100 MHz | T_man at 100 MHz | Ratio to 290 K |
|---|---|---|---|
| City | +21.4 dB | ~40 000 K | ×138 |
| Residential | +17.1 dB | ~15 000 K | ×51 |
| Rural | +11.8 dB | ~4 400 K | ×15 |
| Quiet rural *(extrapolated: curve D ends at 30 MHz)* | −3.6 dB | ~130 K | ×0.44 |
| *(Galactic median at 100 MHz, eq. 13)* | *+6.0 dB* | *~1 150 K* | *×4* |

Key observations:

- **City noise at 100 MHz is ~35× the galactic median** — even a low-noise
  receiver is dominated by interference, not by physics.
- **Rural sits ~4× above the galactic median at 100 MHz** — for anything
  quieter than Rural, both sources must be included.
- **Quiet rural has a shorter range.** Fig. 39 draws curve D only up to
  30 MHz; there Quiet rural (+11.4 dB) is already 6.7 dB below the galactic
  median (+18.0 dB). The 100 MHz row above is the crate's extrapolation.
- **Man-made noise does not stop at 250 MHz.** Eq. 15 is stated up to
  250 MHz for City, Residential and Rural, but at 300 MHz the extrapolated City
  value (+8.2 dB, ~1 900 K) is still about 20× the extrapolated galactic median
  (−5.0 dB, ~92 K). The crate keeps evaluating eq. 15 beyond the stated
  ranges instead of stopping; whether such a value suits a given link is for
  the caller to judge.

---

## Scope

### Included

| Source | Model | Reference |
|---|---|---|
| **Outdoor AWGN man-made noise** (median) | Power-law `F_am = c − d · log(f_MHz)` | P.372-16 §6.1, eq. 15; Table 1 |
| **Decile deviations** (time and location) | Table 2 constants per environment | P.372-16 §6.1, Table 2 |

### Excluded

| Source | Reason for exclusion |
|---|---|
| **Indoor man-made noise** (§6.2) | Only two sparse data points exist in Table 3 (210 MHz and 425 MHz); not enough for an analytical formula |
| **Impulsive noise (IN)** | Named as a category of man-made noise in Part 6; P.372-16 gives no data for it |
| **Single-carrier noise (SCN)** | Named in Part 6, which says it indicates a single nearby source or a few; P.372-16 gives no data for it |
| **fxF2 dependence of curve D** | §6.1.1 describes curve D (Quiet rural) as man-made noise reflected by the ionosphere, observed below the extraordinary-wave critical frequency fxF2, which depends on time of day, season and sunspot cycle. The crate evaluates eq. 15 at any frequency and does not model fxF2 |
| **Galactic noise curve E** | Already implemented in `sky_noise_temperature` |

---

## Public API

```rust
use itu_rf::prelude::*;
use itu_rf::units::{Frequency, megahertz};

// Median noise figure and temperature.
// Returns None for a non-positive or NaN frequency.
let noise: ManMadeNoise = ManMadeNoise::for_environment(
    Frequency::new::<megahertz>(100.0),
    NoiseEnvironment::City,
).expect("positive frequency");
println!("F_am = {:.1} dB   T_man = {:.0} K",
         noise.noise_figure_db, noise.temperature_k);

// Decile deviations for stochastic / margin analysis.
// Returns None for QuietRural (no Table 2 entry in the spec).
if let Some(dev) = ManMadeNoiseDeviations::for_environment(NoiseEnvironment::City) {
    println!("Time deviation: +{:.1} / -{:.1} dB",
             dev.upper_time_db, dev.lower_time_db);
}
```

### `NoiseEnvironment`

```rust
pub enum NoiseEnvironment {
    City,        // Table 1 "City", curve A
    Residential, // Table 1 "Residential", curve B
    Rural,       // Table 1 "Rural", curve C
    QuietRural,  // Table 1 "Quiet rural", curve D: ionosphere-reflected, drawn 0.3–30 MHz
}
```

The names and curve letters are all that P.372-16 gives for the categories.
§6.1.1 calls them typical outdoor environments, and §1.1 (Note 5) says the
data represent each one "with typical levels of electrical and electronic
activity operating normally, at typical distances for that environment".
Choosing the category for a site is left to the caller.

### `ManMadeNoise`

```rust
pub struct ManMadeNoise {
    pub noise_figure_db: f64,  // F_am = c − d · log(f_MHz)   [dB]
    pub temperature_k:   f64,  // 290 · 10^(F_am / 10)        [K]
}
```

### `ManMadeNoiseDeviations`

```rust
pub struct ManMadeNoiseDeviations {
    pub upper_time_db:        f64,  // upper decile deviation with time     [dB]
    pub lower_time_db:        f64,  // lower decile deviation with time     [dB]
    pub upper_location_db:    f64,  // upper decile deviation with location [dB]
    pub lower_location_db:    f64,  // lower decile deviation with location [dB]
}
```

### Combining with sky noise

For HF/VHF ground-based receivers in populated environments, both sky noise and
man-made noise are present simultaneously.

**Rigorous approach — `combine_noise_figures` (P.372-16 §7.1, recommended):**
Each source is log-normally distributed; moment-matching in the log domain
produces the combined median noise figure (`F_amT`) and asymmetric decile spread.
Call it once with time deviations and once with location deviations to get both
variability types:

```rust
use itu_rf::prelude::*;
use itu_rf::units::{Decibel, Frequency, megahertz};

let freq = Frequency::new::<megahertz>(100.0);
let sky  = sky_noise_temperature(freq, Decibel(0.0), &AtmosphericConditions::default())
    .expect("positive frequency");
let mmn  = ManMadeNoise::for_environment(freq, NoiseEnvironment::City).unwrap();
let dev  = ManMadeNoiseDeviations::for_environment(NoiseEnvironment::City).unwrap();

// `from_sky_noise` separates the lognormal galactic component from the
// deterministic atmospheric-emission offset; fold the offset back in after.
let (sky_in, atm_offset) = NoiseCombinationInput::from_sky_noise(&sky);

// Time-variability pass.
let combined = atm_offset.apply_to(combine_noise_figures(&[
    sky_in,
    NoiseCombinationInput::from_man_made_time(mmn, dev),
]).expect("non-empty sources"));
// combined.median_db  — F_amT (combined median, dB)
// combined.upper_decile_db / combined.lower_decile_db  — D_uT / D_lT
```

**Approximate approach — simple temperature addition:**
The noise temperatures of uncorrelated sources add.  Adding the two median
temperatures yields the quantity §7.1 writes as γ_T in eq. 24, the sum of the
individual medians (here plus the deterministic atmospheric term that
`total_k` carries), rather than the §7.1 median, and it has no decile spread.
For City + galactic at 100 MHz the two differ by only 0.09 dB; for other
pairs of sources the gap can exceed a dB, in either direction (see
[p372-16-noise-combination.md](p372-16-noise-combination.md)):

```rust
let t_total = sky.total_k + mmn.temperature_k; // sum of medians (eq. 24 form), no spread
let snr = SnrService::default().compute(&budget, bandwidth, t_total);
```

See [p372-16-noise-combination.md](p372-16-noise-combination.md)
for the full §7.1 algorithm, design decisions, and test reference.

---

## Algorithm

### Step 1 — Median noise figure (P.372-16 §6.1, eq. 15)

```text
F_am = c − d · log(f_MHz)                    [dB]
```

`f_MHz` is the carrier frequency in MHz.  `c` and `d` are the Table 1
constants for the environment category.

**Table 1 — (c, d) coefficients:**

| Environment | c | d | Range (§6.1.1, Fig. 39) |
|---|---|---|---|
| City (curve A) | 76.8 | 27.7 | 0.3–250 MHz |
| Residential (curve B) | 72.5 | 27.7 | 0.3–250 MHz |
| Rural (curve C) | 67.2 | 27.7 | 0.3–250 MHz |
| Quiet rural (curve D) | 53.6 | 28.6 | 0.3–30 MHz, as drawn; §6.1.1 describes curve D as man-made noise reflected by the ionosphere, observed below fxF2 |

Note that City, Residential, and Rural all share `d = 27.7`; only Quiet rural
differs (`d = 28.6`).  The slopes are nearly identical — the curves are
essentially parallel on the log-frequency axis, separated by fixed offsets in `c`.

**Worked examples at 10 MHz** (log₁₀(10) = 1):

| Environment | F_am |
|---|---|
| City | 76.8 − 27.7 × 1 = **49.1 dB** |
| Residential | 72.5 − 27.7 × 1 = **44.8 dB** |
| Rural | 67.2 − 27.7 × 1 = **39.5 dB** |
| Quiet rural | 53.6 − 28.6 × 1 = **25.0 dB** |

**Worked examples at 100 MHz** (log₁₀(100) = 2):

| Environment | F_am |
|---|---|
| City | 76.8 − 27.7 × 2 = **+21.4 dB** |
| Residential | 72.5 − 27.7 × 2 = **+17.1 dB** |
| Rural | 67.2 − 27.7 × 2 = **+11.8 dB** |
| Quiet rural (extrapolated) | 53.6 − 28.6 × 2 = **−3.6 dB** |

A negative `F_am` means the man-made noise power is *below* the `kT₀b`
reference (290 K · bandwidth).  The Quiet rural value at 100 MHz (T_man ≈
130 K) is an extrapolation: Fig. 39 draws curve D only up to 30 MHz.

### Step 2 — Equivalent noise temperature

```text
T_man = 290 · 10^(F_am / 10)                 [K]
```

This is the standard noise-figure-to-temperature conversion using the IEEE
reference temperature T₀ = 290 K.  The result is the equivalent noise
temperature that, applied to a noiseless receiver input, would produce the
same noise power as the observed man-made interference.

**Valid range, per curve.** P.372-16 §6.1.1: "equation (15) is valid in the
range 0.3 to 250 MHz for all the environmental categories except those of
curves D and E as indicated on the Figure."

| Category | Curve | Range |
|---|---|---|
| City, Residential, Rural | A, B, C | 0.3–250 MHz |
| Quiet rural | D | 0.3–30 MHz, as drawn in Fig. 39 |

No clamping is applied; the formula is evaluated as-is.  Beyond these ranges
the value is an extrapolation by this crate, not a P.372-16 result, and using
it is the caller's call.  `quiet_rural_above_30mhz_is_extrapolated` and
`city_residential_rural_above_250mhz_are_extrapolated` pin that every category
still returns `Some` there.

### Step 3 — Decile deviations (Table 2)

Table 2 provides the **upper and lower decile deviations** of the noise figure
with both time and location for City, Residential, and Rural (Quiet rural has
no entry).  These are the parameters of log-normal half-distributions on each
side of the median.

| Category | Upper time (dB) | Lower time (dB) | Upper location (dB) | Lower location (dB) |
|---|---|---|---|---|
| City | 11.0 | 6.7 | 8.4 | 8.4 |
| Residential | 10.6 | 5.3 | 5.8 | 5.8 |
| Rural | 9.2 | 4.6 | 6.8 | 6.8 |

**What P.372-16 says about them (§6.1.1, §7.1):**

- **Time deviations** — the upper and lower decile deviations of the noise
  power with time, D_u and D_l, averaged over the 0.3–250 MHz range of eq. 15.
- **Location deviations** — the deviation with location, given in the same
  table.
- **Half-normal distributions** — the two variations may be assumed
  uncorrelated, with lognormal half-distributions on each side of the median.
  §7.1 takes their standard deviations as `σ_u = D_u / 1.282` above the median
  and `σ_l = D_l / 1.282` below it (1.282 is the one-sided 90th-percentile
  factor).

For the combination of multiple noise sources under these distributions, see
P.372-16 §7.1 (eqs. 16–24) — implemented in this crate as `combine_noise_figures`.

---

## Design decisions

| Decision | Choice | Rationale |
|---|---|---|
| Return type | `ManMadeNoise { noise_figure_db, temperature_k }` | Noise figure in dB is the natural unit the spec works in; temperature in K is the unit `SnrService` accepts; returning both avoids redundant conversion in the caller |
| Deviations | Separate `ManMadeNoiseDeviations` struct with its own `for_environment` constructor | Median path stays simple; deviations are only needed for stochastic or margin analysis — bundling them into the main struct would burden every deterministic caller |
| Enum name | `City` (spec Table 1 name) | Follows Table 1 ("City (curve A)") and Table 2 ("City"). P.372-16 §6.1.1 leads into Table 2 with "For the business, residential and rural categories, …" |
| QuietRural deviations | `ManMadeNoiseDeviations::for_environment` returns `Option::None` | No Table 2 entry exists in the spec; `None` is the explicit signal, preventing callers from using zero-filled defaults silently |
| Frequency clamping | None; document the per-curve range | The formula is continuous and does not blow up outside 0.3–250 MHz (0.3–30 MHz for Quiet rural); the caller is responsible for knowing the valid range |
| Non-positive / NaN frequency | `!(f_mhz > 0.0)` guard returning `None` | `log₁₀(f_MHz)` is undefined at and below zero; the negated-comparison form also rejects `NaN` (every comparison with `NaN` is false, so the negation succeeds), which a plain `f_mhz <= 0.0` would leak straight into eq. 15 |
| Indoor noise (§6.2) | Excluded | Only two data points at 210 and 425 MHz (Table 3); not enough for an analytical formula |
| File location | `src/p372/man_made_noise.rs` (separate from `src/p372/sky_noise.rs`) | Man-made noise is a ground-level site property; sky noise is an antenna-direction property; keeping them separate reflects this semantic distinction |
| Coefficients | Inline `match` in `NoiseEnvironment::coefficients()` private method | Four rows of constants; a lookup table or lazy static adds complexity without benefit |

---

## Test coverage

Tests live at the bottom of `src/p372/man_made_noise.rs`.

| Test | Condition | Expected | Purpose |
|---|---|---|---|
| `city_10mhz_noise_figure` | City, 10 MHz | F_am = 49.1 dB ± 0.05 | Clean anchor (log₁₀(10) = 1); checks the City `(c, d)` coefficients and eq. 15 simultaneously |
| `quiet_rural_10mhz_noise_figure` | QuietRural, 10 MHz | F_am = 25.0 dB ± 0.05 | Checks the only environment with d ≠ 27.7; catches coefficient transposition between City and QuietRural |
| `quiet_rural_above_30mhz_is_extrapolated` | QuietRural, 100 MHz | `Some`, F_am = −3.6 dB | Curve D ends at 30 MHz in Fig. 39, but the crate extrapolates; catches a per-curve range guard returning `None` and a clamp of f to 30 MHz |
| `city_residential_rural_above_250mhz_are_extrapolated` | City, Residential, Rural, 300 MHz | `Some`, F_am = 8.18 / 3.88 / −1.42 dB (± 1e-9) | Curves A–C end at 250 MHz; catches a guard returning `None` above 250 MHz and a clamp of f to 250 MHz |
| `temperature_matches_noise_figure` | All environments × {1, 10, 100} MHz | `temperature_k == 290 · 10^(F_am/10)` ± 0.001 | Guards struct construction — a field assignment typo or independent rounding would break downstream callers silently |
| `higher_frequency_reduces_noise` | All four: F_am(1 MHz) vs F_am(30 MHz) | F_am decreases with frequency | Guards sign of the frequency term; an inverted log would produce increasing noise with frequency |
| `coefficients_match_table1` | All four, 1 MHz and 10 MHz | F_am(1 MHz) = c, F_am(10 MHz) = c − d, to 1e-9 dB, with (c, d) typed from Table 1 | Pins every coefficient of every row; the ordering test would pass a Residential or Rural value off by a tenth of a dB |
| `environments_ordered_city_to_quiet_rural` | All four, 10 MHz | F_am: City > Residential > Rural > QuietRural | Guards the environment ordering; a swapped coefficient pair would silently invert two adjacent curves |
| `deviations_none_for_quiet_rural` | QuietRural | `ManMadeNoiseDeviations::for_environment` returns `None` | Prevents callers from accidentally using a zero-filled deviation struct |
| `deviations_match_table2` | City, Residential, Rural | All four fields of each Table 2 row, exactly (City 11.0 / 6.7 / 8.4 / 8.4) | Transposition and typo guard for the twelve independent deviation constants |
| `deviations_some_for_all_non_quiet_rural` | City, Residential, Rural | Returns `Some` with all positive deviations | Ensures any future new variant gets a Table 2 arm; validates all existing non-QuietRural variants are covered |
| `for_environment_rejects_zero_frequency` | City, 0 MHz | `None` | `log₁₀(0) = −∞` would flood `noise_figure_db` with garbage; guards callers that build a `Frequency` from a default-initialised zero or a divisor underflow |
| `for_environment_rejects_negative_frequency` | City, −5 MHz | `None` | `log₁₀` of a negative is `NaN`; negative frequencies are meaningless but representable on `f64` |
| `for_environment_rejects_nan_frequency` | City, `f64::NAN` | `None` | Pins the `!(f_mhz > 0.0)` guard form — a naive `f_mhz <= 0.0` guard would leak `NaN` into eq. 15 |

---

## Running the tests

```bash
cargo test p372::man_made_noise
```

Expected: 14 tests pass. This module needs no cargo features — it is pure closed-form arithmetic
over the Table 1 and Table 2 constants and reads no external data.

---

## Files

| File / reference | Role |
|---|---|
| `src/p372/man_made_noise.rs` | `NoiseEnvironment` enum, `ManMadeNoise::for_environment`, `ManMadeNoiseDeviations::for_environment`, 14 unit tests + 2 doc-tests |
| `src/p372/combination.rs` | `NoiseCombinationInput`, `CombinedNoise`, `combine_noise_figures` — P.372-16 §7.1 (see [p372-16-noise-combination.md](p372-16-noise-combination.md)) |
| `src/p372/mod.rs` | Module declarations and re-exports for the P.372-16 models |
| `src/prelude.rs` | Re-exports all public items |
| [ITU-R P.372-16 (08/2022)](https://www.itu.int/rec/R-REC-P.372/en) | The Recommendation itself (§6.1 eq. 15 and Tables 1–2; §7.1 combination formulas eqs. 16–24).  Not distributed with this crate — obtain it from the ITU |

---

## References

- **[ITU-R P.372-16](https://www.itu.int/rec/R-REC-P.372/en)** (08/2022) — Radio
  noise.  §6.1 (outdoor man-made noise, eq. 15, Tables 1–2); §6.2 (indoor
  man-made noise, Table 3 — excluded); §7.1 (combination of noises from several
  sources, eqs. 16–24 — implemented in `combine_noise_figures`; see
  [p372-16-noise-combination.md](p372-16-noise-combination.md)).
- **ITU-R P.372-16** §4.1 — Galactic noise curve E (`c = 52.0, d = 23.0`,
  identical to eq. 13) is listed in Table 1 for reference; it is implemented
  in `sky_noise_temperature` as `T_gal = 290 · 10^((52 − 23·log₁₀(f_MHz))/10)`.
- **[Recommendation ITU-R SM.1753](https://www.itu.int/rec/R-REC-SM.1753/en)**
  and **[Recommendation ITU-R SM.2093](https://www.itu.int/rec/R-REC-SM.2093/en)**
  — P.372-16 §6: "Methods for the measurement and the representation of
  man-made noise are given in Recommendation ITU-R SM.1753 (outdoor) and
  Recommendation ITU-R SM.2093 (indoor)."  Listed without a revision because
  P.372-16 gives none.  A pointer only: nothing is taken from either.
