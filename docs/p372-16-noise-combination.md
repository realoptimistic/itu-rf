# ITU-R P.372-16 §7.1 — Noise combination

> **ITU-R attribution.** This document describes an independent implementation of a Recommendation
> published by the International Telecommunication Union. It is not affiliated with or endorsed by
> the ITU, and the Recommendation is authoritative. Constants quoted here are reproduced with
> attribution for the purpose of documenting that implementation. See the repository `NOTICE`.

Implementation of **Recommendation ITU-R P.372-16** (August 2022), §7.1
(eqs. 16–24) in `itu_rf::p372::combination`.  Provides statistical combination
of two or more concurrent noise sources (galactic, man-made) into a single
combined median noise figure and asymmetric decile spread via lognormal
moment-matching.

---

## Why this matters

Each outdoor noise source — galactic sky noise, man-made interference — has a
log-normal amplitude distribution.  Its median is reported as a noise figure
`F_ami` (dB) and its spread as upper/lower decile deviations `D_u` / `D_l`.

Summing the sources' median noise temperatures gives what P.372-16 calls "the
simple power sum of the individual median noise factors" — γ_T of eq. 24.
That is neither the median nor the mean of the combined distribution, and it
can land on either side of the §7.1 median.  Which side depends on the
sources' levels and decile deviations together, not only on which source is
stronger:

| Sources (median, decile deviation) | γ_T minus §7.1 median |
|---|---|
| City + galactic, 100 MHz, upper time deciles | +0.09 dB |
| 20 dB (11 dB) + 20 dB (2 dB) | +1.80 dB |
| 30 dB (5 dB) + 20 dB (5 dB) | −0.21 dB |
| 20 dB (5 dB) + 20 dB (5 dB) | −0.70 dB |
| 20 dB (11 dB) + 20 dB (11 dB) | −1.46 dB |

The sum of the lognormal means, α_T of eq. 19, is far higher still: 29.9 dB
for City + galactic at 100 MHz with the upper deciles.  A plain temperature
sum also gives no decile spread.

§7.1 is the Recommendation's procedure:

| Approach | What you get | When to use |
|---|---|---|
| `T_total = T_1 + T_2` | Sum of the median powers (γ_T, eq. 24); no spread | Quick deterministic estimate; it can sit more than a dB from the §7.1 median, on either side |
| `combine_noise_figures` (§7.1) | Combined **median** + asymmetric decile spread | Stochastic link budgets, fade margins, system trade studies |

**Worked example at 100 MHz — City + Galactic:**

| Quantity | Galactic | City MMN | Combined (§7.1) |
|---|---|---|---|
| F_am (dB) | +6.0 (eq. 13) | +21.4 | +21.4 (median) |
| D_u time (dB) | 2.0 | 11.0 | 11.0 |
| D_l time (dB) | 2.0 | 6.7 | 6.6 |
| Sum of median temperatures (dB) | — | — | +21.5 (γ_T, eq. 24; 0.1 dB above the §7.1 median) |

At 100 MHz the City man-made noise sits 15 dB above the eq. 13 galactic
median, so the combination barely moves it — the machinery matters when the
sources are *comparable* (e.g. Rural at higher frequencies, or galactic vs
Quiet-rural), and for the decile spread, which simple temperature addition
cannot provide at all.

---

## Scope

### Included

| Source | σ input | Reference |
|---|---|---|
| **Galactic sky noise** | Fixed σ = 1.56 dB (symmetric) | P.372-16 §7.1 |
| **Man-made noise — time variability** | `σ_u = D_u_time / 1.282`, `σ_l = D_l_time / 1.282` | P.372-16 Table 2 |
| **Man-made noise — location variability** | `σ_u = σ_l = D_loc / 1.282` | P.372-16 Table 2 |

### Excluded

| Source | Reason |
|---|---|
| **Atmospheric lightning noise** (§5.1) | Requires geographic look-up tables (Figs 13–36); strongly time-of-day/season dependent |
| **Indoor man-made noise** (§6.2) | Only two sparse data points in Table 3; no analytical formula |
| **Atmospheric emission noise** | Deterministic (no decile spread in §7.1); add as a temperature offset after combination |

---

## Public API

```rust
use itu_rf::prelude::*;
use itu_rf::units::{Decibel, Frequency, megahertz};

let freq = Frequency::new::<megahertz>(100.0);
let sky  = sky_noise_temperature(freq, Decibel(0.0), &AtmosphericConditions::default())
    .expect("positive frequency");
let mmn  = ManMadeNoise::for_environment(freq, NoiseEnvironment::City).unwrap();
let dev  = ManMadeNoiseDeviations::for_environment(NoiseEnvironment::City).unwrap();

// `from_sky_noise` returns the lognormal galactic input and the deterministic
// atmospheric-emission offset as a tuple.  Apply the offset to the combined
// result so the atmospheric term is correctly included in the median.
let (sky_in, atm_offset) = NoiseCombinationInput::from_sky_noise(&sky);

// Time-variability pass: use Table 2 time deciles.
let combined_time = atm_offset.apply_to(combine_noise_figures(&[
    sky_in,
    NoiseCombinationInput::from_man_made_time(mmn, dev),
]).expect("non-empty sources"));

// Location-variability pass.  Both input types are `Copy`, so the values
// from the first pass could be reused; deriving them again keeps each pass
// self-contained.
let (sky_in2, atm_offset2) = NoiseCombinationInput::from_sky_noise(&sky);
let combined_loc = atm_offset2.apply_to(combine_noise_figures(&[
    sky_in2,
    NoiseCombinationInput::from_man_made_location(mmn, dev),
]).expect("non-empty sources"));
```

### `NoiseCombinationInput`

```rust
pub struct NoiseCombinationInput {
    pub median_db:       f64,  // F_ami  [dB]
    pub upper_decile_db: f64,  // D_u    [dB]
    pub lower_decile_db: f64,  // D_l    [dB]
}
```

Convenience constructors (recommended over manual field filling):

| Constructor | Returns | Median source | Deciles |
|---|---|---|---|
| `from_sky_noise(&sky)` | `(NoiseCombinationInput, AtmosphericOffsetK)` | `10·log₁₀(sky.galactic_k / 290)` — the §7.1-prescribed eq. 13 median, since `galactic_k` is derived from eq. 13 | Fixed σ = 1.56 dB → D ≈ 2.0 dB (symmetric) |
| `from_man_made_time(mmn, dev)` | `NoiseCombinationInput` | `mmn.noise_figure_db` | `dev.upper_time_db / dev.lower_time_db` |
| `from_man_made_location(mmn, dev)` | `NoiseCombinationInput` | `mmn.noise_figure_db` | `dev.upper_location_db / dev.lower_location_db` |

`from_sky_noise` returns a tuple `(NoiseCombinationInput, AtmosphericOffsetK)`
— the lognormal galactic input for §7.1 combination and the deterministic
atmospheric-emission offset (`sky.atmospheric_k`) separately.  Call
`AtmosphericOffsetK::apply_to` on the `CombinedNoise` result to fold the
offset back into the median.  A constructor returning only the lognormal
input would let `sky.atmospheric_k` be dropped silently; the tuple makes that
impossible — the caller has to name the offset to ignore it.

### `CombinedNoise`

```rust
pub struct CombinedNoise {
    pub median_db:       f64,  // F_amT  [dB]  — combined median (eq. 16)
    pub upper_decile_db: f64,  // D_uT   [dB]  — upper combined decile (eq. 21)
    pub lower_decile_db: f64,  // D_lT   [dB]  — lower combined decile (eq. 22)
}
```

The 90th percentile is `median_db + upper_decile_db`; the 10th percentile is
`median_db − lower_decile_db`.

### `combine_noise_figures`

```rust
pub fn combine_noise_figures(sources: &[NoiseCombinationInput]) -> Option<CombinedNoise>
```

Returns `None` if `sources` is empty.

---

## Algorithm

### Constants

```text
c     = 10 / ln(10) = 4.343               [dB unit conversion]
1.282 = decile deviation per σ of a half-normal: the standard normal's 90 %
        point to the four digits P.372-16 §7.1 prints (σ = D/1.282 before
        eq. 16; eqs. 21–22)
```

### Step 1 — Per-source σ from decile

```text
σ_i = D_i / 1.282                         [dB]
```

### Step 2 — Lognormal moments (run for upper and lower halves separately)

```text
α_i = exp(F_ami/c + σ_i²/(2c²))           [lognormal mean, W]       (eq. 19 term)
β_i = α_i² · (exp(σ_i²/c²) − 1)          [lognormal variance, W²]  (eq. 20 term)
γ_i = exp(F_ami / c)                       [median noise factor, W]  (eq. 24 term)
```

### Step 3 — Aggregate

```text
α_T = Σ α_i                               (eq. 19)
β_T = Σ β_i                               (eq. 20)
γ_T = Σ γ_i                               (eq. 24)
```

### Step 4 — Combined σ_T

```text
σ_T = c · √(ln(1 + β_T / α_T²))          (eq. 17)
```

**Cap (eq. 23):** when any input decile exceeds 12 dB, P.372-16 §7.1 restricts
the eq. 17 value to a **maximum** of:

```text
σ_T = min( σ_T,  c · √(2 · ln(α_T / γ_T)) )    (eq. 23)
```

The cap is an upper bound, not a replacement.  It binds when a weak source
with a wild spread inflates the lognormal moments (β_T) far beyond what the
median power sum (γ_T) justifies — with the cap applied, F_amT degenerates to
the simple power sum of the medians (`c·ln γ_T`).  For comparable sources the
eq. 17 value is already below the cap and is kept.  For the current data
(City upper-time = 11.0 dB, galactic D = 2.0 dB) the threshold is not crossed.

### Step 5 — Combined median and decile

```text
F_amT = c · (ln(α_T) − σ_T² / (2c²))    (eq. 16)
D_T   = 1.282 · σ_T                      (eq. 21/22)
```

### Two-pass structure

The algorithm runs twice — once with each source's upper decile (`D_u`) and
once with its lower decile (`D_l`) — producing an asymmetric combined spread:

- **Upper pass** → `F_amT` (reported as `median_db`) and `D_uT`
- **Lower pass** → `D_lT` only (its `F_amT` is discarded; taking the median from the upper
  pass is this crate's choice — see Design decisions)

For the current combination (galactic + man-made), the asymmetry comes from
the man-made noise: City time deviations are 11.0 dB above vs 6.7 dB below.

---

## Design decisions

| Decision | Choice | Rationale |
|---|---|---|
| Return type | `CombinedNoise { median_db, upper_decile_db, lower_decile_db }` | Mirrors the input shape; median + two deciles is what margin analysis needs |
| Two-pass structure | Internal; single `combine_noise_figures` call | Upper and lower half are implementation details of §7.1; callers need one result |
| Sky noise input | `from_sky_noise` uses `galactic_k` for the lognormal input | Atmospheric emission (`T_atm`) is deterministic — no decile spread in §7.1; it is returned as an `AtmosphericOffsetK` and folded back in after combination |
| Galactic median | Derived from `galactic_k` (= eq. 13 by construction) | §7.1 explicitly prescribes the eq. 13 median for galactic noise |
| Galactic σ | Hardcoded at 1.56 dB in `from_sky_noise` | The spec states this as a fixed constant; encoding it in the constructor prevents callers from using the wrong value |
| Time vs location | Caller calls twice (time pass, location pass) | The two variability types are physically independent distributions; merging them into one call would force a design choice the spec does not make |
| `exp_m1` | Used for `β_i = α_i² · (exp(sc²) − 1)` | Numerically stable near zero; avoids catastrophic cancellation for small σ |
| Cap formula | `σ_T = min(eq. 17, eq. 23)` when any source's D > 12 dB | Recommendation ITU-R P.372-16 §7.1 states that σ_T "should be restricted to a maximum value of" the eq. 23 expression (quoted verbatim from P.372-16 §7.1) — that is an upper bound, not a replacement; both the bound-holds and bound-binds cases are tested |
| Median from upper half | `F_amT` evaluated with upper-half σ values | Eq. 16 is a single formula, and §7.1 ties the halves only to eqs. 21 and 22, so the σ_i set behind the median is left open; the upper set is this crate's pick. Feeding eq. 16 the lower-half σ_i gives 21.51 dB instead of 21.44 dB for City + galactic at 100 MHz. The lower pass therefore supplies D_lT alone |
| Atmospheric lightning | Excluded | Requires geographic chart look-up tables (Figs 13–36); the function signature accepts an arbitrary slice, so a future source can be appended without API changes |

---

## Test coverage

Tests live at the bottom of `src/p372/combination.rs`.

| Test | Condition | Expected | Purpose |
|---|---|---|---|
| `single_source_is_identity` | One source, arbitrary F_am/D_u/D_l | Output equals input exactly (to 1e-3) | The lognormal moments collapse algebraically to the identity for N = 1; any floating-point deviation indicates a formula error |
| `two_equal_sources_raise_median_and_reduce_spread` | Two identical symmetric sources | median > individual; D_u < individual | Doubling power raises the median; pooling two equally variable sources reduces relative spread (σ_T < σ_i) |
| `dominant_source_controls_median` | One source 20 dB above another | Combined median within 0.5 dB of dominant | A source 100× stronger contributes ≈ 99% of total; weak source should barely shift the result |
| `cap_is_upper_bound_not_replacement` | Two equal sources, D_u = 15 dB (> 12 dB threshold) | D_uT ≈ 14.27 dB (moment-matched, below the 15.0 dB cap) | The eq. 23 cap must not be substituted unconditionally — for comparable sources eq. 17 is below the cap and must be kept |
| `cap_binds_for_weak_wild_source` | Dominant (30 dB, D = 5) + weak (10 dB, D = 15) | D_uT ≈ 6.19 dB (cap), median ≈ 30 dB | The case eq. 23 exists for: a weak wild source inflates β_T; the cap bounds the spread and anchors the median at the power sum |
| `cap_gate_opens_only_above_12_db` | (30 dB, D_u = D_l = 1) + (20 dB, D_u = x, D_l = 1), x = 12.0 and 12.5 dB | D_uT = 10.101 dB at 12.0 (eq. 17), 6.680 dB at 12.5 (eq. 23), ± 0.001 | The gate is "exceeds 12 dB": catches `>=`, a cap always applied and a cap never applied |
| `each_half_gates_its_own_cap` | As above with x = 12.5 dB and the weak source's D_l = 10 dB | D_uT = 6.680 dB (capped), D_lT = 6.339 dB (eq. 17, not the capped 4.469) | § 7.1 states the gate once per half; catches one gate shared by both |
| `median_comes_from_the_upper_half_pass` | As `cap_gate_opens_only_above_12_db` | Median 25.941 dB at 12.0 (upper pass, uncapped σ_T), 30.414 dB at 12.5 (capped: the power sum of the medians); the lower pass would give 30.425 dB | Pins this crate's choice of the upper pass for eq. 16, and that the cap reaches the median |
| `empty_input_returns_none` | Empty slice | `None` | §7.1 is undefined for zero sources; `Option` lets callers fall back gracefully |
| `from_sky_noise_returns_input_and_offset` | `from_sky_noise` at 100 MHz | D_u = D_l ≈ 2.0 dB; offset = `sky.atmospheric_k` | Verifies the fixed σ = 1.56 dB → D = 2.0 dB constant and that the atmospheric term cannot be dropped |
| `from_sky_noise_median_is_the_eq13_galactic_median` | `from_sky_noise` at 100 MHz, A = 0 and 10 dB | Median = 6.0 dB (eq. 13) both times, to 1e-9 | The median comes from `galactic_k` alone: catches one taken from `total_k` (6.83 dB at 10 dB of loss) or missing the division by 290 K |
| `zero_atmospheric_offset_is_identity` | `AtmosphericOffsetK(0.0)` | Result unchanged | Zero offset must round-trip exactly through the K → dB → K conversion |
| `equal_atmospheric_offset_adds_3db_median` | 290 K median + 290 K offset | Median +3.01 dB; deciles unchanged | Doubling power shifts the median one power-of-two step; deterministic terms add no variance |
| `man_made_time_constructor_maps_correct_fields` | `from_man_made_time` with City deviations | Fields match `upper_time_db` / `lower_time_db` | `ManMadeNoiseDeviations` has four similar names; time/location transposition is a silent bug |
| `man_made_location_constructor_maps_correct_fields` | `from_man_made_location` with City deviations | Fields match `upper_location_db` / `lower_location_db` | Same transposition risk for the location variant |
| `sky_plus_city_combined_median_matches_section_7_1` | Galactic + City at 100 MHz (time pass) | Combined median 21.4375 ± 0.001 dB, between City alone (21.4 dB) and the power sum of the medians (21.5235 dB) | End-to-end check from the input constructors to the combined median; the galactic source moves it by only 0.04 dB, so the tight bound catches a dropped source, the lower-pass median and the power sum |

---

## Running the tests

```bash
cargo test -p itu-rf p372::combination
```

Expected: 16 tests pass.

---

## Files

| File or reference | Role |
|---|---|
| `src/p372/combination.rs` | `NoiseCombinationInput` struct + 3 constructors, `CombinedNoise` and `AtmosphericOffsetK` structs, `combine_noise_figures` and `half_combine` functions, 16 unit tests + 2 doc-tests |
| `src/p372/mod.rs` | Module declaration and re-exports |
| `src/prelude.rs` | Re-exports `NoiseCombinationInput`, `CombinedNoise`, `AtmosphericOffsetK`, `combine_noise_figures` |
| [ITU-R P.372-16 (08/2022)](https://www.itu.int/rec/R-REC-P.372/en) | The Recommendation itself — §7.1 (eqs. 16–24, pp. 101–102).  Obtain it from the ITU; it is not reproduced here |

---

## References

- **ITU-R P.372-16** (08/2022) — Radio noise.  §7.1 (combination of noises from
  several sources, eqs. 16–24, pp. 101–102).  §6.1 (man-made noise eq. 15,
  Tables 1–2 — coefficients and per-source decile values used as inputs).
  <https://www.itu.int/rec/R-REC-P.372/en>
- **ITU-R P.372-16** §4.1 — Galactic noise; §7.1 specifies its fixed σ = 1.56 dB.
- **Recommendation ITU-R SM.1753** — P.372-16 §6 points to it for outdoor
  "methods for the measurement and the representation of man-made noise",
  without a revision, so none is given here.  A pointer only: nothing is taken
  from it.
  <https://www.itu.int/rec/R-REC-SM.1753/en>
- Later revisions of P.372 exist — P.372-17 (08/2024) and P.372-18 (09/2026) —
  but this document and the implementation it describes track revision 16 and
  no other.
