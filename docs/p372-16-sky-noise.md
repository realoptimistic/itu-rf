# ITU-R P.372-16 — Sky Noise Temperature

> **ITU-R attribution.** This document describes an independent implementation of a Recommendation
> published by the International Telecommunication Union. It is not affiliated with or endorsed by
> the ITU, and the Recommendation is authoritative. Constants quoted here are reproduced with
> attribution for the purpose of documenting that implementation. See the repository `NOTICE`.

Implementation of **Recommendation ITU-R P.372-16** (August 2022) in the
`p372::sky_noise` module of `itu-rf`.
Provides the external antenna noise temperature from galactic background,
atmospheric emission, and the cosmic microwave background — the three
analytically tractable contributions to sky noise for ground-based receivers.

---

## Why this matters

Thermal noise in any radio system has two origins: the receiver hardware
(characterised by the noise figure, handled by `SnrService`) and the
**external environment seen by the antenna**.  For the standard engineering
assumption of `noise_temperature_k = 290 K` to be realistic, the antenna must
be surrounded by room-temperature objects.  A dish antenna pointed upward is
not: it sees cold sky, and the actual noise temperature may be tens of Kelvin.

The gap is significant for any low-noise receiver:

| Frequency | Dominant source | T_sky (median, clear sky) | SNR change vs 290 K, noiseless receiver |
|---|---|---|---|
| 100 MHz (VHF) | Galactic | ≈ 1 157 K | −6 dB (sky is *hotter* than 290 K) |
| 300 MHz (UHF) | Galactic | ≈ 95 K | **+5 dB** |
| 1 GHz (L) | Galactic + cosmic | ≈ 8.5 K | **+15 dB** |
| 3 GHz (S) | Cosmic | ≈ 3 K | **+20 dB** |
| 10 GHz (X) | Cosmic + atmosphere | ≈ 6–7 K (zenith) | **+16 to +17 dB** |
| 22 GHz (K) | Atmospheric (H₂O) | ≈ 35–37 K (zenith) | **+9 dB** |
| 30 GHz (Ka) | Atmospheric (gas) | ≈ 55 K (10 km horizontal path, not zenith) | **+7 dB** |

Inputs behind the rows:

- 100 MHz to 3 GHz: a transparent atmosphere (A = 0 dB).  Above 100 MHz the
  galactic part is the crate's extrapolation of eq. 13 (Step 1).
- 10 GHz and 22 GHz: a vertical path from the ground to 100 km through
  `ClearAirAtmosphere::with_oxygen_equivalent_height(h_o)` with
  `AtmosphericConditions::default()`; the ranges span h_o = 5–7 km
  (A = 0.05–0.07 dB at 10 GHz, 0.57–0.59 dB at 22 GHz).  These two rows are
  inside the frequency range and the Earth-space geometry that §3.1 states
  eq. 10 for.
- 30 GHz: the horizontal-path example in Step 4.

The last column assumes a receiver that adds no noise (NF = 0 dB).  A real
receiver adds `T_eff = T_ref · (10^(NF/10) − 1)`, and the sky temperature only
matters as far as it is comparable to that.  With NF = 2 dB (T_eff ≈ 170 K)
the same sky temperatures shift the reported SNR only between −4.6 dB
(100 MHz) and +4.2 dB (3 GHz), and no sky, however cold, can raise it by more
than 4.3 dB (the value as T_sky → 0).

> **Note at VHF:** below ~180 MHz the galactic median (eq. 13, extrapolated
> above 100 MHz) exceeds 290 K.
> The sky is genuinely hotter than the standard assumption in this range —
> the 290 K reference is too optimistic, not too pessimistic.

---

## Scope and sources

### Included in T_sky

| Source | Model | Section |
|---|---|---|
| **Galactic background** | Median noise figure `F_am = 52 − 23·log₁₀(f_MHz)` → temperature | P.372-16 §4.1, eq. 13 |
| **Atmospheric emission** | Radiometer equation using the link's atmospheric loss A | P.372-16 §3.1, eq. 10 |
| **Cosmic microwave background** | 2.7 K constant, attenuated by atmosphere | P.372-16 §3.1, eq. 10 (second term) |

### Excluded from T_sky

| Source | Reason for exclusion |
|---|---|
| **Lightning noise** (§5) | Requires chart lookup by season / geographic region; not analytically tractable; dominant only at MF/HF |
| **Man-made noise** (§6) | Site-dependent environment category — a property of the site, not of the sky; implemented separately in `src/p372/man_made_noise.rs` (§6.1) and combined with this result through §7.1 `combine_noise_figures` |
| **Sun** (§4.1) | Point source; requires antenna pointing direction (RA/Dec or Az/El); quiet Sun ≈ 10⁴ K at 10 GHz |
| **Moon** (§4.1) | Point source; 140–280 K above 1 GHz; requires pointing |
| **Ionospheric shielding** | Not modelled. P.372-16 §4.1: galactic noise is not observed below foF2 and is reduced up to about three times foF2, so T_gal is an upper bound there |
| **Clouds** | The crate has no cloud attenuation model, so nothing feeds cloud absorption into A |

Together, the three included terms are not a complete sky noise budget, and
each comes with its own limits.  P.372-16 gives eq. 13 for frequencies up to
about 100 MHz, and the crate carries it on above that (Step 1).  It gives
eq. 10 for 2–30 GHz, looking along an Earth-space path (Step 3).  The
absorption that eq. 10 needs comes from `ClearAirAtmosphere`, which stops at
350 GHz.  Nothing here accounts for clouds, lightning, the Sun, the Moon or
other discrete sources.

---

## Public API

```rust
use itu_rf::prelude::*;
use itu_rf::units::{Decibel, Frequency, gigahertz};

// Compute sky noise from the already-assembled link budget.
// `None` for a frequency that is not positive, NaN included.
let sky: SkyNoiseTemperature = sky_noise_temperature(
    frequency,                        // carrier frequency
    budget.atmospheric_loss,          // path absorption (Decibel, from P.676-13/P.838-3)
    &AtmosphericConditions::default(), // only temperature_c is used
)
.expect("positive frequency");

// Diagnostic breakdown.
println!("T_gal = {:.1} K  T_atm = {:.1} K  T_sky = {:.1} K",
         sky.galactic_k, sky.atmospheric_k, sky.total_k);

// Feed into SnrService.
let snr = SnrService::default().compute(&budget, bandwidth, sky.total_k);
```

### Return type

```rust
pub struct SkyNoiseTemperature {
    pub galactic_k:    f64,  // galactic median: 290 · 10^((52 − 23·log10(f_MHz))/10)
    pub atmospheric_k: f64,  // atmospheric emission + attenuated 2.7 K cosmic
    pub total_k:       f64,  // galactic_k + atmospheric_k
}
```

### Why no elevation angle parameter

`budget.atmospheric_loss` is the path atmospheric loss already integrated
by `ClearAirAtmosphere` (or `RainAtmosphere`) during the link budget computation.
Eq. 10 requires the path-integrated attenuation A (dB), and on an Earth-space
path this field is that value; on a terrestrial link it is only part of it (see
the next paragraph).  Passing `Decibel(0.0)` (from `TransparentAtmosphere`)
correctly yields `T_atm = 2.7 K`, the cosmic floor with a transparent sky.
`budget.diffraction_loss` stays out: eq. 10 treats A as absorption by air
radiating at T_mr, and diffraction by terrain is not that.

§3.1 states eq. 10 for the direction of an Earth-space path, with A the total
attenuation along it.  A terrestrial link's `atmospheric_loss` ends at the far
station, yet the antenna beam keeps going and also picks up emission from the
air behind that station; T_atm is therefore too low (Step 3).

One caveat inherited from the provider, not from P.372-16: a P.676-13 slant path
needs an oxygen equivalent height, which `ClearAirAtmosphere::new()` does not have.
Without one — an explicit `ClearAirAtmosphere::with_oxygen_equivalent_height(km)`,
or the Annex 2 table supplied by the caller under the `p676-annex2` feature —
`one_way_loss` returns `None` on a slant path, so no loss value reaches this
function at all.  Horizontal paths are unaffected and need no external data.

---

## AtmosphericConditions

`sky_noise_temperature` uses only one field:

```rust
pub struct AtmosphericConditions {
    pub temperature_c: f64,   // surface temperature (°C) → used for T_mr via eq. 11
    // other fields used by ClearAirAtmosphere / RainAtmosphere, not here
}
```

The `temperature_c` field feeds eq. 11 to compute the mean radiating
temperature `T_mr = 37.34 + 0.81 · T_s` (K).  All other fields (`pressure_hpa`,
`relative_humidity`, `rain_rate_mm_hr`) are irrelevant for T_sky and are ignored.

---

## Algorithm — four steps

### Step 1 — Galactic background (P.372-16 §4.1, eq. 13)

P.372-16 gives the **median galactic noise figure** for a vertical antenna
(eq. 13, identical to Table 1 curve E) with a decile deviation of ±2 dB:

```text
F_am  = 52 − 23·log₁₀(f_MHz)                    [dB]   (eq. 13)
T_gal = 290 · 10^(F_am / 10)                    [K]
      = 5.79 · f_GHz^−2.3                       [K]    (closed form)
```

This is the spec's own median over sky directions — eq. 14's
`(f/f_0)^−2.75` scaling law is for extrapolating a *known* brightness
temperature in a specific pointing direction (e.g. one read from the 408 MHz
sky-temperature maps of Figs 11a–11d) and is not used here, because the
crate's API carries no antenna pointing direction.  P.372-16 Part 2 says
that measurements show a 2 dB variation about the sky-average galactic curve,
and that a narrow beam toward the galactic pole sees 3 dB less than that curve
(the maximum for narrow beams is a dashed curve in its Fig. 3); § 4.1 gives
decile deviations of 2 dB.  §7.1 represents the spread as the fixed
σ = 1.56 dB lognormal that `NoiseCombinationInput::from_sky_noise` encodes.

§7.1 explicitly prescribes the eq. 13 median when combining galactic noise
with other sources, so deriving the combination input from `galactic_k`
follows § 7.1 by construction.

Values: 1 154 K at 100 MHz, inside the stated range; 45 K at 408 MHz and
5.8 K at 1 GHz, both the crate's extrapolation.

**Valid range:** eq. 13 is stated for frequencies up to about 100 MHz. Above
that the crate extrapolates the same 23 dB/decade slope; the extrapolation is
the crate's own, not part of P.372-16. §4.1 also says that galactic noise is not
observed below foF2 and is reduced up to about three times foF2. Eq. 13 is
stated "neglecting ionospheric shielding", and the crate does not model it
either, so the values are an upper bound there.

### Step 2 — Mean radiating temperature T_mr (P.372-16 §3.1, eq. 11)

```text
T_s  = conditions.temperature_c + 273.15         [K]   (surface temperature)
T_mr = 37.34 + 0.81 · T_s                        [K]   (eq. 11)
```

`T_mr` is the effective blackbody temperature of the atmosphere as a thermal
radiator.  At 15 °C, the temperature of `AtmosphericConditions::default()`:

```text
T_s  = 288.15 K
T_mr = 37.34 + 0.81 × 288.15 = 270.7 K
```

Eq. 11 gives 270.7 K at 15 °C and 250.5 K at −10 °C.  §3.1 introduces it "for
clear and cloudy weather", and adds that "In the absence of local data an
atmospheric mean radiating temperature, Tmr, of 275 K may be used for clear and
rainy weather."  The crate always uses eq. 11 with `temperature_c`.

### Step 3 — Atmospheric brightness temperature + cosmic background (P.372-16 §3.1, eq. 10)

```text
A_linear = 10^(−A_dB / 10)

T_atm = T_mr · (1 − A_linear) + 2.7 · A_linear  [K]    (eq. 10)
```

This is the **radiometer equation** for a single absorbing layer.  Intuition:

| A (dB) | A_linear | Physical meaning | T_atm |
|---|---|---|---|
| 0 | 1.0 | Fully transparent; atmosphere emits nothing | 2.7 K (cosmic floor only) |
| 1 | 0.794 | 20.6 % of power absorbed | T_mr × 0.206 + 2.7 × 0.794 ≈ 58 K |
| 10 | 0.100 | 90 % absorbed | T_mr × 0.9 + 2.7 × 0.1 ≈ 244 K |
| 30 | 0.001 | Essentially opaque | ≈ T_mr (atmosphere = blackbody) |

The `2.7 · A_linear` term is the 2.7 K cosmic microwave background (CMB)
transmitted through the atmosphere.  At low frequencies where the atmosphere is
transparent, T_atm = 2.7 K — the CMB is the irreducible sky noise floor.

`A_dB` is passed as `budget.atmospheric_loss` — the path loss already
computed by `ClearAirAtmosphere` or `RainAtmosphere`.  Rain and gas absorption
both contribute to `T_atm`: a rain-attenuated path is also a more emitting path.
Eq. 11 is stated for clear and cloudy weather, though, and the crate uses it
with rain too (Step 2).

**Scope.** §3.1 gives eq. 10 as an estimate "for frequencies between 2 and
30 GHz in the direction of the propagation path from the receiver to the
spacecraft transmitter", with A the total atmospheric attenuation along that
path.  `sky_noise_temperature` does not check either condition: it evaluates
eq. 10 at every frequency and for any loss value, and a result obtained
outside 2–30 GHz or off an Earth-space path is this crate's extension of the
equation.  On a terrestrial link the loss stops at the far station while the
antenna still sees the air beyond it, so T_atm comes out low.

### Step 4 — Total sky noise temperature

```text
T_sky = T_gal + T_atm                            [K]
```

The two sources are **additive in temperature** (i.e., in linear noise power),
which is the correct way to combine uncorrelated noise sources.

At 1 GHz through a transparent atmosphere (A = 0 dB):

```text
F_am  = 52 − 23·log₁₀(1000) = −17 dB
T_gal = 290 · 10^−1.7 = 5.79 K
T_atm = 270.7 · 0 + 2.7 · 1.0 = 2.7 K
T_sky = 5.79 + 2.7 = 8.49 K
```

At 30 GHz (`ClearAirAtmosphere`, 10 km horizontal path at ground level,
`AtmosphericConditions::default()`, A ≈ 0.95 dB).  This geometry is not the
Earth-space one §3.1 describes, and A leaves out everything past the far end
of the 10 km, so an antenna aimed along the path sees more than this T_atm:

```text
T_gal = 5.79 · 30^−2.3 ≈ 0.002 K  (negligible; eq. 13 extrapolated)
A_lin = 10^(−0.0949) ≈ 0.804
T_atm = 270.7 · 0.196 + 2.7 · 0.804 ≈ 53.1 + 2.2 = 55.3 K
T_sky ≈ 55.3 K
```

---

## Design decisions

| Decision | Choice | Rationale |
|---|---|---|
| Galactic model | Median noise figure, eq. 13 (`F_am = 52 − 23·log f_MHz`) | The spec's own median; the §7.1 combination prescribes exactly this value; no sky-map lookup or pointing direction needed |
| Atmospheric formula | Full P.372-16 eq. 10 including 2.7 K CMB term | CMB is the minimum sky temperature; transparent sky returns 2.7 K naturally. Applied at any frequency and to any path, beyond eq. 10's stated 2–30 GHz Earth-space scope |
| Mean radiating temperature | From `temperature_c` via eq. 11 at each call | More accurate than a constant; `AtmosphericConditions` already carries T_s |
| Elevation / path geometry | Not a parameter; use `budget.atmospheric_loss` directly | P.676-13/P.838-3 already integrate over the path; passing elevation separately would duplicate that work |
| Non-positive / NaN frequency | `!(f_mhz > 0.0)` guard returning `None` | Eq. 13's `log₁₀(f_MHz)` is undefined there: without the guard, 0 Hz gives an infinite `galactic_k` and a negative or NaN frequency gives NaN, which `from_sky_noise` would carry into §7.1. Same guard as `ManMadeNoise::for_environment` |
| Return type | `Option<SkyNoiseTemperature { galactic_k, atmospheric_k, total_k }>` | Components enable diagnostics; `Snr`-struct pattern is already established. `None` only for a frequency that is not positive (row above) |
| Lightning noise | Excluded | Chart-based, HF/MF-only; not analytically tractable without large lookup tables |
| Man-made noise | Excluded from T_sky; its own module | Different character (site property, not sky property); the simple formula `F_a = c − d·log(f)` warrants its own function — `p372::man_made_noise`, combined with this result via §7.1 |
| Sun / Moon | Excluded | Point sources requiring antenna pointing (RA/Dec / Az/El) not yet available in the API |

---

## Test coverage

Tests live at the bottom of `src/p372/sky_noise.rs`.

| Test | Condition | Expected | Purpose |
|---|---|---|---|
| `transparent_sky_1ghz_galactic_dominates` | f = 1 GHz, A = 0 dB, 15 °C | T_gal ≈ 5.79 K, T_atm = 2.7 K, T_sky ≈ 8.49 K | Checks the eq. 13 → temperature conversion and the cosmic floor simultaneously |
| `galactic_100mhz_matches_eq13` | f = 100 MHz, A = 0 dB | T_gal ≈ 1 154 K (= 290·10^0.6) | Anchors the implementation to eq. 13 inside its stated validity range; §7.1 prescribes this median for combination |
| `transparent_sky_10ghz_galactic_negligible` | f = 10 GHz, A = 0 dB | T_gal < 0.05 K, T_atm = 2.7 K | Confirms the 23 dB/decade slope suppresses galactic noise above X-band |
| `transparent_atmosphere_always_gives_cosmic_floor` | A = 0 dB, f ∈ {0.5, 1, 10, 30} GHz | T_atm = 2.7 K at every frequency | Boundary identity: a fully transparent sky must give exactly the CMB floor |
| `atmospheric_loss_raises_sky_temperature` | f = 1 GHz, A = 1 dB vs 0 dB | T_atm(1 dB) > T_atm(0 dB) > 2.7 K | Guards sign and direction of the eq. 10 radiometer formula |
| `opaque_atmosphere_saturates_at_t_mr` | f = 10 GHz, A = 30 dB, 15 °C | T_atm ≈ T_mr = 270.7 K ± 1 K | Saturation limit: opaque atmosphere radiates as a blackbody at T_mr |
| `surface_temperature_scales_t_mr` | f = 10 GHz, A = 30 dB, T_s = 30 °C vs 0 °C | ΔT_atm = 0.81 × 30 = 24.3 K ± 0.5 K | Confirms `temperature_c` is propagated through eq. 11; guards against a hard-coded T_mr constant |
| `total_is_sum_of_components` | f = 5 GHz, A = 2 dB | `total_k == galactic_k + atmospheric_k` exactly | Struct construction identity; a field assignment typo would break downstream callers silently |
| `rejects_zero_frequency` | f = 0 | `None` | Eq. 13 at 0 Hz is infinite; catches a missing guard and one written as `f_mhz < 0.0` |
| `rejects_negative_frequency` | f = −1 GHz | `None` | `log₁₀` of a negative is NaN; catches a guard written as `f_mhz == 0.0` |
| `rejects_nan_frequency` | f = NaN | `None` | Pins the `!(f_mhz > 0.0)` guard form; a `f_mhz <= 0.0` guard lets NaN through |

---

## Running the tests

```bash
cargo test -p itu-rf p372::sky_noise
```

Expected: 11 tests pass.

---

## Files

| File / reference | Role |
|---|---|
| `src/p372/sky_noise.rs` | `SkyNoiseTemperature` struct, `sky_noise_temperature` function, 11 tests + 1 doc-test |
| `src/p372/mod.rs` | Module declaration and re-exports |
| `src/p372/combination.rs` | `NoiseCombinationInput::from_sky_noise` — consumes `galactic_k` as the §7.1 median and `atmospheric_k` as the deterministic offset |
| `src/prelude.rs` | Re-exports `sky_noise_temperature`, `SkyNoiseTemperature` |
| `src/atmosphere.rs` | `AtmosphericConditions` struct — provides `temperature_c` for T_mr |
| [ITU-R P.372-16 (08/2022)](https://www.itu.int/rec/R-REC-P.372/en) | The Recommendation itself (§3.1 eqs. 10–11; §4.1 eqs. 13–14) — obtain it from the ITU |

---

## References

- **[ITU-R P.372-16](https://www.itu.int/rec/R-REC-P.372/en)** (revision 16,
  08/2022) — Radio noise.  §3.1 (atmospheric brightness
  temperature, eqs. 10–11); §4.1 (extra-terrestrial sources, eqs. 13–14;
  Figs 2–3 galactic noise curves; Figs 11a–11d 408 MHz sky maps).
- **[ITU-R P.676-13](https://www.itu.int/rec/R-REC-P.676/en)** (revision 13,
  08/2022) — Atmospheric gas attenuation.  The `atmospheric_loss`
  fed to `sky_noise_temperature` is computed by `ClearAirAtmosphere`; the same
  loss that attenuates the signal also determines how much the atmosphere emits.
- **[ITU-R P.838-3](https://www.itu.int/rec/R-REC-P.838/en)** (revision 3,
  03/2005) — Specific rain attenuation.  `RainAtmosphere` adds
  rain loss to `atmospheric_loss`; rain-attenuated paths have higher T_atm.
