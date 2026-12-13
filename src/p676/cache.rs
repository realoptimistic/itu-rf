//! Caching wrapper around the ITU-R P.676-13 LBL coefficient computation.
//!
//! [`CachingClearAirAtmosphere`] caches the expensive LBL coefficient step —
//! thermodynamics + the 44-line O₂ sum + the 35-line H₂O sum — and runs the
//! cheap path-integration step on every call.  When to use it, its memory
//! limit and its behaviour across threads are documented on the type itself.

use std::collections::HashMap;
use std::fmt;
use std::sync::{PoisonError, RwLock, RwLockReadGuard, RwLockWriteGuard};

use crate::atmosphere::{AtmosphericConditions, RfAtmosphereProvider};
use crate::units::{Decibel, Frequency, gigahertz};

use super::{
    ClearAirAtmosphere, LblCoefficients, OxygenEquivalentHeight, apply_path, lbl_coefficients,
};

/// Altitude quantisation step for the cache key (m).
///
/// Rounding to the nearest 10 m moves the altitude the coefficients are
/// computed at by at most 5 m.  Under this crate's fixed 8 500 m barometric
/// scale height that changes the pressure by at most 0.06 %.  The loss moves
/// by at most about 0.12 % with a fixed h_o, and by at most about 0.18 % with
/// the Annex 2 table, whose h_o is also looked up at the rounded altitude's
/// pressure (1–350 GHz, endpoints up to 20 km, the default conditions and
/// corners of the validated ones), far below the model's accuracy.  Without
/// binning, every metre an endpoint moves would mint a new cache key — zero
/// hit rate for any moving station, and a cache that keeps filling up.
const H_QUANT_M: f64 = 10.0;

/// Default limit on the number of cached entries.
///
/// An entry is an 80 B key/value pair.  std's `HashMap` keeps its table at
/// most 7/8 full and sizes it in powers of two, so 65 536 entries occupy
/// 131 072 slots of 81 B: about 10.6 MB at the limit.
const DEFAULT_MAX_ENTRIES: usize = 65_536;

type LblMap = HashMap<LblCacheKey, LblCoefficients>;

/// Cache key: exact bit-pattern of every input that affects `lbl_coefficients`,
/// with the lower altitude quantised to [`H_QUANT_M`] bins.
///
/// `rain_rate_mm_hr` is omitted — [`ClearAirAtmosphere`] ignores it.
/// Each field is stored as its bit pattern ([`f64::to_bits`]), which makes
/// the key hashable and comparable without [`Hash`] on
/// [`AtmosphericConditions`].  Matching bits is stricter than `==`: a
/// temperature of −0.0 °C gets an entry of its own beside 0.0 °C, holding the
/// same coefficients.  The guards in `one_way_loss` run before the lookup, so
/// a NaN or infinite frequency, temperature, pressure or humidity never gets
/// this far.
///
/// [`ClearAirAtmosphere`]: crate::p676::ClearAirAtmosphere
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
struct LblCacheKey {
    f_bits: u64,     // f_ghz
    h_low_bits: u64, // h_low_m quantised to H_QUANT_M bins (clamped ≥ 0)
    p_bits: u64,     // pressure_hpa
    t_bits: u64,     // temperature_c
    rh_bits: u64,    // relative_humidity
}

impl LblCacheKey {
    fn new(f_ghz: f64, h_low_m: f64, conditions: &AtmosphericConditions) -> Self {
        Self {
            f_bits: f_ghz.to_bits(),
            h_low_bits: h_low_m.to_bits(),
            p_bits: conditions.pressure_hpa.to_bits(),
            t_bits: conditions.temperature_c.to_bits(),
            rh_bits: conditions.relative_humidity.to_bits(),
        }
    }
}

/// Drop-in replacement for [`ClearAirAtmosphere`] that caches the expensive
/// LBL coefficient computation (Steps 1–5 of the algorithm in the
/// [`p676`](crate::p676) module docs) keyed on
/// `(frequency, lower-altitude, atmospheric-conditions)`.
///
/// Build it as a [`ClearAirAtmosphere`] is built, with [`new`](Self::new) or
/// [`with_oxygen_equivalent_height`](Self::with_oxygen_equivalent_height), or
/// from a configured one, an Annex 2 table included, with
/// [`wrapping`](Self::wrapping) or `From`, which keep its source of the
/// oxygen equivalent height.
///
/// ## When to use
///
/// When many paths share the same carrier frequency and atmospheric
/// conditions, for example all pairwise paths among N ≥ 8 stations.  At sea
/// level with homogeneous conditions every one of the N² path evaluations
/// maps to a single cache entry, reducing O(N²) expensive LBL computations to
/// O(1).  Calls that never repeat a (frequency, 10 m altitude band,
/// conditions) key gain nothing, for example when the conditions change from
/// call to call: every such call misses.
///
/// ## Accuracy
///
/// The coefficient altitude is quantised to 10 m bins, so
/// results can differ from [`ClearAirAtmosphere`] by up to about 0.12 % of
/// the loss with a fixed h_o, and up to about 0.18 % with the Annex 2 table
/// (its h_o follows the rounded altitude's pressure too) — well below the
/// model's own accuracy.  The path-integration step always uses the exact
/// altitudes.
///
/// ## Memory
///
/// The cache holds at most 65 536 entries by default, about 10.6 MB;
/// [`with_max_entries`](Self::with_max_entries) changes the limit.  When a new
/// entry would go over it, the cache is emptied first and refills from there.
/// The cached computation is a pure function, so emptying the cache changes
/// speed, never results.  The altitude quantisation keeps moving stations from
/// adding an entry every metre: one entry per 10 m altitude band per
/// frequency/conditions pair.
///
/// ## Threads
///
/// A provider shared between threads gives the same results, but every call
/// takes the same lock, and total throughput does not grow with the number of
/// threads sharing it.  For parallel work give each worker thread its own
/// clone: cloning is cheap, keeps the configuration (an Annex 2 table is
/// shared, not copied) and starts with an empty cache.  The limit applies to
/// each clone separately.
///
/// ```
/// use std::thread;
///
/// use itu_rf::prelude::*;
/// use itu_rf::units::{Frequency, gigahertz};
///
/// let provider = CachingClearAirAtmosphere::with_oxygen_equivalent_height(5.0);
/// let conditions = AtmosphericConditions::default();
/// let carrier = Frequency::new::<gigahertz>(10.0);
///
/// thread::scope(|s| {
///     for worker in 0..4_u32 {
///         let local = provider.clone(); // one cache per worker thread
///         let conditions = &conditions;
///         s.spawn(move || {
///             let range_m = 20_000.0 + 1_000.0 * f64::from(worker);
///             local.one_way_loss(carrier, 0.0, 3_000.0, range_m, conditions)
///         });
///     }
/// });
/// ```
///
/// [`ClearAirAtmosphere`]: crate::p676::ClearAirAtmosphere
pub struct CachingClearAirAtmosphere {
    equivalent_height: OxygenEquivalentHeight,
    max_entries: usize,
    cache: RwLock<LblMap>,
}

impl CachingClearAirAtmosphere {
    /// Annex 1 only: specific attenuation and horizontal paths, no external
    /// data required. Slant paths return `None`; see
    /// [`ClearAirAtmosphere::new`] for what counts as horizontal.
    pub fn new() -> Self {
        Self::default()
    }

    /// Cache in front of a configured [`ClearAirAtmosphere`], inheriting its
    /// oxygen equivalent-height source.  `CachingClearAirAtmosphere::from`
    /// (or `.into()` on the clear-air model) does the same.
    pub fn wrapping(inner: ClearAirAtmosphere) -> Self {
        Self {
            equivalent_height: inner.equivalent_height().clone(),
            max_entries: DEFAULT_MAX_ENTRIES,
            cache: RwLock::default(),
        }
    }

    /// Use a fixed oxygen equivalent height `h_o` (km) for slant paths.
    ///
    /// See [`ClearAirAtmosphere::with_oxygen_equivalent_height`].
    pub fn with_oxygen_equivalent_height(h_o_km: f64) -> Self {
        Self::wrapping(ClearAirAtmosphere::with_oxygen_equivalent_height(h_o_km))
    }

    /// Limit the cache to `max_entries` entries instead of the default 65 536.
    ///
    /// Choose a limit above the number of distinct (frequency, 10 m altitude
    /// band, conditions) combinations your calls use; below it the cache keeps
    /// emptying itself and most calls miss.  `0` turns caching off: every call
    /// computes and nothing is stored.  The limit applies at once: a cache
    /// that already holds more entries is emptied and its memory released.
    #[must_use]
    pub fn with_max_entries(mut self, max_entries: usize) -> Self {
        self.max_entries = max_entries;
        let map = self.cache.get_mut().unwrap_or_else(PoisonError::into_inner);
        if map.len() > max_entries {
            *map = LblMap::new();
        }
        self
    }

    /// Number of cached entries.
    pub fn len(&self) -> usize {
        self.map().len()
    }

    /// Whether the cache holds no entries.
    pub fn is_empty(&self) -> bool {
        self.map().is_empty()
    }

    /// Remove every cached entry.
    ///
    /// Useful when the conditions you pass change for good, for example after
    /// a weather update: entries for the old conditions would never be hit
    /// again.  The memory stays allocated for the entries that follow.
    pub fn clear(&self) {
        self.map_mut().clear();
    }

    // Nothing under the write lock can panic partway through an update — the
    // key's hash can't panic and every entry is a finished value — so a
    // poisoned lock still guards a usable map.
    fn map(&self) -> RwLockReadGuard<'_, LblMap> {
        self.cache.read().unwrap_or_else(PoisonError::into_inner)
    }

    fn map_mut(&self) -> RwLockWriteGuard<'_, LblMap> {
        self.cache.write().unwrap_or_else(PoisonError::into_inner)
    }
}

impl Default for CachingClearAirAtmosphere {
    fn default() -> Self {
        Self::wrapping(ClearAirAtmosphere::default())
    }
}

impl From<ClearAirAtmosphere> for CachingClearAirAtmosphere {
    /// Equivalent to [`wrapping`](Self::wrapping).  The result finds h_o as
    /// `clear_air` does, whether it has none, a fixed value or an Annex 2
    /// table (shared with any clone of the model, not copied), holds no entry
    /// yet, and may grow to 65 536 of them, as any new provider may.
    fn from(clear_air: ClearAirAtmosphere) -> Self {
        Self::wrapping(clear_air)
    }
}

/// The clone keeps the configuration — equivalent-height source and entry
/// limit — and starts with an empty cache, so each clone can serve its own
/// worker thread without sharing a lock.  Results are the same either way.
impl Clone for CachingClearAirAtmosphere {
    fn clone(&self) -> Self {
        Self {
            equivalent_height: self.equivalent_height.clone(),
            max_entries: self.max_entries,
            cache: RwLock::default(),
        }
    }
}

impl fmt::Debug for CachingClearAirAtmosphere {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        // The entry count, not the entries: a full cache holds 65 536 of them.
        f.debug_struct("CachingClearAirAtmosphere")
            .field("equivalent_height", &self.equivalent_height)
            .field("len", &self.len())
            .field("max_entries", &self.max_entries)
            .finish()
    }
}

impl RfAtmosphereProvider for CachingClearAirAtmosphere {
    fn one_way_loss(
        &self,
        frequency: Frequency,
        observer_alt_m: f64,
        target_alt_m: f64,
        slant_range_m: f64,
        conditions: &AtmosphericConditions,
    ) -> Option<Decibel> {
        let f_ghz = frequency.get::<gigahertz>();

        // Step 0 — the same guards, in the same order, as
        // ClearAirAtmosphere::one_way_loss in mod.rs; keep the two identical.
        // They run before the lookup, so no NaN or infinite input reaches the
        // cache key.
        if !slant_range_m.is_finite() || slant_range_m <= 0.0 {
            return None;
        }
        if !f_ghz.is_finite() || f_ghz > 350.0 {
            return None;
        }
        if !(conditions.temperature_c.is_finite()
            && conditions.pressure_hpa.is_finite()
            && conditions.relative_humidity.is_finite())
        {
            return None;
        }
        if f_ghz < 1.0 {
            return Some(Decibel(0.0));
        }

        let h_low_m = observer_alt_m.min(target_alt_m).max(0.0);
        let h_high_m = observer_alt_m.max(target_alt_m).max(0.0);

        // Quantise the *coefficient* altitude so endpoint movement maps to
        // a stable key; `apply_path` below still uses the exact altitudes.
        let h_low_q = (h_low_m / H_QUANT_M).round() * H_QUANT_M;
        let key = LblCacheKey::new(f_ghz, h_low_q, conditions);

        // Fast path: shared read-lock, released before the slow path.
        if let Some(&coeff) = self.map().get(&key) {
            return apply_path(coeff, h_low_m, h_high_m, slant_range_m);
        }

        // Slow path: compute outside the lock, store under the write-lock.
        let coeff = lbl_coefficients(f_ghz, h_low_q, conditions, &self.equivalent_height);
        if self.max_entries > 0 {
            let mut map = self.map_mut();
            // Empty a full cache before adding a new key.  Another thread may
            // have stored this key since our read-lock miss; then nothing is
            // new, `or_insert` keeps the existing (identical) entry, and the
            // cache is left as it is.
            if map.len() >= self.max_entries && !map.contains_key(&key) {
                map.clear();
            }
            map.entry(key).or_insert(coeff);
        }
        apply_path(coeff, h_low_m, h_high_m, slant_range_m)
    }
}

#[cfg(test)]
mod tests {
    use crate::units::{Decibel, Frequency, gigahertz};
    use approx::assert_abs_diff_eq;

    use super::*;
    use crate::atmosphere::{AtmosphericConditions, RfAtmosphereProvider};
    use crate::p676::ClearAirAtmosphere;

    /// Representative h_o for the cache tests. The Annex 2 coefficient table
    /// is not distributed with this crate (see `NOTICE`), so the reference and
    /// the cached provider are both pinned to the same fixed value — which is
    /// exactly what these tests need, since they assert the two agree.
    const TEST_H_O_KM: f64 = 5.0;

    /// What `AtmosphericConditions::default()` returns: this crate's own
    /// 1 013.25 hPa, 15 °C and 60 % RH.
    fn defaults() -> AtmosphericConditions {
        AtmosphericConditions::default()
    }
    fn freq(ghz: f64) -> Frequency {
        Frequency::new::<gigahertz>(ghz)
    }

    /// `CachingClearAirAtmosphere` must return the same value as
    /// `ClearAirAtmosphere` for representative inputs covering every branch:
    /// the sub-1 GHz guard, a horizontal path at 10 GHz, near the H₂O
    /// resonance at 22.235 GHz, the 60 GHz O₂ peak, and a slant path with
    /// an elevated lower endpoint.
    ///
    /// **Why:** if the guard set or thermodynamic derivation ever diverges from
    /// the reference implementation the cache silently introduces systematic
    /// bias into every link budget.  Comparing against the authoritative
    /// `ClearAirAtmosphere` output rather than hard-coded expected values means
    /// this test tracks any future corrections to the reference automatically.
    #[test]
    fn caching_provider_matches_clear_air() {
        let reference = ClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM);
        let cached = CachingClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM);
        let c = defaults();

        for (f_ghz, obs_alt, tgt_alt, range_m) in [
            (0.5_f64, 0.0, 0.0, 10_000.0),      // sub-1 GHz guard → Some(0.0)
            (10.0, 0.0, 0.0, 50_000.0),         // 10 GHz, horizontal
            (22.235, 0.0, 100.0, 10_050.0),     // near H₂O resonance, mild slant
            (60.0, 0.0, 0.0, 5_000.0),          // O₂ peak band
            (100.0, 500.0, 10_000.0, 10_012.5), // slant, elevated lower endpoint
        ] {
            let f = freq(f_ghz);
            let ref_val = reference.one_way_loss(f, obs_alt, tgt_alt, range_m, &c);
            let cached_val = cached.one_way_loss(f, obs_alt, tgt_alt, range_m, &c);
            match (ref_val, cached_val) {
                (None, None) => {}
                (Some(r), Some(v)) => assert_abs_diff_eq!(r.0, v.0, epsilon = 1e-4),
                _ => panic!("Some/None mismatch at {f_ghz} GHz"),
            }
        }
    }

    /// The second call with identical inputs returns the same value and does
    /// not grow the cache beyond one entry.
    ///
    /// **Why:** a broken `or_insert` that always recomputes would pass the
    /// correctness test above but negate the entire performance benefit.
    /// Checking the cache length after two identical calls verifies the
    /// hit path is exercised.
    #[test]
    fn second_call_same_key_returns_consistent_result() {
        let provider = CachingClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM);
        let c = defaults();

        let first = provider.one_way_loss(freq(10.0), 0.0, 0.0, 50_000.0, &c);
        let second = provider.one_way_loss(freq(10.0), 0.0, 0.0, 50_000.0, &c);
        assert_eq!(
            first, second,
            "identical calls must return identical results"
        );

        let cache_len = provider.len();
        assert_eq!(
            cache_len, 1,
            "repeated call on the same key must not grow the cache"
        );
    }

    /// Two different frequencies produce two separate cache entries, and both
    /// return distinct (correct) attenuation values.
    ///
    /// **Why:** a hash collision or key-construction bug (e.g. only hashing
    /// `h_low_bits` and not `f_bits`) could map two frequencies to the same
    /// cached result, introducing systematic errors whenever several carriers
    /// share one provider.
    #[test]
    fn different_frequencies_get_separate_cache_entries() {
        let provider = CachingClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM);
        let c = defaults();

        let loss_10 = provider
            .one_way_loss(freq(10.0), 0.0, 0.0, 50_000.0, &c)
            .unwrap();
        let loss_22 = provider
            .one_way_loss(freq(22.235), 0.0, 0.0, 50_000.0, &c)
            .unwrap();

        assert!(
            (loss_10.0 - loss_22.0).abs() > 0.01,
            "10 GHz and 22.235 GHz must give distinct attenuation values",
        );
        assert_eq!(
            provider.len(),
            2,
            "two distinct frequencies must produce two cache entries",
        );
    }

    /// Altitudes within the same 10 m bin share a single cache entry, and
    /// the quantised result stays within 0.1 % of the exact reference.
    ///
    /// **Why:** without quantisation every metre an endpoint moves mints
    /// a new key — zero hit rate and unbounded growth for any moving
    /// station, defeating the cache's purpose.  The 498 m and 503 m calls
    /// both round to the 500 m bin.  Rounding moves the coefficient altitude
    /// by at most 5 m, which under this crate's fixed 8 500 m barometric scale
    /// height changes the pressure by at most 0.06 %.  Here the 2 m shift
    /// changes the loss by 0.013 %, inside the 0.1 % bound; coefficients
    /// computed at 0 m in place of the binned altitude change it by 3.1 %
    /// and fail the bound.
    #[test]
    fn nearby_altitudes_share_cache_entry() {
        let provider = CachingClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM);
        let reference = ClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM);
        let c = defaults();

        let a = provider
            .one_way_loss(freq(22.235), 498.0, 5_000.0, 20_000.0, &c)
            .unwrap();
        let b = provider
            .one_way_loss(freq(22.235), 503.0, 5_000.0, 20_000.0, &c)
            .unwrap();
        assert_eq!(
            provider.len(),
            1,
            "498 m and 503 m must both quantise to the 500 m bin",
        );

        let r = reference
            .one_way_loss(freq(22.235), 498.0, 5_000.0, 20_000.0, &c)
            .unwrap();
        assert!(
            (a.0 - r.0).abs() / r.0 < 1e-3,
            "quantised loss {:.4} dB must stay within 0.1 % of exact {:.4} dB",
            a.0,
            r.0,
        );
        // b shares the coefficients with a; only apply_path's exact
        // altitude differs, so the two must be close but not identical.
        assert!((a.0 - b.0).abs() / a.0 < 1e-2);
    }

    /// Guard-path calls (range ≤ 0, f > 350 GHz, f < 1 GHz) return the
    /// correct sentinel without writing to the cache.
    ///
    /// **Why:** a guard that falls through to `lbl_coefficients` would invoke
    /// the LBL sum at an out-of-range frequency and could permanently cache a
    /// garbage or NaN result for that key.  The cache must stay empty after
    /// all three guard paths are exercised.
    #[test]
    fn guards_bypass_cache() {
        let provider = CachingClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM);
        let c = defaults();

        assert!(
            provider
                .one_way_loss(freq(10.0), 0.0, 0.0, -1.0, &c)
                .is_none(),
            "degenerate range must return None"
        );
        assert!(
            provider
                .one_way_loss(freq(400.0), 0.0, 0.0, 1_000.0, &c)
                .is_none(),
            "above-350-GHz must return None"
        );
        assert_eq!(
            provider.one_way_loss(freq(0.5), 0.0, 0.0, 1_000.0, &c),
            Some(Decibel(0.0)),
            "sub-1-GHz must return Some(0.0)",
        );

        assert_eq!(
            provider.len(),
            0,
            "guard-path calls must not write to the cache",
        );
    }

    /// Each guard boundary (the calls listed on `guard_boundary_test_calls`)
    /// gives the same result as `ClearAirAtmosphere`, bit for bit, and the
    /// outcome the list names; the calls that end at a guard store nothing,
    /// and each call that runs the line sums stores one entry.
    ///
    /// **Why:** the cache repeats the uncached guards by hand, so this copy
    /// can drift on its own.  `>= 350.0` or `<= 1.0` here, in place of
    /// `> 350.0` and `< 1.0`, changes the result at exactly 350 GHz or 1 GHz;
    /// a range guard moved after the sub-1 GHz shortcut returns `Some(0 dB)`
    /// for a zero range at 0.5 GHz; and a guard moved after the lookup stores
    /// an entry for the call.  `guards_bypass_cache` stays 50 GHz and 0.5 GHz
    /// away from the boundaries, so it sees none of this.
    #[test]
    fn guard_boundaries_match_the_uncached_model_and_store_nothing() {
        use crate::p676::GuardOutcome;

        let reference = ClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM);
        let provider = CachingClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM);
        let c = defaults();
        let mut entries = 0;
        for (f_ghz, range_m, outcome) in crate::p676::guard_boundary_test_calls() {
            let got = provider.one_way_loss(freq(f_ghz), 0.0, 0.0, range_m, &c);
            let what = format!("{f_ghz:e} GHz, range {range_m} m");
            assert_eq!(
                got,
                reference.one_way_loss(freq(f_ghz), 0.0, 0.0, range_m, &c),
                "{what}"
            );
            let matches = match outcome {
                GuardOutcome::NoModel => got.is_none(),
                GuardOutcome::Floor => got == Some(Decibel(0.0)),
                GuardOutcome::Evaluated => got.is_some_and(|loss| loss.0 > 0.0),
            };
            assert!(matches, "{what}: expected {outcome:?}, got {got:?}");
            if outcome == GuardOutcome::Evaluated {
                entries += 1;
            }
            assert_eq!(provider.len(), entries, "cache length after {what}");
        }
    }

    /// A NaN or infinite input (the cases listed on `non_finite_test_calls`)
    /// gives `None`, as it does from `ClearAirAtmosphere`, and stores nothing.
    ///
    /// **Why:** the cache repeats the uncached guards by hand, before its
    /// lookup.  A guard missing from this copy, or placed after the sub-1 GHz
    /// shortcut, returns `Some(0 dB)` at 0.5 GHz; one placed after the lookup
    /// stores an entry for the call, NaN key or not, and that shows as a
    /// non-empty cache even where the result is still `None`.
    #[test]
    fn non_finite_inputs_give_none_and_store_nothing() {
        let provider = CachingClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM);
        for (f, a, b, r, c) in crate::p676::non_finite_test_calls() {
            assert_eq!(
                provider.one_way_loss(f, a, b, r, &c),
                None,
                "{:?} GHz, ({a}, {b}) m, range {r} m, {c:?}",
                f.get::<gigahertz>(),
            );
        }
        assert!(
            provider.is_empty(),
            "no call with a non-finite input may reach the cache",
        );
    }

    /// A full cache is emptied before a new key is stored: it never holds
    /// more than the limit, a hit leaves it alone, and every result matches
    /// the uncached provider exactly.
    ///
    /// **Why:** a limit that is never checked lets memory grow without bound,
    /// which is what the limit exists to stop.  Emptying on a hit would throw
    /// away entries for nothing, and dropping the new entry or returning a
    /// stale one after emptying would show up as a wrong length or a wrong
    /// loss.  h_low = 0 sits on a bin boundary, so the cached and uncached
    /// losses are bit-identical.
    #[test]
    fn full_cache_is_emptied_before_a_new_key() {
        let reference = ClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM);
        let provider = CachingClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM)
            .with_max_entries(2);
        let c = defaults();
        let check = |ghz: f64, expected_len: usize| {
            let got = provider.one_way_loss(freq(ghz), 0.0, 1_000.0, 20_000.0, &c);
            let want = reference.one_way_loss(freq(ghz), 0.0, 1_000.0, 20_000.0, &c);
            assert_eq!(got, want, "loss at {ghz} GHz");
            assert_eq!(provider.len(), expected_len, "length after {ghz} GHz");
        };

        check(10.0, 1);
        check(22.235, 2); // now full
        check(10.0, 2); // hit: nothing emptied
        check(60.0, 1); // new key: emptied, then stored
        check(22.235, 2); // refilled with the same result as before
    }

    /// `with_max_entries(0)` turns caching off: results still match the
    /// uncached provider and nothing is stored, even on a provider that
    /// already holds entries.
    ///
    /// **Why:** without the explicit zero case the "empty when full" check
    /// would run on every miss and then store the entry anyway, so a caller
    /// who asked for no cache would still get a one-entry cache.  And since
    /// the limit is only checked when storing, entries already present when
    /// the limit is set would otherwise stay and keep being served forever.
    #[test]
    fn zero_limit_stores_nothing() {
        let reference = ClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM);
        let provider = CachingClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM)
            .with_max_entries(0);
        let c = defaults();

        for ghz in [10.0, 10.0, 60.0] {
            assert_eq!(
                provider.one_way_loss(freq(ghz), 0.0, 1_000.0, 20_000.0, &c),
                reference.one_way_loss(freq(ghz), 0.0, 1_000.0, 20_000.0, &c),
            );
        }
        assert!(provider.is_empty(), "a zero limit must store nothing");

        let used = CachingClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM);
        used.one_way_loss(freq(10.0), 0.0, 1_000.0, 20_000.0, &c);
        let used = used.with_max_entries(0);
        assert!(
            used.is_empty(),
            "setting a zero limit must drop existing entries"
        );
        used.one_way_loss(freq(10.0), 0.0, 1_000.0, 20_000.0, &c);
        assert!(
            used.is_empty(),
            "a zero limit must store nothing afterwards"
        );
    }

    /// A provider holding 3 entries keeps them all under a new limit of 3,
    /// and is emptied by a limit of 2, below what it holds.
    ///
    /// **Why:** the limit applies at once, to a provider over it only.  A
    /// test of the limit with `>=` would empty a provider that holds exactly
    /// its limit, and one that emptied only for a limit of 0 would keep 3
    /// entries under a limit of 2 until the next miss.
    #[test]
    fn a_lower_limit_empties_only_a_provider_over_it() {
        let c = defaults();
        let filled = || {
            let provider = CachingClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM);
            for ghz in [10.0, 22.235, 60.0] {
                provider.one_way_loss(freq(ghz), 0.0, 1_000.0, 20_000.0, &c);
            }
            assert_eq!(provider.len(), 3);
            provider
        };
        assert_eq!(filled().with_max_entries(3).len(), 3);
        assert!(filled().with_max_entries(2).is_empty());
    }

    /// Every constructor starts with the 65 536-entry default limit, and a
    /// provider from `new()` or `default()` actually caches.
    ///
    /// **Why:** the limit field defaults to 0 for a derived `Default`, which
    /// turns caching off without changing a single result, so no other test
    /// would notice.  The value itself is quoted in the rustdoc and the
    /// changelog, and in `docs/p676-13.md` and `CONTRIBUTING.md` in the source
    /// repository.
    #[test]
    fn every_constructor_gets_the_default_limit() {
        assert_eq!(DEFAULT_MAX_ENTRIES, 65_536, "the documented default");
        let c = defaults();
        for provider in [
            CachingClearAirAtmosphere::new(),
            CachingClearAirAtmosphere::default(),
            CachingClearAirAtmosphere::wrapping(ClearAirAtmosphere::new()),
            CachingClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM),
        ] {
            assert_eq!(provider.max_entries, DEFAULT_MAX_ENTRIES);
            // Horizontal path: needs no h_o, so `new()` handles it too.
            provider.one_way_loss(freq(10.0), 0.0, 0.0, 10_000.0, &c);
            assert_eq!(provider.len(), 1, "the provider must cache");
        }
    }

    /// `CachingClearAirAtmosphere::from` a `ClearAirAtmosphere` with no h_o,
    /// with a fixed h_o and, with the `p676-annex2` feature, with a table of
    /// three invented rows starts empty with the default limit, and gives the
    /// losses of the caching provider that its own constructors make for that
    /// source (`new`, `with_oxygen_equivalent_height`, `wrapping`) bit for
    /// bit, and those of the clear-air model itself within the documented
    /// 0.12 % (fixed h_o) or 0.18 % (Annex 2 table) of the 10 m altitude bins:
    /// on a horizontal path and on slant paths from endpoints off and on a bin
    /// boundary.  The slant paths are `None` without an h_o and `Some` with
    /// one.
    ///
    /// **Why:** a `from` that ignored its argument and returned `new()` would
    /// have no h_o for any input and give `None` for every slant path, and
    /// one that read h_o from the table once and kept it as a fixed value
    /// would move them off the uncached model's.  One that set its limit from
    /// a derived `Default`, 0, would cache nothing without changing a single
    /// result, and one that started from a filled cache would not be empty.
    #[test]
    fn from_clear_air_keeps_the_configuration_with_the_default_limit() {
        type Source = fn() -> ClearAirAtmosphere;
        type Direct = fn() -> CachingClearAirAtmosphere;
        #[cfg_attr(not(feature = "p676-annex2"), allow(unused_mut))]
        let mut sources: Vec<(&str, Source, Direct, f64)> = vec![
            (
                "no h_o",
                ClearAirAtmosphere::new,
                CachingClearAirAtmosphere::new,
                1.2e-3,
            ),
            (
                "a fixed h_o",
                || ClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM),
                || CachingClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM),
                1.2e-3,
            ),
        ];
        #[cfg(feature = "p676-annex2")]
        {
            fn table() -> ClearAirAtmosphere {
                let rows = "10.0 1.0 0.01 0.001 0.02\n\
                            11.0 2.0 0.006 0.003 0.1\n\
                            12.0 0.5 0.012 0.002 0.05\n";
                ClearAirAtmosphere::with_annex2_data(rows.as_bytes()).expect("parses")
            }
            sources.push((
                "an Annex 2 table",
                table,
                || CachingClearAirAtmosphere::wrapping(table()),
                1.8e-3,
            ));
        }
        let c = defaults();
        // (GHz, lower m, upper m, range m): horizontal, then slant paths from
        // endpoints on and off the 10 m bins.
        let calls = [
            (10.25, 0.0, 0.0, 10_000.0),
            (10.25, 498.0, 5_000.0, 20_000.0),
            (11.5, 0.0, 3_000.0, 30_000.0),
            (11.0, 1_003.0, 9_000.0, 40_000.0),
        ];
        for (name, source, direct, bound) in sources {
            let converted = CachingClearAirAtmosphere::from(source());
            assert_eq!(converted.max_entries, DEFAULT_MAX_ENTRIES, "{name}");
            assert!(converted.is_empty(), "{name}: a new cache is empty");
            let built = direct();
            let uncached = source();
            for (i, &(ghz, low_m, high_m, range_m)) in calls.iter().enumerate() {
                let got = converted.one_way_loss(freq(ghz), low_m, high_m, range_m, &c);
                let want = built.one_way_loss(freq(ghz), low_m, high_m, range_m, &c);
                let what = format!("{name}, {ghz} GHz, {low_m} → {high_m} m over {range_m} m");
                assert_eq!(
                    got.map(|l| l.0.to_bits()),
                    want.map(|l| l.0.to_bits()),
                    "{what}"
                );
                let exact = uncached.one_way_loss(freq(ghz), low_m, high_m, range_m, &c);
                match (got, exact) {
                    (Some(g), Some(e)) => {
                        approx::assert_relative_eq!(g.0, e.0, max_relative = bound)
                    }
                    (None, None) => {}
                    _ => panic!("{what}: {got:?} against the uncached {exact:?}"),
                }
                let slant = i > 0;
                let has_h_o = name != "no h_o";
                assert_eq!(got.is_some(), !slant || has_h_o, "{what}: {got:?}");
            }
            assert!(!converted.is_empty(), "{name}: the provider caches");
        }
    }

    /// A clone keeps the configuration but starts empty, and each provider's
    /// cache is its own.
    ///
    /// **Why:** a clone that lost the h_o source would turn every slant path
    /// into `None`, and one that lost the limit would grow without bound.  A
    /// clone that shared the map would also share its lock, which is exactly
    /// what a per-thread clone exists to avoid.
    #[test]
    fn clone_keeps_configuration_and_starts_empty() {
        let original = CachingClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM)
            .with_max_entries(1);
        let c = defaults();
        let slant = |p: &CachingClearAirAtmosphere, ghz: f64| {
            p.one_way_loss(freq(ghz), 0.0, 3_000.0, 30_000.0, &c)
        };

        let before = slant(&original, 10.0);
        assert!(before.is_some());

        let copy = original.clone();
        assert!(copy.is_empty(), "a clone must start with an empty cache");
        assert_eq!(
            slant(&copy, 10.0),
            before,
            "the clone must keep the h_o source"
        );
        slant(&copy, 22.235);
        assert_eq!(copy.len(), 1, "the clone must keep the entry limit");
        assert_eq!(
            original.len(),
            1,
            "filling the clone must not touch the original"
        );
    }

    /// `clear` empties the cache, and the next call refills it with the same
    /// result as before.
    ///
    /// **Why:** `clear` is how a caller drops entries that can no longer be
    /// hit, for example after a weather update.  If it left entries behind
    /// they would stay in memory, and the refilled entry must give the same
    /// loss as the one it replaces.
    #[test]
    fn clear_empties_cache_and_keeps_results() {
        let provider = CachingClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM);
        let c = defaults();

        let first = provider.one_way_loss(freq(10.0), 0.0, 3_000.0, 30_000.0, &c);
        provider.one_way_loss(freq(22.235), 0.0, 3_000.0, 30_000.0, &c);
        assert_eq!(provider.len(), 2);

        provider.clear();
        assert!(provider.is_empty(), "clear must remove every entry");
        assert_eq!(
            provider.one_way_loss(freq(10.0), 0.0, 3_000.0, 30_000.0, &c),
            first,
        );
        assert_eq!(provider.len(), 1);
    }

    /// Eight threads sharing one provider with a two-entry limit get exactly
    /// the results a provider used from one thread gets.
    ///
    /// **Why:** with 12 keys and room for 2 the cache is emptied constantly
    /// while other threads read it, which is where a race would hand one key's
    /// coefficients to another or lose an update.  Any mix-up shows up as a
    /// wrong loss.  The length is checked after every call: a limit check made
    /// under the read lock and acted on under the write lock lets the cache
    /// overshoot mid-run and still end small.
    #[test]
    fn shared_provider_matches_single_threaded_results() {
        let c = defaults();
        let inputs: Vec<(f64, f64)> = [10.0, 22.235, 60.0, 100.0, 183.0, 300.0]
            .into_iter()
            .flat_map(|ghz| [(ghz, 0.0), (ghz, 500.0)])
            .collect();
        let path = |p: &CachingClearAirAtmosphere, (ghz, h_m): (f64, f64)| {
            p.one_way_loss(freq(ghz), h_m, h_m + 3_000.0, 30_000.0, &c)
        };

        let serial = CachingClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM);
        let expected: Vec<_> = inputs.iter().map(|&i| path(&serial, i)).collect();

        let shared = CachingClearAirAtmosphere::with_oxygen_equivalent_height(TEST_H_O_KM)
            .with_max_entries(2);
        std::thread::scope(|s| {
            for thread in 0..8 {
                let (shared, inputs, expected, path) = (&shared, &inputs, &expected, &path);
                s.spawn(move || {
                    for round in 0..20 {
                        for k in 0..inputs.len() {
                            let i = (k + thread + round) % inputs.len();
                            assert_eq!(path(shared, inputs[i]), expected[i], "input {i}");
                            assert!(shared.len() <= 2, "the limit must hold after every call");
                        }
                    }
                });
            }
        });
    }
}
