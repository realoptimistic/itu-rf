//! [`CachingLayeredAtmosphere`]: the layered slant path of ITU-R P.676-13
//! Annex 1 § 2.2 of [`LayeredAtmosphere`], with what it reads of its profile
//! kept and the specific attenuation taken from a table per frequency.  The
//! method, its accuracy, its memory and its behaviour across threads are
//! documented on the type.

use std::collections::HashMap;
use std::fmt;
use std::sync::{Arc, PoisonError, RwLock, RwLockReadGuard, RwLockWriteGuard};

use crate::atmosphere::{AtmosphericConditions, RfAtmosphereProvider, VerticalProfile};
use crate::p835::ReferenceAtmosphere;
use crate::units::{Decibel, Frequency};

use super::tables::{GammaTable, ProfileTables};
use super::{
    LayerState, LayeredAtmosphere, LayeredPathBreakdown, Method, guarded_path, to_the_top_km,
    two_endpoint_path,
};

/// Default limit on the number of tables of γ a provider keeps, one per
/// frequency.
///
/// A table of the ITU-R P.835-7 profiles has up to about 550 intervals of
/// 48 B, some 26 KB, so 64 of them take about 1.7 MB.  This crate's choice: a
/// link budget or a sweep uses a few carriers, and a provider that sees more
/// frequencies than this rebuilds tables it emptied.
const DEFAULT_MAX_ENTRIES: usize = 64;

type TableMap = HashMap<u64, Arc<GammaTable>>;

/// [`LayeredAtmosphere`] for many calls: the same layered slant path of
/// ITU-R P.676-13 Annex 1 § 2.2 through the same kind of
/// [`VerticalProfile`], which reads its profile once at the heights fixed by
/// the profile alone, and takes the specific attenuation γ from a table per
/// frequency instead of running the line sums of Annex 1 § 1 at every node of
/// the integral.
///
/// ## What it computes
///
/// [`slant_path`](Self::slant_path), [`earth_space`](Self::earth_space) and
/// [`between`](Self::between), and `one_way_loss` through `between`, are
/// those of [`LayeredAtmosphere`] with the same profile: the same guards in
/// the same order, the same integral of eq. 11 and, for `between`, the same
/// solver.  The temperature, the pressure, the water vapour and n come from
/// the profile at every node, as the exact type takes them, so the geometry
/// is the exact type's bit for bit: the bending, the excess path length, the
/// apparent elevation, the central angle, and whether there is a result at
/// all (`None` where the exact type gives `None`, save for a total
/// attenuation within the table's error of 0, which only a profile whose γ
/// turns negative somewhere can give, since both types refuse a negative
/// total).  Only the attenuation differs, by the table of γ.
///
/// The printed layer sum of eq. 13
/// ([`slant_path_layer_sum`](LayeredAtmosphere::slant_path_layer_sum),
/// [`earth_space_layer_sum`](LayeredAtmosphere::earth_space_layer_sum)) is
/// not offered here: it reads γ at the mid-point of each printed layer, and a
/// table would change that procedure.  Use [`LayeredAtmosphere`] for it.
///
/// ## The table of γ, and its accuracy
///
/// For each frequency, γ is evaluated by the line sums, as the exact type
/// evaluates it, at a grid of heights from the ground to the top of the
/// profile, and between two of them ln γ is the cubic through the two ends of
/// the interval and the next grid height on either side.  The grid follows
/// the profile.  It breaks at every breakpoint the profile lists, with the
/// side of a step each part of the profile holds on either side.  It starts
/// from heights at which cubics follow the profile's temperature, dry
/// pressure and water-vapour pressure, checked at the boundaries of eq. 15
/// (about 10 m apart at 1 km, a hundredth of the height) and at the middle of
/// every interval, so that a layer of water vapour tens of metres thick gets
/// heights across it.  Each interval is then halved while its cubic misses
/// the line sums at its middle by more than 2.5 × 10⁻⁷ of γ; an interval that
/// still misses at 1 mm, or where γ is not positive and finite, takes γ from
/// the line sums, and so do the heights within 4 units in the last place of a
/// listed breakpoint.
///
/// No grid read at chosen heights sees a layer thin enough to fall between
/// them, so every node is also checked: where the profile's temperature, dry
/// pressure and water-vapour pressure at the node stray from the cubics through
/// the starting heights by more than 10⁻⁷ (the sum of the misses of their
/// logarithms, each weighted by how strongly γ depends on it), the node takes γ
/// from the line sums.  A layer the grid misses then moves γ by about 10⁻⁷ at
/// most where the check lets it through, and not at all where it does not, for
/// states like those of the ITU-R P.835-7 profiles, which the weights were
/// measured over; a table much colder than they are (about 130 K) and reaching
/// pressures of about 10⁻⁵ hPa can see up to about 1.4 times that, still inside
/// the bound below.  In this crate's measurements no node of the ITU-R P.835-7
/// profiles failed the check.  In its test profiles the only nodes that failed
/// it, and took the line sums, lay within 10 m of the centre of a layer that
/// fell between the heights the grid is checked at: a notch of water vapour 1 m
/// thick at 4.707 km and a humid layer 4 m thick at 3.012 km.  Whether the grid
/// sees a layer a few metres thick depends on where it falls between the
/// boundaries of eq. 15: centred at 1.0 or 3.0 km, the same humid layer got
/// starting heights across it, and none of its nodes failed the check.
///
/// In this crate's measurements the table stayed within 3.4 × 10⁻⁷ of the line
/// sums at every height it checked (the largest miss lay 46.7 km up in the
/// seasonal profile at 22° in summer, at 571 GHz): in the global ITU-R P.835-7
/// profile and its seasonal ones at seven latitudes from 0° to 60°, summer and
/// winter (fourteen distinct profiles in all), every 0.5 GHz from 1 to
/// 1 000 GHz and at and beside every line of the Annex 1 tables, and in nine
/// test profiles with a duct or a layer of water vapour 1 m to 30 m thick (the
/// docs in the source repository, `docs/p676-13.md`, give the worst cases by
/// band).  This crate states the bound as 5 × 10⁻⁷, which leaves room for a
/// layer the check lets through.  The attenuation is γ at the nodes of the
/// integral times positive weights, so it stays within the same share of
/// [`LayeredAtmosphere`]'s; in this crate's sweeps the largest gap was about
/// 2.4 × 10⁻⁷, a fortieth of the discretisation error of the printed layer sum
/// from the surface at 1° and above, and far below the accuracy of the method.
///
/// ## Cost and memory
///
/// [`new`](Self::new) reads the profile at every boundary of eq. 15 from its
/// ground up to the top (922 of them from a ground at 0 km to a 100 km top), at
/// the integral's panel edges and listed breakpoints, and at the starting
/// heights of the tables of γ, fits the cubics the nodes are checked against,
/// and builds the integral's view of the profile from its ground to the top
/// once, keeping the fits it makes about the profile's troughs and bends (see
/// [The integral](LayeredAtmosphere#the-integral)); for a profile whose ground
/// breaks the [`VerticalProfile`] contract, or whose top lies above 1 000 km,
/// whose every call is `None`, it reads nothing.  The readings take 100 to
/// 140 KB for the ITU-R P.835-7 profiles (up to 180 KB for this crate's duct
/// and layer test profiles), shared by every clone, in some 0.4 ms (1.1 to
/// 1.5 ms).  The first call at a frequency builds its table, which runs the
/// line sums at about twice as many heights as the table has intervals: some
/// 1.7 to 2 ms for the ITU-R P.835-7 profiles (3 to 4 ms for the test
/// profiles), about three times one `earth_space` call of the exact type.  The
/// table then serves every later call at that frequency; one takes up to about
/// 26 KB for the ITU-R P.835-7 profiles and 37 KB for the test profiles.  After
/// that first call, a call costs about what the geometry costs, where the
/// tables follow the profile (see below for a table of levels; as this crate
/// timed it at 22.235 GHz on one core, against the exact type): a `slant_path`
/// from the surface to 3 km 24 µs (157 µs), an `earth_space` from the surface
/// 59 µs (696 µs), and `between` for level links at 2 km over 150 km 46 µs
/// (88 µs), at 10 km over 300 km 53 µs (101 µs) and at 12 km over 300 km 88 µs
/// (158 µs).  These sizes and times are for profiles with a 100 km top: the
/// tables start from heights 1 km apart up to the top, so a profile whose top
/// lies higher takes proportionally more of both, and so does each first call
/// at a frequency, whatever its path, up to the 1 000 km above which the
/// layered models read no profile.
///
/// A table of levels ([`TabulatedProfile`](crate::p676::TabulatedProfile))
/// lists a breakpoint at each level, and the readings keep an edge at each and
/// the tables of γ break at each, so both grow with the levels.  For tables
/// sampled from the ITU-R P.835-7 global profile at 32, 100, 1 000 and
/// 5 000 levels up to 100 km, this crate measured `new` at 0.35, 0.52, 2.4 and
/// 7.6 ms, the readings it keeps at 114 KB, 176 KB, 0.94 MB and 3.9 MB (the
/// heap it holds after `new`, counted as for the profiles above; at
/// 5 000 levels it holds some 8 MB more while it builds them), the first call
/// at a frequency, an `earth_space` from the surface at 5°, at 2.2, 3.5, 18 and
/// 91 ms (`new` included), and a table of γ at up to 16 KB, 26 KB, 144 KB and
/// 583 KB.  At 5 000 levels the starting heights run out before every span has
/// a cubic that follows the inputs, and a fifth of the nodes take the line sums
/// (within the bound still); a warm `earth_space` from the surface then takes
/// 32 ms, against 1.4 ms at 1 000 levels (the exact model, 121 ms and 24 ms).
///
/// A dry level among moist ones costs the grid more: across an interval with
/// a dry end the water-vapour pressure falls linearly to 0, which the check
/// follows in its logarithm down to the narrowest interval.  In this crate's
/// measurements each such level took some 1 500 starting heights: the README
/// example's sounding, whose water vapour ends at 20 km, 1 083 against 74
/// with traces of 10⁻³ and 10⁻⁴ g/m³ at 20 and 30 km (`new` 2.4 ms against
/// 0.23 ms, a warm call unchanged), and 100 levels sampled from the global
/// profile to 30 km with 1, 2 and 3 dry levels between 8 and 25 km, 1 876,
/// 3 359 and 4 171 against
/// 365.  From about three such levels the 4 096 starting heights run out, a
/// share of the nodes take the line sums, and the warm call approaches the
/// exact model's cost: an `earth_space` from the surface at 5° took 0.77 ms
/// with 3 dry levels and 0.90 ms with 5, against 0.14 ms with none (the exact
/// model, 2.3 ms).  Structure finer than the grid can follow does the same.
/// A trace of water vapour in place of 0 (10⁻³ g/m³, say) avoids it; the
/// results stay within the bound either way.
///
/// A provider keeps at most 64 tables by default;
/// [`with_max_entries`](Self::with_max_entries) changes the limit.  When a new
/// table would go over it, the provider empties itself first and refills from
/// there.  A table is a pure function of the profile and the frequency, so
/// emptying the cache, the limit and the order of the calls change speed,
/// never results.  The key is the bit pattern of the frequency in GHz; a call
/// that ends at a guard, one below 1 GHz (0 dB, this crate's floor), and one
/// whose path needs no γ (no ray, or the straight line above the top) build
/// and store no table.  A table is looked up when the first node of a path
/// needs γ, so a `slant_path` or `earth_space` whose ray a later node finds
/// ducted can build one and still give `None`.
///
/// ## Threads
///
/// A provider shared between threads gives the same results, but every call
/// takes the same lock to look up its table, and a table built by one thread
/// is not seen by another until it is stored.  For parallel work give each
/// worker thread its own clone: a clone shares the readings of the profile
/// (they never change) and starts with no tables.  The limit applies to each
/// clone separately.
///
/// ```
/// use std::thread;
///
/// use itu_rf::p676::CachingLayeredAtmosphere;
/// use itu_rf::units::{Frequency, gigahertz};
///
/// let provider = CachingLayeredAtmosphere::default(); // ITU-R P.835-7 Annex 1
/// let carrier = Frequency::new::<gigahertz>(22.235);
///
/// thread::scope(|s| {
///     for worker in 0..4_u32 {
///         let local = provider.clone(); // one cache per worker thread
///         s.spawn(move || {
///             let range_m = 100_000.0 + 10_000.0 * f64::from(worker);
///             local.between(carrier, 2_000.0, 2_000.0, range_m)
///         });
///     }
/// });
/// ```
///
/// ## When to use which
///
/// Use this type where many paths share a frequency and a profile: after
/// the first call at a frequency, a terrestrial path costs about as much as
/// the geometry alone.  Use [`LayeredAtmosphere`] for a few calls per
/// frequency, where the table would not pay for itself, for γ from the line
/// sums at every node, and for the printed layer sum.  `From` (or `.into()`)
/// turns a [`LayeredAtmosphere`] into this type over its profile; to keep
/// both, give each a reference to the profile or an `Arc` of it (see
/// [`VerticalProfile`]).
///
/// ```
/// use itu_rf::p676::{CachingLayeredAtmosphere, LayeredAtmosphere};
/// use itu_rf::units::{Frequency, gigahertz};
///
/// let exact = LayeredAtmosphere::default();
/// let cached = CachingLayeredAtmosphere::default();
/// let f = Frequency::new::<gigahertz>(22.235);
///
/// let a = exact.between(f, 2_000.0, 2_000.0, 150_000.0).expect("in sight");
/// let b = cached.between(f, 2_000.0, 2_000.0, 150_000.0).expect("in sight");
/// // The same ray, bit for bit, and nearly the same attenuation.
/// assert_eq!(a.apparent_elevation_deg, b.apparent_elevation_deg);
/// assert_eq!(a.central_angle_rad, b.central_angle_rad);
/// let share = (b.attenuation.value() / a.attenuation.value() - 1.0).abs();
/// assert!(share < 1e-6);
/// assert_eq!(cached.len(), 1); // one table, for 22.235 GHz
/// ```
pub struct CachingLayeredAtmosphere<P = ReferenceAtmosphere> {
    profile: P,
    tables: Arc<ProfileTables>,
    max_entries: usize,
    cache: RwLock<TableMap>,
    /// How many times `table` was asked for a table and how many it built,
    /// for the tests.
    #[cfg(test)]
    counts: TableCounts,
}

/// The counts of `CachingLayeredAtmosphere::table`, for the tests.
#[cfg(test)]
#[derive(Debug, Default)]
struct TableCounts {
    lookups: std::sync::atomic::AtomicUsize,
    builds: std::sync::atomic::AtomicUsize,
}

impl Default for CachingLayeredAtmosphere<ReferenceAtmosphere> {
    /// The ITU-R P.835-7 Annex 1 reference atmosphere,
    /// [`ReferenceAtmosphere::global`], as for [`LayeredAtmosphere`].
    fn default() -> Self {
        Self::new(ReferenceAtmosphere::global())
    }
}

impl<P: VerticalProfile> From<LayeredAtmosphere<P>> for CachingLayeredAtmosphere<P> {
    /// The caching provider over the exact one's profile, which moves into
    /// it: equivalent to [`new`](Self::new) with that profile, so it reads
    /// the profile here and holds no table yet, with room for 64.
    fn from(exact: LayeredAtmosphere<P>) -> Self {
        Self::new(exact.profile)
    }
}

impl<P: VerticalProfile> CachingLayeredAtmosphere<P> {
    /// A caching layered atmosphere that takes its temperature, pressure and
    /// water-vapour density from `profile`, which it reads here at the
    /// heights fixed by the profile alone (see
    /// [Cost and memory](Self#cost-and-memory)), with room for 64 tables of γ.
    ///
    /// Like [`LayeredAtmosphere`], it relies on the profile being read-only
    /// (see [`VerticalProfile`]): it reads each of those heights once.
    pub fn new(profile: P) -> Self {
        let tables = Arc::new(ProfileTables::new(&profile));
        Self {
            profile,
            tables,
            max_entries: DEFAULT_MAX_ENTRIES,
            cache: RwLock::default(),
            #[cfg(test)]
            counts: TableCounts::default(),
        }
    }

    /// [`LayeredAtmosphere::slant_path`] with γ from the table of the
    /// frequency: the path from `lower_alt_m` to `upper_alt_m` (m above mean
    /// sea level) of the ray that leaves the lower endpoint at the apparent
    /// elevation `apparent_elevation_deg` (degrees, −90 to 90).  Its
    /// geometry, and whether it is `None`, are the exact type's bit for bit
    /// (see [What it computes](Self#what-it-computes)).
    pub fn slant_path(
        &self,
        frequency: Frequency,
        lower_alt_m: f64,
        upper_alt_m: f64,
        apparent_elevation_deg: f64,
    ) -> Option<LayeredPathBreakdown> {
        guarded_path(
            &self.profile,
            &*self.tables,
            frequency,
            (lower_alt_m / 1_000.0, upper_alt_m / 1_000.0),
            apparent_elevation_deg,
            false,
            Method::Integral,
            |f_ghz| self.gamma_source(f_ghz),
        )
    }

    /// [`LayeredAtmosphere::earth_space`] with γ from the table of the
    /// frequency: the path from a station at `station_alt_m` (m above mean
    /// sea level) to the top of the profile, for a ray that leaves the
    /// station at `apparent_elevation_deg` (degrees, −90 to 90).  Its
    /// geometry, and whether it is `None`, are the exact type's bit for bit.
    pub fn earth_space(
        &self,
        frequency: Frequency,
        station_alt_m: f64,
        apparent_elevation_deg: f64,
    ) -> Option<LayeredPathBreakdown> {
        guarded_path(
            &self.profile,
            &*self.tables,
            frequency,
            to_the_top_km(&self.profile, station_alt_m),
            apparent_elevation_deg,
            true,
            Method::Integral,
            |f_ghz| self.gamma_source(f_ghz),
        )
    }

    /// [`LayeredAtmosphere::between`] with γ from the table of the frequency:
    /// the path between two endpoints at `alt_a_m` and `alt_b_m` (m above mean
    /// sea level, in either order) whose straight-line distance is `range_m`
    /// (m).  The solver and every ray it traces are the exact type's, so the
    /// elevation it finds, the rest of the geometry and whether it is `None`
    /// are the exact type's bit for bit.
    pub fn between(
        &self,
        frequency: Frequency,
        alt_a_m: f64,
        alt_b_m: f64,
        range_m: f64,
    ) -> Option<LayeredPathBreakdown> {
        two_endpoint_path(
            &self.profile,
            &*self.tables,
            frequency,
            alt_a_m,
            alt_b_m,
            range_m,
            |f_ghz| self.gamma_source(f_ghz),
        )
    }

    /// γ (dB/km) at `f_ghz` for a node, from the frequency's table, which the
    /// first node that needs it looks up or builds.
    fn gamma_source(&self, f_ghz: f64) -> impl FnMut(&LayerState) -> f64 + '_ {
        let mut table: Option<Arc<GammaTable>> = None;
        move |layer: &LayerState| {
            table
                .get_or_insert_with(|| self.table(f_ghz))
                .gamma_db_per_km(&self.tables, layer)
        }
    }

    /// The table of γ at `f_ghz`: the one kept, or one built now and kept,
    /// the provider emptied first where it is full.
    fn table(&self, f_ghz: f64) -> Arc<GammaTable> {
        #[cfg(test)]
        self.counts
            .lookups
            .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let key = f_ghz.to_bits();
        if let Some(table) = self.map().get(&key) {
            return Arc::clone(table);
        }
        // Built outside the lock; stored under the write lock.
        #[cfg(test)]
        self.counts
            .builds
            .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let table = Arc::new(GammaTable::new(&self.profile, &self.tables, f_ghz));
        if self.max_entries == 0 {
            return table;
        }
        let mut map = self.map_mut();
        // Another thread may have stored this key since the miss; then
        // nothing is new, `or_insert` keeps the identical table stored, and
        // the cache is left as it is.
        if map.len() >= self.max_entries && !map.contains_key(&key) {
            map.clear();
        }
        Arc::clone(map.entry(key).or_insert(table))
    }
}

impl<P> CachingLayeredAtmosphere<P> {
    /// The profile this atmosphere reads.
    pub const fn profile(&self) -> &P {
        &self.profile
    }

    /// Keep at most `max_entries` tables of γ, one per frequency, instead of
    /// the default 64.
    ///
    /// Choose a limit above the number of frequencies your calls use; below
    /// it the provider keeps emptying itself and rebuilding tables.  `0`
    /// turns caching off: every call that needs γ builds the table of its
    /// frequency and drops it, which gives the same results at far more cost
    /// than [`LayeredAtmosphere`].  The limit applies at once: a provider
    /// that already holds more tables is emptied and its memory released.
    #[must_use]
    pub fn with_max_entries(mut self, max_entries: usize) -> Self {
        self.max_entries = max_entries;
        let map = self.cache.get_mut().unwrap_or_else(PoisonError::into_inner);
        if map.len() > max_entries {
            *map = TableMap::new();
        }
        self
    }

    /// Number of tables of γ kept, one per frequency.
    pub fn len(&self) -> usize {
        self.map().len()
    }

    /// Whether no table of γ is kept.
    pub fn is_empty(&self) -> bool {
        self.map().is_empty()
    }

    /// Remove every table of γ.  The readings of the profile stay.
    pub fn clear(&self) {
        self.map_mut().clear();
    }

    // Nothing under the write lock can panic partway through an update, so a
    // poisoned lock still guards a usable map.
    fn map(&self) -> RwLockReadGuard<'_, TableMap> {
        self.cache.read().unwrap_or_else(PoisonError::into_inner)
    }

    fn map_mut(&self) -> RwLockWriteGuard<'_, TableMap> {
        self.cache.write().unwrap_or_else(PoisonError::into_inner)
    }
}

/// The clone keeps the profile, the limit and the readings of the profile,
/// which it shares with the original (they never change), and starts with no
/// tables of γ, so that each clone can serve its own worker thread without
/// sharing a lock.  Results are the same either way.
impl<P: Clone> Clone for CachingLayeredAtmosphere<P> {
    fn clone(&self) -> Self {
        Self {
            profile: self.profile.clone(),
            tables: Arc::clone(&self.tables),
            max_entries: self.max_entries,
            cache: RwLock::default(),
            #[cfg(test)]
            counts: TableCounts::default(),
        }
    }
}

impl<P: fmt::Debug> fmt::Debug for CachingLayeredAtmosphere<P> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        // The number of tables, not the tables.
        f.debug_struct("CachingLayeredAtmosphere")
            .field("profile", &self.profile)
            .field("len", &self.map().len())
            .field("max_entries", &self.max_entries)
            .finish_non_exhaustive()
    }
}

/// The two-endpoint form as an atmospheric-loss provider, as for
/// [`LayeredAtmosphere`]: [`one_way_loss`](RfAtmosphereProvider::one_way_loss)
/// is the attenuation of [`between`](CachingLayeredAtmosphere::between), and
/// `None` wherever `between` gives `None`.  The [`AtmosphericConditions`] are
/// not read.
impl<P: VerticalProfile> RfAtmosphereProvider for CachingLayeredAtmosphere<P> {
    fn one_way_loss(
        &self,
        frequency: Frequency,
        observer_alt_m: f64,
        target_alt_m: f64,
        slant_range_m: f64,
        _conditions: &AtmosphericConditions,
    ) -> Option<Decibel> {
        self.between(frequency, observer_alt_m, target_alt_m, slant_range_m)
            .map(|path| path.attenuation)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::atmosphere::ProfilePoint;
    use crate::p676::GuardOutcome;
    use crate::p835::Season;
    use crate::units::gigahertz;

    /// The share of γ by which the table may miss the line sums, as the docs
    /// state it.
    const BOUND: f64 = 5e-7;

    fn freq(ghz: f64) -> Frequency {
        Frequency::new::<gigahertz>(ghz)
    }

    /// The ITU-R P.835-7 seasonal profile at 45°: n·r steps down at 15 km in
    /// summer, and up at 10 km in winter.
    fn seasonal(season: Season) -> ReferenceAtmosphere {
        ReferenceAtmosphere::seasonal(45.0, season).expect("a valid latitude")
    }

    /// The global reference atmosphere with `extra_g_m3` more water vapour
    /// below `centre_km`, falling off over a logistic step `width_km` wide:
    /// a layer of strong gradient (a bend) for 1 g/m³ over 20 m, and a
    /// trapping layer (a trough) for 10 g/m³ over 5 m.
    #[derive(Debug, Clone, Copy)]
    struct Layer {
        extra_g_m3: f64,
        centre_km: f64,
        width_km: f64,
    }

    impl VerticalProfile for Layer {
        fn at(&self, height_km: f64) -> Option<ProfilePoint> {
            let base = ReferenceAtmosphere::global().at(height_km)?;
            let x = (height_km - self.centre_km) / self.width_km;
            Some(ProfilePoint {
                water_vapour_density_g_m3: base.water_vapour_density_g_m3
                    + self.extra_g_m3 / (1.0 + x.exp()),
                ..base
            })
        }
        fn top_km(&self) -> f64 {
            100.0
        }
        fn breakpoints_km(&self) -> Vec<f64> {
            ReferenceAtmosphere::global().breakpoints_km()
        }
    }

    const BEND: Layer = Layer {
        extra_g_m3: 1.0,
        centre_km: 1.0,
        width_km: 0.02,
    };
    const DUCT: Layer = Layer {
        extra_g_m3: 10.0,
        centre_km: 2.015,
        width_km: 0.005,
    };

    /// The global reference atmosphere with two layers of strong gradient,
    /// 1 g/m³ more water vapour below 1 km over 20 m and 0.5 g/m³ more below
    /// 3 km over 30 m: two bends, whose fits the tables keep by their centres.
    #[derive(Debug, Clone, Copy)]
    struct TwoBends;

    impl VerticalProfile for TwoBends {
        fn at(&self, height_km: f64) -> Option<ProfilePoint> {
            let base = ReferenceAtmosphere::global().at(height_km)?;
            let step = |centre_km: f64, width_km: f64| {
                1.0 / (1.0 + ((height_km - centre_km) / width_km).exp())
            };
            Some(ProfilePoint {
                water_vapour_density_g_m3: base.water_vapour_density_g_m3
                    + step(1.0, 0.02)
                    + 0.5 * step(3.0, 0.03),
                ..base
            })
        }
        fn top_km(&self) -> f64 {
            100.0
        }
        fn breakpoints_km(&self) -> Vec<f64> {
            ReferenceAtmosphere::global().breakpoints_km()
        }
    }

    /// The global reference atmosphere with a thin layer of water vapour, a
    /// Gaussian of 1/e half-width `width_km` about `centre_km`, thinner than
    /// the spacing of the boundaries of eq. 15 there: `extra_g_m3` more at
    /// its centre, and `share` of the global profile's water vapour less.
    #[derive(Debug, Clone, Copy)]
    struct Thin {
        extra_g_m3: f64,
        share: f64,
        centre_km: f64,
        width_km: f64,
    }

    impl VerticalProfile for Thin {
        fn at(&self, height_km: f64) -> Option<ProfilePoint> {
            let base = ReferenceAtmosphere::global().at(height_km)?;
            let x = (height_km - self.centre_km) / self.width_km;
            let weight = (-x * x).exp();
            Some(ProfilePoint {
                water_vapour_density_g_m3: base.water_vapour_density_g_m3
                    * (1.0 - self.share * weight)
                    + self.extra_g_m3 * weight,
                ..base
            })
        }
        fn top_km(&self) -> f64 {
            100.0
        }
        fn breakpoints_km(&self) -> Vec<f64> {
            ReferenceAtmosphere::global().breakpoints_km()
        }
    }

    /// Asserts that `cached` has `exact`'s geometry bit for bit, the same
    /// `Some` or `None`, and an attenuation within `BOUND` of it (0 dB where
    /// it is 0 dB); returns whether there was a path.
    fn agree(
        exact: Option<LayeredPathBreakdown>,
        cached: Option<LayeredPathBreakdown>,
        what: &str,
    ) -> bool {
        match (exact, cached) {
            (None, None) => false,
            (Some(e), Some(c)) => {
                let bits = |p: &LayeredPathBreakdown| {
                    [
                        p.bending_rad.to_bits(),
                        p.excess_path_length_m.to_bits(),
                        p.apparent_elevation_deg.to_bits(),
                        p.central_angle_rad.to_bits(),
                    ]
                };
                assert_eq!(bits(&e), bits(&c), "{what}: geometry");
                let (a, b) = (e.attenuation.value(), c.attenuation.value());
                if a == 0.0 {
                    assert_eq!(b, 0.0, "{what}: attenuation");
                } else {
                    assert!(
                        (b / a - 1.0).abs() <= BOUND,
                        "{what}: {b} dB against {a} dB"
                    );
                }
                true
            }
            _ => panic!("{what}: {exact:?} against {cached:?}"),
        }
    }

    /// `slant_path`, `earth_space` and `between` of the caching model give the
    /// exact model's geometry bit for bit, the same `None`s, and the exact
    /// attenuation within the documented bound, in the global and two
    /// seasonal ITU-R P.835-7 profiles (from endpoints on and next to their
    /// steps too), through a layer of strong gradient and a trapping layer
    /// (from 10⁻⁸ and 10⁻⁷ km above its least n·r too, where the legs end
    /// under the rule for an end where n·r falls and in the zone of a trough
    /// next to the end), and above, between and just beside two layers of
    /// strong gradient.
    ///
    /// **Why:** the caching model promises the exact model's geometry, since
    /// it runs the same column on the same readings of the profile.  Readings
    /// kept at the wrong heights (a boundary of eq. 15 off by one, an edge
    /// built from the wrong next height), a kept fit handed to the wrong bend
    /// (a lookup that ignored the bend's centre would give the second bend
    /// the first one's fit) or to a trough found next to the end of a call's
    /// legs, or a solver that took another path, would move rays; a γ table
    /// read at the wrong interval would break the bound; and a table that
    /// turned a missing path into one would show as `Some` against `None`.
    #[test]
    fn the_geometry_is_the_exact_models_bit_for_bit() {
        fn check<P: VerticalProfile + Clone>(profile: P, name: &str, heights_km: &[f64]) -> u32 {
            let exact = LayeredAtmosphere::new(profile.clone());
            let cached = CachingLayeredAtmosphere::new(profile);
            let mut paths = 0;
            for f_ghz in [22.235, 0.5] {
                let f = freq(f_ghz);
                for &h in heights_km {
                    let m = h * 1_000.0;
                    for elevation in [-0.2, -1e-4, 0.0, 0.5, 30.0] {
                        for up in [0.0, 2_000.0] {
                            let what =
                                format!("{name} {f_ghz} GHz slant {m} m +{up} m {elevation}°");
                            paths += u32::from(agree(
                                exact.slant_path(f, m, m + up, elevation),
                                cached.slant_path(f, m, m + up, elevation),
                                &what,
                            ));
                        }
                        let what = format!("{name} {f_ghz} GHz earth_space {m} m {elevation}°");
                        paths += u32::from(agree(
                            exact.earth_space(f, m, elevation),
                            cached.earth_space(f, m, elevation),
                            &what,
                        ));
                    }
                    for range_km in [30.0, 150.0, 400.0] {
                        for up in [0.0, 3_000.0] {
                            let r = range_km * 1_000.0;
                            let what =
                                format!("{name} {f_ghz} GHz between {m}–{} m over {r} m", m + up);
                            paths += u32::from(agree(
                                exact.between(f, m, m + up, r),
                                cached.between(f, m, m + up, r),
                                &what,
                            ));
                        }
                    }
                }
            }
            paths
        }
        let mut paths = check(
            ReferenceAtmosphere::global(),
            "global",
            &[0.0, 2.0, 11.019, 12.0, 150.0],
        );
        paths += check(
            seasonal(Season::Summer),
            "summer 45°",
            &[0.05, 15.0, 15.000_001],
        );
        paths += check(
            seasonal(Season::Winter),
            "winter 45°",
            &[9.999, 10.0, 10.001],
        );
        paths += check(BEND, "bend", &[1.05]);
        paths += check(DUCT, "duct", &[2.1, 2.037_882_217, 2.037_882_307]);
        paths += check(TwoBends, "two bends", &[1.05, 3.01, 3.6]);
        assert!(paths > 350, "{paths} paths compared");
    }

    /// `profile` from the ground at `ground_km` up: no point below it, and
    /// the breakpoints the profile lists, with 0.5 km, 0.7 km and the ground
    /// itself added, at and below the ground, which the models ignore.
    #[derive(Debug, Clone, Copy)]
    struct Raised<P> {
        profile: P,
        ground_km: f64,
    }

    impl<P: VerticalProfile> VerticalProfile for Raised<P> {
        fn at(&self, height_km: f64) -> Option<ProfilePoint> {
            if height_km < self.ground_km {
                return None;
            }
            self.profile.at(height_km)
        }
        fn top_km(&self) -> f64 {
            self.profile.top_km()
        }
        fn surface_km(&self) -> f64 {
            self.ground_km
        }
        fn breakpoints_km(&self) -> Vec<f64> {
            let mut listed = vec![0.5, 0.7, self.ground_km];
            listed.extend(self.profile.breakpoints_km());
            listed.sort_by(f64::total_cmp);
            listed
        }
    }

    /// Over a raised ground, a trapping layer 0.5 km above it (the duct at
    /// 2.015 km over a ground at 1.5 km) and a layer of strong gradient
    /// 0.2 km above it (the bend at 1 km over a ground at 0.8 km): the
    /// caching model gives the exact model's geometry bit for bit, the same
    /// `None`s and the exact attenuation within the bound, on the calls of
    /// `the_geometry_is_the_exact_models_bit_for_bit` from endpoints at, just
    /// above and 0.1 km above the ground and inside the layers.
    ///
    /// **Why:** the tables keep the readings of a column from the ground to
    /// the top (the boundaries of eq. 15, the panel edges, the fits of the
    /// troughs and bends) and the grid of γ from the ground.  Tables that
    /// counted any of them from mean sea level, as the exact model does not,
    /// would give it other readings, and some ray another path: check
    /// heights counted from 0 km moved a slant path from 1.5 to 3 km at 0.3°
    /// through the raised duct by 0.95 km at the far end.
    #[test]
    fn the_geometry_is_the_exact_models_over_a_raised_ground() {
        let duct = Raised {
            profile: DUCT,
            ground_km: 1.5,
        };
        let bend = Raised {
            profile: BEND,
            ground_km: 0.8,
        };
        let mut paths = 0;
        for (profile, heights_km) in [
            (duct, [1.5, 1.500_001, 1.6, 2.02]),
            (bend, [0.8, 0.800_001, 0.9, 1.01]),
        ] {
            let exact = LayeredAtmosphere::new(profile);
            let cached = CachingLayeredAtmosphere::new(profile);
            let f = freq(22.235);
            for h in heights_km {
                let m = h * 1_000.0;
                for elevation in [-0.2, -1e-4, 0.0, 0.3, 30.0] {
                    for up in [0.0, 1_500.0] {
                        let what = format!("{h} km slant +{up} m {elevation}°");
                        paths += u32::from(agree(
                            exact.slant_path(f, m, m + up, elevation),
                            cached.slant_path(f, m, m + up, elevation),
                            &what,
                        ));
                    }
                    let what = format!("{h} km earth_space {elevation}°");
                    paths += u32::from(agree(
                        exact.earth_space(f, m, elevation),
                        cached.earth_space(f, m, elevation),
                        &what,
                    ));
                }
                for range_km in [30.0, 150.0] {
                    for up in [0.0, 3_000.0] {
                        let r = range_km * 1_000.0;
                        let what = format!("{h} km between +{up} m over {r} m");
                        paths += u32::from(agree(
                            exact.between(f, m, m + up, r),
                            cached.between(f, m, m + up, r),
                            &what,
                        ));
                    }
                }
            }
        }
        assert!(paths > 80, "{paths} paths compared");
    }

    /// The attenuation of paths from the surface, from a raised endpoint and
    /// between two raised endpoints stays within the documented bound of the
    /// exact model's at the line centres and in the windows from 1 to
    /// 1 000 GHz, and at one of the largest gaps this crate found (a level link
    /// at 50 m over 30 km, 118.75 GHz, 45° in summer, 2.3 × 10⁻⁷), which is no
    /// rounding: the table serves those calls.
    ///
    /// **Why:** pins the bound the docs state on whole paths, and, by the
    /// lower bound on the largest gap, that the table, not the line sums,
    /// serves these calls: a table read in the wrong interval breaks the
    /// bound, and a check of the nodes that refused every node, or checked
    /// them against the wrong interval's cubics, leaves the largest gap at
    /// the rounding.  The tolerance of the table and its interpolation are
    /// pinned where they show, in the tests of the tables
    /// (`the_table_follows_the_line_sums`,
    /// `the_tables_of_the_reference_profiles_stay_small`).
    #[test]
    fn the_attenuation_stays_within_the_bound() {
        let exact = LayeredAtmosphere::default();
        let cached = CachingLayeredAtmosphere::default();
        let mut largest = 0.0_f64;
        for f_ghz in [
            1.0, 10.0, 22.235, 60.0, 118.75, 183.31, 325.15, 556.936, 1_000.0,
        ] {
            let f = freq(f_ghz);
            let calls: [(
                &str,
                Option<LayeredPathBreakdown>,
                Option<LayeredPathBreakdown>,
            ); 4] = [
                (
                    "earth_space 0 m 1°",
                    exact.earth_space(f, 0.0, 1.0),
                    cached.earth_space(f, 0.0, 1.0),
                ),
                (
                    "earth_space 12 km 20°",
                    exact.earth_space(f, 12_000.0, 20.0),
                    cached.earth_space(f, 12_000.0, 20.0),
                ),
                (
                    "slant 0–3 km 0.5°",
                    exact.slant_path(f, 0.0, 3_000.0, 0.5),
                    cached.slant_path(f, 0.0, 3_000.0, 0.5),
                ),
                (
                    "between 2 km over 150 km",
                    exact.between(f, 2_000.0, 2_000.0, 150e3),
                    cached.between(f, 2_000.0, 2_000.0, 150e3),
                ),
            ];
            for (what, e, c) in calls {
                assert!(agree(e, c, &format!("{f_ghz} GHz {what}")));
                let gap =
                    (c.unwrap().attenuation.value() / e.unwrap().attenuation.value() - 1.0).abs();
                largest = largest.max(gap);
            }
        }
        assert!(largest > 1e-9, "the table serves the calls: {largest:e}");
        // The largest gap this crate found over its paths: a level link at
        // 50 m over 30 km at 118.75 GHz in the profile at 45° in summer.
        let summer = seasonal(Season::Summer);
        let f = freq(118.75);
        let (e, c) = (
            LayeredAtmosphere::new(summer).between(f, 50.0, 50.0, 30e3),
            CachingLayeredAtmosphere::new(summer).between(f, 50.0, 50.0, 30e3),
        );
        assert!(agree(e, c, "118.75 GHz at 45° in summer"));
        let gap = c.unwrap().attenuation.value() / e.unwrap().attenuation.value() - 1.0;
        assert!(gap.abs() > 2e-7, "{gap:e}");
    }

    /// Each guard of `between` (the calls of `layered_guard_test_calls`)
    /// gives the exact model's result, and the calls that end at a guard or
    /// below 1 GHz store nothing, while each call that integrates γ at a new
    /// frequency stores one table.
    ///
    /// **Why:** the caching model shares the exact model's guards rather than
    /// repeating them, so a guard moved after the lookup would show only as
    /// a stored table: for a NaN frequency, a key that would never be hit
    /// again; and a floor moved after the lookup would build a table for a
    /// frequency below 1 GHz, where the method has no γ.
    #[test]
    fn guards_come_before_the_lookup() {
        let exact = LayeredAtmosphere::default();
        let cached = CachingLayeredAtmosphere::default();
        let conditions = AtmosphericConditions::default();
        let mut frequencies: Vec<u64> = Vec::new();
        for (f_ghz, a_m, b_m, range_m, outcome) in crate::p676::layered::layered_guard_test_calls()
        {
            let what = format!("{f_ghz:e} GHz, {a_m}–{b_m} m over {range_m} m: {outcome:?}");
            let got = cached.between(freq(f_ghz), a_m, b_m, range_m);
            agree(exact.between(freq(f_ghz), a_m, b_m, range_m), got, &what);
            assert_eq!(
                cached.one_way_loss(freq(f_ghz), a_m, b_m, range_m, &conditions),
                got.map(|path| path.attenuation),
                "{what}"
            );
            if outcome == GuardOutcome::Evaluated && !frequencies.contains(&f_ghz.to_bits()) {
                frequencies.push(f_ghz.to_bits());
            }
            assert_eq!(cached.len(), frequencies.len(), "{what}");
        }
        assert_eq!(frequencies.len(), 4, "1, 10, 350 and 1 000 GHz");
        // The same guards on the paths from an apparent elevation.
        let empty = CachingLayeredAtmosphere::default();
        for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_eq!(empty.slant_path(freq(x), 0.0, 1_000.0, 5.0), None);
            assert_eq!(empty.slant_path(freq(22.235), x, 1_000.0, 5.0), None);
            assert_eq!(empty.slant_path(freq(22.235), 0.0, 1_000.0, x), None);
            assert_eq!(empty.earth_space(freq(22.235), x, 5.0), None);
            assert_eq!(empty.earth_space(freq(22.235), 0.0, x), None);
        }
        assert_eq!(empty.slant_path(freq(1_000.5), 0.0, 1_000.0, 5.0), None);
        assert_eq!(empty.slant_path(freq(22.235), 2_000.0, 1_000.0, 5.0), None);
        assert!(empty.is_empty(), "no guarded call may store a table");
    }

    /// Below 1 GHz, at +0 and −0 GHz among them, the caching model gives 0 dB
    /// with the exact model's geometry and stores nothing; so do the calls
    /// whose path needs no γ (no ray: `between` below the horizon, and
    /// `slant_path` and `earth_space` dipping steeply into the surface; or the
    /// loss-free straight line above the top).  Two frequencies one unit in
    /// the last place apart get a table each.
    ///
    /// **Why:** the key is the frequency's bit pattern, and a table is built
    /// only by a call that integrates γ.  A key rounded (to the kHz, say)
    /// would serve one frequency with another's table; a table built before
    /// the geometry, by any of the three entry points, would be stored for
    /// every path with no ray, which costs the build for nothing.
    #[test]
    fn only_a_call_that_needs_gamma_stores_a_table() {
        let exact = LayeredAtmosphere::default();
        let cached = CachingLayeredAtmosphere::default();
        for f_ghz in [0.0, -0.0, 0.5] {
            let f = freq(f_ghz);
            let got = cached.between(f, 0.0, 1_000.0, 10_000.0);
            agree(exact.between(f, 0.0, 1_000.0, 10_000.0), got, "floor");
            assert_eq!(got.map(|path| path.attenuation), Some(Decibel(0.0)));
            agree(
                exact.earth_space(f, 0.0, 5.0),
                cached.earth_space(f, 0.0, 5.0),
                "floor",
            );
        }
        let f = freq(22.235);
        assert_eq!(
            cached.between(f, 0.0, 0.0, 30_000.0),
            None,
            "below the horizon"
        );
        assert_eq!(cached.slant_path(f, 1_000.0, 2_000.0, -30.0), None);
        assert_eq!(cached.earth_space(f, 1_000.0, -30.0), None);
        let above = cached
            .earth_space(f, 150_000.0, 5.0)
            .expect("above the top");
        assert_eq!(above.attenuation, Decibel(0.0));
        assert!(cached.slant_path(f, 120_000.0, 130_000.0, 1.0).is_some());
        assert!(cached.is_empty(), "no call so far needed γ");
        let next = f64::from_bits(22.235_f64.to_bits() + 1);
        cached.earth_space(freq(22.235), 0.0, 5.0);
        cached.earth_space(freq(next), 0.0, 5.0);
        assert_eq!(cached.len(), 2, "one table per bit pattern");
        cached.earth_space(freq(22.235), 1_000.0, 5.0);
        assert_eq!(cached.len(), 2, "a hit adds nothing");
    }

    /// A call at a frequency whose table the provider holds looks the table
    /// up once and builds nothing: over three calls at 22.235 GHz, one table
    /// is built and three are looked up, and the table a later lookup gives
    /// is the one stored.
    ///
    /// **Why:** a warm call is what the type is for, and its speed shows in
    /// no result.  A lookup that never found the stored table would rebuild
    /// it at every call, some 30 to 60 times the cost of the call, with the
    /// same results and the same length (the rebuilt table replaces an equal
    /// one); a lookup at every node rather than once per call would take the
    /// lock some 200 times a path.
    #[test]
    fn a_warm_call_reuses_its_table() {
        use std::sync::atomic::Ordering::Relaxed;
        let cached = CachingLayeredAtmosphere::default();
        let f = freq(22.235);
        cached.slant_path(f, 0.0, 3_000.0, 1.0).expect("a path");
        assert_eq!(cached.counts.builds.load(Relaxed), 1);
        assert_eq!(cached.counts.lookups.load(Relaxed), 1);
        cached.earth_space(f, 0.0, 10.0).expect("a path");
        cached.between(f, 2_000.0, 2_000.0, 150e3).expect("a path");
        assert_eq!(cached.counts.builds.load(Relaxed), 1, "hits build nothing");
        assert_eq!(cached.counts.lookups.load(Relaxed), 3, "one lookup a call");
        let stored = Arc::clone(cached.map().get(&22.235_f64.to_bits()).expect("stored"));
        assert!(Arc::ptr_eq(&cached.table(22.235), &stored));
    }

    /// A full provider is emptied before a new table is stored: it never
    /// holds more than its limit, a hit leaves it alone, and every result is
    /// the one a provider with room for all gives, bit for bit.
    ///
    /// **Why:** a limit that is never checked lets memory grow with every new
    /// frequency; emptying on a hit would throw tables away for nothing; and
    /// a table dropped, or one kept under the wrong key, after emptying would
    /// show as a wrong length or a changed result.
    #[test]
    fn a_full_provider_is_emptied_before_a_new_table() {
        let roomy = CachingLayeredAtmosphere::default();
        let small = CachingLayeredAtmosphere::default().with_max_entries(2);
        let check = |ghz: f64, expected_len: usize| {
            let got = small.slant_path(freq(ghz), 500.0, 3_000.0, 1.0);
            assert_eq!(
                got,
                roomy.slant_path(freq(ghz), 500.0, 3_000.0, 1.0),
                "{ghz} GHz"
            );
            assert_eq!(small.len(), expected_len, "length after {ghz} GHz");
        };
        check(10.0, 1);
        check(22.235, 2); // now full
        check(10.0, 2); // a hit: nothing emptied
        check(60.0, 1); // a new frequency: emptied, then stored
        check(22.235, 2); // rebuilt, with the same result
    }

    /// `with_max_entries(0)` turns caching off: results stay those of a
    /// caching provider, bit for bit, and nothing is stored, even on a
    /// provider that held tables before.
    ///
    /// **Why:** without the zero case the "empty when full" check would store
    /// the table anyway, and a limit set on a used provider must drop what it
    /// holds; the results must not depend on whether the table was kept,
    /// which a zero limit that fell back to the line sums would break.
    #[test]
    fn a_zero_limit_stores_nothing() {
        let roomy = CachingLayeredAtmosphere::default();
        let none = CachingLayeredAtmosphere::default().with_max_entries(0);
        for ghz in [10.0, 10.0, 60.0] {
            assert_eq!(
                none.between(freq(ghz), 2_000.0, 2_000.0, 100_000.0),
                roomy.between(freq(ghz), 2_000.0, 2_000.0, 100_000.0),
            );
        }
        assert!(none.is_empty());
        let used = CachingLayeredAtmosphere::default();
        used.earth_space(freq(10.0), 0.0, 5.0);
        assert_eq!(used.len(), 1);
        let used = used.with_max_entries(0);
        assert!(used.is_empty(), "setting a zero limit drops the tables");
        used.earth_space(freq(10.0), 0.0, 5.0);
        assert!(used.is_empty(), "and stores none afterwards");
    }

    /// A provider holding 3 tables keeps them all under a new limit of 3,
    /// and is emptied by a limit of 2, below what it holds.
    ///
    /// **Why:** the limit applies at once, to a provider over it only.  A
    /// test of the limit with `>=` would empty a provider that holds exactly
    /// its limit, and one that emptied only for a limit of 0 would keep 3
    /// tables under a limit of 2 until the next new frequency.
    #[test]
    fn a_lower_limit_empties_only_a_provider_over_it() {
        let filled = || {
            let provider = CachingLayeredAtmosphere::default();
            for ghz in [10.0, 22.235, 60.0] {
                provider.earth_space(freq(ghz), 0.0, 5.0);
            }
            assert_eq!(provider.len(), 3);
            provider
        };
        assert_eq!(filled().with_max_entries(3).len(), 3);
        assert!(filled().with_max_entries(2).is_empty());
    }

    /// A clone keeps the profile, the limit and the readings of the profile,
    /// which it shares, and starts with no tables; each provider's tables
    /// are its own.
    ///
    /// **Why:** a clone that shared the map would share its lock, which a
    /// clone per worker thread exists to avoid; one that lost the limit would
    /// grow without bound; one that copied the readings would cost their
    /// memory again for every thread.
    #[test]
    fn a_clone_shares_the_readings_and_starts_empty() {
        let original = CachingLayeredAtmosphere::new(seasonal(Season::Summer)).with_max_entries(1);
        let before = original.earth_space(freq(22.235), 0.0, 5.0);
        assert_eq!(original.len(), 1);
        let copy = original.clone();
        assert!(copy.is_empty(), "a clone starts with no tables");
        assert!(Arc::ptr_eq(&copy.tables, &original.tables));
        assert_eq!(copy.profile(), original.profile());
        assert_eq!(copy.earth_space(freq(22.235), 0.0, 5.0), before);
        copy.earth_space(freq(60.0), 0.0, 5.0);
        assert_eq!(copy.len(), 1, "the clone keeps the limit");
        assert_eq!(original.len(), 1, "filling the clone leaves the original");
    }

    /// Every constructor gets the default limit of 64 tables, and a provider
    /// from `default()`, `new` or `From<LayeredAtmosphere>` caches.
    ///
    /// **Why:** a derived default would give a limit of 0, which turns
    /// caching off without changing a single result, so no other test would
    /// notice; the value is quoted in the docs.
    #[test]
    fn every_constructor_gets_the_default_limit() {
        assert_eq!(DEFAULT_MAX_ENTRIES, 64, "the documented default");
        for provider in [
            CachingLayeredAtmosphere::default(),
            CachingLayeredAtmosphere::new(ReferenceAtmosphere::global()),
            CachingLayeredAtmosphere::from(LayeredAtmosphere::default()),
        ] {
            assert_eq!(provider.max_entries, DEFAULT_MAX_ENTRIES);
            provider.earth_space(freq(10.0), 0.0, 5.0);
            assert_eq!(provider.len(), 1, "the provider caches");
        }
    }

    /// Along a notch of water vapour 1 m thick (80 % less at its centre, at
    /// 4.707 45 km, between two starting heights of the grid) and through a
    /// humid layer 4 m thick (2 g/m³ more at 3.012 3 km, which the grid
    /// misses too): paths that start in the layer or run along it keep the
    /// exact model's geometry, bit for bit, and its attenuation within the
    /// documented bound.
    ///
    /// **Why:** the bound has to hold where a layer is too thin for the grid
    /// of the table.  Nodes inside either layer take the line sums, since
    /// their inputs fail the check against the grid's cubics; without that
    /// check the table gives the notch the γ of the air around it, and a path
    /// along it (from 1 mm below its centre at 30°) had 5 times the
    /// attenuation of the exact model at 183.31 GHz, and a nearly level
    /// `earth_space` from its centre 2 × 10⁻³ of it.
    #[test]
    fn a_layer_too_thin_for_the_grid_keeps_the_bound() {
        let notch = Thin {
            extra_g_m3: 0.0,
            share: 0.8,
            centre_km: 4.707_45,
            width_km: 0.000_5,
        };
        let humid = Thin {
            extra_g_m3: 2.0,
            share: 0.0,
            centre_km: 3.012_3,
            width_km: 0.002,
        };
        fn check<P: VerticalProfile + Clone>(profile: P, name: &str, centre_m: f64) -> u32 {
            let exact = LayeredAtmosphere::new(profile.clone());
            let cached = CachingLayeredAtmosphere::new(profile);
            let mut paths = 0;
            for f_ghz in [22.235, 183.31, 325.15] {
                let f = freq(f_ghz);
                for elevation in [0.0, 0.5, 30.0] {
                    let what = format!("{name} {f_ghz} GHz earth_space {elevation}°");
                    paths += u32::from(agree(
                        exact.earth_space(f, centre_m, elevation),
                        cached.earth_space(f, centre_m, elevation),
                        &what,
                    ));
                    let what = format!("{name} {f_ghz} GHz slant from 1 mm below {elevation}°");
                    paths += u32::from(agree(
                        exact.slant_path(f, centre_m - 0.001, centre_m, elevation),
                        cached.slant_path(f, centre_m - 0.001, centre_m, elevation),
                        &what,
                    ));
                }
                for range_m in [1e3, 30e3] {
                    let what = format!("{name} {f_ghz} GHz between over {range_m} m");
                    paths += u32::from(agree(
                        exact.between(f, centre_m + 2.0, centre_m + 2.0, range_m),
                        cached.between(f, centre_m + 2.0, centre_m + 2.0, range_m),
                        &what,
                    ));
                }
            }
            paths
        }
        let paths = check(notch, "notch", 4_707.45) + check(humid, "humid layer", 3_012.3);
        assert!(paths >= 40, "{paths} paths compared");
    }

    /// The results do not depend on the order of the calls, on which tables
    /// the provider holds, or on `clear`: the same calls in two orders, with
    /// the provider emptied between, give the same bits.
    ///
    /// **Why:** a table that depended on the first call that built it (its
    /// grid refined only where that call's nodes fell, say) would make every
    /// result depend on the history of the provider.
    #[test]
    fn results_do_not_depend_on_the_order_of_the_calls() {
        let calls = [
            (22.235, 0.0, 3_000.0, 0.3),
            (60.0, 2_000.0, 2_000.0, -0.3),
            (22.235, 11_000.0, 20_000.0, 2.0),
            (183.31, 0.0, 100_000.0, 10.0),
        ];
        let run = |provider: &CachingLayeredAtmosphere, order: &[usize]| {
            let mut out = vec![None; calls.len()];
            for &k in order {
                let (f_ghz, lower, upper, elevation) = calls[k];
                out[k] = provider.slant_path(freq(f_ghz), lower, upper, elevation);
            }
            out
        };
        let provider = CachingLayeredAtmosphere::default().with_max_entries(1);
        let forward = run(&provider, &[0, 1, 2, 3]);
        provider.clear();
        assert!(provider.is_empty());
        let backward = run(&provider, &[3, 2, 1, 0]);
        let fresh = run(&CachingLayeredAtmosphere::default(), &[2, 0, 3, 1]);
        assert_eq!(forward, backward);
        assert_eq!(forward, fresh);
    }

    /// Eight threads sharing one provider with room for two tables get the
    /// results a provider used from one thread gets, and it never holds more
    /// than two.
    ///
    /// **Why:** with four frequencies and room for two the provider is
    /// emptied constantly while other threads read it, which is where a race
    /// would hand one frequency another's table or lose an update.
    #[test]
    fn a_shared_provider_matches_single_threaded_results() {
        let inputs = [10.0, 22.235, 60.0, 118.75];
        let path = |p: &CachingLayeredAtmosphere, f_ghz: f64| {
            p.between(freq(f_ghz), 1_000.0, 4_000.0, 60_000.0)
        };
        let serial = CachingLayeredAtmosphere::default();
        let expected: Vec<_> = inputs.iter().map(|&f| path(&serial, f)).collect();
        let shared = CachingLayeredAtmosphere::default().with_max_entries(2);
        std::thread::scope(|s| {
            for thread in 0..8 {
                let (shared, expected, path) = (&shared, &expected, &path);
                s.spawn(move || {
                    for round in 0..3 {
                        for k in 0..inputs.len() {
                            let i = (k + thread + round) % inputs.len();
                            assert_eq!(path(shared, inputs[i]), expected[i], "input {i}");
                            assert!(shared.len() <= 2, "the limit holds after every call");
                        }
                    }
                });
            }
        });
    }

    /// The provider can be sent to and shared between threads.
    ///
    /// **Why:** the documented pattern moves clones into worker threads, and
    /// the scoped example shares one; a field that is not `Send` or `Sync`
    /// (an `Rc` for the shared readings, a `RefCell` for the tables) would
    /// break both at compile time for every user.
    #[test]
    fn the_provider_is_send_and_sync() {
        fn assert_send_sync<T: Send + Sync>() {}
        assert_send_sync::<CachingLayeredAtmosphere>();
        assert_send_sync::<CachingLayeredAtmosphere<Layer>>();
    }

    /// Over tables of levels the caching model keeps the exact model's
    /// geometry bit for bit, the same `None`s, and the attenuation within the
    /// bound, at 22.235 and 183.31 GHz: a sounding of 12 levels whose
    /// inversion at 0.8 km traps the rays that leave below it nearly level
    /// (dips, climbs and `between`, from under, in and above the inversion,
    /// level and rising), and a table of 100 levels sampled from the global
    /// reference atmosphere, every one of them a listed breakpoint.
    ///
    /// **Why:** a table of levels lists a breakpoint at every level, many
    /// more than a reference atmosphere, and the readings kept for the column
    /// include an edge at each, built for the span up to the next.  Readings
    /// kept for the wrong span move the rays off the exact model's, and a
    /// table of γ read in the wrong interval misses the bound.  (The tables
    /// of γ also break at every listed breakpoint, but their grid refines
    /// itself across a level until it meets the bound, so this test cannot
    /// tell whether it breaks there; the steps of the reference atmospheres,
    /// where it must, are pinned in `tables`.)
    #[test]
    fn a_table_of_levels_keeps_the_geometry_and_the_bound() {
        use crate::p676::TabulatedProfile;
        let level = |t: f64, p: f64, rho: f64| ProfilePoint {
            temperature_k: t,
            pressure_hpa: p,
            water_vapour_density_g_m3: rho,
        };
        let sounding = TabulatedProfile::new(
            vec![
                0.0, 0.3, 0.6, 0.8, 0.82, 0.9, 1.2, 2.0, 5.0, 12.0, 20.0, 30.0,
            ],
            vec![
                level(298.0, 1_013.0, 18.0),
                level(295.5, 978.0, 16.8),
                level(293.0, 944.0, 16.0),
                level(291.2, 922.0, 15.5),
                level(297.0, 920.0, 6.0),
                level(297.5, 911.0, 5.0),
                level(295.5, 877.0, 4.2),
                level(290.0, 794.0, 3.0),
                level(269.0, 540.0, 1.0),
                level(220.0, 193.0, 0.02),
                level(213.0, 55.0, 0.0),
                level(226.0, 12.0, 0.0),
            ],
        )
        .unwrap();
        let global = ReferenceAtmosphere::global();
        let heights: Vec<f64> = (0..100_u32)
            .map(|j| 100.0 * (3.0 * f64::from(j) / 99.0).exp_m1() / 3.0_f64.exp_m1())
            .collect();
        let sampled = TabulatedProfile::new(
            heights.clone(),
            heights.iter().map(|&h| global.at(h).unwrap()).collect(),
        )
        .unwrap();
        let mut paths = 0;
        for (name, table, heights_km) in [
            ("sounding", &sounding, &[0.0, 0.5, 0.81, 0.9, 2.0][..]),
            ("sampled", &sampled, &[0.0, 1.0, 10.0][..]),
        ] {
            let exact = LayeredAtmosphere::new(table.clone());
            let cached = CachingLayeredAtmosphere::new(table.clone());
            for f_ghz in [22.235, 183.31] {
                let f = freq(f_ghz);
                for &h in heights_km {
                    let m = h * 1_000.0;
                    for elevation in [-0.3, -0.05, 0.0, 0.2, 0.5, 5.0] {
                        let what = format!("{name} {f_ghz} GHz slant {m} m {elevation}°");
                        paths += u32::from(agree(
                            exact.slant_path(f, m, m + 1_500.0, elevation),
                            cached.slant_path(f, m, m + 1_500.0, elevation),
                            &what,
                        ));
                        let what = format!("{name} {f_ghz} GHz earth_space {m} m {elevation}°");
                        paths += u32::from(agree(
                            exact.earth_space(f, m, elevation),
                            cached.earth_space(f, m, elevation),
                            &what,
                        ));
                    }
                    for range_km in [30.0, 150.0, 250.0] {
                        for up in [0.0, 1_000.0] {
                            let r = range_km * 1_000.0;
                            let what =
                                format!("{name} {f_ghz} GHz between {m} m +{up} m over {r} m");
                            paths += u32::from(agree(
                                exact.between(f, m, m + up, r),
                                cached.between(f, m, m + up, r),
                                &what,
                            ));
                        }
                    }
                }
            }
        }
        assert!(paths > 150, "{paths} paths compared");
    }
}
