//! Benchmarks for ITU-R P.676-13 clear-air attenuation and its cache, and
//! for the layered slant path of Annex 1 § 2.2, exact and cached.
//!
//! ```text
//! cargo bench --bench p676                  # everything
//! cargo bench --bench p676 -- p676/cached   # the CachingClearAirAtmosphere cases
//! cargo bench --bench p676 -- layered       # the layered slant path
//! ```
//!
//! Absolute times depend on the machine; compare cases with each other, or
//! the same case before and after a change (`--save-baseline` / `--baseline`).

// `criterion_group!` generates an undocumented `pub fn`, which the crate-wide
// `missing_docs = "deny"` would reject. That lint is meant for the library.
#![allow(missing_docs)]

use std::hint::black_box;
use std::sync::Barrier;
use std::thread;
use std::time::{Duration, Instant};

use criterion::{BatchSize, BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use itu_rf::atmosphere::{ProfilePoint, VerticalProfile};
use itu_rf::prelude::*;
use itu_rf::units::{Frequency, gigahertz};

/// Oxygen equivalent height for the slant paths (km). A representative value:
/// these benches measure speed, not accuracy.
const H_O_KM: f64 = 5.0;

fn carrier() -> Frequency {
    Frequency::new::<gigahertz>(10.0)
}

/// Slant range for call `i` (m). Varying it, and passing every input through
/// `black_box`, keeps the optimiser from computing the loss once and reusing
/// it across the timing loop. The range never changes the cache key.
fn range_m(i: u64) -> f64 {
    30_000.0 + (i % 1_000) as f64
}

/// The model without a cache: what every cache case is compared against.
fn uncached(c: &mut Criterion) {
    let model = ClearAirAtmosphere::with_oxygen_equivalent_height(H_O_KM);
    let conditions = AtmosphericConditions::default();
    let mut group = c.benchmark_group("p676/uncached");

    let mut i = 0_u64;
    group.bench_function("horizontal", |b| {
        b.iter(|| {
            i += 1;
            model.one_way_loss(
                black_box(carrier()),
                0.0,
                0.0,
                black_box(range_m(i)),
                black_box(&conditions),
            )
        })
    });
    group.bench_function("slant", |b| {
        b.iter(|| {
            i += 1;
            model.one_way_loss(
                black_box(carrier()),
                0.0,
                3_000.0,
                black_box(range_m(i)),
                black_box(&conditions),
            )
        })
    });
    group.finish();
}

/// Single-threaded cache behaviour, from the best case to the worst.
fn cached(c: &mut Criterion) {
    let conditions = AtmosphericConditions::default();
    let mut group = c.benchmark_group("p676/cached");

    // Every call has the same key: one computation, then hits.
    let model = CachingClearAirAtmosphere::with_oxygen_equivalent_height(H_O_KM);
    let mut i = 0_u64;
    group.bench_function("hit", |b| {
        b.iter(|| {
            i += 1;
            model.one_way_loss(
                black_box(carrier()),
                0.0,
                3_000.0,
                black_box(range_m(i)),
                black_box(&conditions),
            )
        })
    });

    // The lower endpoint sweeps 0–10 km in 1 m steps: 1 001 altitude bands,
    // all of which fit in the cache, so after one sweep every call hits.
    let model = CachingClearAirAtmosphere::with_oxygen_equivalent_height(H_O_KM);
    let mut i = 0_u64;
    group.bench_function("moving_endpoint", |b| {
        b.iter(|| {
            i += 1;
            let h_low_m = (i % 10_001) as f64;
            model.one_way_loss(
                black_box(carrier()),
                h_low_m,
                h_low_m + 3_000.0,
                30_000.0,
                black_box(&conditions),
            )
        })
    });

    // Temperature drifts on every call, so every call is a new key: the
    // cache's overhead when it cannot help.
    let model = CachingClearAirAtmosphere::with_oxygen_equivalent_height(H_O_KM);
    let mut i = 0_u64;
    group.bench_function("miss", |b| {
        b.iter(|| {
            i += 1;
            let drifting = AtmosphericConditions {
                temperature_c: 15.0 + i as f64 * 1e-9,
                ..conditions
            };
            model.one_way_loss(
                black_box(carrier()),
                0.0,
                3_000.0,
                30_000.0,
                black_box(&drifting),
            )
        })
    });

    // 2 000 altitude bands cycle through a 1 000-entry limit: the cache keeps
    // emptying itself, and every call misses.
    let model =
        CachingClearAirAtmosphere::with_oxygen_equivalent_height(H_O_KM).with_max_entries(1_000);
    let mut i = 0_u64;
    group.bench_function("over_limit", |b| {
        b.iter(|| {
            i += 1;
            let h_low_m = (i % 2_000) as f64 * 10.0;
            model.one_way_loss(
                black_box(carrier()),
                h_low_m,
                h_low_m + 3_000.0,
                30_000.0,
                black_box(&conditions),
            )
        })
    });
    group.finish();
}

/// Runs `iters` cache hits on each of `threads` threads and returns the wall
/// time from the moment all of them are ready until the last one finishes.
///
/// With `clone_per_thread` each thread works on its own clone; otherwise all
/// of them share `model`. Each thread makes one call before the start so that
/// only hits are timed.
fn run_threads(
    model: &CachingClearAirAtmosphere,
    threads: usize,
    iters: u64,
    clone_per_thread: bool,
) -> Duration {
    let conditions = AtmosphericConditions::default();
    let ready = Barrier::new(threads + 1);
    thread::scope(|s| {
        let workers: Vec<_> = (0..threads)
            .map(|_| {
                let (ready, conditions) = (&ready, &conditions);
                s.spawn(move || {
                    let own;
                    let model = if clone_per_thread {
                        own = model.clone();
                        &own
                    } else {
                        model
                    };
                    black_box(model.one_way_loss(carrier(), 0.0, 3_000.0, 30_000.0, conditions));
                    ready.wait();
                    for i in 0..iters {
                        black_box(model.one_way_loss(
                            black_box(carrier()),
                            0.0,
                            3_000.0,
                            black_box(range_m(i)),
                            black_box(conditions),
                        ));
                    }
                })
            })
            .collect();
        ready.wait();
        let start = Instant::now();
        for worker in workers {
            worker.join().expect("benchmark thread panicked");
        }
        start.elapsed()
    })
}

/// Cache hits from several threads: one provider shared by all of them
/// against one clone per thread.
///
/// The time is per call on each thread; the throughput is all threads
/// together. A shared provider's lock keeps total throughput roughly flat as
/// threads are added, while clones scale with the cores.
fn threads(c: &mut Criterion) {
    let cores = thread::available_parallelism().map_or(1, usize::from);
    let mut counts = vec![1, 4, cores];
    counts.sort_unstable();
    counts.dedup();

    let model = CachingClearAirAtmosphere::with_oxygen_equivalent_height(H_O_KM);
    let mut group = c.benchmark_group("p676/threads");
    for &n in &counts {
        group.throughput(Throughput::Elements(n as u64));
        group.bench_with_input(BenchmarkId::new("shared", n), &n, |b, &n| {
            b.iter_custom(|iters| run_threads(&model, n, iters, false))
        });
        group.bench_with_input(BenchmarkId::new("clone_per_thread", n), &n, |b, &n| {
            b.iter_custom(|iters| run_threads(&model, n, iters, true))
        });
    }
    group.finish();
}

/// The carrier of the layered cases: the 22.235 GHz water-vapour line.
fn layered_carrier() -> Frequency {
    Frequency::new::<gigahertz>(22.235)
}

/// Benches `$call`, which reads the provider as `$a`, on the exact model
/// (`exact/$name`) and on the caching one after its first call at the
/// frequency (`cached/$name`).
macro_rules! exact_and_cached {
    ($group:expr, $name:expr, $exact:expr, $cached:expr, |$a:ident| $call:expr) => {{
        let $a = &$exact;
        $group.bench_function(BenchmarkId::new("exact", $name), |b| b.iter(|| $call));
        let $a = &$cached;
        black_box($call);
        $group.bench_function(BenchmarkId::new("cached", $name), |b| b.iter(|| $call));
    }};
}

/// The ITU-R P.835-7 global reference atmosphere with 10 g/m³ more water
/// vapour below about 2.015 km, falling off over some 5 m: a trapping layer,
/// whose trough the integral crosses in a variable of its own and whose
/// dipping rays the solver of `between` scans.
#[derive(Debug, Clone, Copy)]
struct ElevatedDuct;

impl VerticalProfile for ElevatedDuct {
    fn at(&self, height_km: f64) -> Option<ProfilePoint> {
        let mut point = ReferenceAtmosphere::global().at(height_km)?;
        point.water_vapour_density_g_m3 += 10.0 / (1.0 + ((height_km - 2.015) / 0.005).exp());
        Some(point)
    }
    fn top_km(&self) -> f64 {
        100.0
    }
    fn breakpoints_km(&self) -> Vec<f64> {
        ReferenceAtmosphere::global().breakpoints_km()
    }
}

/// The layered slant path of Annex 1 § 2.2 at 22.235 GHz, exact and cached,
/// through the ITU-R P.835-7 global reference atmosphere: from the surface to
/// 3 km at 1°, from the ground to space at 10°, level links at 2 km over
/// 150 km and at 10 km over 300 km, and `between` from above the profile's
/// 11.019 km breakpoint, where the solver scans the dipping rays (level at
/// 12 km over 300 km, at 20 km over 400 km); then the first call at a
/// frequency, which builds the table of γ (`cached_first`: a fresh clone for
/// every call, sharing the readings of the profile and holding no table), and
/// `new`, which reads the profile; and one `slant_path` and one `between`
/// through a trapping layer.
fn layered(c: &mut Criterion) {
    let f = layered_carrier();
    let exact = LayeredAtmosphere::default();
    let cached = CachingLayeredAtmosphere::default();
    let mut group = c.benchmark_group("p676/layered");
    group.sample_size(20);
    exact_and_cached!(group, "slant_0_3km_1deg", exact, cached, |a| a.slant_path(
        black_box(f),
        0.0,
        black_box(3_000.0),
        1.0
    ));
    exact_and_cached!(group, "earth_space_0km_10deg", exact, cached, |a| a
        .earth_space(black_box(f), black_box(0.0), 10.0));
    exact_and_cached!(group, "between_2km_150km", exact, cached, |a| a.between(
        black_box(f),
        2_000.0,
        2_000.0,
        black_box(150e3)
    ));
    exact_and_cached!(group, "between_10km_300km", exact, cached, |a| a.between(
        black_box(f),
        10_000.0,
        10_000.0,
        black_box(300e3)
    ));
    exact_and_cached!(group, "between_12km_300km", exact, cached, |a| a.between(
        black_box(f),
        12_000.0,
        12_000.0,
        black_box(300e3)
    ));
    exact_and_cached!(group, "between_20km_400km", exact, cached, |a| a.between(
        black_box(f),
        20_000.0,
        20_000.0,
        black_box(400e3)
    ));
    group.bench_function(BenchmarkId::new("cached_first", "slant_0_3km_1deg"), |b| {
        b.iter_batched(
            || cached.clone(),
            |fresh| fresh.slant_path(black_box(f), 0.0, 3_000.0, 1.0),
            BatchSize::SmallInput,
        )
    });
    group.bench_function(
        BenchmarkId::new("cached_first", "earth_space_0km_10deg"),
        |b| {
            b.iter_batched(
                || cached.clone(),
                |fresh| fresh.earth_space(black_box(f), 0.0, 10.0),
                BatchSize::SmallInput,
            )
        },
    );
    group.bench_function("cached_new/global", |b| {
        b.iter(|| CachingLayeredAtmosphere::new(black_box(ReferenceAtmosphere::global())))
    });
    let exact = LayeredAtmosphere::new(ElevatedDuct);
    let cached = CachingLayeredAtmosphere::new(ElevatedDuct);
    exact_and_cached!(group, "duct_slant_2.1km_-0.2deg", exact, cached, |a| a
        .slant_path(black_box(f), 2_100.0, black_box(2_100.0), -0.2));
    exact_and_cached!(group, "duct_between_2.1km_300km", exact, cached, |a| a
        .between(black_box(f), 2_100.0, 2_100.0, black_box(300e3)));
    group.finish();
}

criterion_group! {
    name = benches;
    // Shorter than criterion's defaults (3 s warm-up, 5 s measurement): the
    // differences these benches exist to show are large.
    config = Criterion::default()
        .warm_up_time(Duration::from_secs(1))
        .measurement_time(Duration::from_secs(3));
    targets = uncached, cached, threads, layered
}
criterion_main!(benches);
