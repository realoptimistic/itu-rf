//! Benchmarks for ITU-R P.838-3 rain attenuation.
//!
//! ```text
//! cargo bench --bench p838              # everything
//! cargo bench --bench p838 -- rain_only # names containing "rain_only"
//! ```
//!
//! Absolute times depend on the machine; compare cases with each other, or
//! the same case before and after a change (`--save-baseline` / `--baseline`).

// `criterion_group!` generates an undocumented `pub fn`, which the crate-wide
// `missing_docs = "deny"` would reject. That lint is meant for the library.
#![allow(missing_docs)]

use std::hint::black_box;
use std::time::Duration;

use criterion::{Criterion, criterion_group, criterion_main};
use itu_rf::prelude::*;
use itu_rf::units::{Frequency, gigahertz};

/// Oxygen equivalent height for the clear-air model under the rain (km). A
/// representative value: these benches measure speed, not accuracy.
const H_O_KM: f64 = 5.0;

/// Top of the rain layer (km). `RainAtmosphere` has no default; like
/// `H_O_KM`, this is a representative value. Every bench path starts at 0 m,
/// inside the layer.
const RAIN_HEIGHT_KM: f64 = 5.0;

fn carrier() -> Frequency {
    Frequency::new::<gigahertz>(10.0)
}

fn raining() -> AtmosphericConditions {
    AtmosphericConditions {
        rain_rate_mm_hr: 10.0,
        ..AtmosphericConditions::default()
    }
}

/// Path length for call `i` (m). Varying it, and passing every input through
/// `black_box`, keeps the optimiser from computing the loss once and reusing
/// it across the timing loop.
fn range_m(i: u64) -> f64 {
    30_000.0 + (i % 1_000) as f64
}

fn rain_over<A: RfAtmosphereProvider>(inner: A, polarisation: Polarisation) -> RainAtmosphere<A> {
    RainAtmosphere {
        inner,
        rain_height_km: RAIN_HEIGHT_KM,
        polarisation,
    }
}

/// The P.838-3 term on its own, over `TransparentAtmosphere`.
fn rain_only(c: &mut Criterion) {
    let circular = rain_over(TransparentAtmosphere, Polarisation::RightCircular);
    let linear = rain_over(TransparentAtmosphere, Polarisation::linear_deg(30.0));
    let (wet, dry) = (raining(), AtmosphericConditions::default());
    let mut group = c.benchmark_group("p838/rain_only");

    let mut i = 0_u64;
    group.bench_function("horizontal", |b| {
        b.iter(|| {
            i += 1;
            circular.one_way_loss(
                black_box(carrier()),
                0.0,
                0.0,
                black_box(range_m(i)),
                black_box(&wet),
            )
        })
    });
    // 0 → 3 km: the whole path is inside the rain layer and the elevation
    // term of the polarisation correction is active.
    group.bench_function("slant", |b| {
        b.iter(|| {
            i += 1;
            circular.one_way_loss(
                black_box(carrier()),
                0.0,
                3_000.0,
                black_box(range_m(i)),
                black_box(&wet),
            )
        })
    });
    // A tilted linear polarisation adds a cosine to the correction.
    group.bench_function("slant_linear_polarisation", |b| {
        b.iter(|| {
            i += 1;
            linear.one_way_loss(
                black_box(carrier()),
                0.0,
                3_000.0,
                black_box(range_m(i)),
                black_box(&wet),
            )
        })
    });
    // A different frequency on every call, as in a sweep: the frequency-only
    // coefficients are computed every time. This is the case that measures
    // the Gaussian sums themselves.
    group.bench_function("new_frequency_each_call", |b| {
        b.iter(|| {
            i += 1;
            let frequency = Frequency::new::<gigahertz>(10.0 + i as f64 * 1e-9);
            circular.one_way_loss(
                black_box(frequency),
                0.0,
                3_000.0,
                black_box(range_m(i)),
                black_box(&wet),
            )
        })
    });
    // No rain: the call returns the inner loss before any P.838-3 work.
    group.bench_function("no_rain", |b| {
        b.iter(|| {
            i += 1;
            circular.one_way_loss(
                black_box(carrier()),
                0.0,
                3_000.0,
                black_box(range_m(i)),
                black_box(&dry),
            )
        })
    });
    group.finish();
}

/// Rain over P.676-13 clear air, the stack a link budget uses, with and
/// without the clear-air cache. Shows how much of each call the rain term is.
fn over_clear_air(c: &mut Criterion) {
    let uncached = rain_over(
        ClearAirAtmosphere::with_oxygen_equivalent_height(H_O_KM),
        Polarisation::RightCircular,
    );
    let cached = rain_over(
        CachingClearAirAtmosphere::with_oxygen_equivalent_height(H_O_KM),
        Polarisation::RightCircular,
    );
    let wet = raining();
    let mut group = c.benchmark_group("p838/over_clear_air");

    let mut i = 0_u64;
    group.bench_function("uncached", |b| {
        b.iter(|| {
            i += 1;
            uncached.one_way_loss(
                black_box(carrier()),
                0.0,
                3_000.0,
                black_box(range_m(i)),
                black_box(&wet),
            )
        })
    });
    // Same key every call, so the clear-air part is a cache hit.
    group.bench_function("cached_hit", |b| {
        b.iter(|| {
            i += 1;
            cached.one_way_loss(
                black_box(carrier()),
                0.0,
                3_000.0,
                black_box(range_m(i)),
                black_box(&wet),
            )
        })
    });
    group.finish();
}

criterion_group! {
    name = benches;
    // Shorter than criterion's defaults (3 s warm-up, 5 s measurement): the
    // differences these benches exist to show are large.
    config = Criterion::default()
        .warm_up_time(Duration::from_secs(1))
        .measurement_time(Duration::from_secs(3));
    targets = rain_only, over_clear_air
}
criterion_main!(benches);
