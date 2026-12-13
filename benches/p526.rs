//! Benchmarks for ITU-R P.526-16 diffraction.
//!
//! ```text
//! cargo bench --bench p526                  # everything
//! cargo bench --bench p526 -- general_path  # names containing "general_path"
//! ```
//!
//! Absolute times depend on the machine; compare cases with each other, or
//! the same case before and after a change (`--save-baseline` / `--baseline`).

// `criterion_group!` generates an undocumented `pub fn`, which the crate-wide
// `missing_docs = "deny"` would reject. That lint is meant for the library.
#![allow(missing_docs)]

use std::hint::black_box;
use std::time::Duration;

use criterion::{BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use itu_rf::p526::FALLBACK_EFFECTIVE_RADIUS;
use itu_rf::prelude::*;
use itu_rf::units::{Frequency, megahertz};

fn earth() -> SphericalEarth {
    SphericalEarth::horizontal(
        FALLBACK_EFFECTIVE_RADIUS,
        GroundConstants::new(15.0, 0.005).unwrap(),
    )
}

fn carrier() -> Frequency {
    Frequency::new::<megahertz>(600.0)
}

/// Antenna height for call `i` (m). Varying it, and passing every input
/// through `black_box`, keeps the optimiser from computing the loss once and
/// reusing it across the timing loop.
fn antenna_m(i: u64) -> f64 {
    10.0 + (i % 100) as f64 * 0.01
}

/// A 50 km profile of `n` evenly spaced samples over hills up to about
/// 240 m, high enough that 10 m antennas have no line of sight.
fn hills(n: usize) -> HeightSamples {
    let last = (n - 1) as f64;
    let distances = (0..n).map(|i| 50_000.0 * i as f64 / last).collect();
    let heights = (0..n)
        .map(|i| {
            let x = i as f64 / last;
            100.0 + 80.0 * (7.0 * x).sin() + 60.0 * (17.0 * x).sin().powi(2)
        })
        .collect();
    HeightSamples::new(distances, heights).unwrap()
}

/// § 3.2 on its own: beyond the radio horizon, one first-term evaluation at
/// the effective radius; inside it, the reflection point, the required
/// clearance and a first-term evaluation at the modified radius.
fn smooth_path(c: &mut Criterion) {
    let earth = earth();
    let mut group = c.benchmark_group("p526/smooth_path");

    let mut i = 0_u64;
    // 80 km between antennas about 30 m and 10 m high: d_los is about 36 km.
    group.bench_function("beyond_horizon", |b| {
        b.iter(|| {
            i += 1;
            earth.smooth_path_loss(
                black_box(carrier()),
                black_box(80_000.0),
                black_box(20.0 + antenna_m(i)),
                black_box(10.0),
            )
        })
    });
    group.bench_function("inside_horizon", |b| {
        b.iter(|| {
            i += 1;
            earth.smooth_path_loss(
                black_box(carrier()),
                black_box(20_000.0),
                black_box(20.0 + antenna_m(i)),
                black_box(10.0),
            )
        })
    });
    group.finish();
}

/// § 4.5 over profiles of increasing length. The work is a few passes over
/// the samples plus one § 3.2 evaluation, so time per sample should level
/// off as the profile grows.
fn general_path(c: &mut Criterion) {
    let earth = earth();
    let mut group = c.benchmark_group("p526/general_path");

    let mut i = 0_u64;
    for n in [101_usize, 1_001, 10_001] {
        let samples = hills(n);
        group.throughput(Throughput::Elements(n as u64));
        group.bench_with_input(BenchmarkId::from_parameter(n), &samples, |b, samples| {
            b.iter(|| {
                i += 1;
                earth.general_path_loss(
                    black_box(carrier()),
                    black_box(samples),
                    black_box(antenna_m(i)),
                    black_box(10.0),
                )
            })
        });
    }
    group.finish();
}

criterion_group! {
    name = benches;
    // Shorter than criterion's defaults (3 s warm-up, 5 s measurement): the
    // differences these benches exist to show are large.
    config = Criterion::default()
        .warm_up_time(Duration::from_secs(1))
        .measurement_time(Duration::from_secs(3));
    targets = smooth_path, general_path
}
criterion_main!(benches);
