//! ITU-R P.676-13 Annex 1 § 2.2: what
//! [`CachingLayeredAtmosphere`](super::CachingLayeredAtmosphere) keeps
//! between calls.
//!
//! - `ProfileTables`, built once per provider from its profile alone: the
//!   breakpoints the profile lists, its state at every boundary of eq. 15 from
//!   the ground to the top, the integral's edges (`Edge`) at the fixed panel
//!   edges and at the listed breakpoints, the least values and the fits of
//!   the troughs and the fits across the bends that a column from the ground
//!   to the top finds (`Recorder`), and the heights at which each table of γ
//!   starts, with cubics through the profile's inputs to the line sums there,
//!   against which each node is checked.  Every value a column reads from
//!   them is the one the integral computes from the profile with the same
//!   arguments, so a column built with them (`Column::with_readings`, through
//!   [`Readings`]) gives the results of one built without, bit for bit, while
//!   reading the profile less often; with other arguments the column computes
//!   the value itself.
//! - `GammaTable`, built once per frequency: γ from the line sums of § 1 at a
//!   grid of heights, from which γ at any other height is interpolated as a
//!   cubic in ln γ.  The grid starts from heights that follow the profile and
//!   is refined, frequency by frequency, until the cubic meets the line sums
//!   at the middle of every interval to [`TABLE_TOLERANCE`]; an interval where
//!   that fails, or where γ is not positive and finite, gives γ from the line
//!   sums themselves, and so does a node whose inputs stray from the cubics
//!   through the starting heights ([`NODE_INPUT_TOLERANCE`]), such as one
//!   inside a layer too thin for the grid to see.  Only the specific
//!   attenuation comes from the table: the geometry, which needs n alone,
//!   reads the profile as the exact model does.

use std::cell::RefCell;

use crate::atmosphere::VerticalProfile;

use super::integral::{
    Anchor, BendFit, Column, Edge, Quadrature, Readings, SIDE_ULPS, TroughFit, nudged,
};
use super::{LayerState, MAX_TOP_KM, eq15_boundary_km, layer_gamma_db_per_km, state_at};

/// The most boundaries of eq. 15 the tables keep, from h₁ = 0 up: those up to
/// h₄₀₉₆ = 0.0001·(e^40.95 − 1)/(e^0.01 − 1) km, some 6 × 10¹⁵ km, far above
/// any profile's top.  A column reads a boundary beyond them from the profile,
/// as it reads every other height.
const MAX_BOUNDARIES: u32 = 4_096;

/// The widest spacing (km) of the heights a table of γ starts from inside a
/// segment between two listed breakpoints (see `ProfileTables::segments`).
/// This crate's choice: over the ITU-R P.835-7 profiles and its duct and layer
/// test profiles, starting grids of 1 km and 2 km gave tables of much the same
/// size, since the refinement of each table sets the final spacing.
const GRID_SPACING_KM: f64 = 1.0;

/// How far ln γ moves, at most, per unit change of the natural logarithm of
/// each input of the line sums: the temperature, the dry pressure and the
/// water-vapour pressure (see [`VAPOUR_FLOOR_HPA`]).  These weight the misses
/// of the three inputs in the checks of the starting heights and of the
/// nodes, so that the weighted sum bounds, to first order, the miss of ln γ
/// the inputs cause.  This crate's measurement, rounded up: over 1 to
/// 1 000 GHz and 0 to 100 km in the ITU-R P.835-7 global and seasonal
/// profiles, |∂ ln γ / ∂ ln T| reached 11.9 (91 km up, next to a line at
/// 923 GHz), |∂ ln γ / ∂ ln p_dry| 2.0 and |∂ ln γ / ∂ ln e| 1.33.
const INPUT_WEIGHTS: [f64; 3] = [12.0, 2.0, 1.5];

/// How closely a cubic through the starting heights of the tables of γ must
/// follow the profile's inputs to the line sums, as the weighted sum of the
/// misses of their natural logarithms ([`INPUT_WEIGHTS`]), at every boundary
/// of eq. 15 between two of those heights and at the middle of every
/// interval; a starting interval where it does not is split, at the boundary
/// nearest its middle, or where no boundary misses, at its middle (down to
/// [`MIN_INTERVAL_KM`]).  This crate's choice: it puts starting heights
/// across every layer of the profile that the boundaries of eq. 15 or the
/// middles see, so that each table of γ starts from them, and it makes the
/// cubics follow a smooth profile closely enough that its nodes pass the
/// check of [`NODE_INPUT_TOLERANCE`].
const GRID_INPUT_TOLERANCE: f64 = 2.5e-8;

/// The weighted miss ([`INPUT_WEIGHTS`]) of the inputs at a node, against the
/// cubics through the starting heights, beyond which the node takes γ from
/// the line sums rather than from its table: there the profile strays from
/// what the grid saw, as inside a layer thinner than the spacing of the
/// boundaries of eq. 15 that falls between the heights the grid was checked
/// at.  This crate's choice: four times [`GRID_INPUT_TOLERANCE`], for the
/// cubics' own error away from the heights they were checked at; so a layer
/// the check lets through moves ln γ by about this much at most.
const NODE_INPUT_TOLERANCE: f64 = 4.0 * GRID_INPUT_TOLERANCE;

/// Added to the water-vapour pressure (hPa) before its logarithm is taken for
/// the checks of the inputs, so that dry air has a finite one.  This crate's
/// choice, far below the vapour pressure of the ITU-R P.835-7 profiles
/// wherever they hold water vapour (some 4 × 10⁻⁹ hPa at 90 km in the global
/// one).
const VAPOUR_FLOOR_HPA: f64 = 1e-10;

/// The number of starting heights, over all segments, past which no starting
/// interval is split.  The even grids alone take one height per kilometre up to
/// the top, at most some 1 000 below the highest top the layered models read
/// (`MAX_TOP_KM`).  This crate's choice, far above what the ITU-R P.835-7
/// profiles and its duct and layer test profiles need; a table of levels with a
/// few dry levels among moist ones can use it up, since the check of the water
/// vapour follows its logarithm toward 0 across each interval with a dry end
/// (see `CachingLayeredAtmosphere`).
const MAX_GRID_HEIGHTS: usize = 4_096;

/// How far (in the natural logarithm, so as a share of γ) the cubic of an
/// interval of a table of γ may miss γ of the line sums at the interval's
/// middle; an interval that misses by more is split there.  This crate's
/// choice, by measurement: with it, on the starting heights of
/// [`GRID_INPUT_TOLERANCE`], the cubics stayed within 3.4 × 10⁻⁷ of the line
/// sums at every height this crate checked, and within 3 × 10⁻⁷ for 99.9 % of
/// its tables (see
/// [`CachingLayeredAtmosphere`](super::CachingLayeredAtmosphere)), a
/// thirtieth of the discretisation error of the printed layer sum from the
/// surface.  The largest misses lie off the middles of the intervals, where
/// the cubic's own error peaks on an uneven grid.
const TABLE_TOLERANCE: f64 = 2.5e-7;

/// The narrowest interval (km), 1 mm, that the refinement of a table of γ,
/// or of its starting heights at their middles, still splits; one that
/// misses [`TABLE_TOLERANCE`] at that width gives γ from the line sums, and
/// one whose inputs miss [`GRID_INPUT_TOLERANCE`] leaves the nodes there to
/// the check of [`NODE_INPUT_TOLERANCE`].  This crate's choice.
const MIN_INTERVAL_KM: f64 = 1e-6;

/// The most intervals of a table of γ.  Past it no interval is split, and
/// those that still miss [`TABLE_TOLERANCE`] give γ from the line sums.  This
/// crate's choice: the tables of the ITU-R P.835-7 profiles have up to about
/// 550 intervals, those of its duct and layer test profiles up to about 780.
const MAX_TABLE_INTERVALS: usize = 16_384;

/// The least value of a trough a column found, with the arguments of
/// `Column::trough_least` as bit patterns.
type KeptLeast = ([u64; 4], Option<(Anchor, f64)>);

/// A fit about such a least value, with the arguments of `Column::trough_fit`
/// as bit patterns.
type KeptTroughFit = ([u64; 3], Option<TroughFit>);

/// The fit across a bend a column found, by the bit pattern of the middle of
/// the bend's least span.
type KeptBendFit = (u64, Option<BendFit>);

/// The integral's view of a profile at the heights fixed by the profile
/// alone, read once (see the module docs).
#[derive(Debug)]
pub(super) struct ProfileTables {
    /// [`VerticalProfile::breakpoints_km`] as the profile lists them.
    listed_km: Box<[f64]>,
    /// The state at the boundary h_i of eq. 15 for i = 1, 2, … at index
    /// i − 1, up to the top of the profile or [`MAX_BOUNDARIES`]; `None` where
    /// the profile has no point.
    boundaries: Box<[Option<LayerState>]>,
    /// The column's edges, as `Column::with_readings` builds them for a column
    /// whose legs end at the top, and each listed breakpoint as an edge on its
    /// own, with the arguments of `Edge::new`; by increasing height.
    edges: Box<[KeptEdge]>,
    /// The starting heights of the tables of γ: one list per segment of the
    /// profile between two listed breakpoints (or the ground and the top), by
    /// increasing height.
    segments: Box<[Box<[GridHeight]>]>,
    /// The cubics through the inputs at the starting heights, against which
    /// each node is checked (`follows`).
    inputs: InputCubics,
    /// The least values of n·r of the troughs a column from the ground to
    /// the top finds (`Column::trough_least`), each with its arguments as bit
    /// patterns.
    trough_leasts: Box<[KeptLeast]>,
    /// The fits about those least values (`Column::trough_fit`), the same way.
    trough_fits: Box<[KeptTroughFit]>,
    /// The fits of n·r across the bends that column finds
    /// (`Column::fit_about`), by the bit pattern of the middle of each bend's
    /// least span.
    bend_fits: Box<[KeptBendFit]>,
}

/// An edge `Edge::new` built, with the arguments it built it from.
#[derive(Debug)]
struct KeptEdge {
    height_km: f64,
    breakpoint: bool,
    listed: bool,
    next_km: f64,
    edge: Option<Edge>,
}

/// A height of a table of γ, with the profile's state there (`None` where
/// the profile has no point).
#[derive(Debug, Clone, Copy)]
struct GridHeight {
    height_km: f64,
    state: Option<LayerState>,
}

impl GridHeight {
    /// The height `height_km`, read from `profile`.
    fn read<P: VerticalProfile>(profile: &P, height_km: f64) -> Self {
        Self {
            height_km,
            state: state_at(profile, height_km),
        }
    }
}

/// The inputs of the line sums ([`inputs`]) along the profile, as cubics
/// over the intervals between the starting heights of the tables of γ.
#[derive(Debug)]
struct InputCubics {
    /// Where each interval starts (km), by increasing height, and last where
    /// the last one ends: the top of the profile.
    starts_km: Box<[f64]>,
    /// For each interval, the three inputs as cubics in t, the share of the
    /// interval below the height (`horner`), and 1 / its width (per km); a
    /// NaN first coefficient for the gap of 8 units in the last place about
    /// each listed breakpoint and for an interval with no cubic (a state
    /// missing or an input not finite at a height of its stencil).
    cubics: Box<[([[f64; 4]; 3], f64)]>,
}

impl InputCubics {
    /// The cubics over the intervals of `segments` (see `stencil`).
    fn new(segments: &[Box<[GridHeight]>]) -> Self {
        let mut starts_km = Vec::new();
        let mut cubics = Vec::new();
        for segment in segments {
            let Some(last) = segment.last() else {
                continue; // no room between two breakpoints: the gap covers it
            };
            let xs: Vec<f64> = segment.iter().map(|at| at.height_km).collect();
            let values: Vec<Option<[f64; 3]>> = segment.iter().map(|at| inputs(at.state)).collect();
            for k in 0..xs.len() - 1 {
                let (lo, hi) = stencil(k, xs.len());
                let at_stencil: Option<Vec<[f64; 3]>> = values[lo..hi].iter().copied().collect();
                let three = at_stencil.map_or([[f64::NAN; 4]; 3], |at_stencil| {
                    std::array::from_fn(|c| {
                        let ys: Vec<f64> = at_stencil.iter().map(|v| v[c]).collect();
                        cubic_in_t(&xs[lo..hi], &ys, xs[k], xs[k + 1])
                    })
                });
                starts_km.push(xs[k]);
                cubics.push((three, 1.0 / (xs[k + 1] - xs[k])));
            }
            // The gap up to the next segment, about a listed breakpoint.
            starts_km.push(last.height_km);
            cubics.push(([[f64::NAN; 4]; 3], f64::NAN));
        }
        // The last segment ends at the top, where no interval starts.
        cubics.pop();
        Self {
            starts_km: starts_km.into_boxed_slice(),
            cubics: cubics.into_boxed_slice(),
        }
    }

    /// Whether the inputs at `at` lie within [`NODE_INPUT_TOLERANCE`] of the
    /// cubics, as the weighted sum of their misses ([`INPUT_WEIGHTS`]); false
    /// in a gap, where the interval has no cubic, and where an input is not
    /// finite.
    fn follow(&self, at: &LayerState) -> bool {
        let h = at.height_km;
        let k = self.starts_km.partition_point(|&start| start <= h);
        let Some((three, inverse)) = k.checked_sub(1).and_then(|j| self.cubics.get(j)) else {
            return false; // below the ground, at or above the top, or NaN
        };
        if three[0][0].is_nan() {
            return false;
        }
        let Some(want) = inputs(Some(*at)) else {
            return false;
        };
        let t = (h - self.starts_km[k - 1]) * inverse;
        weighted_miss(|c| horner(three[c], t), want) <= NODE_INPUT_TOLERANCE
    }
}

impl ProfileTables {
    /// Reads `profile` at the heights fixed by the profile alone: its listed
    /// breakpoints, the boundaries of eq. 15 up to its top, the edges of the
    /// standard rule (`Quadrature::STANDARD`) and the starting heights of the
    /// tables of γ.
    pub(super) fn new<P: VerticalProfile>(profile: &P) -> Self {
        let (ground_km, top_km) = (profile.surface_km(), profile.top_km());
        if !(ground_km >= 0.0 && ground_km < top_km && top_km <= MAX_TOP_KM) {
            // A ground outside the contract of `surface_km`, or a top above
            // `MAX_TOP_KM`, gives `None` at every entry point before any
            // reading is asked for: nothing to read, however far below 0 km
            // (or infinite) that ground is, or however high that top.
            return Self {
                listed_km: Box::default(),
                boundaries: Box::default(),
                edges: Box::default(),
                segments: Box::default(),
                inputs: InputCubics::new(&[]),
                trough_leasts: Box::default(),
                trough_fits: Box::default(),
                bend_fits: Box::default(),
            };
        }
        let listed_km = profile.breakpoints_km().into_boxed_slice();
        let boundaries: Box<[Option<LayerState>]> = (1..=MAX_BOUNDARIES)
            .map(|i| (i, ground_km + eq15_boundary_km(i)))
            // Not at or below the top for NaN as well.
            .take_while(|&(_, h)| h <= top_km)
            .map(|(_, h)| state_at(profile, h))
            .collect();
        // The edges of a column whose legs end at the top, the ground first,
        // as `Column::with_readings` builds them.
        let heights: Vec<(f64, bool)> = std::iter::once((ground_km, true))
            .chain(Quadrature::STANDARD.edges_km(profile, top_km))
            .collect();
        let mut edges: Vec<KeptEdge> = heights
            .iter()
            .enumerate()
            .map(|(i, &(h, breakpoint))| {
                let next_km = heights.get(i + 1).map_or(top_km, |&(next, _)| next);
                let listed = breakpoint && i > 0;
                KeptEdge {
                    height_km: h,
                    breakpoint,
                    listed,
                    next_km,
                    edge: Edge::new(profile, h, breakpoint, listed, next_km),
                }
            })
            .collect();
        // Each listed breakpoint as an edge on its own, whose regime reaches
        // up to the next one or the top (`Column::listed_edge`).
        let breaks_km: Vec<f64> = heights[1..]
            .iter()
            .filter_map(|&(h, breakpoint)| breakpoint.then_some(h))
            .collect();
        // The edges of the column, in increasing height, are the only ones
        // a breakpoint can find already built: those pushed below lie at
        // lower breakpoints.  Searching them by height keeps the loop from
        // growing as the square of the breakpoints, of which a table of
        // levels can list thousands.
        let column_edges = edges.len();
        for (j, &b_km) in breaks_km.iter().enumerate() {
            let next_km = breaks_km.get(j + 1).copied().unwrap_or(top_km);
            let from = edges[..column_edges].partition_point(|kept| kept.height_km < b_km);
            let known = edges[from..column_edges]
                .iter()
                .take_while(|kept| kept.height_km == b_km)
                .any(|kept| kept.listed && kept.next_km.to_bits() == next_km.to_bits());
            if !known {
                edges.push(KeptEdge {
                    height_km: b_km,
                    breakpoint: true,
                    listed: true,
                    next_km,
                    edge: Edge::new(profile, b_km, true, true, next_km),
                });
            }
        }
        edges.sort_by(|a, b| a.height_km.total_cmp(&b.height_km));
        let segments = starting_heights(profile, &boundaries, ground_km, top_km, &breaks_km);
        let inputs = InputCubics::new(&segments);
        let mut tables = Self {
            listed_km,
            boundaries,
            edges: edges.into_boxed_slice(),
            segments,
            inputs,
            trough_leasts: Box::default(),
            trough_fits: Box::default(),
            bend_fits: Box::default(),
        };
        // The troughs and the bends of the profile, and their fits, as a
        // column from the ground to the top finds and makes them.
        let recorder = Recorder {
            tables: &tables,
            kept: RefCell::default(),
        };
        if let Some(column) =
            Column::with_readings(profile, &recorder, Quadrature::STANDARD, ground_km, top_km)
        {
            column.fit_every_bend();
        }
        let Recorder { kept, .. } = recorder;
        let (trough_leasts, trough_fits, bend_fits) = kept.into_inner();
        tables.trough_leasts = trough_leasts.into_boxed_slice();
        tables.trough_fits = trough_fits.into_boxed_slice();
        tables.bend_fits = bend_fits.into_boxed_slice();
        tables
    }

    /// The state at the boundary h_i of eq. 15 for i = `i`, where the tables
    /// keep it (`None` for one they do not; `Some(None)` where the profile has
    /// no point there).
    fn kept_boundary(&self, i: u32) -> Option<Option<LayerState>> {
        let index = usize::try_from(i.checked_sub(1)?).ok()?;
        self.boundaries.get(index).copied()
    }

    /// The edge `Edge::new` builds from these arguments, where the tables
    /// built it from the same ones (`None` for one they did not).
    fn kept_edge(
        &self,
        height_km: f64,
        breakpoint: bool,
        listed: bool,
        next_km: f64,
    ) -> Option<Option<Edge>> {
        let from = self
            .edges
            .partition_point(|kept| kept.height_km < height_km);
        self.edges[from..]
            .iter()
            .take_while(|kept| kept.height_km == height_km)
            .find(|kept| {
                kept.height_km.to_bits() == height_km.to_bits()
                    && kept.breakpoint == breakpoint
                    && kept.listed == listed
                    && kept.next_km.to_bits() == next_km.to_bits()
            })
            .map(|kept| kept.edge)
    }

    /// Whether the profile's inputs to the line sums at the node `at` follow
    /// the cubics through the starting heights, so that a table of γ may
    /// serve it (see [`NODE_INPUT_TOLERANCE`]).
    fn follows(&self, at: &LayerState) -> bool {
        self.inputs.follow(at)
    }
}

/// The starting heights of the tables of γ, per segment between the listed
/// breakpoints `breaks_km` (increasing, strictly between the ground
/// `ground_km` and the top) of `profile`, whose states at the boundaries of
/// eq. 15, from the ground, are `boundaries`: each segment from [`SIDE_ULPS`]
/// above its lower breakpoint (or the ground) to as far below its upper one
/// (or the top), where the profile reads the side of each step
/// that the segment holds; evenly spaced by [`GRID_SPACING_KM`] at most, and
/// split where the profile's temperature, dry pressure or water-vapour
/// pressure strays from a cubic through the heights so far
/// ([`GRID_INPUT_TOLERANCE`]).
fn starting_heights<P: VerticalProfile>(
    profile: &P,
    boundaries: &[Option<LayerState>],
    ground_km: f64,
    top_km: f64,
    breaks_km: &[f64],
) -> Box<[Box<[GridHeight]>]> {
    // The boundaries of eq. 15 with their states, against which the cubics
    // are checked.
    let lattice: Vec<GridHeight> = boundaries
        .iter()
        .enumerate()
        .map(|(k, &state)| GridHeight {
            height_km: ground_km + eq15_boundary_km(k as u32 + 1),
            state,
        })
        .collect();
    let mut ends = vec![ground_km];
    ends.extend_from_slice(breaks_km);
    ends.push(top_km);
    let mut budget = MAX_GRID_HEIGHTS;
    ends.windows(2)
        .map(|pair| {
            let from_km = if pair[0] == ground_km {
                ground_km
            } else {
                nudged(pair[0], SIDE_ULPS)
            };
            let to_km = if pair[1] == top_km {
                top_km
            } else {
                nudged(pair[1], -SIDE_ULPS)
            };
            // Not below for NaN as well.
            if from_km.partial_cmp(&to_km) != Some(std::cmp::Ordering::Less) {
                return Box::default();
            }
            let heights = segment_heights(profile, &lattice, from_km, to_km, budget);
            budget = budget.saturating_sub(heights.len());
            heights.into_boxed_slice()
        })
        .collect()
}

/// The starting heights of one segment, from `from_km` to `to_km`, splitting
/// no interval once there are more than `budget` of them (see
/// `starting_heights`); `lattice` holds the boundaries of eq. 15.
fn segment_heights<P: VerticalProfile>(
    profile: &P,
    lattice: &[GridHeight],
    from_km: f64,
    to_km: f64,
    budget: usize,
) -> Vec<GridHeight> {
    // The boundaries strictly inside the segment.
    let lattice = &lattice[lattice.partition_point(|at| at.height_km <= from_km)
        ..lattice.partition_point(|at| at.height_km < to_km)];
    // Even spacing of at most GRID_SPACING_KM, a thousand steps or so at most
    // below the highest top the tables are built for (`MAX_TOP_KM`).
    let steps = ((to_km - from_km) / GRID_SPACING_KM).ceil().max(1.0) as usize;
    let mut heights: Vec<GridHeight> = (0..=steps)
        .map(|j| {
            let h = if j == steps {
                to_km
            } else {
                from_km + (to_km - from_km) * j as f64 / steps as f64
            };
            GridHeight::read(profile, h)
        })
        .collect();
    // The middle of each interval, once read.
    let mut middles: Vec<Option<GridHeight>> = vec![None; heights.len() - 1];
    loop {
        if heights.len() > budget {
            return heights;
        }
        let at_heights: Vec<Option<[f64; 3]>> = heights.iter().map(|at| inputs(at.state)).collect();
        let mut splits: Vec<(usize, GridHeight)> = Vec::new();
        for k in 0..heights.len() - 1 {
            let (lo, hi) = stencil(k, heights.len());
            let Some(values) = at_heights[lo..hi]
                .iter()
                .copied()
                .collect::<Option<Vec<_>>>()
            else {
                continue; // no cubic without every state
            };
            let xs: Vec<f64> = heights[lo..hi].iter().map(|at| at.height_km).collect();
            let (a_km, b_km) = (heights[k].height_km, heights[k + 1].height_km);
            let middle_km = a_km + 0.5 * (b_km - a_km);
            let inside = &lattice[lattice.partition_point(|at| at.height_km <= a_km)
                ..lattice.partition_point(|at| at.height_km < b_km)];
            let misses = |at: &GridHeight| {
                inputs(at.state).is_some_and(|want| {
                    let ys: [Vec<f64>; 3] =
                        std::array::from_fn(|c| values.iter().map(|v| v[c]).collect());
                    weighted_miss(|c| lagrange(&xs, &ys[c], at.height_km), want)
                        > GRID_INPUT_TOLERANCE
                })
            };
            if inside.iter().any(misses) {
                // At the boundary nearest the middle.
                let split = inside.iter().min_by(|p, q| {
                    (p.height_km - middle_km)
                        .abs()
                        .total_cmp(&(q.height_km - middle_km).abs())
                });
                if let Some(&split) = split {
                    splits.push((k, split));
                }
            } else if b_km - a_km > MIN_INTERVAL_KM {
                let middle =
                    *middles[k].get_or_insert_with(|| GridHeight::read(profile, middle_km));
                if misses(&middle) {
                    splits.push((k, middle));
                }
            }
        }
        if splits.is_empty() {
            return heights;
        }
        for (k, split) in splits.into_iter().rev() {
            heights.insert(k + 1, split);
            middles[k] = None;
            middles.insert(k + 1, None);
        }
    }
}

/// What a column makes of the profile alone while [`ProfileTables::new`]
/// builds one from the ground to the top: its readings come from the tables
/// built so far, and the troughs' least values and fits and the bends' fits
/// it computes are kept, with their arguments.
struct Recorder<'t> {
    tables: &'t ProfileTables,
    kept: RefCell<(Vec<KeptLeast>, Vec<KeptTroughFit>, Vec<KeptBendFit>)>,
}

impl Readings for &Recorder<'_> {
    fn listed_km<P: VerticalProfile>(self, profile: &P) -> Vec<f64> {
        self.tables.listed_km(profile)
    }

    fn boundary<P: VerticalProfile>(
        self,
        profile: &P,
        i: u32,
        height_km: f64,
    ) -> Option<LayerState> {
        self.tables.boundary(profile, i, height_km)
    }

    fn edge<P: VerticalProfile>(
        self,
        profile: &P,
        height_km: f64,
        breakpoint: bool,
        listed: bool,
        next_km: f64,
    ) -> Option<Edge> {
        self.tables
            .edge(profile, height_km, breakpoint, listed, next_km)
    }

    fn trough_least(
        self,
        key: [f64; 4],
        make: impl FnOnce() -> Option<(Anchor, f64)>,
    ) -> Option<(Anchor, f64)> {
        let made = make();
        self.kept.borrow_mut().0.push((key.map(f64::to_bits), made));
        made
    }

    fn trough_fit(
        self,
        key: [f64; 3],
        make: impl FnOnce() -> Option<TroughFit>,
    ) -> Option<TroughFit> {
        let made = make();
        self.kept.borrow_mut().1.push((key.map(f64::to_bits), made));
        made
    }

    fn bend_fit(self, centre_km: f64, make: impl FnOnce() -> Option<BendFit>) -> Option<BendFit> {
        let made = make();
        self.kept.borrow_mut().2.push((centre_km.to_bits(), made));
        made
    }
}

/// The column's readings from the tables, and from the profile at a height
/// they do not keep: the same values bit for bit, since the tables read them
/// from the profile with the same arguments.
impl Readings for &ProfileTables {
    fn listed_km<P: VerticalProfile>(self, _profile: &P) -> Vec<f64> {
        self.listed_km.to_vec()
    }

    fn boundary<P: VerticalProfile>(
        self,
        profile: &P,
        i: u32,
        height_km: f64,
    ) -> Option<LayerState> {
        match self.kept_boundary(i) {
            Some(kept) => kept,
            None => state_at(profile, height_km),
        }
    }

    fn edge<P: VerticalProfile>(
        self,
        profile: &P,
        height_km: f64,
        breakpoint: bool,
        listed: bool,
        next_km: f64,
    ) -> Option<Edge> {
        match self.kept_edge(height_km, breakpoint, listed, next_km) {
            Some(kept) => kept,
            None => Edge::new(profile, height_km, breakpoint, listed, next_km),
        }
    }

    fn trough_least(
        self,
        key: [f64; 4],
        make: impl FnOnce() -> Option<(Anchor, f64)>,
    ) -> Option<(Anchor, f64)> {
        let bits = key.map(f64::to_bits);
        match self.trough_leasts.iter().find(|(kept, _)| *kept == bits) {
            Some((_, kept)) => *kept,
            None => make(),
        }
    }

    fn trough_fit(
        self,
        key: [f64; 3],
        make: impl FnOnce() -> Option<TroughFit>,
    ) -> Option<TroughFit> {
        let bits = key.map(f64::to_bits);
        match self.trough_fits.iter().find(|(kept, _)| *kept == bits) {
            Some((_, kept)) => *kept,
            None => make(),
        }
    }

    fn bend_fit(self, centre_km: f64, make: impl FnOnce() -> Option<BendFit>) -> Option<BendFit> {
        let bits = centre_km.to_bits();
        match self.bend_fits.iter().find(|(kept, _)| *kept == bits) {
            Some((_, kept)) => *kept,
            None => make(),
        }
    }
}

/// The inputs of the line sums against which the starting heights and the
/// nodes are checked, in the natural logarithm: the temperature, the dry
/// pressure and the water-vapour pressure plus [`VAPOUR_FLOOR_HPA`]; `None`
/// where the state is missing or one of them is not finite.
fn inputs(state: Option<LayerState>) -> Option<[f64; 3]> {
    let state = state?;
    let values = [
        state.temperature_k.ln(),
        state.dry_pressure_hpa.ln(),
        (state.vapour_pressure_hpa + VAPOUR_FLOOR_HPA).ln(),
    ];
    values.iter().all(|v| v.is_finite()).then_some(values)
}

/// The weighted sum ([`INPUT_WEIGHTS`]) of the misses of the inputs `want`
/// by the values `cubic` gives for each of them (by index).
fn weighted_miss(cubic: impl Fn(usize) -> f64, want: [f64; 3]) -> f64 {
    (0..3)
        .map(|c| INPUT_WEIGHTS[c] * (cubic(c) - want[c]).abs())
        .sum()
}

/// The nodes (from, to) of the cubic of the interval `k`, between the `k`-th
/// and the next of `count` heights: the interval's two ends and the next
/// height on either side, or, for the first and the last interval, the
/// first four or the last four heights; all of them where there are fewer
/// than four.
fn stencil(k: usize, count: usize) -> (usize, usize) {
    if count <= 4 {
        return (0, count);
    }
    let from = if k == 0 {
        0
    } else if k + 2 >= count {
        count - 4
    } else {
        k - 1
    };
    (from, from + 4)
}

/// The polynomial through (`xs`, `ys`) at `x`, in Lagrange's form.
fn lagrange(xs: &[f64], ys: &[f64], x: f64) -> f64 {
    let mut sum = 0.0;
    for (i, (&x_i, &y_i)) in xs.iter().zip(ys).enumerate() {
        let mut weight = 1.0;
        for (j, &x_j) in xs.iter().enumerate() {
            if i != j {
                weight *= (x - x_j) / (x_i - x_j);
            }
        }
        sum += weight * y_i;
    }
    sum
}

/// The coefficients c₀…c₃ of the polynomial through (`xs`, `ys`) (two to
/// four points) as c₀ + c₁t + c₂t² + c₃t³ in t = (x − `from_km`) /
/// (`to_km` − `from_km`): Newton's divided differences in t, multiplied out.
fn cubic_in_t(xs: &[f64], ys: &[f64], from_km: f64, to_km: f64) -> [f64; 4] {
    let width = to_km - from_km;
    let ts: Vec<f64> = xs.iter().map(|&x| (x - from_km) / width).collect();
    let mut differences = ys.to_vec();
    for order in 1..ts.len() {
        for j in (order..ts.len()).rev() {
            differences[j] = (differences[j] - differences[j - 1]) / (ts[j] - ts[j - order]);
        }
    }
    // Σ d_j·Π_{m<j} (t − t_m), with the product's coefficients kept as it
    // grows.
    let mut coefficients = [0.0; 4];
    let mut product = [1.0, 0.0, 0.0, 0.0];
    for (j, &d) in differences.iter().enumerate() {
        for (c, p) in coefficients.iter_mut().zip(&product) {
            *c += d * p;
        }
        if j + 1 < ts.len() {
            // product ← product·(t − t_j)
            let mut next = [0.0; 4];
            for k in 0..4 {
                next[k] -= ts[j] * product[k];
                if k + 1 < 4 {
                    next[k + 1] += product[k];
                }
            }
            product = next;
        }
    }
    coefficients
}

/// c₀ + c₁t + c₂t² + c₃t³.
fn horner([c0, c1, c2, c3]: [f64; 4], t: f64) -> f64 {
    c0 + t * (c1 + t * (c2 + t * c3))
}

/// γ (dB/km) of one frequency along a profile, as `CachingLayeredAtmosphere`
/// takes it (see the module docs): a cubic in ln γ over each interval of a
/// grid of heights, and the line sums at the heights that no cubic covers.
#[derive(Debug)]
pub(super) struct GammaTable {
    /// The frequency (GHz).
    f_ghz: f64,
    /// Where each interval starts (km), by increasing height, and last where
    /// the last one ends: the top of the profile.
    starts_km: Box<[f64]>,
    /// For each interval, ln γ as a cubic in t, the share of the interval
    /// below the height (`horner`), and 1 / its width (per km); a NaN first
    /// coefficient for an interval that takes γ from the line sums: the gap
    /// of 8 units in the last place about each listed breakpoint, and an
    /// interval whose cubic missed [`TABLE_TOLERANCE`] or where γ was not
    /// positive and finite.
    cubics: Box<[[f64; 5]]>,
}

impl GammaTable {
    /// The table of `f_ghz` (1 to 1 000 GHz) along `profile`, whose tables are
    /// `tables`: γ from the line sums at the starting heights, then each
    /// interval split at its middle while its cubic misses the line sums there
    /// by more than [`TABLE_TOLERANCE`] (down to [`MIN_INTERVAL_KM`], and up to
    /// [`MAX_TABLE_INTERVALS`] in all).
    pub(super) fn new<P: VerticalProfile>(profile: &P, tables: &ProfileTables, f_ghz: f64) -> Self {
        let ln_gamma = |state: Option<LayerState>| -> f64 {
            // NaN where the profile has no point, or γ is not positive and
            // finite: such a value takes no part in a cubic.
            state.map_or(f64::NAN, |at| {
                let gamma = layer_gamma_db_per_km(f_ghz, &at);
                if gamma > 0.0 && gamma.is_finite() {
                    gamma.ln()
                } else {
                    f64::NAN
                }
            })
        };
        let mut starts_km = Vec::new();
        let mut cubics = Vec::new();
        let mut budget = MAX_TABLE_INTERVALS;
        for segment in &tables.segments {
            let Some(last) = segment.last() else {
                continue; // no room between two breakpoints: the gap covers it
            };
            let mut xs: Vec<f64> = segment.iter().map(|at| at.height_km).collect();
            let mut ys: Vec<f64> = segment.iter().map(|at| ln_gamma(at.state)).collect();
            // ln γ at the middle of each interval, once computed.
            let mut middles: Vec<Option<f64>> = vec![None; xs.len() - 1];
            let middle_of = |xs: &[f64], k: usize| xs[k] + 0.5 * (xs[k + 1] - xs[k]);
            // Whether the cubic of the interval `k` meets the line sums at its
            // middle, `middle`: `None` where it has no cubic.
            let meets = |xs: &[f64], ys: &[f64], k: usize, middle: f64| -> Option<bool> {
                let (lo, hi) = stencil(k, xs.len());
                if !(ys[lo..hi].iter().all(|y| y.is_finite()) && middle.is_finite()) {
                    return None;
                }
                let cubic = cubic_in_t(&xs[lo..hi], &ys[lo..hi], xs[k], xs[k + 1]);
                Some((horner(cubic, 0.5) - middle).abs() <= TABLE_TOLERANCE)
            };
            loop {
                let mut splits = Vec::new();
                for k in 0..xs.len() - 1 {
                    let middle = *middles[k]
                        .get_or_insert_with(|| ln_gamma(state_at(profile, middle_of(&xs, k))));
                    let wide = xs[k + 1] - xs[k] > MIN_INTERVAL_KM;
                    if meets(&xs, &ys, k, middle) == Some(false) && wide {
                        splits.push(k);
                    }
                }
                if splits.is_empty() || xs.len() + splits.len() > budget {
                    break;
                }
                for &k in splits.iter().rev() {
                    let middle_km = middle_of(&xs, k);
                    let middle = middles[k].take().unwrap_or(f64::NAN);
                    xs.insert(k + 1, middle_km);
                    ys.insert(k + 1, middle);
                    middles.insert(k + 1, None);
                }
            }
            budget = budget.saturating_sub(xs.len());
            for k in 0..xs.len() - 1 {
                let middle = middles[k].unwrap_or(f64::NAN);
                let (lo, hi) = stencil(k, xs.len());
                let cubic = if meets(&xs, &ys, k, middle) == Some(true) {
                    cubic_in_t(&xs[lo..hi], &ys[lo..hi], xs[k], xs[k + 1])
                } else {
                    [f64::NAN; 4]
                };
                let [c0, c1, c2, c3] = cubic;
                starts_km.push(xs[k]);
                cubics.push([c0, c1, c2, c3, 1.0 / (xs[k + 1] - xs[k])]);
            }
            // The gap up to the next segment, about a listed breakpoint: from
            // the line sums.
            starts_km.push(last.height_km);
            cubics.push([f64::NAN; 5]);
        }
        // The last segment ends at the top, where no interval starts.
        cubics.pop();
        Self {
            f_ghz,
            starts_km: starts_km.into_boxed_slice(),
            cubics: cubics.into_boxed_slice(),
        }
    }

    /// γ (dB/km) at the node `at` along the profile whose readings are
    /// `tables` (those the table was built from): from the cubic of the
    /// interval that holds its height where the node's inputs follow the
    /// cubics through the starting heights (`ProfileTables::follows`), and
    /// from the line sums, as `LayeredAtmosphere` evaluates them, where they
    /// do not and at a height no cubic covers (the top itself among them).
    pub(super) fn gamma_db_per_km(&self, tables: &ProfileTables, at: &LayerState) -> f64 {
        let h = at.height_km;
        let k = self.starts_km.partition_point(|&start| start <= h);
        if let Some(&[c0, c1, c2, c3, inverse]) = k.checked_sub(1).and_then(|j| self.cubics.get(j))
        {
            if !c0.is_nan() && tables.follows(at) {
                let t = (h - self.starts_km[k - 1]) * inverse;
                return horner([c0, c1, c2, c3], t).exp();
            }
        }
        layer_gamma_db_per_km(self.f_ghz, at)
    }
}

#[cfg(test)]
mod tests {
    use super::super::integral::FromProfile;
    use super::*;
    use crate::atmosphere::ProfilePoint;
    use crate::p835::{ReferenceAtmosphere, Season};

    /// The share of γ by which a table may miss the line sums, as the docs
    /// state it.
    const BOUND: f64 = 5e-7;

    /// The ITU-R P.835-7 seasonal profile at 45° in summer, whose water
    /// vapour ends at 15 km, where n·r and γ step down.
    fn summer_45() -> ReferenceAtmosphere {
        ReferenceAtmosphere::seasonal(45.0, Season::Summer).expect("a valid latitude")
    }

    /// Heights spread over `0..top` by the golden ratio, `count` of them.
    fn spread(count: u32, top_km: f64) -> impl Iterator<Item = f64> {
        (1..=count).map(move |j| (f64::from(j) * 0.618_033_988_749_894_9).fract() * top_km)
    }

    /// The relative gap between γ of `table`, along the profile whose
    /// readings are `tables`, at `height_km` and γ of the line sums there.
    fn gap<P: VerticalProfile>(
        profile: &P,
        tables: &ProfileTables,
        table: &GammaTable,
        height_km: f64,
    ) -> f64 {
        let at = state_at(profile, height_km).expect("inside the profile");
        let exact = layer_gamma_db_per_km(table.f_ghz, &at);
        table.gamma_db_per_km(tables, &at) / exact - 1.0
    }

    /// The tables hold, for each boundary of eq. 15 and each edge they keep,
    /// the value the profile gives there, bit for bit, and the list of
    /// breakpoints as the profile gives it; heights and edges they do not
    /// keep come from the profile.
    ///
    /// **Why:** the caching model's geometry is the exact model's bit for bit
    /// only because a column reads the same states either way.  Tables built
    /// with the boundaries off by one index, or read at a nudged height, would
    /// change the rises of n·r the column is built from, and with them every
    /// ray; and a lookup of the kept edges that ignored the next height would
    /// hand an edge built for one next height to a call with another (the
    /// check with a next height 5 m above the lowest breakpoint).
    #[test]
    fn the_tables_hold_what_the_profile_gives() {
        let profile = ReferenceAtmosphere::global();
        let tables = ProfileTables::new(&profile);
        assert_eq!(tables.listed_km.to_vec(), profile.breakpoints_km());
        assert_eq!(
            tables.boundaries.len(),
            922,
            "h_922 = 99.457 km is the last below 100 km"
        );
        for i in [1_u32, 2, 100, 461, 692, 922, 923, 5_000] {
            let h = eq15_boundary_km(i);
            let from_tables = (&tables).boundary(&profile, i, h);
            let from_profile = FromProfile.boundary(&profile, i, h);
            assert_eq!(from_tables, from_profile, "boundary {i}");
        }
        // Every kept edge, and one the tables do not keep.
        let mut checked = 0;
        for kept in &tables.edges {
            let (h, bp, listed, next) =
                (kept.height_km, kept.breakpoint, kept.listed, kept.next_km);
            let got = (&tables)
                .edge(&profile, h, bp, listed, next)
                .expect("an edge");
            let want = Edge::new(&profile, h, bp, listed, next).expect("an edge");
            assert_eq!(format!("{got:?}"), format!("{want:?}"), "edge at {h} km");
            checked += 1;
        }
        assert!(checked > 20, "{checked} edges kept");
        // The lowest listed breakpoint with a next height 5 m above it, closer
        // than any the tables keep it with: `Edge::new` reads that height, so
        // the edge differs from the kept ones at the same breakpoint.
        let b_km = tables.listed_km[0];
        let next_km = b_km + 0.005;
        assert!(tables.edges.iter().any(|kept| kept.height_km == b_km));
        assert!(tables.kept_edge(b_km, true, true, next_km).is_none());
        let unkept = (&tables)
            .edge(&profile, b_km, true, true, next_km)
            .expect("an edge");
        let want = Edge::new(&profile, b_km, true, true, next_km).expect("an edge");
        assert_eq!(format!("{unkept:?}"), format!("{want:?}"));
    }

    /// At the heights it was built from, the table gives the line sums to
    /// the rounding of ln and exp; between them it stays within the bound the
    /// docs state, at 60 GHz and 183.31 GHz in the global profile and the
    /// seasonal one at 45° in summer, and at the largest miss this crate found
    /// (571 GHz, 22° in summer, 46.73 km, 3.4 × 10⁻⁷); and a height within the
    /// gap about a listed breakpoint, or on one, takes the line sums exactly.
    ///
    /// **Why:** this is the table's accuracy at its source.  A cubic built
    /// across a listed breakpoint would carry the step of γ at the 15 km end
    /// of the water vapour into the heights beside it, some tens of percent at
    /// 183.31 GHz; a refinement that stopped short of its tolerance, or a
    /// cubic evaluated in the wrong interval (off by one in the search), would
    /// break the bound between the grid heights; and a gap that interpolated
    /// would give the own value of a breakpoint the γ of one side.
    #[test]
    fn the_table_follows_the_line_sums() {
        let summer = summer_45();
        let global = ReferenceAtmosphere::global();
        for f_ghz in [60.0, 183.31] {
            for (name, profile) in [("global", &global), ("summer 45°", &summer)] {
                let tables = ProfileTables::new(profile);
                let table = GammaTable::new(profile, &tables, f_ghz);
                let mut worst = 0.0_f64;
                for &start in &table.starts_km[..table.starts_km.len() - 1] {
                    let g = gap(profile, &tables, &table, start).abs();
                    assert!(
                        g < 1e-13,
                        "{name} {f_ghz} GHz: {g:e} at the grid height {start} km"
                    );
                }
                for h in spread(4_000, profile.top_km()) {
                    worst = worst.max(gap(profile, &tables, &table, h).abs());
                }
                assert!(worst < BOUND, "{name} {f_ghz} GHz: {worst:e}");
                assert!(
                    worst > 1e-10,
                    "{name} {f_ghz} GHz: a table, not the line sums"
                );
                for b in profile.breakpoints_km() {
                    for h in [b, nudged(b, -1), nudged(b, 1)] {
                        let at = state_at(profile, h).expect("inside");
                        assert_eq!(
                            table.gamma_db_per_km(&tables, &at).to_bits(),
                            layer_gamma_db_per_km(f_ghz, &at).to_bits(),
                            "{name} {f_ghz} GHz at {h} km"
                        );
                    }
                }
            }
        }
        // The largest miss this crate found: at 571 GHz in the profile at 22°
        // in summer, 46.73 km up, 3.4 × 10⁻⁷ (see `TABLE_TOLERANCE`).
        let s22 = ReferenceAtmosphere::seasonal(22.0, Season::Summer).expect("a valid latitude");
        let tables = ProfileTables::new(&s22);
        let table = GammaTable::new(&s22, &tables, 571.0);
        let largest = gap(&s22, &tables, &table, 46.73).abs();
        assert!(largest > 3e-7 && largest < BOUND, "{largest:e}");
        // Either side of the 15 km step at 45° in summer, 1 m away, where a
        // cubic across the step would be far off.
        let tables = ProfileTables::new(&summer);
        let table = GammaTable::new(&summer, &tables, 183.31);
        for h in [14.999, 15.001] {
            assert!(gap(&summer, &tables, &table, h).abs() < BOUND, "at {h} km");
        }
    }

    /// A layer of water vapour 20 m thick gets grid heights across it, and
    /// the table follows γ through it within the bound.
    ///
    /// **Why:** the requirement that the grid follow the profile.  A grid of
    /// even steps, refined at the middles of its intervals only, would start
    /// with 1 km intervals and could leave the layer between two middles; the
    /// starting heights are also checked at the boundaries of eq. 15, about
    /// 10 m apart there, which see it.
    #[test]
    fn the_grid_follows_a_thin_layer() {
        /// The global reference atmosphere with 2 g/m³ more water vapour
        /// below 1 km, falling off over a logistic step 20 m wide.
        struct Layer;
        impl VerticalProfile for Layer {
            fn at(&self, height_km: f64) -> Option<ProfilePoint> {
                let base = ReferenceAtmosphere::global().at(height_km)?;
                let x = (height_km - 1.0) / 0.02;
                Some(ProfilePoint {
                    water_vapour_density_g_m3: base.water_vapour_density_g_m3
                        + 2.0 / (1.0 + x.exp()),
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
        let tables = ProfileTables::new(&Layer);
        let across = tables.segments[0]
            .iter()
            .filter(|at| (at.height_km - 1.0).abs() < 0.1)
            .count();
        assert!(
            across >= 6,
            "{across} starting heights within 100 m of the layer"
        );
        let table = GammaTable::new(&Layer, &tables, 22.235);
        let worst = (0..=2_000)
            .map(|j| 0.9 + 0.2 * f64::from(j) / 2_000.0)
            .map(|h| gap(&Layer, &tables, &table, h).abs())
            .fold(0.0, f64::max);
        assert!(worst < BOUND, "{worst:e}");
    }

    /// Two layers that fall between the boundaries of eq. 15 get no starting
    /// height within 3 m: a notch of water vapour 1 m thick (80 % less at its
    /// centre) at 4.707 45 km, where the boundaries lie 47 m apart, and a
    /// humid layer 4 m thick (2 g/m³ more at its centre) at 3.012 3 km, where
    /// they lie 30 m apart.  A node at the centre of either fails the check of
    /// its inputs and takes γ from the line sums, bit for bit, while nodes
    /// 10 m and more away pass it and take γ from the table within the bound.
    ///
    /// **Why:** no grid of heights read at chosen points sees a layer that
    /// falls between them; only the check at the node itself does.  Without
    /// it, the table gives the notch the γ of the air around it, 3 to 5 times
    /// the line sums at the lines of 22.235, 183.31 and 325.15 GHz, and a path
    /// along the notch carries that into its attenuation.  A check that never
    /// refuses would give the table's γ at the centre; one that always
    /// refuses, or checks a node against the cubics of the next interval,
    /// would refuse the nodes 10 m away too.  The humid layer adds water
    /// vapour where the notch takes it away, so a check that looked only for
    /// less water vapour than the cubics give would let its centre through.
    #[test]
    fn a_node_in_a_layer_the_grid_misses_takes_the_line_sums() {
        /// The global reference atmosphere with a Gaussian layer of 1/e
        /// half-width `width_km` about `centre_km`: `share` of its water
        /// vapour less and `extra_g_m3` more at the centre.
        struct Thin {
            centre_km: f64,
            width_km: f64,
            share: f64,
            extra_g_m3: f64,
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
        let notch = Thin {
            centre_km: 4.707_45,
            width_km: 0.000_5,
            share: 0.8,
            extra_g_m3: 0.0,
        };
        let humid = Thin {
            centre_km: 3.012_3,
            width_km: 0.002,
            share: 0.0,
            extra_g_m3: 2.0,
        };
        for (name, layer) in [("notch", notch), ("humid layer", humid)] {
            let tables = ProfileTables::new(&layer);
            let nearest_m = tables
                .segments
                .iter()
                .flat_map(|segment| segment.iter())
                .map(|at| (at.height_km - layer.centre_km).abs() * 1_000.0)
                .fold(f64::INFINITY, f64::min);
            assert!(
                nearest_m > 3.0,
                "{name}: a starting height {nearest_m} m away"
            );
            for f_ghz in [22.235, 183.31, 325.15] {
                let table = GammaTable::new(&layer, &tables, f_ghz);
                let centre = state_at(&layer, layer.centre_km).expect("inside");
                assert!(!tables.follows(&centre), "{name}");
                assert_eq!(
                    table.gamma_db_per_km(&tables, &centre).to_bits(),
                    layer_gamma_db_per_km(f_ghz, &centre).to_bits(),
                    "{name} {f_ghz} GHz at the centre"
                );
                for away_m in [-50.0, -10.0, 10.0, 50.0] {
                    let h = layer.centre_km + away_m / 1_000.0;
                    let at = state_at(&layer, h).expect("inside");
                    assert!(tables.follows(&at), "{name} {away_m} m away");
                    let g = gap(&layer, &tables, &table, h).abs();
                    assert!(
                        g < BOUND && g > 0.0,
                        "{name} {f_ghz} GHz {away_m} m away: {g:e}"
                    );
                }
            }
        }
    }

    /// The ITU-R P.835-7 global profile from a ground at 1.5 km, with a
    /// trapping layer (10 g/m³ more water vapour below 2.015 km, over 5 m)
    /// and a layer of strong gradient (1 g/m³ more below 3 km, over 20 m)
    /// above it: no point below the ground, where a read panics.
    struct AboveGround;

    impl VerticalProfile for AboveGround {
        fn at(&self, height_km: f64) -> Option<ProfilePoint> {
            assert!(
                height_km >= 1.5 || height_km.is_nan(),
                "read below the ground, at {height_km} km"
            );
            let base = ReferenceAtmosphere::global().at(height_km)?;
            let step = |centre_km: f64, width_km: f64| {
                1.0 / (1.0 + ((height_km - centre_km) / width_km).exp())
            };
            Some(ProfilePoint {
                water_vapour_density_g_m3: base.water_vapour_density_g_m3
                    + 10.0 * step(2.015, 0.005)
                    + step(3.0, 0.02),
                ..base
            })
        }
        fn top_km(&self) -> f64 {
            100.0
        }
        fn surface_km(&self) -> f64 {
            1.5
        }
        fn breakpoints_km(&self) -> Vec<f64> {
            ReferenceAtmosphere::global().breakpoints_km()
        }
    }

    /// Over a ground at 1.5 km, the tables start where the profile does:
    /// the first kept edge and the first height of the grid of γ are the
    /// ground, the kept boundary i of eq. 15 is the profile's state at
    /// 1.5 km + h_i, bit for bit, the fits of the trough and the bend above
    /// the ground are kept, every node from the ground up passes the check of
    /// its inputs, and nothing is read below the ground, in building the
    /// tables or in tracing rays over them.
    ///
    /// **Why:** the caching model promises the exact model's geometry over any
    /// ground, and serves γ from its tables only where their nodes pass the
    /// check.  Tables that started the grid of γ, or the kept edges, at 0 km
    /// read the profile below the ground; boundaries of eq. 15 counted from
    /// 0 km leave most nodes failing the check, so that the cache costs what
    /// the exact model costs; and a column of fits run from 0 km keeps no fit
    /// for the layers above the ground.  Each of these leaves the results
    /// within the bound, so only the tables show it.
    #[test]
    fn the_tables_count_from_a_raised_ground() {
        let profile = AboveGround;
        let tables = ProfileTables::new(&profile);
        assert_eq!(tables.edges[0].height_km, 1.5);
        assert_eq!(tables.segments[0][0].height_km, 1.5);
        for i in [1_u32, 2, 3, 100, 461, 900] {
            let h = 1.5 + eq15_boundary_km(i);
            let want = state_at(&profile, h);
            assert_eq!(tables.kept_boundary(i), Some(want), "boundary {i}");
            assert_eq!((&tables).boundary(&profile, i, h), want, "boundary {i}");
        }
        assert!(!tables.trough_fits.is_empty() && !tables.bend_fits.is_empty());
        let listed = profile.breakpoints_km();
        for h in spread(2_000, 98.5).map(|y| 1.5 + y) {
            if listed.iter().any(|&b| (h - b).abs() < 1e-9) {
                continue;
            }
            let at = state_at(&profile, h).expect("inside");
            assert!(tables.follows(&at), "at {h} km");
        }
        let cached = crate::p676::CachingLayeredAtmosphere::new(AboveGround);
        let f = crate::units::Frequency::new::<crate::units::gigahertz>(22.235);
        assert!(cached.slant_path(f, 1_500.0, 3_000.0, 0.3).is_some());
        assert!(cached.between(f, 1_500.0, 2_100.0, 100e3).is_some());
        assert!(cached.slant_path(f, 2_035.0, 2_035.0, -0.005).is_some());
        assert!(cached.earth_space(f, 1_000.0, 0.5).is_some());
    }

    /// At 2 000 heights spread over each of the ITU-R P.835-7 global profile
    /// and four seasonal ones, every node passes the check of its inputs, so
    /// the tables serve these smooth profiles everywhere.
    ///
    /// **Why:** the check is meant to refuse only a layer the grid cannot
    /// see.  Its cubics follow a smooth profile closely enough only because
    /// the starting heights are also checked at the middles of their
    /// intervals, the only checks high up, where the boundaries of eq. 15 lie
    /// a kilometre apart; without them a tenth of the heights of the global
    /// profile fail it and take the line sums, which leaves every result
    /// within the bound but costs what the exact model costs.
    #[test]
    fn the_nodes_of_the_reference_profiles_pass_the_check() {
        let mut profiles = vec![ReferenceAtmosphere::global()];
        for (latitude, season) in [
            (0.0, Season::Summer),
            (22.0, Season::Summer),
            (45.0, Season::Winter),
            (60.0, Season::Summer),
        ] {
            profiles.push(ReferenceAtmosphere::seasonal(latitude, season).expect("valid"));
        }
        for profile in &profiles {
            let tables = ProfileTables::new(profile);
            let listed = profile.breakpoints_km();
            for h in spread(2_000, profile.top_km()) {
                // Not within the gap about a listed breakpoint.
                if listed.iter().any(|&b| (h - b).abs() < 1e-9) {
                    continue;
                }
                let at = state_at(profile, h).expect("inside");
                assert!(tables.follows(&at), "{profile:?} at {h} km");
            }
        }
    }

    /// The tables of γ of the ITU-R P.835-7 global profile and of four
    /// seasonal ones, at the line centres and in the windows from 1 to
    /// 1 000 GHz, have at most 600 intervals each, some 29 KB.
    ///
    /// **Why:** the docs state the size and the memory of a table, and what
    /// makes it small is the cubic: a table linear in ln γ between its
    /// heights would meet the same tolerance only with many times the
    /// intervals, and so would a tolerance or a narrowest interval that
    /// splits too far.  The accuracy tests cannot see either, since a larger
    /// table is only more accurate.
    #[test]
    fn the_tables_of_the_reference_profiles_stay_small() {
        let mut profiles = vec![ReferenceAtmosphere::global()];
        for (latitude, season) in [
            (0.0, Season::Summer),
            (22.0, Season::Summer),
            (45.0, Season::Winter),
            (60.0, Season::Summer),
        ] {
            profiles.push(ReferenceAtmosphere::seasonal(latitude, season).expect("valid"));
        }
        for profile in &profiles {
            let tables = ProfileTables::new(profile);
            for f_ghz in [1.0, 22.235, 60.0, 118.75, 183.31, 382.0, 1_000.0] {
                let table = GammaTable::new(profile, &tables, f_ghz);
                let intervals = table.cubics.len();
                assert!(intervals <= 600, "{profile:?} {f_ghz} GHz: {intervals}");
                assert_eq!(table.starts_km.len(), intervals + 1);
            }
        }
    }

    /// Where γ is not positive and finite, the table takes the line sums
    /// there, so a profile whose line sums fail gives what the exact model
    /// gives: NaN, which ends the path as `None`.
    ///
    /// **Why:** ln γ of a non-positive γ is NaN or −∞; a cubic through it
    /// would spread that to the heights beside it, or turn a NaN into a
    /// finite value, so the caching model would give a path where the exact
    /// one gives `None`.
    #[test]
    fn a_table_without_positive_gamma_takes_the_line_sums() {
        /// No pressure and no water vapour: the line sums are not finite.
        struct Vacuum;
        impl VerticalProfile for Vacuum {
            fn at(&self, height_km: f64) -> Option<ProfilePoint> {
                (0.0..=10.0).contains(&height_km).then_some(ProfilePoint {
                    temperature_k: 250.0,
                    pressure_hpa: 0.0,
                    water_vapour_density_g_m3: 0.0,
                })
            }
            fn top_km(&self) -> f64 {
                10.0
            }
        }
        let tables = ProfileTables::new(&Vacuum);
        let table = GammaTable::new(&Vacuum, &tables, 22.235);
        assert!(table.cubics.iter().all(|cubic| cubic[0].is_nan()));
        let at = state_at(&Vacuum, 3.0).expect("inside");
        let exact = layer_gamma_db_per_km(22.235, &at);
        assert!(!exact.is_finite() || exact <= 0.0, "{exact}");
        assert_eq!(
            table.gamma_db_per_km(&tables, &at).to_bits(),
            exact.to_bits(),
            "the line sums, bit for bit"
        );
    }

    /// `cubic_in_t` reproduces the polynomial through its points, of two to
    /// four of them, at points between and beyond them.
    ///
    /// **Why:** the expansion of Newton's form into powers of t is where a
    /// sign or an index slips; a wrong coefficient shows as a miss far above
    /// the rounding, while the refinement, which checks the cubic only at the
    /// middles, would split intervals endlessly or accept a wrong curve.
    #[test]
    fn the_cubic_in_t_is_the_interpolating_polynomial() {
        let xs = [1.0, 1.5, 2.25, 3.0];
        let f = |x: f64| 0.3 - 1.2 * x + 0.7 * x * x - 0.05 * x * x * x;
        for count in 2..=4 {
            let (xs, ys): (Vec<f64>, Vec<f64>) = xs[..count].iter().map(|&x| (x, f(x))).unzip();
            let cubic = cubic_in_t(&xs, &ys, 1.5, 2.25);
            for x in [0.8, 1.0, 1.5, 1.9, 2.25, 3.0, 3.3] {
                let t = (x - 1.5) / 0.75;
                let want = lagrange(&xs, &ys, x);
                assert!(
                    (horner(cubic, t) - want).abs() < 1e-12,
                    "{count} points at {x}"
                );
            }
        }
    }
}
