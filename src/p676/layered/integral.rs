//! ITU-R P.676-13 Annex 1 § 2.2.1: the integral of eq. 11, with the Bouguer
//! invariant of eq. 12, evaluated by quadrature, the numerical route that
//! § 2.2.1 names beside the layer sum of eq. 13.
//!
//! [`LayeredAtmosphere`](super::LayeredAtmosphere) takes this route at every
//! apparent elevation, in `slant_path` and `earth_space` and in its
//! two-endpoint form, for both legs of a ray that dips (§ 2.2.2) too; its
//! type docs give the reasons, the accuracy and the cost.  The pieces here:
//!
//! - `Quadrature`: a composite Gauss–Legendre rule on panels whose edges are
//!   fixed heights (the profile's ground plus multiples of `PANEL_KM`, and
//!   its [`breakpoints_km`](crate::atmosphere::VerticalProfile::breakpoints_km)),
//!   so that only the panel at each end of a leg moves with the ray, and a
//!   panel that shrinks to nothing adds nothing;
//! - `Anchor`: the profile at the height where a leg starts, with the rate at
//!   which n changes there, for heights too close to it to resolve;
//! - `Column`: one call's view of the profile from the lower endpoint, with
//!   the panel edges and the heights at which a ray is checked for a duct;
//! - the legs: the climb from the lower endpoint, and the two legs of
//!   § 2.2.2 from the grazing height, which `Column::search_grazing` finds from
//!   eq. 20, as a depth below the lower endpoint or, just below a listed
//!   breakpoint, as a depth below that breakpoint, or in a trough, above its
//!   least n·r;
//! - `Trough`: a local minimum of n·r between listed breakpoints, as in a
//!   trapping layer, with a fit of n·r about it and the change of variable
//!   that the legs take across its zone;
//! - `Bend`: a layer, thin against the panel that holds it, across which the
//!   slope of n·r falls to a least value and recovers, as in a layer of water
//!   vapour, with the heights about it at which the legs end their panels
//!   and a fit of n·r across it;
//! - for the two-endpoint form's search for the highest dipping ray, what the
//!   profile alone shows, a test that traces no ray: whether the central
//!   angle changes strictly with the elevation over the dipping rays above
//!   a given one, so that none of them can join the endpoints once that one
//!   does (`Column::dips_are_monotone`), and the rays worth trying besides
//!   even steps, with the spans the search leaves out, the step gaps and the
//!   jumps next to a step down (`Column::dip_marks`).
//!
//! # The integrals
//!
//! With r = R_E + h (R_E = 6 371 km, eq. 12), M(h) = n(h)·r and the
//! invariant of eq. 12, c = n_1·r_1·cos φ_1, let G(h) = M(h) − c, which is 0
//! where the ray runs level and positive above that.  Along a leg,
//! sin φ = √(G·(2c + G)) / (c + G) and cot φ = c / √(G·(2c + G)), so that
//!
//! - the attenuation of eq. 11 is ∫ γ / sin φ dh;
//! - the excess path length is ∫ (n − 1) / sin φ dh, the integral whose
//!   layer sum is eq. 23 (this form is this crate's);
//! - the central angle is ∫ cot φ / r dh (this crate's geometry, as for the
//!   layer sum);
//! - the bending is φ_1 − φ_end + ψ, the change of the ray's direction: φ_1
//!   and φ_end are the local elevations at the two ends and ψ the central
//!   angle.  Eq. 22b sums to the same identity over the layers.
//!
//! # Numerics
//!
//! 1/sin φ grows as (h − h_p)^(−1/2) near a height h_p where the ray runs
//! level.  Each panel is integrated in its own variable v, h = h_p + v²,
//! dh = 2v dv, which leaves a bounded, smooth integrand when h_p is the
//! turning point of the part of the profile the panel lies in.  With any
//! h_p at or below the panel the substitution leaves the integral as it is;
//! the choice decides only how well the rule converges:
//!
//! - a leg that starts level (the legs of § 2.2.2) takes h_p at its start,
//!   which for a ray that turns just below a listed breakpoint lies below
//!   the leg's anchor, on the breakpoint (see below);
//! - a leg that climbs from the lower endpoint at φ_1 > 0 takes the grazing
//!   depth of the ray at −φ_1 when the profile continues G down to it at or
//!   above the next breakpoint (or the ground), which the search looks for
//!   wherever G at that floor is at or below 0 or n·r may fall with height
//!   above it, and otherwise the depth at which G, continued below that
//!   breakpoint as a quadratic, falls to 0 (`Column::climb_depth_km`): the
//!   quadratic starts from G at the breakpoint as the part above meets it, G at
//!   the breakpoint's own value plus the step of n·r there, with the slope and
//!   curvature of the cubic through that value and G at three points just
//!   above.  The search for the grazing depth reads G of that part, carried
//!   down to the breakpoint, before the breakpoint's own value, which can
//!   belong to the part below or to neither part (`Column::search_grazing`), so
//!   that a turning point between the breakpoint and the check height just
//!   above it is found there and not below the breakpoint;
//! - a panel above an edge that is not a breakpoint keeps the h_p of the
//!   panel below; one above a breakpoint takes the same continuation of the
//!   part of the profile above that breakpoint (`Edge::continued_depth_km`),
//!   with a slope of n·r of at least [`LEAST_RISE`], save above a breakpoint
//!   where the profile only changes slope, whose own slope it takes;
//! - a panel over which G falls toward a listed breakpoint at its top, as
//!   below the least n·r of a trapping layer that lies on a breakpoint, is
//!   integrated the other way up, h = h_q − v², about the point h_q above
//!   the top where G, continued up from the part below, falls to 0
//!   (`Column::leg_through`);
//! - a leg that ends where n·r falls with height, so that G falls toward its
//!   end, integrates each panel about two points at once, its h_p below and
//!   the point h_q above the end where G, continued up from the end, falls
//!   to 0: u = L·sin²θ, with u the height above h_p and L = h_q − h_p, which
//!   leaves a smooth integrand at both ends of the panel; its panels also
//!   end at heights graded toward the end (`END_GRADING_KM`), and G within a
//!   millimetre of the end comes from a cubic through G at points a third
//!   of a millimetre apart.  Below the end, each listed breakpoint toward
//!   which G falls from below takes the same rule for the part of the
//!   profile below it; a listed breakpoint within `END_PANEL_MIN_KM` below
//!   the end hands the rule to that part, and the sliver above it is a panel
//!   of its own (`Column::leg_through`, `two_sided`);
//! - a leg that starts on a listed breakpoint (a climb from a lower endpoint
//!   there, or the leg back up of a dip too shallow to leave it) takes that
//!   continuation too, at 0° as well, where G at the breakpoint's own value
//!   is K (`Column::depth_above_breakpoint`); the leg down of such a dip
//!   lies in the reading below the breakpoint and starts level, at its own
//!   turning point.
//!
//! Near grazing, M and c agree to many digits, so G is built from small
//! pieces rather than taken as M − c: about an anchor at height h_a it is
//! (n(h) − n_a)·r + n_a·(h − h_a) + (M_a − c), where the first piece comes
//! from subtracting the ITU-R P.453-14 refractivities, the second from the
//! quadrature's own offset, and the last is M_a·sin²φ_a / (1 + cos φ_a).
//! Within `LINEAR_SPAN_KM` of the anchor, closer than `f64` heights resolve
//! that subtraction, n(h) − n_a is a parabola with the slope and curvature
//! of the anchor's side of the profile, which meets the subtraction where
//! the span ends.  Its curvature is that at the anchor, from a second
//! difference centred on it (`FIT_STEP_KM` either side) where the anchor's
//! part of the profile reaches that far both ways, from two steps to one
//! side only next to a breakpoint, the top or the ground, and, where the
//! part reaches that far on neither side (between the levels of a dense
//! table), from two steps of half its reach on the side where it reaches
//! farther.  An anchor's
//! parabolas stop at the listed breakpoints, across which the profile may
//! step or bend, and an anchor on a breakpoint has none, save one built from
//! a reading of one side of it (`Edge::reading`), which has that side's.
//!
//! Next to a listed breakpoint, `f64` heights lie a unit in the last place
//! apart, while the part of a leg between its turning point and a breakpoint
//! just above it adds a central angle that grows as the square root of their
//! distance.  So a dipping ray that turns less than the span of the near
//! forms below a listed breakpoint (1 mm, or less where the next breakpoint
//! down is nearer) is taken in the frame of the breakpoint
//! (`Column::search_grazing`): its depth under the breakpoint is solved from G
//! of the part below, carried up to it, and that part's parabola, however small
//! it is, and its legs start there and run up from an anchor on the breakpoint
//! that stands for the part below and carries the reading and the near forms of
//! the part above, with the step of n between the two readings, across it
//! (`Anchor::with_part_above`).  Where the grazing height of a dipping ray
//! lands on a listed breakpoint, the ray turns at it or above it, and where it
//! turns in the part of the profile above, its legs start from that part's
//! reading, with its slope and curvature (`Column::grazing_anchor`): wherever
//! the profile only changes formula there, and where it steps, when the ray's
//! invariant lies nearer n·r of that part, carried to the breakpoint, than n·r
//! of the part below.  Where the breakpoint's own value is the part above, or
//! the profile only changes formula there, the search for the grazing height
//! reads the lower endpoint's parabola at the heights that round onto the
//! breakpoint (`Anchor::reach_through`).
//!
//! Where n·r has a local minimum between listed breakpoints (a trough, as in
//! a trapping layer), the rays whose invariant lies close to the least value
//! pass it nearly level, and 1/sin φ peaks there over a height of about
//! √(G_m/a) (G_m, G at the least value; a, half the curvature of n·r there),
//! which no panel of the rule resolves.  The column finds the least value
//! once (`Trough`: above the lower endpoint when it is built, below it where
//! a ray's search for its grazing height meets it) and fits n·r about it; a
//! leg crosses the trough's zone in a variable t, the height above the least
//! value being s·sinh t (s = √(G_m/a)) for a ray that passes it, u_G·cosh t
//! for one that turns u_G above it, and u_0·e^t for one whose invariant is
//! that value (`TroughMap`), with G the ray's own value at the least n·r plus
//! n·r less that value from the fit.
//!
//! A layer thin against the panel that holds it can make the slope of n·r dip
//! to a least value while n·r itself still grows (a bend): G and 1/sin φ then
//! change by a large share within tens of metres for a ray that crosses the
//! layer at a small elevation, too fast for the rule on a panel of several
//! hundred metres to follow.  The column looks for such layers in windows of four successive
//! boundaries of eq. 15 (`Lattice`, `Shape`, `Column::bend_at`): from the
//! lower endpoint up to the end of the legs as it is built, below the lower
//! endpoint as the rays' searches for their grazing heights read the check
//! heights there, and on past either end of the path, and down past a dipping
//! ray's turning point, while the windows lie within a bend's reach
//! ([`REACH_SCALE_FRACTION`]).  A leg's panels end at heights graded about
//! each bend, u, 2u, 4u, … either side of it, u the spacing of the boundaries
//! there, up to the length of the fixed panel (`bend_splits_km`): only more
//! panel edges in the leg's own variable v.  Near the ends of a bend's reach
//! those heights move onto the fixed panel edges beyond them
//! (`Bend::weight_above`), and a leg takes each by where it has moved to, so
//! that a height comes into a leg or leaves it only where its panel has no
//! width, and which heights a leg takes, and where, follows from the profile
//! and the leg's own span alone.  A leg that starts
//! inside a bend takes G there from a fit of n·r across it (`BendFit`),
//! which does not carry the rounding of the refractivities into the nodes a
//! few millimetres above its turning point.
//!
//! A dipping ray's grazing height, an `f64`, misses the ray's invariant by up
//! to half a unit in the last place of the height times the slope of n·r.
//! Where G at a listed breakpoint above it, where the profile steps, comes
//! within [`BREAKPOINT_FRAME_G_KM`] of 0 as the grazing height reads it, the
//! legs read G there and on up in the lower endpoint's frame, from the ray's
//! own drop below n·r at the lower endpoint, and end at their end's own
//! height (`Column::leg_through`).
//!
//! A profile may step at a listed breakpoint: its value, and so n·r, jumps
//! there.  The heights at which a ray is checked for a duct therefore
//! include both sides of every listed breakpoint, `SIDE_ULPS` below and
//! above it, and the search for the grazing height refuses a bracket that
//! closes on such a jump rather than on a root of eq. 20.  An endpoint within
//! `SIDE_ULPS` of a breakpoint where the profile steps is moved onto it, and
//! the profile there is read on both sides of the jump, each reading carried
//! to the breakpoint (`Edge::side_state`, this crate's rule): the climbs from
//! the lower endpoint start from the reading above, the dips from the
//! reading below, and every ray ends on the reading below at an upper
//! endpoint.  The column then holds one anchor per reading at its lower
//! endpoint (`Column::with_readings`).
//!
//! None of the panels, their rule or the check heights depends on the ray:
//! they follow from the profile and the call's endpoints alone, and the
//! heights graded about the bends from the profile and each leg's own span,
//! whichever rays have met the bends.  So every result moves continuously
//! with the elevation and the endpoint heights, save where the profile steps,
//! and within the resolution of `f64` next to the listed breakpoints, which
//! [`LayeredAtmosphere`](super::LayeredAtmosphere) quantifies.

use std::cell::{OnceCell, RefCell};

use crate::atmosphere::VerticalProfile;

use super::{
    EARTH_RADIUS_KM, FIRST_LAYER_KM, LayerState, MAX_TOP_KM, PathTotals, StraightRun,
    continuous_layer_index, eq15_boundary_km, finite, sin_cos_deg, state_at,
    straight_central_angle,
};

/// Spacing (km) of the fixed panel edges, counted from the profile's ground
/// (0 km in the ITU-R P.835-7 profiles).  This crate's choice, by measurement
/// (see [`LayeredAtmosphere`](super::LayeredAtmosphere)): with the rule of
/// [`GAUSS_LEGENDRE_8`], the attenuation and the excess path length converge
/// to about 10⁻¹⁰ and the central angle to about 10⁻¹³ rad, and a path from
/// the ground to a 100 km top takes 224 line sums, against the 922 layers of
/// the printed grid.  Panels of 2 km with 6 nodes took 360 line sums for
/// about a third of that accuracy; panels of 8 km with 8 nodes took 184 but
/// left the central angle only to 6 × 10⁻¹³ rad.
const PANEL_KM: f64 = 6.0;

/// A fixed edge is left out when one of the profile's breakpoints lies
/// within this fraction of [`PANEL_KM`] (0.75 km) of it and also within half
/// its own height of it: the breakpoint then takes its place, and leaves no
/// sliver of a panel beside it.  The halved edges near the ground, whose
/// panels are short anyway, give way only to a breakpoint that close.
const EDGE_MERGE_FRACTION: f64 = 0.125;

/// How many units in the last place below and above a listed breakpoint the
/// integral reads the profile, to see the two sides of a step there.  A
/// profile may put the breakpoint itself on either side of its switch (the
/// ITU-R P.835-7 global profile does both, at 11.019 km and at 86 km), and the
/// height of a switch computed from a formula can be a unit or two off; this
/// crate checked that 4 units reach both sides at every breakpoint of the
/// ITU-R P.835-7 profiles.  An endpoint this close to a listed breakpoint
/// where the profile steps counts as on it (see [`Column::with_readings`]):
/// about 7 × 10⁻¹⁵ km at 10 km, so only a height that is the breakpoint up to
/// rounding.
pub(super) const SIDE_ULPS: i64 = 4;

/// How far beyond the drop K of the ray whose invariant is n·r of the part
/// of a profile above a breakpoint where it steps down, carried down to the
/// breakpoint, the search for the highest dipping ray tries the ray just
/// past the jump of ψ there (`Column::dip_marks`): this many units of
/// round-off, `f64::EPSILON` times the size of the terms of that drop (n·r
/// of the breakpoint's own value less n·r at the lower endpoint, the step
/// from the own value to the part above, and the drop itself).  The search
/// for the grazing height tells the two sides of the jump by the sum of
/// those terms (`Column::search_grazing`), and the ray reaches it through
/// its elevation; within the rounding of either, the ray could still level
/// off just above the breakpoint.  A millimetre above the 15 km step of the
/// ITU-R P.835-7 seasonal profile at 30° in summer, 4 units in the last
/// place of K (under 10⁻²¹ km) leaves the ray among those, while this margin,
/// about 3.6 × 10⁻¹⁸ km there, puts it past the jump and moves its far end
/// by less than a micrometre from that of the first ray past it (this
/// crate's measurement).  From farther above the step, where that rounding
/// is larger, the first rays past the jump reach farther than this trial ray
/// (by up to 37 mm from 1 km above), and the scan also tries the first of
/// them where this one falls short, and solves the pairs below both to the
/// resolution of `f64` (`highest_dip`).  The value is a
/// safety margin, this crate's choice: on the paths of this crate's tests,
/// any margin from 1 to 10⁷ units picks the same rays, and none, or one of
/// 10⁸ units, does not.
const JUMP_ROUNDING: f64 = 64.0;

/// Where G = n·r − c of a dipping ray lies within this (km) of 0 at a listed
/// breakpoint where the profile steps, above the ray's grazing height, its
/// legs read G at that breakpoint in the lower endpoint's frame, from the
/// ray's drop K there, as the search for the grazing height does, and not
/// from the grazing height itself.  That height is an `f64`, and n·r there
/// misses the ray's invariant by up to the slope of n·r times half a unit in
/// its last place, some 3 × 10⁻¹⁵ km at 47 km: the rays just past the jump of
/// ψ next to a step down, which pass the breakpoint that close to level, then
/// read G there at or below 0, and have no path, and the far end of those
/// with a path follows the rounding of their start, since the square root of
/// G at the breakpoint sets how far a ray reaches past it.  The lower
/// endpoint's frame reads G there to the rounding of K.  This crate's
/// choice, by measurement: where a ray changes frame at this G, the far end
/// moves by about 0.1 µm, and from 1 km above the 47 km steps down of the
/// ITU-R P.835-7 seasonal profiles at 45° and 52.5° in summer, the far end of
/// the rays past the jump follows a smooth curve to 0.5 µm, where a bound of
/// 10⁻¹² km left it 0.5 mm off.
const BREAKPOINT_FRAME_G_KM: f64 = 1e-5;

/// How many units of round-off the last ray that the search for the highest
/// dipping ray tries above a step up of n·r (`Column::step_up_drop_km`) keeps
/// clear of the point past which the search for the grazing height no
/// longer puts a ray of the part of the profile above the step on the
/// breakpoint: `f64::EPSILON` times the ray's depth below the lower endpoint,
/// or, where the breakpoint's own value lies above both parts, times the
/// size of the terms of its drop.  A safety margin, this crate's choice: in
/// its sweeps of some 390 000 ranges across the reach of those rays next to
/// the steps up of the ITU-R P.835-7 profiles, from lower endpoints 5 units
/// in the last place to 100 m above them, margins of 1, 4 and 64 units gave
/// the same rays as this one save at 3, 1 and 1 of those ranges, all next to
/// 10 km at 45° and 52.5° in winter (higher rays with 1 and 4 units, a lower
/// one with 64), and a margin of none gave 14 ranges a lower ray, above the
/// global profile's 20.063 and 32.162 km.
const STEP_UP_ROUNDING: f64 = 16.0;

/// The search for the highest dipping ray tries the rays that level off
/// between a step up of n·r below the lower endpoint and the check height
/// above it only where, by an estimate that reads the profile alone
/// (`Column::step_up_marks`), they can reach farther than the ray at the
/// check height, which it always tries, by more than this (km): 10⁻⁸ km,
/// 10 µm, a hundredth of the solver's 1 mm.  This crate's choice, for the
/// cost: each of those trial rays is a trace more wherever the scan passes
/// the step.  Where they are left out, a range that only they reach within
/// 1 mm lies in a band that narrow just beyond 1 mm past the reach of the ray
/// at the check height, and there the scan returns a lower ray, one that
/// dips through the step.  In this crate's sweeps over the steps up of the
/// ITU-R P.835-7 profiles, the rays left out reached at most 7 µm farther
/// than that ray.  Within [`LINEAR_SPAN_KM`] above the breakpoint of any
/// step up, the scan tries the deepest of them whatever the estimate (see
/// `Column::step_up_drop_km`).
const STEP_UP_REACH_KM: f64 = 1e-8;

/// A residual of eq. 20 at the grazing height larger than this many units of
/// round-off, `f64::EPSILON` times the size of the terms of its difference
/// form (the depth, the height and M − c, and n·r − r at the lower
/// endpoint), cannot come from rounding: the profile jumps there, so that no
/// height has n·r equal to the ray's invariant.  This crate's choice, from
/// its measurements: at some 300 000 roots of eq. 20 more than 1 mm from any
/// breakpoint, in the ITU-R P.835-7 profiles and in its duct test profiles,
/// the residual stayed below 2 units; the smallest step of n·r in the global
/// P.835-7 profile, 1.5 × 10⁻⁹ km at 71.802 km, is about 300 times this
/// bound there, and the smallest in the seasonal ones, 4.5 × 10⁻¹¹ km at
/// 80 km (at 52.5° in winter), about 10 times.
const ROOT_ROUNDING: f64 = 256.0;

/// A difference of n·r between a listed breakpoint's own value and the part
/// of the profile just above it, or just below it, no larger than this many
/// units of round-off, `f64::EPSILON` times (n − 1)·r at the breakpoint (the
/// size of the rounding of a difference of two refractivities there, times
/// r), is no step: the profile only changes formula there.  This crate's
/// choice.  Where the ITU-R P.835-7 profiles do not step, the difference
/// stays within about 10 units below 86 km: 10 at the global profile's
/// water-vapour switch near 23.3 km, and about 6 elsewhere (at 72 km in
/// the seasonal ones).  From 86 km up their pressure is
/// ITU-R P.835-7 Annex 1 eq. 5, the exponential of a polynomial whose terms
/// cancel, which rounds more: 46 units on the side above 86 km, and some
/// 300 at 91 km, where only the curvature of the temperature changes; the
/// rises count that as a step of 2 × 10⁻¹⁹ km, far too small to move a ray,
/// and an endpoint there keeps its height ([`STEP_SHARE`]).  The
/// smallest step of those profiles, 4.5 × 10⁻¹¹ km at 80 km (at 52.5° in
/// winter), is some 10¹⁰ units.
const STEP_ROUNDING: f64 = 64.0;

/// An endpoint counts as on a step (`Edge::steps`) only where n·r of the part
/// of the profile below the breakpoint or above it, carried to it, differs
/// from n·r of the breakpoint's own value by more than this share of
/// (n − 1)·r there, which leaves room for the rounding of a profile's own
/// formulas as well as for that of the subtraction ([`STEP_ROUNDING`]).  This
/// crate's choice, from its computation over every breakpoint of the ITU-R
/// P.835-7 profiles (the global one, and the seasonal ones at 0°, 15°, 30°,
/// 45°, 52.5°, 60° and 75° in both seasons): where they do not step, the
/// difference is at most 7 × 10⁻¹⁴ of (n − 1)·r (at 91 km), and every step
/// is more than 10⁻⁶ of it (the least, 1.2 × 10⁻⁶, at 47 km at 52.5° in
/// winter).  The same test decides how the search for the grazing height and
/// the search for the highest dipping ray treat the breakpoint (see
/// `Edge::steps`), so a change here moves those too.
const STEP_SHARE: f64 = 1e-12;

/// Closer to an anchor than this (km), 1 mm, the change of n is taken on a
/// parabola through the anchor and the profile 1 mm above it (or below it),
/// with the profile's curvature: `f64` resolves a height near 10 km only to
/// about 2 × 10⁻¹⁵ km, so a difference of the profile's own values would
/// step there, while the parabola stays smooth down to any depth.  At 1 mm
/// it meets the profile's own difference, so the two forms join without a
/// step.
const LINEAR_SPAN_KM: f64 = 1e-6;

/// The thinnest part of the profile (km), 10⁻¹⁰ km, between the end of a
/// leg that ends where n·r falls with height and the next listed breakpoint
/// (or zone, or the start of the leg) below it, over which the leg reads the
/// slope of G at its end (`Column::leg_through`).  The slope comes from G at
/// the end and at three points below it inside that part, a fifth of its
/// width apart where it is thinner than 5/3 mm, and G there carries the
/// rounding of the heights, up to some 2 × 10⁻¹⁴ km on a leg 100 km long:
/// over points 2 × 10⁻¹¹ km apart the slope stays within about 0.005 of its
/// value, far inside the least rise of n·r of the ITU-R P.835-7 profiles,
/// 0.66 (see [`LEAST_RISE`]), so that the rule never takes their rounding
/// for a fall.  Above a listed breakpoint closer than this below the end,
/// the rule reads the part of the profile below the breakpoint instead, and
/// the sliver above it is a panel of its own.  This crate's choice.
const END_PANEL_MIN_KM: f64 = 1e-10;

/// How far below 0 (per km) the slope of G going down at the end of a leg,
/// read from the profile alone (`Column::rises_at_end`), must lie for the
/// legs that end there to skip the rule for an end where n·r falls: far
/// above the rounding of that slope, some 10⁻⁸ per km over points a third of
/// a millimetre apart, and far below the least rise of n·r of the ITU-R
/// P.835-7 profiles, 0.66 (see [`LEAST_RISE`]).  This crate's choice.
const END_RISE_MARGIN: f64 = 1e-6;

/// How far below 0 (per km) the slope of G going down at the end of a leg,
/// as the leg reads it (`Column::leg_through`), may lie for the leg to take
/// the rule for an end where n·r falls in its limit as that slope falls to
/// 0: with no point above the end where G falls to 0, and its panel ends
/// graded from the scale of the curvature of G.  Twice [`END_RISE_MARGIN`],
/// so that every end that `Column::rises_at_end` does not skip takes it,
/// whatever the rounding of G the leg reads there; below that the least n·r
/// lies below the end, where the troughs next to the end take the leg
/// (`Column::add_troughs_at_the_end`).  The slope of G there is the curvature
/// of n·r times the height of the end above the least value, so this reaches
/// some 20 µm up from the least n·r of this crate's test profile with an
/// elevated duct, where the troughs take over at about half that.  This
/// crate's choice.
const END_LEVEL_MARGIN: f64 = 2.0 * END_RISE_MARGIN;

/// The least of the first heights (km) below the end of a leg that ends
/// where n·r falls with height, 1 mm, at which its panels end, with twice,
/// four times and so on that distance, down to the next listed breakpoint,
/// zone or start of the leg below the end (`Column::leg_through`); the first
/// is the rise of the rule, or the scale of the curvature of G where that is
/// less, where either exceeds this.  The panels about the point where G,
/// continued up from the end, falls to 0 leave a smooth integrand next to the
/// end, however nearly level the ray arrives; these heights let the rule
/// follow the shape of the profile across the layer as well, which changes
/// over metres where the fixed panels are hundreds of metres long.  This
/// crate's choice, by measurement: see
/// [`LayeredAtmosphere`](super::LayeredAtmosphere#profiles-with-a-duct).
const END_GRADING_KM: f64 = 1e-6;

/// The spacing (km), 2 m, of the points just above a breakpoint from which
/// G is continued below it.  Above the metre to which a profile may place a
/// breakpoint where only a slope changes, and short enough that the cubic
/// through G at the breakpoint and at them follows the slope and curvature
/// of the part of the profile above it.
const FIT_STEP_KM: f64 = 2e-3;

/// How many times the first panel above the ground is halved toward it:
/// the fixed edges include `PANEL_KM`/2, /4, …, /2⁵ (187.5 m).  A climb from
/// a station near the ground at a small elevation has its virtual turning
/// point just below the ground, and these shorter panels keep that point
/// far from each panel relative to its width.
const SURFACE_HALVINGS: i32 = 5;

/// The smallest rate of change of M = n·r with height that a continuation
/// of G below a breakpoint assumes.  Only a profile with a duct there has a
/// smaller one (in the ITU-R P.835-7 profiles it lies between 0.66 and 1,
/// this crate's computation); the virtual
/// turning point is then taken shallower than the slope would put it, which
/// keeps the change of variable exact and costs only accuracy.
///
/// The exception is a listed breakpoint where the profile only changes slope
/// and the part above still rises, however slowly, as at the levels of a
/// table through a layer of strong gradient: there the continuation takes
/// that part's own slope (`Edge::continued_depth_from`).  A ray that passes
/// such a breakpoint nearly level has G there of the size of the rounding
/// the floor would leave, and the floor would put its virtual turning point
/// too shallow: through the table of this crate's surface-duct test profile,
/// a ray that turns just below such a level would end 0.34 m off over
/// 60 km.
const LEAST_RISE: f64 = 0.25;

/// A ray whose grazing height would lie below the ground by no more than
/// this many units of round-off, `f64::EPSILON` times the size of the terms
/// of eq. 20, grazes the ground itself.  It catches the ray of the lowest
/// elevation, whose grazing height is the ground, when rounding puts it a
/// hair below.
const SURFACE_ROUNDING: f64 = 8.0;

/// The shortest span (km), 1 m, over which `dips_are_monotone` takes the
/// slope of n·r between two check heights.  Over a shorter span the rounding
/// of the two values of n·r, a few units in the last place of numbers near
/// R_E taken as a difference, could pass for a change of the slope; the check
/// heights next to a listed breakpoint lie 4 units in the last place apart.
const MIN_SECANT_KM: f64 = 1e-3;

/// How much (relative) `dips_are_monotone` lets g = n / (dM/dh) grow from one
/// span to the next below the lower endpoint and still count it as not
/// growing: the rounding of a slope over [`MIN_SECANT_KM`], which this crate
/// measured below 10⁻¹¹ with n = 1, where g is exactly 1.
const G_ROUNDING: f64 = 1e-9;

/// The share of g at the lower endpoint that the growth of g above it may
/// reach for `dips_are_monotone` to hold.  The bound it enforces needs any
/// share below 1; half leaves room for the sampling of g.
const G_GROWTH_SHARE: f64 = 0.5;

/// The most bisection steps a search for a turning point takes
/// (`bisect_depth`).  The bracket starts at most about 1 km wide, the
/// geometric mean halves the number of binary orders of magnitude between
/// its ends while they differ by more than a factor of 4, and some 52 plain
/// halvings then reach the resolution of `f64` relative to the depth: under
/// 70 steps for any depth once the first try, at K/4, gives the bracket a
/// lower end above 0.  Without one, plain halvings from 1 km reach
/// 10⁻¹²⁰ km within this cap.
const MAX_DEPTH_STEPS: u32 = 400;

/// The 8-point Gauss–Legendre rule on [−1, 1]: the positive nodes x and
/// their weights w, each used at ±x.  The digits are this crate's
/// computation, Newton's method on the Legendre polynomial P_8 in 60-digit
/// decimal arithmetic, rounded to the nearest `f64`;
/// `gauss_legendre_rules_integrate_polynomials_exactly` checks them.
pub(super) const GAUSS_LEGENDRE_8: [(f64, f64); 4] = [
    (0.960_289_856_497_536_3, 0.101_228_536_290_376_26),
    (0.796_666_477_413_626_7, 0.222_381_034_453_374_48),
    (0.525_532_409_916_329, 0.313_706_645_877_887_27),
    (0.183_434_642_495_649_8, 0.362_683_783_378_362),
];

/// The 16-point Gauss–Legendre rule, as [`GAUSS_LEGENDRE_8`]: the rule of
/// the references against which the tests measure how far the standard
/// rule has converged.
#[cfg(test)]
pub(super) const GAUSS_LEGENDRE_16: [(f64, f64); 8] = [
    (0.989_400_934_991_649_9, 0.027_152_459_411_754_096),
    (0.944_575_023_073_232_6, 0.062_253_523_938_647_894),
    (0.865_631_202_387_831_8, 0.095_158_511_682_492_79),
    (0.755_404_408_355_003, 0.124_628_971_255_533_88),
    (0.617_876_244_402_643_8, 0.149_595_988_816_576_74),
    (0.458_016_777_657_227_37, 0.169_156_519_395_002_54),
    (0.281_603_550_779_258_9, 0.182_603_415_044_923_58),
    (0.095_012_509_837_637_44, 0.189_450_610_455_068_5),
];

// ---------------------------------------------------------------------------
// The rule
// ---------------------------------------------------------------------------

/// A composite Gauss–Legendre rule: the panel spacing, the rule on each
/// panel, and whether the profile's breakpoints are panel edges.
#[derive(Debug, Clone, Copy)]
pub(super) struct Quadrature {
    /// Spacing (km) of the fixed panel edges, from the profile's ground,
    /// above which the first panel is halved [`SURFACE_HALVINGS`] times toward
    /// the ground.
    pub(super) panel_km: f64,
    /// Half of a symmetric rule on [−1, 1]: (x, w) for each node x > 0,
    /// used at ±x with the weight w.
    pub(super) half_rule: &'static [(f64, f64)],
    /// Whether the profile's breakpoints are panel edges.  Always on outside
    /// the tests that measure what they are worth.
    pub(super) breakpoints: bool,
}

impl Quadrature {
    /// The rule `LayeredAtmosphere` uses: panels of [`PANEL_KM`], the rule of
    /// [`GAUSS_LEGENDRE_8`], and the profile's breakpoints as edges.
    pub(super) const STANDARD: Self = Self {
        panel_km: PANEL_KM,
        half_rule: &GAUSS_LEGENDRE_8,
        breakpoints: true,
    };

    /// The panel edges of `profile`, by increasing height, strictly between its
    /// ground ([`surface_km`](VerticalProfile::surface_km)) and its top: the
    /// multiples of the panel spacing above the ground and its halvings toward
    /// the ground, less each one that lies within [`EDGE_MERGE_FRACTION`] of a
    /// panel of a breakpoint and also within half its own height above the
    /// ground of it, and the breakpoints, each with whether it is one.  The
    /// multiples stop at the first one at or above `up_to_km`, the height a
    /// call's legs end at, so that a column makes no more of them than its legs
    /// need (the search for bends asks for the rest, up to the top, at most
    /// once, `panel_around_km`); the breakpoints are all listed.  They depend
    /// on the profile and that height alone, never on a ray.  With the top at
    /// most `MAX_TOP_KM`, there are at most a few hundred of them.
    pub(super) fn edges_km<P: VerticalProfile>(
        &self,
        profile: &P,
        up_to_km: f64,
    ) -> Vec<(f64, bool)> {
        self.edges_from_listed(profile, FromProfile, up_to_km)
    }

    /// [`edges_km`](Self::edges_km), with the profile's breakpoints from
    /// `readings` (the same list, bit for bit, see [`Readings`]).
    fn edges_from_listed<P: VerticalProfile, R: Readings>(
        &self,
        profile: &P,
        readings: R,
        up_to_km: f64,
    ) -> Vec<(f64, bool)> {
        let (ground_km, top_km) = (profile.surface_km(), profile.top_km());
        let mut breaks: Vec<f64> = if self.breakpoints {
            readings.listed_km(profile)
        } else {
            Vec::new()
        };
        // False for NaN too.  A breakpoint within `SIDE_ULPS` units in the
        // last place above the ground, whose side below would lie below it,
        // counts as the ground itself.
        breaks.retain(|h| *h > ground_km && !within_side_ulps(*h, ground_km) && *h < top_km);
        self.edges_with_breaks(&breaks, ground_km, top_km, up_to_km)
    }

    /// The height (km) below which [`edges_km`](Self::edges_km) for
    /// `up_to_km` lists every edge a profile with the ground `ground_km` and
    /// the top `top_km` has: the first multiple of the panel spacing above
    /// the ground past `up_to_km`, or the top.
    fn edges_complete_below_km(&self, ground_km: f64, top_km: f64, up_to_km: f64) -> f64 {
        let last_multiple = ((up_to_km.min(top_km) - ground_km) / self.panel_km).floor() as u32 + 1;
        (ground_km + f64::from(last_multiple) * self.panel_km).min(top_km)
    }

    /// [`edges_km`](Self::edges_km) for a profile whose breakpoints strictly
    /// between its ground `ground_km` and its top `top_km`, as that keeps
    /// them, are `breaks`: the one rule for the fixed edges, which the column
    /// also reads the panel lengths from (`Column::fixed_panel_km`).
    fn edges_with_breaks(
        &self,
        breaks: &[f64],
        ground_km: f64,
        top_km: f64,
        up_to_km: f64,
    ) -> Vec<(f64, bool)> {
        let merge_km = EDGE_MERGE_FRACTION * self.panel_km;
        let halvings = (1..=SURFACE_HALVINGS).map(|k| ground_km + self.panel_km * 0.5_f64.powi(k));
        // The number of the first multiple at or above `up_to_km`, at most a
        // few hundred below the highest top the guards let through
        // (`MAX_TOP_KM`); a NaN gives 0.
        let last_multiple = ((up_to_km.min(top_km) - ground_km) / self.panel_km).floor() as u32 + 1;
        let mut edges: Vec<(f64, bool)> = (1..=last_multiple)
            .map(|k| ground_km + f64::from(k) * self.panel_km)
            .take_while(|&h| h < top_km)
            .chain(halvings.filter(|&h| h < top_km))
            .filter(|&h| {
                breaks
                    .iter()
                    .all(|b| (b - h).abs() > merge_km.min(0.5 * (h - ground_km)))
            })
            .map(|h| (h, false))
            .collect();
        edges.extend(breaks.iter().map(|&h| (h, true)));
        edges.sort_by(|a, b| a.0.total_cmp(&b.0).then(b.1.cmp(&a.1)));
        edges.dedup_by(|later, earlier| later.0 == earlier.0);
        edges
    }

    /// The width, in the variable t of a trough's change of variable (see
    /// [`Trough`]), of the panels about a trough: [`TROUGH_STEP`] for the
    /// standard rule, narrowed in proportion for a rule of shorter panels, and
    /// of more nodes, than the standard one.
    fn trough_step(&self) -> f64 {
        let nodes = GAUSS_LEGENDRE_8.len() as f64 / self.half_rule.len() as f64;
        TROUGH_STEP * (self.panel_km / PANEL_KM).min(1.0) * nodes.min(1.0)
    }
}

// ---------------------------------------------------------------------------
// Anchors
// ---------------------------------------------------------------------------

/// The profile at the height where a leg starts, as the differences of n and
/// M from it need it.
///
/// Near the anchor, n(h) − n_a is a parabola with the slope and curvature of
/// the part of the profile the anchor lies in, and farther away the difference
/// of the refractivities.  The parabola never reaches past one of the
/// profile's listed breakpoints: where one lies within [`LINEAR_SPAN_KM`] of
/// the anchor, the parabola stops at it, the points from which its slope and
/// curvature come move back to the anchor's side of it, and beyond it the
/// difference of the refractivities takes over, which carries a step of the
/// profile there.  Where the own value of a breakpoint below the lower
/// endpoint belongs to the part above, the anchor's own part (where the
/// profile steps with its own value in that part, and where it only changes
/// formula), the lower endpoint's parabola also takes in the breakpoint itself
/// ([`reach_through`](Self::reach_through)).  An anchor on a breakpoint has no
/// parabola, save one built from a reading of one side of it (at an endpoint
/// on a breakpoint where the profile steps, see [`Column::with_readings`], and
/// at a grazing height there, see `Column::grazing_anchor`), which has the
/// parabola of that side alone, and the anchor of the legs that turn just
/// below a breakpoint, which has the parabola of the part below and, across
/// the breakpoint, that of the part above
/// ([`with_part_above`](Self::with_part_above)).
#[derive(Debug, Clone, Copy)]
pub(super) struct Anchor {
    /// The state at the anchor, with its height.
    pub(super) state: LayerState,
    /// r = R_E + h (km).
    pub(super) radius_km: f64,
    /// M = n·r (km).
    pub(super) nr_km: f64,
    /// dn/dh (per km) over a span of [`LINEAR_SPAN_KM`] on the anchor's side
    /// of any breakpoint: the one above the anchor; within [`SIDE_ULPS`]
    /// above a breakpoint, the first one above it; and near a breakpoint
    /// above the anchor or near the top, the last one below them.
    pub(super) rate_up_per_km: f64,
    /// dn/dh (per km) over a span of [`LINEAR_SPAN_KM`] on the anchor's side
    /// of any breakpoint: the one below the anchor; within [`SIDE_ULPS`]
    /// below a breakpoint, the last one below it; and near a breakpoint
    /// below the anchor or near the ground, the first one above them.
    pub(super) rate_down_per_km: f64,
    /// The sum of the offsets (km) from the anchor of the two ends of the
    /// span that `rate_up_per_km` spans: [`LINEAR_SPAN_KM`] for the span just
    /// above the anchor.  The secant over a span of a parabola is its slope
    /// at the anchor plus the half curvature times this sum.
    centre_up_km: f64,
    /// The same for `rate_down_per_km`: −[`LINEAR_SPAN_KM`] for the span just
    /// below the anchor.
    centre_down_km: f64,
    /// Up to how far above the anchor (km) the parabola applies:
    /// [`LINEAR_SPAN_KM`], or less where a breakpoint is nearer.
    up_span_km: f64,
    /// The same below the anchor.
    down_span_km: f64,
    /// Half of d²n/dh² (per km²) above the anchor: the bow of n between the
    /// anchor and the end of the span, which the straight line leaves out.
    /// It is the curvature at the anchor itself, from a difference centred on
    /// it over [`FIT_STEP_KM`] on either side, wherever the anchor's part of
    /// the profile reaches that far both ways; next to a breakpoint, the top
    /// or the ground, from two steps of [`FIT_STEP_KM`] on the side where
    /// that part has room for them, which gives the curvature a step away.
    /// Through a layer only tens of metres thick the curvature changes over a
    /// few metres, and that one-sided value would put a ray that turns up to a
    /// few metres below a panel edge or an endpoint up to 0.51 mm off at the
    /// far end (a level link at 1 050 m through the test profile with 3 g/m³
    /// of water vapour at 1 km); with the centred value such rays were at
    /// most 3.1 µm off through the test layers and ducts (this crate's
    /// measurements against an evaluation of those profiles in 40-digit
    /// arithmetic).
    half_curvature_up: f64,
    /// The same below the anchor.
    half_curvature_down: f64,
    /// The listed breakpoint at which the parabola below the anchor stops,
    /// where it also takes in the breakpoint itself: a state whose height is
    /// this one is read on the parabola.  `None` elsewhere (see
    /// [`reach_through`](Self::reach_through)).
    through_km: Option<f64>,
    /// The side of a listed breakpoint the anchor stands for, whose state is
    /// the reading of that side (`Edge::reading`); `None` for an anchor off
    /// a breakpoint.
    side: Option<Side>,
    /// For an anchor that stands for the side below a listed breakpoint and
    /// carries its near forms across it (see
    /// [`with_part_above`](Self::with_part_above)), the near forms of the
    /// part of the profile above; `None` for every other anchor.
    across: Option<Across>,
}

/// The part of a profile above a listed breakpoint, as an anchor that stands
/// for the side below it reads it just above it: that part's reading of the
/// breakpoint, and its near forms, n of that part less n of the anchor at the
/// breakpoint (the step of n there) plus the parabola of that part.
#[derive(Debug, Clone, Copy)]
struct Across {
    /// The reading of the part above (`Edge::reading`), which a node of a
    /// leg above the breakpoint takes where its height rounds onto it.
    reading: LayerState,
    /// n of the reading of the part above less n of the anchor.
    n_step: f64,
    /// dn/dh (per km) of the part above, as its anchor takes it.
    rate_per_km: f64,
    /// The sum of the offsets (km) from the breakpoint of the ends of the
    /// span that `rate_per_km` spans.
    centre_km: f64,
    /// Half of d²n/dh² (per km²) of the part above.
    half_curvature: f64,
    /// Up to how far above the breakpoint (km) the parabola applies.
    span_km: f64,
}

/// `height_km` moved by `ulps` units in the last place, up for a positive
/// count and down for a negative one: for a finite height above 0 whose
/// neighbours of that many units are too.  (`f64::next_up` needs Rust 1.86.)
pub(super) fn nudged(height_km: f64, ulps: i64) -> f64 {
    f64::from_bits(height_km.to_bits().wrapping_add_signed(ulps))
}

#[cfg(test)]
thread_local! {
    /// Whether `Column::leg_through` leaves the rule for an end where n·r
    /// falls out on this thread, for the tests that show where it never
    /// applies.
    pub(super) static END_RULE_OFF: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// The depths (km) below the end of a part of a leg at which its panels end,
/// for a leg that ends where n·r falls with height (`Column::leg_through`):
/// the first the smaller of the rise `rise_km` and the scale of the
/// curvature `curvature_km`, [`END_GRADING_KM`] at least, then twice, four
/// times it and so on, while they lie less than `span_km` down.  Each moves
/// continuously with the rise and that scale, and one comes in or goes out
/// only at the floor of the part, where its panel has no width: a small
/// change of the ray moves the panel ends a little, and never adds or drops a
/// panel of finite width.
fn graded_depths_km(rise_km: f64, curvature_km: f64, span_km: f64) -> impl Iterator<Item = f64> {
    let first_km = END_GRADING_KM.max(rise_km.min(curvature_km));
    std::iter::successors(Some(first_km), |&below_km| Some(2.0 * below_km))
        .take_while(move |&below_km| below_km < span_km)
}

/// Whether two heights above 0 lie within [`SIDE_ULPS`] units in the last
/// place of each other.
fn within_side_ulps(a_km: f64, b_km: f64) -> bool {
    a_km.to_bits().abs_diff(b_km.to_bits()) <= SIDE_ULPS.unsigned_abs()
}

/// One side of a listed breakpoint: the part of the profile below it, or the
/// part above it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Side {
    /// The part of the profile below the breakpoint.
    Below,
    /// The part of the profile above the breakpoint.
    Above,
}

impl Anchor {
    /// The anchor at `height_km`, for a profile whose listed breakpoints are
    /// `breaks_km` (increasing, strictly between the profile's ground and
    /// its top); `None` where the profile has no point.
    pub(super) fn new<P: VerticalProfile>(
        profile: &P,
        height_km: f64,
        breaks_km: &[f64],
    ) -> Option<Self> {
        Self::with_state(profile, state_at(profile, height_km)?, breaks_km, None)
    }

    /// The anchor at `state`, as [`new`](Self::new) builds it from the
    /// profile's own state, or, with a `side`, for a state on a listed
    /// breakpoint that stands for that side of it (`Edge::reading`): its
    /// near forms then keep to that side, with the slope and curvature of the
    /// part of the profile there, and it has none on the other side.  `None`
    /// where the profile has no point.
    fn with_state<P: VerticalProfile>(
        profile: &P,
        state: LayerState,
        breaks_km: &[f64],
        side: Option<Side>,
    ) -> Option<Self> {
        let top_km = profile.top_km();
        let height_km = state.height_km;
        // The nearest breakpoints at or above and at or below the anchor,
        // and the heights the fits may read: the anchor's side of each,
        // `SIDE_ULPS` inside it, the top and the ground.  An anchor for one
        // side of a breakpoint has that breakpoint on its other side only.
        let above_from = match side {
            Some(Side::Above) => breaks_km.partition_point(|&b| b <= height_km),
            _ => breaks_km.partition_point(|&b| b < height_km),
        };
        let above = breaks_km.get(above_from);
        let below = match side {
            Some(Side::Below) => breaks_km.partition_point(|&b| b < height_km),
            _ => breaks_km.partition_point(|&b| b <= height_km),
        }
        .checked_sub(1);
        let below = below.map(|i| breaks_km[i]);
        let ground_km = profile.surface_km();
        let ceiling_km = above.map_or(top_km, |&b| nudged(b, -SIDE_ULPS).min(top_km));
        let floor_km = below.map_or(ground_km, |b| nudged(b, SIDE_ULPS).max(ground_km));
        let up_span_km = above.map_or(LINEAR_SPAN_KM, |&b| (b - height_km).min(LINEAR_SPAN_KM));
        let down_span_km = below.map_or(LINEAR_SPAN_KM, |b| (height_km - b).min(LINEAR_SPAN_KM));

        let refractivity = |h: f64| {
            if h == height_km {
                Some(state.refractivity)
            } else {
                state_at(profile, h).map(|s| s.refractivity)
            }
        };
        // The secant of n over a span, with the sum of its ends' offsets from
        // the anchor; 0 over a part of the profile too thin for any span.
        let secant = |from_km: f64, to_km: f64| -> Option<(f64, f64)> {
            let (from_km, to_km) = (from_km.max(floor_km), to_km.min(ceiling_km));
            if to_km <= from_km {
                return Some((0.0, 0.0));
            }
            let rate = (refractivity(to_km)? - refractivity(from_km)?) * 1e-6 / (to_km - from_km);
            Some((rate, (from_km - height_km) + (to_km - height_km)))
        };
        // Where the span on one side does not fit between the floor and the
        // ceiling, the secant runs over the span of the anchor's regime
        // nearest to the anchor: at the floor for an anchor below it (within
        // `SIDE_ULPS` above the breakpoint) or less than a span above it, at
        // the ceiling for one above it or less than a span below it.
        let (rate_up_per_km, centre_up_km) = if up_span_km <= 0.0 {
            (0.0, 0.0)
        } else if height_km >= floor_km && height_km + LINEAR_SPAN_KM <= ceiling_km {
            let (rate, _) = secant(height_km, height_km + LINEAR_SPAN_KM)?;
            (rate, LINEAR_SPAN_KM)
        } else if height_km < floor_km {
            secant(floor_km, floor_km + LINEAR_SPAN_KM)?
        } else {
            secant(ceiling_km - LINEAR_SPAN_KM, ceiling_km)?
        };
        let (rate_down_per_km, centre_down_km) = if down_span_km <= 0.0 {
            (0.0, 0.0)
        } else if height_km <= ceiling_km && height_km - LINEAR_SPAN_KM >= floor_km {
            let (rate, _) = secant(height_km - LINEAR_SPAN_KM, height_km)?;
            (rate, -LINEAR_SPAN_KM)
        } else if height_km > ceiling_km {
            secant(ceiling_km - LINEAR_SPAN_KM, ceiling_km)?
        } else {
            secant(floor_km, floor_km + LINEAR_SPAN_KM)?
        };
        // Half the second difference of n about the anchor: centred, over a
        // step on either side, where the anchor's part of the profile has
        // room for both, which gives the curvature at the anchor itself;
        // otherwise over two steps on the side where it has room for them
        // (the other side next to a breakpoint, the top or the ground); where
        // it has room for neither, as between the levels of a dense table,
        // over two steps of half the room on the side with more of it, if
        // that is at least `LINEAR_SPAN_KM`; 0 otherwise.
        let n = |at_km: f64| state_at(profile, at_km).map(|s| s.refractivity);
        let one_sided = |step: f64| -> Option<f64> {
            let (first, second) = (n(height_km + step)?, n(height_km + 2.0 * step)?);
            Some(0.5 * (second - 2.0 * first + state.refractivity) * 1e-6 / (step * step))
        };
        let centred = || -> Option<f64> {
            let (below, above) = (n(height_km - FIT_STEP_KM)?, n(height_km + FIT_STEP_KM)?);
            Some(
                0.5 * (above - 2.0 * state.refractivity + below) * 1e-6
                    / (FIT_STEP_KM * FIT_STEP_KM),
            )
        };
        let fits_centred =
            height_km + FIT_STEP_KM <= ceiling_km && height_km - FIT_STEP_KM >= floor_km;
        let fits_up = height_km + 2.0 * FIT_STEP_KM <= ceiling_km;
        let fits_down = height_km - 2.0 * FIT_STEP_KM >= floor_km;
        let (up, down) = (FIT_STEP_KM, -FIT_STEP_KM);
        let spans = up_span_km > 0.0 || down_span_km > 0.0;
        let (room_up_km, room_down_km) = (ceiling_km - height_km, height_km - floor_km);
        let at_anchor = if fits_centred && spans {
            Some(centred()?)
        } else if !(fits_up || fits_down) && spans && room_up_km.max(room_down_km) >= LINEAR_SPAN_KM
        {
            let step = 0.5 * room_up_km.max(room_down_km);
            Some(one_sided(if room_up_km >= room_down_km {
                step
            } else {
                -step
            })?)
        } else {
            None
        };
        let half_curvature_up = match (up_span_km > 0.0, at_anchor, fits_up, fits_down) {
            (true, Some(half), _, _) => half,
            (true, None, true, _) => one_sided(up)?,
            (true, None, false, true) => one_sided(down)?,
            _ => 0.0,
        };
        let half_curvature_down = match (down_span_km > 0.0, at_anchor, fits_down, fits_up) {
            (true, Some(half), _, _) => half,
            (true, None, true, _) => one_sided(down)?,
            (true, None, false, true) => one_sided(up)?,
            _ => 0.0,
        };
        let radius_km = EARTH_RADIUS_KM + height_km;
        Some(Self {
            state,
            radius_km,
            nr_km: state.refractive_index * radius_km,
            rate_up_per_km,
            rate_down_per_km,
            centre_up_km,
            centre_down_km,
            up_span_km,
            down_span_km,
            half_curvature_up,
            half_curvature_down,
            through_km: None,
            side,
            across: None,
        })
    }

    /// This anchor, which stands for the side below a listed breakpoint (it
    /// has no parabola above it), with the reading and the near forms of
    /// `above`, the anchor that stands for the side above, carried across the
    /// breakpoint: just above it, n(h) − n at this anchor is the step of n
    /// from this anchor's reading to that of `above`, plus the parabola of
    /// `above`, as far up as that one reaches.  The anchor of a leg that
    /// turns just below the breakpoint and runs up through it
    /// (`Column::search_grazing`): without these near forms, the leg would read
    /// the part above within its first millimetre by differences of the
    /// refractivities at `f64` heights, whose rounding, next to a turning
    /// point, would move its far end by up to 0.44 mm (from 5 units in the last
    /// place above the kink at 10 km in the ITU-R P.835-7 seasonal profile at
    /// 45° in summer, this crate's measurement).  At the breakpoint itself the
    /// anchor still reads the state it is given, the own value on the column's
    /// edge.
    fn with_part_above(self, above: &Self) -> Self {
        Self {
            across: Some(Across {
                reading: above.state,
                n_step: (above.state.refractivity - self.state.refractivity) * 1e-6,
                rate_per_km: above.rate_up_per_km,
                centre_km: above.centre_up_km,
                half_curvature: above.half_curvature_up,
                span_km: above.up_span_km,
            }),
            ..self
        }
    }

    /// For an anchor that carries its near forms across the listed
    /// breakpoint it stands on (see [`with_part_above`](Self::with_part_above)),
    /// the step of n·r (km) from its own reading to that of the part above;
    /// `None` for every other anchor.
    fn step_across_km(&self) -> Option<f64> {
        self.across.map(|a| a.n_step * self.radius_km)
    }

    /// The anchor's height (km).
    pub(super) fn height_km(&self) -> f64 {
        self.state.height_km
    }

    /// Lets the parabola below the anchor, which stops at the listed
    /// breakpoint `b_km`, take in the breakpoint itself, and so every depth
    /// whose height rounds onto it: for a breakpoint whose own value is the
    /// part of the profile above it, the anchor's own part, where the
    /// profile steps with its own value in that part and where it only
    /// changes formula (see `Column::with_readings`).
    ///
    /// The search for the grazing height (`Column::search_grazing`) then
    /// reads that part, with the anchor's slope and curvature, at the
    /// breakpoint and down to the half unit in the last place below it, and
    /// puts a root there on the breakpoint, as its ray is traced from it
    /// (`Column::grazing_anchor`); and G of the part below, carried up to the
    /// breakpoint, from which a root below it is solved in its frame
    /// (`Column::search_grazing`), meets G of the part above there without a
    /// gap where the profile does not step.  The difference of the
    /// refractivities there would round by some 10⁻¹⁶ km and move such a root
    /// by a fifth of a unit in the last place: from 7 units above 8.5 km in the
    /// ITU-R P.835-7 seasonal profile at 60° in winter, that moved the far end
    /// of a level link by 0.3 mm in 26 mm.  The climbs from a few units in the
    /// last place above a breakpoint where the profile only changes formula, at
    /// elevations up to 10⁻⁴°, whose virtual turning point the same reading
    /// sets, would then jitter from one lower endpoint to the next, a unit in
    /// the last place higher: the second differences of their far ends 2 km
    /// higher reach 0.28 mm that way, against 5 nm with the parabola (this
    /// crate's measurements).
    fn reach_through(&mut self, b_km: f64) {
        self.through_km = Some(b_km);
    }

    /// n(h) − n at the anchor for the point `offset_km` above it (below it
    /// when negative), whose state is `at`: the difference of the
    /// refractivities, or, within the span of the parabola, the parabola
    /// with the anchor's slope and curvature, which meets the difference at
    /// the end of the span.
    fn n_rise(&self, offset_km: f64, at: &LayerState) -> f64 {
        let y = offset_km;
        if y >= 0.0 && y < self.up_span_km {
            y * (self.rate_up_per_km + self.half_curvature_up * (y - self.centre_up_km))
        } else if y < 0.0 && (-y < self.down_span_km || self.through_km == Some(at.height_km)) {
            self.parabola_below(y)
        } else {
            match &self.across {
                Some(a) if y > 0.0 && y < a.span_km => {
                    a.n_step + y * (a.rate_per_km + a.half_curvature * (y - a.centre_km))
                }
                _ => (at.refractivity - self.state.refractivity) * 1e-6,
            }
        }
    }

    /// n(h) − n at the anchor on the parabola below it, for the point
    /// `offset_km` (at or below 0) below it: the near form of `n_rise` there,
    /// whatever the distance.
    fn parabola_below(&self, offset_km: f64) -> f64 {
        let y = offset_km;
        y * (self.rate_down_per_km + self.half_curvature_down * (y - self.centre_down_km))
    }

    /// M(h) − M at the anchor (km) on the parabola below it, for the point
    /// `offset_km` (at or below 0) below it, as [`m_rise`](Self::m_rise)
    /// gives it within the span of that parabola, and at the end of the span
    /// too.
    fn m_rise_below(&self, offset_km: f64) -> f64 {
        self.parabola_below(offset_km) * (self.radius_km + offset_km)
            + self.state.refractive_index * offset_km
    }

    /// [`m_rise`](Self::m_rise) from the difference of the refractivities
    /// at any distance, with no near forms.
    fn m_difference(&self, offset_km: f64, at: &LayerState) -> f64 {
        (at.refractivity - self.state.refractivity) * 1e-6 * (self.radius_km + offset_km)
            + self.state.refractive_index * offset_km
    }

    /// M(h) − M at the anchor (km) for the point `offset_km` above it, whose
    /// state is `at`: (n(h) − n_a)·(r_a + offset) + n_a·offset, with no
    /// difference of two numbers near R_E.
    pub(super) fn m_rise(&self, offset_km: f64, at: &LayerState) -> f64 {
        self.n_rise(offset_km, at) * (self.radius_km + offset_km)
            + self.state.refractive_index * offset_km
    }
}

// ---------------------------------------------------------------------------
// Legs
// ---------------------------------------------------------------------------

/// Where a leg starts and with what ray.
#[derive(Debug, Clone, Copy)]
pub(super) struct LegStart {
    /// The anchor at the start.
    pub(super) anchor: Anchor,
    /// M at the anchor minus the invariant c (km): 0 at a turning point,
    /// M_a·sin²φ / (1 + cos φ) for a ray that leaves at φ ≥ 0.
    pub(super) k_km: f64,
    /// The invariant c = n_a·r_a·cos φ of eq. 12 (km).
    pub(super) invariant_km: f64,
    /// Depth (km) below the start of the (virtual) turning point h_p of the
    /// substitution h = h_p + u²: 0 at a turning point.
    pub(super) depth_km: f64,
    /// The elevation (rad) at the start.
    pub(super) elevation_rad: f64,
    /// Where the leg starts (km), as an offset from the anchor: 0, save for
    /// a leg that turns just below a listed breakpoint and is traced from
    /// an anchor on the breakpoint that stands for the side below it
    /// (`Column::search_grazing`), where it is the ray's turning point,
    /// negative and less than a millimetre below the anchor.
    from_km: f64,
    /// For the legs of a dipping ray from its grazing height, as an `f64`
    /// height: the ray's drop K = M_1 − c from the lower endpoint, in whose
    /// frame the legs read G where it nears 0 at a listed breakpoint (see
    /// [`BREAKPOINT_FRAME_G_KM`]).
    frame_k_km: Option<f64>,
}

/// What a leg adds up to.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct LegTotals {
    /// ∫ γ / sin φ dh (dB), eq. 11.
    pub(super) attenuation_db: f64,
    /// ∫ (n − 1) / sin φ dh (km).
    pub(super) excess_path_length_km: f64,
    /// ∫ cot φ / r dh (rad).
    pub(super) central_angle_rad: f64,
    /// φ_start − φ_end + ψ (rad).
    pub(super) bending_rad: f64,
    /// G = n·r − c at the end of the leg (km), from its difference form.
    pub(super) end_g_km: f64,
}

impl LegTotals {
    /// A leg of no length from a start whose M − c is `k_km`.
    const fn empty(k_km: f64) -> Self {
        Self {
            attenuation_db: 0.0,
            excess_path_length_km: 0.0,
            central_angle_rad: 0.0,
            bending_rad: 0.0,
            end_g_km: k_km,
        }
    }

    fn path_totals(self) -> PathTotals {
        PathTotals {
            attenuation_db: self.attenuation_db,
            bending_rad: self.bending_rad,
            excess_path_length_km: self.excess_path_length_km,
            central_angle_rad: self.central_angle_rad,
        }
    }
}

/// Where a leg's panels end (see `Column::leg_through`).
#[derive(Debug, Clone, Copy)]
enum Stop<'a> {
    /// A panel edge of the column, with the checks for a duct there.
    Edge(&'a Edge),
    /// A panel end that is no edge of the column: a split below a trough's
    /// zone (`Trough::apron_km`), or a height graded about a bend (see
    /// [`Bend`]).
    Split,
    /// A panel end graded toward the end of a leg that ends where n·r falls
    /// with height (`Column::leg_through`), where the leg reads G.
    Graded,
    /// The floor of a trough's zone, whose panels run to the offset given.
    Zone(&'a TroughRay, f64),
}

/// The rule for a leg that ends where n·r falls with height
/// (`Column::leg_through`): where it stands, the cubic of G there, and the
/// rise and curvature it reads from that cubic.
#[derive(Debug, Clone, Copy)]
struct EndFrame {
    /// The offset (km above the leg's start) the rule stands at: the end of
    /// the leg, or the reading of the part below a listed breakpoint.
    y_f: f64,
    /// The offset of the top of the part of the leg the rule covers: the end,
    /// or the breakpoint.
    top_y: f64,
    /// The offset of its floor: the next listed breakpoint below, the ceiling
    /// of a zone, or the start of the leg.
    floor_y: f64,
    /// G there (km).
    g_f: f64,
    /// The forward differences of G downward from `y_f`, at steps of
    /// `near_km`.
    differences: [f64; 3],
    /// The spacing (km) of the cubic's points.
    near_km: f64,
    /// How far above `y_f` (km) G, continued up, falls to 0.
    rise_km: f64,
    /// The curvature of G (per km), as the rule counts it.
    curvature: f64,
}

/// No part of the rule for a leg that ends where n·r falls: the frame of the
/// sliver above a breakpoint just below the end, whose G the leg reads from
/// the profile.
const NO_FRAME: &EndFrame = &EndFrame {
    y_f: f64::NEG_INFINITY,
    top_y: f64::NEG_INFINITY,
    floor_y: f64::NEG_INFINITY,
    g_f: 0.0,
    differences: [0.0; 3],
    near_km: 0.0,
    rise_km: 0.0,
    curvature: 0.0,
};

impl EndFrame {
    /// G at the offset `y` from the cubic, within its span below `y_f`.
    fn cubic(&self, y: f64) -> Option<f64> {
        let below_km = self.y_f - y;
        (below_km >= 0.0 && below_km <= 3.0 * self.near_km).then(|| {
            let [d1, d2, d3] = self.differences;
            let u = below_km / self.near_km;
            self.g_f + u * (d1 + (u - 1.0) * (0.5 * d2 + (u - 2.0) * d3 / 6.0))
        })
    }
}

/// The sums a leg adds its panels to: ∫ γ / sin φ dh (dB), ∫ (n − 1) / sin φ
/// dh (km) and ∫ cot φ / r dh (rad).
#[derive(Debug, Default)]
struct Sums {
    attenuation: f64,
    excess: f64,
    psi: f64,
}

/// M_a − c (km) of a ray that leaves an anchor with M = `nr_km` at the
/// elevation whose sine and cosine are given: M_a·(1 − cos φ), written
/// M_a·sin²φ / (1 + cos φ), which keeps its digits near 0°.
pub(super) fn k_of(nr_km: f64, sin_phi: f64, cos_phi: f64) -> f64 {
    nr_km * sin_phi * sin_phi / (1.0 + cos_phi)
}

impl LegStart {
    /// The climb from `anchor` at the apparent elevation `elevation_deg`
    /// (0° to 90°), whose virtual turning point lies `depth_km` below it.
    pub(super) fn climb(anchor: Anchor, elevation_deg: f64, depth_km: f64) -> Self {
        let (sin_phi, cos_phi) = sin_cos_deg(elevation_deg);
        Self {
            anchor,
            k_km: k_of(anchor.nr_km, sin_phi, cos_phi),
            invariant_km: anchor.nr_km * cos_phi,
            depth_km,
            elevation_rad: elevation_deg.to_radians(),
            from_km: 0.0,
            frame_k_km: None,
        }
    }

    /// A leg that starts level at `anchor`, a turning point.
    pub(super) fn level(anchor: Anchor) -> Self {
        Self {
            anchor,
            k_km: 0.0,
            invariant_km: anchor.nr_km,
            depth_km: 0.0,
            elevation_rad: 0.0,
            from_km: 0.0,
            frame_k_km: None,
        }
    }

    /// A leg that starts level `below_km` below the listed breakpoint on
    /// which `anchor` stands for the part of the profile below it, carrying
    /// the part above across it (`Anchor::with_part_above`), for a ray whose
    /// G = M − c is `g_km` at that part's reading there (see
    /// `Column::grazing`).
    fn below_breakpoint(anchor: Anchor, g_km: f64, below_km: f64) -> Self {
        Self {
            anchor,
            k_km: g_km,
            invariant_km: anchor.nr_km - g_km,
            depth_km: 0.0,
            elevation_rad: 0.0,
            from_km: -below_km,
            frame_k_km: None,
        }
    }

    /// A leg that starts level `above_km` above the least n·r of a trough,
    /// whose anchor is `anchor`, for a ray whose G = n·r − c is `g_km` there
    /// (at or below 0): it turns in the part of the trough's zone above the
    /// least n·r (see [`Trough`]).
    fn in_trough(anchor: Anchor, g_km: f64, above_km: f64) -> Self {
        Self {
            anchor,
            k_km: g_km,
            invariant_km: anchor.nr_km - g_km,
            depth_km: 0.0,
            elevation_rad: 0.0,
            from_km: above_km,
            frame_k_km: None,
        }
    }
}

// ---------------------------------------------------------------------------
// One call's view of the profile
// ---------------------------------------------------------------------------

/// A fixed height the integral treats specially: a panel edge, or the
/// ground, with three points of the profile just above it, from which G can
/// be continued below the edge as the regime above it would carry on.
#[derive(Debug, Clone, Copy)]
pub(super) struct Edge {
    /// The state at the edge, with its height.
    state: LayerState,
    /// The spacing (km) of the points above the edge.
    step_km: f64,
    /// For a breakpoint (the ground counts as one: nothing lies below it),
    /// the states at one to three steps above the edge; `None` for an edge
    /// that is not one, across which the profile's regime carries on.
    above: Option<[LayerState; 3]>,
    /// For a breakpoint the profile lists, the states [`SIDE_ULPS`] below
    /// and above it: the two sides of a step there, whichever side the
    /// profile puts the breakpoint itself on.  `None` for the ground and
    /// for an edge that is not a breakpoint.
    sides: Option<[LayerState; 2]>,
    /// For a breakpoint the profile lists, how far (km) n·r of the part of
    /// the profile above it, carried down to it, lies above n·r of the
    /// edge's own value: the step of the profile there, as the side above
    /// meets it.  0 where the difference is within [`STEP_ROUNDING`] units
    /// of round-off, since the profile then only changes formula there; 0
    /// at the ground and at an edge that is not a breakpoint.
    rise_above_km: f64,
    /// The same for the part of the profile below a listed breakpoint,
    /// carried up to it: how far its n·r there lies above n·r of the edge's
    /// own value.  `rise_above_km − rise_below_km` is the step of n·r going
    /// up through the breakpoint.  0 where `rise_above_km` is.
    rise_below_km: f64,
}

impl Edge {
    /// The edge at `height_km`, whose regime reaches up to `next_km` (the
    /// next edge, or the top), with the points of a breakpoint at steps of
    /// [`FIT_STEP_KM`], or a fifth of the gap to `next_km` when that is
    /// less, and, for one the profile `listed`, its two sides and its step,
    /// the side below measured against a point [`FIT_STEP_KM`] (or a fifth of
    /// the edge's height) below it.  `None` where the profile has no point.
    pub(super) fn new<P: VerticalProfile>(
        profile: &P,
        height_km: f64,
        breakpoint: bool,
        listed: bool,
        next_km: f64,
    ) -> Option<Self> {
        let step_km = FIT_STEP_KM.min(0.2 * (next_km - height_km));
        let at = |k: f64| state_at(profile, height_km + k * step_km);
        let above = if breakpoint {
            Some([at(1.0)?, at(2.0)?, at(3.0)?])
        } else {
            None
        };
        let sides = if listed {
            let side = |ulps: i64| state_at(profile, nudged(height_km, ulps));
            Some([side(-SIDE_ULPS)?, side(SIDE_ULPS)?])
        } else {
            None
        };
        let state = state_at(profile, height_km)?;
        let rise_above_km = match (sides, above) {
            (Some([_, side]), Some([first, ..])) => side_rise_km(&state, &side, &first),
            _ => 0.0,
        };
        let rise_below_km = match sides {
            Some([side, _]) => {
                let above_ground_km = height_km - profile.surface_km();
                let first = state_at(profile, height_km - FIT_STEP_KM.min(0.2 * above_ground_km))?;
                side_rise_km(&state, &side, &first)
            }
            None => 0.0,
        };
        Some(Self {
            state,
            step_km,
            above,
            sides,
            rise_above_km,
            rise_below_km,
        })
    }

    /// The step (km) of n·r going up through a listed breakpoint, from the
    /// part of the profile below it to the part above it, each carried to
    /// the breakpoint; 0 within the rounding of either part, and at an edge
    /// the profile does not list.
    fn step_km(&self) -> f64 {
        self.rise_above_km - self.rise_below_km
    }

    /// Whether the profile steps at this listed breakpoint: whether n·r of the
    /// part below it or of the part above it, carried to it, differs from n·r
    /// of its own value by more than [`STEP_SHARE`] of (n − 1)·r there.  It
    /// decides where an endpoint is placed (`Column::with_readings`), which
    /// trial ray the search for the highest dipping ray takes past the jump
    /// next to a step down (`Column::dip_marks`), which trial ray it tries
    /// next to a step up (`Column::step_up_marks`), which state a ray that
    /// turns on the breakpoint or just below it starts from
    /// (`Column::grazing_anchor`, `Edge::reading`), whether the lower
    /// endpoint's parabola takes in a breakpoint below it
    /// (`Anchor::reach_through`), and, through
    /// [`own_value_above_part_above`](Self::own_value_above_part_above), how
    /// the search for the grazing height reads the breakpoint
    /// (`Column::search_grazing`).  Everything else takes the rises as they
    /// are.
    fn steps(&self) -> bool {
        let bound_km = STEP_SHARE
            * (self.state.refractive_index - 1.0).abs()
            * (EARTH_RADIUS_KM + self.height_km());
        self.rise_above_km.abs() > bound_km || self.rise_below_km.abs() > bound_km
    }

    /// Whether the profile steps at this listed breakpoint (`steps`) with
    /// n·r of the breakpoint's own value above that of the part of the
    /// profile above it, carried down to it (`rise_above_km` below 0): where
    /// the own value belongs to the part below, at a step down of n·r going
    /// up, or to neither part.  A descending ray can then level off in the
    /// part above within the units in the last place just above the
    /// breakpoint while n·r at the own value is still above its invariant
    /// (`Column::search_grazing`).  The test of `steps` leaves out a
    /// negative rise within the rounding of a profile's formulas, such as the
    /// −8 × 10⁻²⁰ km at 91 km in the ITU-R P.835-7 global profile, where the
    /// profile does not step.
    fn own_value_above_part_above(&self) -> bool {
        self.rise_above_km < 0.0 && self.steps()
    }

    /// Whether the profile steps at this listed breakpoint (`steps`) with
    /// the breakpoint's own value in the part of the profile above it
    /// (`rise_above_km` exactly 0), as at 86 km in the ITU-R P.835-7 global
    /// profile and at several round heights of the seasonal ones.
    fn own_value_is_part_above(&self) -> bool {
        self.rise_above_km == 0.0 && self.steps()
    }

    /// The state that stands for `side` of this listed breakpoint at its
    /// height: the refractivity of its own value moved by the rise of that
    /// side (`rise_below_km` or `rise_above_km`), so that n·r there is that
    /// of the part of the profile on that side, carried to the breakpoint;
    /// the temperature and the pressures of the side, [`SIDE_ULPS`] away.
    /// `None` for an edge the profile does not list.
    fn side_state(&self, side: Side) -> Option<LayerState> {
        let [below, above] = self.sides?;
        let (from, rise_km) = match side {
            Side::Below => (below, self.rise_below_km),
            Side::Above => (above, self.rise_above_km),
        };
        let refractivity =
            self.state.refractivity + rise_km * 1e6 / (EARTH_RADIUS_KM + self.height_km());
        Some(LayerState {
            height_km: self.height_km(),
            refractivity,
            // ITU-R P.453-14 eq. 1, as `state_at` evaluates it.
            refractive_index: 1.0 + refractivity * 1e-6,
            ..from
        })
    }

    /// The state that stands for `side` of this listed breakpoint where a
    /// ray turns next to it (`Column::grazing_anchor`,
    /// `Column::search_grazing`): the reading of that side (`side_state`) where
    /// the profile steps, and the breakpoint's own value where it only changes
    /// formula, since both parts meet it there.  The rises of a breakpoint that
    /// does not step, such as the 2 × 10⁻¹⁹ km of n·r between the two sides of
    /// 91 km in the ITU-R P.835-7 global profile, are rounding of the profile's
    /// formulas, and a reading moved by them would put a step of that size next
    /// to the turning point: from 1 µm above 91 km, the far end would jump by
    /// 0.1 mm next to the ray that levels off on the breakpoint (this crate's
    /// measurement).  `None` for an edge the profile does not list.
    fn reading(&self, side: Side) -> Option<LayerState> {
        if self.steps() {
            self.side_state(side)
        } else {
            self.sides.map(|_| self.state)
        }
    }

    /// The states at which a ray is checked for a duct at this edge: the
    /// edge's own and, for a listed breakpoint, its two sides.
    fn checked_states(&self) -> impl Iterator<Item = &LayerState> {
        std::iter::once(&self.state).chain(self.sides.iter().flatten())
    }

    /// Whether the edge is a breakpoint, or the ground.
    fn breakpoint(&self) -> bool {
        self.above.is_some()
    }

    /// The edge's height (km).
    fn height_km(&self) -> f64 {
        self.state.height_km
    }

    /// The depth (km) below a breakpoint at which G, continued below it from
    /// the regime above, falls to 0, for a ray whose G is `g(state)` at a
    /// state of the profile: the virtual turning point of that regime.
    ///
    /// G at the edge as the regime above meets it is G at the edge's own
    /// value plus the step of the profile there (`rise_above_km`): exact to
    /// the rounding of G itself, which keeps the turning point of a ray that
    /// runs nearly level at the breakpoint where the ray's own G puts it.
    /// The cubic through that value and G at the three points above the
    /// edge gives the slope s and the curvature q at the edge, and below the
    /// edge G continues as the quadratic of [`continued_depth_km`].  A step
    /// of the profile at the edge, such as the printed base pressures of
    /// ITU-R P.835-7 Annex 1 make, so stays out of the fit.  0 for an edge
    /// that is not a breakpoint.
    ///
    /// The slope is floored at [`LEAST_RISE`], save at a listed breakpoint
    /// where the profile only changes slope (`steps` false) and the part
    /// above rises more slowly than that: the continuation takes its own
    /// slope there.
    fn continued_depth_km(&self, g: impl Fn(&LayerState) -> f64) -> f64 {
        self.continued_depth_from(g(&self.state) + self.rise_above_km, g)
    }

    /// [`continued_depth_km`](Self::continued_depth_km) with G at the edge,
    /// as the regime above meets it, given as `g0_km`.
    fn continued_depth_from(&self, g0_km: f64, g: impl Fn(&LayerState) -> f64) -> f64 {
        let Some(above) = &self.above else {
            return 0.0;
        };
        let a = self.step_km;
        let g0 = g0_km;
        let [g1, g2, g3] = above.each_ref().map(g);
        // Forward differences from x = 0 through the points at 0, a, 2a and
        // 3a; the cubic's slope and curvature at 0.
        let (d1, d2, d3) = (g1 - g0, g2 - 2.0 * g1 + g0, g3 - 3.0 * g2 + 3.0 * g1 - g0);
        let slope = (d1 - 0.5 * d2 + d3 / 3.0) / a;
        let slow_kink = self.sides.is_some() && slope > 0.0 && slope < LEAST_RISE && !self.steps();
        let least_rise = if slow_kink { slope } else { LEAST_RISE };
        continued_depth_km(g0, slope, (d2 - d3) / (a * a), least_rise)
    }
}

/// How far (km) n·r of the part of a profile on one side of a listed
/// breakpoint, carried to it, lies above n·r of the breakpoint's own value
/// `at`, from `side`, the state [`SIDE_ULPS`] beyond it on that side, and
/// `first`, a point of that part a little farther away: n·r at the side less
/// the secant slope from there to `first` times the side's offset, since that
/// offset's share, a few units of round-off, would otherwise count as a step.
/// 0 within [`STEP_ROUNDING`] units of round-off.
fn side_rise_km(at: &LayerState, side: &LayerState, first: &LayerState) -> f64 {
    // n·r at a state less n·r at `at`, with no difference of two numbers
    // near R_E.
    let rise = |to: &LayerState| {
        (to.refractivity - at.refractivity) * 1e-6 * (EARTH_RADIUS_KM + to.height_km)
            + at.refractive_index * (to.height_km - at.height_km)
    };
    let (y_side, y_first) = (
        side.height_km - at.height_km,
        first.height_km - at.height_km,
    );
    let slope = (rise(first) - rise(side)) / (y_first - y_side);
    let step_km = rise(side) - slope * y_side;
    let rounding_km = STEP_ROUNDING
        * f64::EPSILON
        * (EARTH_RADIUS_KM + at.height_km)
        * (at.refractive_index - 1.0).abs();
    if step_km.abs() > rounding_km {
        step_km
    } else {
        0.0
    }
}

/// The depth (km) below a height at which G, `g_km` there, with slope s and
/// curvature q, continued downward as F(x) = G − s·x + ½·q·x², falls to 0.
/// The same distance, taken upward from the height, for a G that falls with
/// height at the rate s: the continuation of a panel whose G falls toward
/// its top (`Column::leg_through`).
///
/// A slope below `least_rise` ([`LEAST_RISE`], save where the caller knows
/// the slope to be the profile's own, see `Edge::continued_depth_from`) is
/// taken as that floor, with no curvature.  Past x_q = s / (2|q|), where the
/// slope of the quadratic has moved by half, the continuation is its tangent
/// at x_q, so that the depth grows without bound with G and stays a smooth
/// function of it.  0 for a G of 0 or less.
fn continued_depth_km(g_km: f64, slope: f64, curvature_per_km: f64, least_rise: f64) -> f64 {
    if !above_zero(g_km) {
        return 0.0;
    }
    let (s, q) = if slope >= least_rise && curvature_per_km.is_finite() {
        (slope, curvature_per_km)
    } else {
        (least_rise, 0.0)
    };
    if q == 0.0 {
        return g_km / s;
    }
    let x_q = s / (2.0 * q.abs());
    let at_x_q = g_km - s * x_q + 0.5 * q * x_q * x_q;
    if at_x_q <= 0.0 {
        // The smaller root of ½q·x² − s·x + G, in the form that keeps its
        // digits for a small G.
        2.0 * g_km / (s + (s * s - 2.0 * q * g_km).sqrt())
    } else {
        x_q + at_x_q / (s - q * x_q)
    }
}

// ---------------------------------------------------------------------------
// Troughs: the least n·r of a trapping layer
// ---------------------------------------------------------------------------

/// The polynomial degree of [`TroughModel`].
const TROUGH_DEGREE: usize = 16;

/// How far above its least value (km), 1 m, n·r reaches at the edge of the
/// span over which [`TroughModel`] stands for it: the span is
/// √(this / a) on either side of the least n·r, a half the second derivative
/// of n·r there (see [`Trough`]).  This crate's choice: the rays whose G at
/// the least value lies within this of 0 turn or pass within the span, where
/// the fit keeps G free of the rounding of the refractivities.
const TROUGH_MODEL_RISE_KM: f64 = 1e-3;

/// A check height counts as a local minimum of n·r only where n·r there lies
/// below that at both neighbouring check heights by more than this many
/// units of round-off, `f64::EPSILON` times (n − 1)·r there: the rounding of
/// the profile's own values.  A safety margin, this crate's choice.
const TROUGH_ROUNDING: f64 = 64.0;

/// [`TroughModel`] stands for n·r only where its last two coefficients are
/// no larger than this many units of round-off, `f64::EPSILON` times
/// (n − 1)·r at the least n·r; otherwise its span is halved.  This crate's
/// choice.
const TROUGH_TAIL: f64 = 64.0;

/// The width (in the variable t of `Trough`'s change of variable) of the
/// panels about a trough, of the standard rule.  This crate's choice, by
/// measurement: a quarter of it moves the far end of the rays through the
/// test profile with a layer of 2 g/m³ of water vapour at 1 km by less than
/// 10⁻³ mm.
const TROUGH_STEP: f64 = 1.0;

/// The number of intervals, N, into which the Chebyshev–Lobatto points of
/// [`TroughModel`]'s fit divide its span: N + 1 points, y = span·cos(πj/N).
/// An odd N leaves out the centre, the height of the least n·r that a
/// golden-section search found, where the rounding of the profile's value
/// tends to be low (the search picks the lowest reading it meets).  This
/// crate's choice: the fit of degree [`TROUGH_DEGREE`] to 64 points averages
/// that rounding down to about half of its spread at the least value.
const TROUGH_FIT_INTERVALS: usize = 63;

/// The number of terms of [`TroughModel`]'s series: its degree,
/// [`TROUGH_DEGREE`], and one.
const TROUGH_TERMS: usize = TROUGH_DEGREE + 1;

/// The number of points of [`TroughModel`]'s fit: [`TROUGH_FIT_INTERVALS`]
/// and one.
const TROUGH_POINTS: usize = TROUGH_FIT_INTERVALS + 1;

/// n·r − n·r at the least value near a trough, as a polynomial of the
/// height: its least-squares fit of degree [`TROUGH_DEGREE`] to the
/// differences of the profile's own values at the Chebyshev–Lobatto points
/// of ±`span_km` (see [`TROUGH_FIT_INTERVALS`]), fixed once per column.
/// Those differences round by some 10⁻¹⁵ km, which is a large share of
/// n·r − c for the rays that pass the least n·r nearly level; the polynomial
/// does not round with the height it is read at, and the fit averages the
/// rounding at its points.
type TroughModel = ChebyshevFit<TROUGH_TERMS, TROUGH_POINTS>;

/// A polynomial of the height about a centre, as a Chebyshev series of
/// `TERMS` terms in x = y / `span_km` (y the height above the centre), fitted
/// by least squares to values at the `POINTS` Chebyshev–Lobatto points of
/// ±`span_km`: the smooth stand-in for n·r next to a trough ([`TroughModel`])
/// and in a bend ([`BendModel`]).
#[derive(Debug, Clone, Copy)]
struct ChebyshevFit<const TERMS: usize, const POINTS: usize> {
    /// The half-width (km) of the span.
    span_km: f64,
    /// The Chebyshev coefficients (km) in x = y / `span_km`.
    coefficients: [f64; TERMS],
}

impl<const TERMS: usize, const POINTS: usize> ChebyshevFit<TERMS, POINTS> {
    /// The least-squares fit to `values` (km) at the points of
    /// [`points_km`](Self::points_km), in the discrete norm of those points
    /// with half weight at the two ends, in which the Chebyshev polynomials
    /// up to degree N = `POINTS` − 1 are orthogonal: each coefficient is the
    /// discrete Chebyshev transform of the values, the fit the interpolant
    /// through all of them cut off at degree `TERMS` − 1.
    fn new(span_km: f64, values: &[f64; POINTS]) -> Self {
        let n = POINTS - 1;
        let mut coefficients = [0.0; TERMS];
        for (j, &f) in values.iter().enumerate() {
            let weighted = if j == 0 || j == n { 0.5 * f } else { f };
            let x = Self::node(j);
            // T_k(x) by the three-term recurrence, stable for |x| ≤ 1.
            let (mut before, mut t) = (1.0, x);
            coefficients[0] += weighted;
            coefficients[1] += weighted * x;
            for coefficient in coefficients.iter_mut().skip(2) {
                (before, t) = (t, 2.0 * x * t - before);
                *coefficient += weighted * t;
            }
        }
        let scale = 2.0 / n as f64;
        for (k, coefficient) in coefficients.iter_mut().enumerate() {
            *coefficient *= if k == 0 { 0.5 * scale } else { scale };
        }
        Self {
            span_km,
            coefficients,
        }
    }

    /// The `j`-th point of the fit in x: cos(πj/N).
    fn node(j: usize) -> f64 {
        (std::f64::consts::PI * j as f64 / (POINTS - 1) as f64).cos()
    }

    /// The points (km) at which [`new`](Self::new) takes its values.
    fn points_km(span_km: f64) -> [f64; POINTS] {
        std::array::from_fn(|j| span_km * Self::node(j))
    }

    /// The sum of `coefficients` times the Chebyshev polynomials at x, by
    /// Clenshaw's recurrence.
    fn clenshaw(coefficients: &[f64], x: f64) -> f64 {
        let (mut b1, mut b2) = (0.0, 0.0);
        for &c in coefficients.iter().skip(1).rev() {
            (b1, b2) = (c + 2.0 * x * b1 - b2, b1);
        }
        coefficients[0] + x * b1 - b2
    }

    /// The coefficients of the derivative (in x) of the series `coefficients`.
    fn derivative(coefficients: &[f64; TERMS]) -> [f64; TERMS] {
        let n = TERMS - 1;
        let mut d = [0.0; TERMS];
        for k in (1..=n).rev() {
            let above = if k < n { d[k + 1] } else { 0.0 };
            d[k - 1] = above + 2.0 * k as f64 * coefficients[k];
        }
        d[0] *= 0.5;
        d
    }

    /// The value (km) at `y_km` from the centre.
    fn value(&self, y_km: f64) -> f64 {
        Self::clenshaw(&self.coefficients, y_km / self.span_km)
    }

    /// The coefficients (km per kmᵏ) of the polynomial's Taylor series about
    /// `y_km` from the centre, less its value there: the same polynomial, in
    /// powers of the height above `y_km`, whose terms keep their digits next
    /// to that height, where the series in x rounds by a unit of its largest
    /// term.
    fn taylor(&self, y_km: f64) -> [f64; TERMS] {
        let x = y_km / self.span_km;
        let mut coefficients = self.coefficients;
        let mut taylor = [0.0; TERMS];
        let mut scale = 1.0;
        for (k, term) in taylor.iter_mut().enumerate().skip(1) {
            coefficients = Self::derivative(&coefficients);
            scale *= k as f64 * self.span_km;
            *term = Self::clenshaw(&coefficients, x) / scale;
        }
        taylor
    }

    /// The polynomial `rise_km` above `from_km` (from the centre) less its
    /// value at `from_km`: Σ c_k·(T_k(x + δ) − T_k(x)), each difference from
    /// its own three-term recurrence, D_{k+1} = 2x·D_k + 2δ·T_k(x + δ) − D_{k−1}
    /// with D_0 = 0 and D_1 = δ, so that a rise of any size keeps its digits,
    /// where the difference of two values of the series would round by a unit
    /// of their size.
    fn rise(&self, from_km: f64, rise_km: f64) -> f64 {
        let x = from_km / self.span_km;
        let delta = rise_km / self.span_km;
        let x_to = x + delta;
        let (mut d_before, mut d) = (0.0, delta);
        let (mut t_before, mut t) = (1.0, x_to);
        let mut sum = self.coefficients[1] * d;
        for &c in self.coefficients.iter().skip(2) {
            let d_next = 2.0 * x * d + 2.0 * delta * t - d_before;
            let t_next = 2.0 * x_to * t - t_before;
            (d_before, d) = (d, d_next);
            (t_before, t) = (t, t_next);
            sum += c * d;
        }
        sum
    }

    /// Whether the series has converged to the rounding `tolerance_km`: its
    /// last two coefficients are no larger.
    fn converged(&self, tolerance_km: f64) -> bool {
        let n = TERMS - 1;
        self.coefficients[n].abs() + self.coefficients[n - 1].abs() <= tolerance_km
    }

    /// The least value of the polynomial next to the centre, by Newton's
    /// method on its derivative from the centre: the offset (km) and the
    /// value (km) there, and half the second derivative (per km).  `None`
    /// where the polynomial curves downward there or the iteration leaves the
    /// span.
    fn least(&self) -> Option<(f64, f64, f64)> {
        let d1 = Self::derivative(&self.coefficients);
        let d2 = Self::derivative(&d1);
        let mut x = 0.0_f64;
        for _ in 0..64 {
            let (slope, curvature) = (Self::clenshaw(&d1, x), Self::clenshaw(&d2, x));
            if !above_zero(curvature) {
                return None;
            }
            let next = x - slope / curvature;
            if !next.is_finite() || next.abs() > 1.0 {
                return None;
            }
            if next == x {
                break;
            }
            x = next;
        }
        let span = self.span_km;
        let half_curvature = 0.5 * Self::clenshaw(&d2, x) / (span * span);
        Some((
            x * span,
            Self::clenshaw(&self.coefficients, x),
            half_curvature,
        ))
    }
}

/// A local minimum of n·r strictly between two listed breakpoints, the top
/// of a trapping layer, as the legs of a call need it: the anchor there, the
/// polynomial that stands for n·r next to it, and the span of heights (its
/// zone) over which the legs take their change of variable about it.
///
/// With y the height above the least n·r at h_m and G = n·r − c, the rays
/// that pass the least n·r nearly level have G = G_m + D(y), D ≈ a·y², and
/// 1/√G peaks there over a width √(G_m/a), which no fixed panel resolves as
/// G_m tends to 0 (it is then as narrow as the rounding of G).  In the
/// variable t of y = s·sinh t, s = √(G_m/a), that peak is flat: G =
/// G_m·cosh²t for D = a·y².  A ray whose invariant lies above the least n·r
/// (G_m < 0) turns at y_G above it, where G = 0, and in the variable of y =
/// y_G·cosh t, G = a·y_G²·sinh²t near there: the turning point and the
/// mirror root below the least n·r, which lies as close, are both taken
/// out.  Each is an exact change of variable; the legs integrate every
/// panel between the floor and the ceiling of the zone in it, on panels of
/// t, and below the floor and above the ceiling as elsewhere.
#[derive(Debug, Clone)]
struct Trough {
    /// The anchor at the height of the least n·r found by a golden-section
    /// search, h_m: the centre of the model.
    anchor: Anchor,
    /// n·r at h_m less n·r at the lower endpoint (km), from the anchor the
    /// dipping rays read there, and from the one the climbs read, where the
    /// lower endpoint lies on a step.
    rise_km: f64,
    climb_rise_km: Option<f64>,
    /// n·r − n·r at h_m next to it.
    model: TroughModel,
    /// Where the model's least value lies (km above h_m), that value (km),
    /// and half its second derivative there, a (per km).
    least_y_km: f64,
    least_km: f64,
    half_curvature: f64,
    /// The model less its least value, as a polynomial in u, the height
    /// above that least value (`TroughModel::taylor`): what the legs read
    /// within half the model's span of it, where G is small.
    taylor: [f64; TROUGH_TERMS],
    /// The zone (km): from the local maximum of n·r below h_m, or the listed
    /// breakpoint or the ground below it, up to the local maximum above it,
    /// or the listed breakpoint, the top or the end of the legs above it.
    floor_km: f64,
    ceiling_km: f64,
    /// Heights (km) below the floor, by increasing height, at which the legs
    /// split their panels below the zone: an eighth of the height of the
    /// zone below h_m under the floor, then twice as far each, down to the
    /// panel edge below.  The profile's structure that makes the trough
    /// reaches below the floor, where n·r stops rising going down.  Empty
    /// where the floor is a listed breakpoint or the ground.
    apron_km: Vec<f64>,
    /// Heights (km) inside the zone, by increasing height, at which the legs
    /// also end their panels there: every eighth of the height of the zone
    /// below h_m, from the floor up to that height above h_m (short of the
    /// ceiling).  They resolve the profile's own structure there, which the
    /// change of variable about h_m does not, for a ray that passes the least
    /// n·r well clear of it.
    inner_km: Vec<f64>,
    /// For a trough below the lower endpoint, the index of the check height
    /// below it at which n·r is least: a ray takes it only where its search
    /// for the grazing height reached the check height below that one.
    /// `None` for one above the lower endpoint, which every ray takes.
    found_at: Option<usize>,
}

impl Trough {
    /// The height (km) of the least n·r, h_m.
    fn height_km(&self) -> f64 {
        self.anchor.height_km()
    }

    /// n·r less its least value (km) at `u_km` above the height of that
    /// least value, where the profile's state is `at`: the model's Taylor
    /// series within half its span, the model within its span, and the
    /// difference of the refractivities outside it.
    fn rise(&self, u_km: f64, at: &LayerState) -> f64 {
        let y_km = self.least_y_km + u_km;
        if u_km.abs() <= 0.5 * self.model.span_km {
            let mut sum = 0.0;
            for &term in self.taylor.iter().skip(1).rev() {
                sum = (sum + term) * u_km;
            }
            sum
        } else if y_km.abs() <= self.model.span_km {
            self.model.value(y_km) - self.least_km
        } else {
            (at.refractivity - self.anchor.state.refractivity)
                * 1e-6
                * (self.anchor.radius_km + y_km)
                + self.anchor.state.refractive_index * y_km
                - self.least_km
        }
    }

    /// n·r at u_G·cosh t above the least value less n·r at u_G = `turn_km`
    /// (km), from the Taylor series, whose terms each take u^k − u_G^k as
    /// u_G^k·((1 + p)^k − 1), p = cosh t − 1 = 2 sinh²(t/2): no two nearly
    /// equal numbers are subtracted as t tends to 0.
    fn rise_above_turn(&self, turn_km: f64, t: f64) -> f64 {
        let half = (0.5 * t).sinh();
        let p = 2.0 * half * half;
        let (mut q, mut power, mut sum) = (0.0, 1.0, 0.0);
        for &term in self.taylor.iter().skip(1) {
            q = q * (1.0 + p) + p;
            power *= turn_km;
            sum += term * power * q;
        }
        sum
    }

    /// G at h_m (km) of a ray whose drop below n·r at the lower endpoint is
    /// `k_km`, measured from the climbs' anchor with `climb`.
    fn g_at_centre(&self, k_km: f64, climb: bool) -> f64 {
        let rise = if climb {
            self.climb_rise_km.unwrap_or(self.rise_km)
        } else {
            self.rise_km
        };
        rise + k_km
    }

    /// G at the model's least value (km) of that ray.
    fn g_at_least(&self, k_km: f64, climb: bool) -> f64 {
        self.g_at_centre(k_km, climb) + self.least_km
    }
}

/// The model of a [`Trough`] about its least n·r (`Column::trough_fit`):
/// the model, where its least value lies and what it is, half its second
/// derivative there, and its Taylor series about that least value.
#[derive(Debug, Clone, Copy)]
pub(super) struct TroughFit {
    model: TroughModel,
    least_y_km: f64,
    least_km: f64,
    half_curvature: f64,
    taylor: [f64; TROUGH_TERMS],
}

/// A ray's change of variable about a trough (see [`Trough`]), with u the
/// height above the model's least value.
#[derive(Debug, Clone, Copy, PartialEq)]
enum TroughMap {
    /// u = s·sinh t: a ray that passes the least n·r, with G there G_m > 0.
    Pass { scale_km: f64 },
    /// u = u_G·cosh t: a ray that turns at u_G above the least n·r, where G
    /// is `g_turn_km`, 0 up to the rounding of the search for it.
    Turn { turn_km: f64, g_turn_km: f64 },
    /// u = u_a·eᵗ: a ray whose invariant is the least n·r itself, from
    /// u_a above it.
    Level { from_km: f64 },
}

impl TroughMap {
    /// u and du/dt at t.
    fn at(self, t: f64) -> (f64, f64) {
        match self {
            Self::Pass { scale_km } => (scale_km * t.sinh(), scale_km * t.cosh()),
            Self::Turn { turn_km, .. } => (turn_km * t.cosh(), turn_km * t.sinh()),
            Self::Level { from_km } => {
                let y = from_km * t.exp();
                (y, y)
            }
        }
    }

    /// The t at which u is `y_km` (at or above the turning point for a
    /// `Turn`, at or above 0 for a `Level`), in forms that keep their digits
    /// next to t = 0.
    fn t_of(self, y_km: f64) -> f64 {
        match self {
            Self::Pass { scale_km } => (y_km / scale_km).asinh(),
            Self::Turn { turn_km, .. } => {
                // acosh(1 + w) = asinh(√(w·(2 + w))), w = (y − y_G)/y_G.
                let w = ((y_km - turn_km) / turn_km).max(0.0);
                (w * (2.0 + w)).sqrt().asinh()
            }
            Self::Level { from_km } => (y_km / from_km).ln(),
        }
    }
}

/// A ray's view of one trough: the trough, its G at the least n·r, and its
/// change of variable there.
#[derive(Debug, Clone, Copy)]
struct TroughRay {
    /// The index of the trough among the column's.
    index: usize,
    /// G (km) at the model's least value, n·r there less the ray's
    /// invariant.
    g_least_km: f64,
    map: TroughMap,
}

// ---------------------------------------------------------------------------
// Bends: the least slope of n·r in a thin layer
// ---------------------------------------------------------------------------

/// A least slope of n·r between listed breakpoints counts as a bend (see
/// [`Bend`]) where the slope curves there on a scale √(|s|/κ) shorter than
/// this share of the fixed panel that holds it: s the slope of n·r across the
/// middle of a window of four boundaries of eq. 15, κ the second derivative
/// of that slope with height (see [`Shape`]).  Such a layer is too thin for
/// the rule on that panel.  This crate's choice.  By its computation over
/// every such window from the ground to the top of the ITU-R P.835-7
/// profiles (the global one, and the seasonal ones at every 0.5° of latitude
/// in both seasons), their slope has a least value between breakpoints only
/// in the seasonal profiles up to 34° of latitude in summer and 42° in
/// winter, over the lowest kilometre, and curves there on a scale at least
/// 3.3 times the fixed panel; through the layers and ducts of this crate's
/// test profiles it curves on at most 0.04 times the panel.
const BEND_SCALE_FRACTION: f64 = 0.5;

/// How far the heights graded about a bend reach (see [`Bend`]): a window of
/// four boundaries of eq. 15 lies within a bend's reach where the slope of
/// n·r across it changes on a scale shorter than this share of the fixed
/// panel that holds it, the lesser of √(|s|/|κ|) and |s|/|s′| (s′ the first
/// derivative of the slope with height, see [`Shape`]), and so does every
/// window between it and the bend.  The first scale grows without bound
/// where the slope has an inflection in a layer's flank, the second at the
/// least slope itself; the lesser of the two does neither.  This crate's
/// choice: three times [`BEND_SCALE_FRACTION`], so that the reach runs well
/// out into a flank (about nine times the width of the logistic layers of
/// the test profiles), and below the least scale in the ITU-R P.835-7
/// profiles, 2.17 times the panel (by the computation of
/// [`BEND_SCALE_FRACTION`]), so that none of their windows lies within a
/// reach and the search reads nothing past the heights the legs need.
const REACH_SCALE_FRACTION: f64 = 1.5;

/// The number of terms of [`BendModel`]'s series: its degree, 32, and one.
/// This crate's choice: over ±80 m about the least slope of the test profile
/// with 2 g/m³ of water vapour over 30 m at 1 km, and ±40 m about that with
/// 1 g/m³ over 20 m, its last terms fall to the rounding of n·r.
const BEND_TERMS: usize = 33;

/// The number of points of [`BendModel`]'s fit, an even number, so that the
/// Chebyshev–Lobatto points leave out the centre, as for [`TroughModel`].
const BEND_POINTS: usize = 128;

/// The half-width of [`BendModel`]'s span to begin with, in units of the
/// thickness of the layer of eqs. 14 and 15 at the bend: about as many
/// boundaries on either side, over which the slope of n·r in the layers of
/// this crate's test profiles recovers most of the way to that above and
/// below them.  This crate's choice.
const BEND_FIT_UNITS: f64 = 8.0;

/// [`BendModel`] stands for n·r only where its last two coefficients are no
/// larger than this many units of round-off, `f64::EPSILON` times (n − 1)·r
/// at the bend: about where the rounding of the profile's own values leaves
/// them; otherwise its span is halved.  This crate's choice.
const BEND_FIT_ROUNDING: f64 = 8.0;

/// n·r less n·r at the middle of a bend's least span, as a polynomial of the
/// height: its least-squares fit of degree 32 to the differences of the
/// profile's own values at the Chebyshev–Lobatto points of ±`span_km` about
/// that middle, fixed once per column (see [`BendFit`]).
type BendModel = ChebyshevFit<BEND_TERMS, BEND_POINTS>;

/// A smooth stand-in for n·r in a bend, from which a leg that starts inside
/// its span takes G at the heights the span covers.
///
/// Where the slope s of n·r is small, a ray that turns there is nearly level
/// over a long run, and the far end follows G at the heights a few
/// millimetres above its turning point, which the panels about a bend put
/// nodes at whenever the turning point lies a few metres below one of their
/// ends.  Taken as differences of the profile's own refractivities, G there
/// carries their rounding, a few 10⁻¹⁵ km, and moves the far end by up to
/// 13 µm between neighbouring `f64` elevations through the test profile
/// with 2 g/m³ of water vapour over 30 m at 1 km, where s falls to 0.11
/// (this crate's measurement); the polynomial does not round with the
/// height it is read at, and the fit averages the rounding at its points.
#[derive(Debug, Clone, Copy)]
pub(super) struct BendFit {
    /// The height (km) the fit is centred on.
    centre_km: f64,
    /// n·r less n·r at `centre_km` next to it.
    model: BendModel,
}

impl BendFit {
    /// Whether the fit stands for n·r at `height_km`.
    fn covers(&self, height_km: f64) -> bool {
        (height_km - self.centre_km).abs() <= self.model.span_km
    }
}

/// A boundary of eq. 15 as the search for bends reads it (see [`Lattice`]).
#[derive(Debug, Clone, Copy, Default)]
struct Point {
    /// The height (km).
    height_km: f64,
    /// n·r less n·r at the lower endpoint (km).
    rise_km: f64,
}

/// How the slope of n·r changes across a window of four boundaries of eq. 15
/// by increasing height, from the slopes of its three spans.
#[derive(Debug, Clone, Copy)]
struct Shape {
    /// Whether the slope across the middle span lies below that across the
    /// span under it and no higher than that across the span over it.
    least: bool,
    /// The middle (km) of the middle span.
    centre_km: f64,
    /// The slope of n·r across the middle span.
    slope: f64,
    /// √(|s|/|κ|) (km), the scale on which the slope curves: s the slope
    /// across the middle span, κ twice the second divided difference of the
    /// three slopes at the middles of their spans.
    curvature_km: f64,
    /// The lesser (km) of `curvature_km` and |s|/|s′|, s′ the change of the
    /// slope from the span under the middle one to the span over it, per
    /// kilometre between their middles: the scale on which the slope changes.
    change_km: f64,
}

impl Shape {
    /// The shape of the window `p`.
    fn of(p: &[Point; 4]) -> Self {
        let slope = |a: &Point, b: &Point| (b.rise_km - a.rise_km) / (b.height_km - a.height_km);
        let mid = |a: &Point, b: &Point| 0.5 * (a.height_km + b.height_km);
        let (s_a, s_b, s_c) = (
            slope(&p[0], &p[1]),
            slope(&p[1], &p[2]),
            slope(&p[2], &p[3]),
        );
        let (m_a, m_b, m_c) = (mid(&p[0], &p[1]), mid(&p[1], &p[2]), mid(&p[2], &p[3]));
        let kappa = 2.0 * ((s_c - s_b) / (m_c - m_b) - (s_b - s_a) / (m_b - m_a)) / (m_c - m_a);
        let change = (s_c - s_a) / (m_c - m_a);
        let curvature_km = (s_b.abs() / kappa.abs()).sqrt();
        Self {
            least: s_b < s_a && s_b <= s_c,
            centre_km: m_b,
            slope: s_b,
            curvature_km,
            // `min` takes the other where one is NaN.
            change_km: curvature_km.min(s_b.abs() / change.abs()),
        }
    }
}

/// The slopes of n·r across the last two spans between the boundaries of
/// eq. 15 fed in order, upward or downward, to tell cheaply where the slope
/// across the middle of a window is least (see [`Shape`]).
#[derive(Debug, Clone, Copy)]
struct LeastSlope {
    /// The slope across the span before the last, and across the last.
    slopes: [f64; 2],
}

impl Default for LeastSlope {
    fn default() -> Self {
        Self {
            slopes: [f64::NAN; 2],
        }
    }
}

impl LeastSlope {
    /// Takes the span from `from` to `to`, the next boundary: whether the
    /// window of the three spans that ends with it has its least slope in the
    /// middle, the slope across it below that across the span under it and no
    /// higher than that across the span over it, whichever way the boundaries
    /// were fed.  False while fewer than three spans are known.
    fn push(&mut self, from: Point, to: Point) -> bool {
        let slope = (to.rise_km - from.rise_km) / (to.height_km - from.height_km);
        let [first, middle] = self.slopes;
        self.slopes = [middle, slope];
        let (under, over) = if to.height_km > from.height_km {
            (first, slope)
        } else {
            (slope, first)
        };
        middle < under && middle <= over
    }
}

/// The boundaries of eq. 15 from the lower endpoint up to `end_km` as
/// `Column::with_readings` streams them past, with the windows of four among
/// them whose slope is least in the middle.
#[derive(Debug, Default)]
struct BoundaryStream {
    /// How many have passed.
    count: u32,
    /// Those that have passed, in order.
    points: Vec<Point>,
    /// The slopes across the last spans.
    slopes: LeastSlope,
    /// Each window whose slope is least in the middle, by the number of its
    /// lowest boundary counted from the first.
    least: Vec<u32>,
}

impl BoundaryStream {
    /// Takes the next boundary up.
    fn push(&mut self, point: Point) {
        if let Some(&last) = self.points.last() {
            if self.slopes.push(last, point) {
                self.least.push(self.count - 3);
            }
        }
        self.points.push(point);
        self.count += 1;
    }

    /// The windows whose slope is least in the middle, by the index of their
    /// lowest boundary, for the lowest at index `base`.
    fn least_windows(&self, base: u32) -> Vec<u32> {
        self.least.iter().map(|&k| base + k).collect()
    }
}

/// A bend of n·r: a least slope of n·r between listed breakpoints in a layer
/// thin against the fixed panel that holds it (see [`BEND_SCALE_FRACTION`]),
/// as in a layer of water vapour tens of metres thick across which n·r still
/// grows with height but more and more slowly, or on the flank of a trapping
/// layer.
///
/// For a ray that crosses such a layer at a small elevation, G = n·r − c and
/// 1/sin φ change by a large share within a few tens of metres, too fast for
/// the rule on a panel of several hundred metres to follow (on the fixed
/// panels alone, this crate measured the far end of such rays up to 10 m
/// off on a level link at 1 050 m through the test profile with 1 g/m³ of
/// water vapour over 20 m at 1 km, up to 98 m from 950 m to 1 200 m, and up
/// to 0.72 km on a level link at 2 km through the one with 2 g/m³ over
/// 30 m).  So the legs end their panels at heights graded about it: u, 2u,
/// 4u, … above and below the middle of its least span, u the thickness of the
/// layer of eqs. 14 and 15 there (about the spacing of the boundaries), while
/// that is shorter than the fixed panel that holds it.  The panels next to the
/// bend are then as thin as the boundaries resolve it, and each panel farther
/// out about as long as its distance from the bend, over which its flank
/// changes smoothly.  Those heights are only more panel ends in each leg's
/// own variable (`Column::leg_through`).
///
/// A leg that starts next to the top of the bend's reach (`reach_km`, as far
/// as its flank changes fast, see [`REACH_SCALE_FRACTION`]), or ends next to
/// its bottom, takes the heights beyond the bend's middle moved onto the
/// fixed panel edges beyond them ([`Bend::weight_above`],
/// [`Bend::weight_below`]), and one that starts above that top or ends below
/// that bottom takes none of them.  A leg takes a moved height where it lies
/// strictly inside the leg after the move, wherever it lay before, so that it
/// comes into the leg or leaves it only as the leg's start or end passes it,
/// or as it reaches the edge it moves onto, where its panel has no width
/// (`Column::leg_splits_km`).  Which heights a leg takes, and where, then
/// follows from the profile and the leg's own span alone, whichever rays
/// have found the bend, so that the results move continuously with the
/// elevation and the endpoint heights: a search that reads the boundaries
/// down from a dipping ray's turning point, or on past either end of a path,
/// meets every bend whose reach takes in the start or the end of the legs
/// before it stops (`Column::read_on_down`, `Column::read_on_up`).
#[derive(Debug)]
struct Bend {
    /// The index of the lowest boundary of the window that shows it.
    window: u32,
    /// The middle (km) of the span of least slope.
    centre_km: f64,
    /// The slope of n·r across that span.
    least_slope: f64,
    /// The heights (km), increasing, at which the legs end their panels
    /// about it (`bend_splits_km`).
    splits_km: Vec<f64>,
    /// Its reach (km), below and above it: `Column::reach_down` and
    /// `Column::reach_up`.
    reach_km: (f64, f64),
    /// The spacing (km) of the boundaries of eq. 15 at each end of its
    /// reach, over which its panel ends slide onto the fixed panel edges
    /// (see [`Bend::weight_above`]).
    ramps_km: (f64, f64),
    /// Its fit of n·r (see [`BendFit`]), made on first use; `None` where
    /// n·r does not rise across the least span, in a trapping layer, whose
    /// trough the legs cross in a variable of their own (see [`Trough`]),
    /// and where no span converges.
    fit: OnceCell<Option<BendFit>>,
}

impl Bend {
    /// How far (0 to 1) the heights graded about the bend above the middle of
    /// its least span move from where they lie onto the next fixed panel edge
    /// above (or the end of the leg) for a leg that starts at `start_km`: 0
    /// up to the boundary below the top of its reach, rising linearly to 1 at
    /// that top and above it, where the search of a ray that turns there need
    /// not have met the bend (see `Column::reach_up`).  A height moved onto
    /// an edge leaves a panel of no width, which adds nothing, so a bend
    /// comes into a ray's panels continuously.
    fn weight_above(&self, start_km: f64) -> f64 {
        let (_, top_km) = self.reach_km;
        let ramp_km = self.ramps_km.1;
        ((start_km - (top_km - ramp_km)) / ramp_km).clamp(0.0, 1.0)
    }

    /// The same for the heights below the middle of its least span, which
    /// move onto the next fixed panel edge below (or the start of the leg),
    /// for a leg that ends at `end_km`: 0 down to the boundary above the
    /// bottom of its reach, rising to 1 at that bottom and below it (see
    /// `Column::reach_down`).
    fn weight_below(&self, end_km: f64) -> f64 {
        let (bottom_km, _) = self.reach_km;
        let ramp_km = self.ramps_km.0;
        ((bottom_km + ramp_km - end_km) / ramp_km).clamp(0.0, 1.0)
    }
}

/// The boundaries of eq. 15 as the search for bends has read them, each with
/// n·r less n·r at the lower endpoint, found and evaluated as the search
/// needs them: those from the lower endpoint up to `end_km` as the column is
/// built, those below the lower endpoint as the searches for a grazing
/// height read the check heights there (`Column::read_below`), and those
/// past either end as the search for bends reads on.  The same boundary
/// always has the same value however it is read, since it depends on the
/// profile and the lower endpoint alone.
#[derive(Debug)]
struct Lattice {
    /// The index of the lowest boundary at or above the lower endpoint.
    base: u32,
    /// How many boundaries lie from `base` up to `end_km`.
    in_path: u32,
    /// The boundaries from `base` up, as far as read: those up to `end_km`
    /// as the column is built, and on as the search asks for them
    /// (`Column::boundary_point`).
    up: Vec<Point>,
    /// How many of the boundaries from `base` − 1 down, which the column
    /// reads among the check heights below the lower endpoint
    /// (`Below::boundaries`), the search has examined for a bend: each as the
    /// lowest boundary of a window (`Column::examine_read_below`).
    examined: usize,
    /// The slopes across the last spans going down, from `base` + 2 on, to
    /// tell for each boundary examined whether the window whose lowest
    /// boundary it is has its least slope in the middle.
    down_slopes: LeastSlope,
    /// Those windows, by the index of their lowest boundary, that the search
    /// has not yet taken for a bend (`Column::bend_at`).
    pending: Vec<u32>,
    /// For each window whose lowest boundary lies below the lower endpoint,
    /// from the highest (`base` − 1) down, whether it lies within the reach of
    /// a bend (`Column::within_reach_at`), where asked: 0 not asked yet, 1
    /// no, 2 yes.
    reach_below: Vec<u8>,
}

/// The thickness (km) of the layer of eqs. 14 and 15 at `height_km` above the
/// ground, where the layers start: eq. 14, δ_i = δ₁·e^((i−1)/100), at the
/// continuous index i that inverting eq. 15 gives for that height, which is
/// δ₁ + h·(e^(1/100) − 1).
fn eq15_thickness_km(height_km: f64) -> f64 {
    FIRST_LAYER_KM + height_km * 0.01_f64.exp_m1()
}

/// The heights (km) at which the legs end their panels about a bend whose
/// least span has its middle at `centre_km`, in a fixed panel `panel_km` long,
/// strictly between the ground `ground_km` and `top_km` (see [`Bend`]):
/// `centre_km` ± u·2ᵏ from u, the thickness of the layer of eqs. 14 and 15 at
/// `centre_km`, the layers counted from the ground, while u·2ᵏ is shorter than
/// the panel; increasing.
fn bend_splits_km(centre_km: f64, panel_km: f64, ground_km: f64, top_km: f64) -> Vec<f64> {
    let unit_km = eq15_thickness_km(centre_km - ground_km);
    let mut splits = Vec::new();
    let mut offset_km = unit_km;
    while offset_km < panel_km {
        for h in [centre_km - offset_km, centre_km + offset_km] {
            if h > ground_km && h < top_km {
                splits.push(h);
            }
        }
        offset_km *= 2.0;
    }
    splits.sort_by(f64::total_cmp);
    splits
}

/// A bend as the tests read it (`Column::bend_reaches_km`): the middle (km)
/// of its least span, its reach and the ramps at the two ends of the reach.
#[cfg(test)]
pub(super) type BendReach = (f64, (f64, f64), (f64, f64));

/// The index i of the highest boundary of eq. 15 at or below `height_km`,
/// counted from the ground at `ground_km` (h_i above it, `height_km` at or
/// above it); `continuous_layer_index` inverts eq. 15 up to rounding.
fn boundary_at_or_below(ground_km: f64, height_km: f64) -> u32 {
    let boundary_km = |i: u32| ground_km + eq15_boundary_km(i);
    let mut i = (continuous_layer_index(height_km - ground_km).floor() as u32).max(1);
    while i > 1 && boundary_km(i) > height_km {
        i -= 1;
    }
    while boundary_km(i + 1) <= height_km {
        i += 1;
    }
    i
}

/// What a search for the grazing height (`Column::search_grazing`) solves
/// besides the root of eq. 20 as a depth below the lower endpoint.  A root in
/// the zone of a trough above its least n·r (see [`Trough`]) is solved in the
/// trough's frame either way.
#[derive(Debug, Clone, Copy)]
struct Search {
    /// Whether a root just below a listed breakpoint is solved in the
    /// breakpoint's frame (`Grazing::BelowBreakpoint`).
    frames: bool,
    /// Whether, having found a root between two check heights as usual, the
    /// search reads on below it for a trough just below the root
    /// (`Column::trough_under_root`).
    troughs_under: bool,
}

impl Search {
    /// For a climb, which needs only the depth of its virtual turning point.
    const CLIMB: Self = Self {
        frames: false,
        troughs_under: false,
    };
    /// For a climb whose G is above 0 at the floor of its change of
    /// variable, where n·r may fall with height above that floor
    /// (`Column::falls_above_floor`): a root found there can lie just above
    /// the least n·r of a trough, whose frame the climb then takes.
    const CLIMB_ABOVE_FLOOR: Self = Self {
        frames: false,
        troughs_under: true,
    };
    /// For a dipping ray, whose legs start at its turning point.
    const DIP: Self = Self {
        frames: true,
        troughs_under: true,
    };
    /// For the depth of a dipping ray's turning point alone, as the tests
    /// read it.
    #[cfg(test)]
    const DEPTH: Self = Self {
        frames: false,
        troughs_under: true,
    };
}

/// Where the change of variable of a climb puts its virtual turning point
/// (`Column::climb_depth_km`).
#[derive(Debug, Clone, Copy)]
struct ClimbStart {
    /// Its depth (km) below the lower endpoint.
    depth_km: f64,
    /// How many check heights below the lower endpoint the search for it
    /// read (see `Column::trough_rays`).
    examined: usize,
    /// The trough in whose frame the search put it, by its index among the
    /// column's, with its height (km) above that trough's least value.
    turning: Option<(usize, f64)>,
}

/// The bisection of the searches for a turning point (`Column::depth_between`
/// and `Column::root_below_breakpoint`): the bracket (`shallower_km`,
/// `deeper_km`], where `f`, G as a function of the depth, is `f_shallower`,
/// above 0, at the first end and at or below 0 at the second, narrowed to
/// the resolution of `f64` relative to the depth.  From a shallower end of 0
/// it first tries `first_try_km`, which, where `f` is above 0 there, gives
/// the geometric mean a lower end above 0 however small the depth is; it
/// then halves the bracket on the geometric mean while its ends differ by
/// more than a factor of 4, and on the arithmetic mean after that, at most
/// [`MAX_DEPTH_STEPS`] times.  Returns the shallower end with `f` there and
/// the deeper end; `None` where `f` is.
fn bisect_depth(
    (shallower_km, f_shallower): (f64, f64),
    deeper_km: f64,
    first_try_km: f64,
    mut f: impl FnMut(f64) -> Option<f64>,
) -> Option<(f64, f64, f64)> {
    let (mut lo, mut f_lo, mut hi) = (shallower_km, f_shallower, deeper_km);
    if lo == 0.0 && first_try_km < hi {
        let f_try = f(first_try_km)?;
        if f_try > 0.0 {
            (lo, f_lo) = (first_try_km, f_try);
        }
    }
    for _ in 0..MAX_DEPTH_STEPS {
        let mid = if lo > 0.0 && hi > 4.0 * lo {
            (lo * hi).sqrt()
        } else {
            lo + 0.5 * (hi - lo)
        };
        if !(mid > lo && mid < hi) {
            break;
        }
        let f_mid = f(mid)?;
        if f_mid > 0.0 {
            (lo, f_lo) = (mid, f_mid);
        } else {
            hi = mid;
        }
    }
    Some((lo, f_lo, hi))
}

/// A check height with M − M at the lower endpoint there and n, as
/// `Column::dips_are_monotone` reads them.
#[derive(Debug, Clone, Copy)]
struct Sample {
    /// The height (km).
    height_km: f64,
    /// M − M at the lower endpoint (km).
    rise_km: f64,
    /// n at the height.
    n: f64,
}

/// The check heights below a lower endpoint found so far, downward, and
/// where the search for the next one resumes.
#[derive(Debug)]
struct Below {
    /// The heights (km), decreasing.
    heights_km: Vec<f64>,
    /// M − M at the lower endpoint (km) at each.
    rises_km: Vec<f64>,
    /// n at each.
    n: Vec<f64>,
    /// The index i of the next eq. 15 boundary h_i, 0 once past h_1 = 0.
    next_boundary: u32,
    /// How many of the edge checks (the ground first) lie below the heights
    /// found.
    next_check: usize,
    /// The boundaries of eq. 15 among those heights, downward, as the search
    /// for bends reads them (see [`Lattice`]).
    boundaries: Vec<Point>,
}

/// The profile seen from the lower endpoint of a call, for any ray from it.
pub(super) struct Column<'a, P, R = FromProfile> {
    profile: &'a P,
    /// The profile's ground ([`surface_km`](VerticalProfile::surface_km),
    /// km): the lowest edge, where the boundaries of eq. 15 and the fixed
    /// panel edges start, and below which no ray goes.
    ground_km: f64,
    /// Where the column reads the profile at the heights fixed by the profile
    /// alone (see [`Readings`]).
    readings: R,
    quadrature: Quadrature,
    /// The breakpoints the profile lists strictly between its ground and its
    /// top, increasing, which every anchor keeps its near forms clear of.
    breaks_km: Vec<f64>,
    /// The anchor at the lower endpoint for the dipping rays and for every
    /// search for them (`dip_anchor`), and for the climbing rays too, save at
    /// an endpoint on a listed breakpoint where the profile steps: there it
    /// is the reading below the breakpoint, and the climbs take `climb`.
    pub(super) lower: Anchor,
    /// For a lower endpoint on a listed breakpoint where the profile steps,
    /// the anchor of the reading above it, from which the climbing rays
    /// start, and the least of M − M at it over the check heights above the
    /// lower endpoint.  `None` elsewhere.
    climb: Option<(Anchor, f64)>,
    /// Where every leg ends inside the profile (km): the upper endpoint, or
    /// the top when that is lower.
    end_km: f64,
    /// The state at `end_km`, where every upward leg ends: for an upper
    /// endpoint on a listed breakpoint where the profile steps, the reading
    /// below it, since every ray climbs to it through the part below.
    end_state: LayerState,
    /// R_E + the top of the profile (km).
    r_top_km: f64,
    /// The upper endpoint (km), as the column places it: on a listed
    /// breakpoint where the profile steps, for one within [`SIDE_ULPS`] of
    /// it.
    upper_km: f64,
    /// R_E + the upper endpoint (km).
    r_upper_km: f64,
    /// The ground, then the panel edges below `end_km`, by height.
    edges: Vec<Edge>,
    /// The listed breakpoints among `edges` where the profile steps with its
    /// own value above the part of the profile above it
    /// (`Edge::own_value_above_part_above`), each as its height and
    /// `Edge::rise_above_km` (km), by height; empty for most profiles.
    own_above_part_above: Vec<(f64, f64)>,
    /// The states at which the edges check a ray for a duct (each edge's
    /// own, and the two sides of each listed breakpoint), by increasing
    /// height.
    edge_checks: Vec<LayerState>,
    /// The heights below the lower endpoint at which a dipping ray is
    /// checked, the boundaries of eq. 15 and the edge checks, by decreasing
    /// height down to the ground, each with M − M at the lower endpoint (km):
    /// found and evaluated downward as the search for a grazing height needs
    /// them.
    below: RefCell<Below>,
    /// M at the ground − M at the lower endpoint (km).
    surface_rise_km: f64,
    /// The least of M − M at the lower endpoint (km) over the check heights
    /// above the lower endpoint up to `end_km` (the boundaries of eq. 15 and
    /// the edge checks), +∞ if there are none.
    least_rise_above_km: f64,
    /// The index of the last boundary of eq. 15 below the lower endpoint (1
    /// from the ground), from which the check heights above it count.
    boundary_below: u32,
    /// Those check heights, as [`Column::above`] gives them once evaluated.
    above: OnceCell<Option<Vec<Sample>>>,
    /// The anchors that stand for the side below a listed breakpoint among
    /// `edges` that a search for a grazing height has needed so far
    /// (`Column::search_grazing`), each with the index of its edge: `None`
    /// where the profile has no point.  Few calls need any.
    below_anchors: RefCell<Vec<(usize, Option<Anchor>)>>,
    /// The troughs of n·r found so far (see [`Trough`]): those above the lower
    /// endpoint, which `with_readings` finds among the check heights above it,
    /// then those below it, as the searches for the grazing height meet them.
    /// Empty for a profile whose n·r rises with height between its
    /// breakpoints, such as the ITU-R P.835-7 ones.
    troughs: RefCell<Vec<Trough>>,
    /// The check heights below the lower endpoint at which the searches have
    /// asked for a trough, each with the index of the one found there, if
    /// any.
    troughs_below: RefCell<Vec<(usize, Option<usize>)>>,
    /// The heights (km) above the lower endpoint, up to `end_km`, at which
    /// n·r stops rising going up: its local maxima at the check heights, and
    /// the listed breakpoints.  Only the troughs read them.
    tops_above_km: OnceCell<Vec<f64>>,
    /// For each check height below the lower endpoint below which the
    /// search for a trough under a root has read n·r at heights twice as far
    /// down each (`trough_under_root`), the highest n·r less n·r at the lower
    /// endpoint among them.
    under_samples: RefCell<Vec<(usize, f64)>>,
    /// Once every check height below the lower endpoint has been read
    /// (`read_all_below`), those where n·r lies below that at the next one
    /// down, by index: every trough below the lower endpoint has its least
    /// n·r at one of them.
    below_rising: OnceCell<Vec<usize>>,
    /// Whether n·r at the first check height above the lower endpoint lies
    /// above n·r there.
    rises_above: bool,
    /// That check height, as the search for troughs reads it; `None` where
    /// there is none below `end_km`.
    first_above: Option<Check>,
    /// The bends of n·r found so far (see [`Bend`]), each once, by any ray
    /// from the lower endpoint.
    bends: RefCell<Vec<Bend>>,
    /// The boundaries of eq. 15 that the search for bends has read.
    lattice: RefCell<Lattice>,
    /// The fixed panel edges and the listed breakpoints, with the ground and
    /// the top, by increasing height, as `edges_km` gives them for `end_km`:
    /// complete below `panels_complete_km`, the first multiple of the panel
    /// spacing above `end_km`, or the top (see `fixed_panel_km`).
    panel_bounds_km: Vec<f64>,
    /// The height (km) below which `panel_bounds_km` is complete.
    panels_complete_km: f64,
    /// The same bounds up to the top, made on first use above
    /// `panels_complete_km`.
    all_panel_bounds_km: OnceCell<Vec<f64>>,
    /// Whether n·r rises with height at the lower endpoint and at `end_km`,
    /// read once for every leg that ends there (`Column::rises_at_end`).
    ends_rise: [OnceCell<bool>; 2],
    /// Whether n·r may fall with height somewhere between the floor of the
    /// climbs' change of variable and the lower endpoint, read once for the
    /// climbs that need it (`Column::falls_above_floor`).
    falls_above_floor: OnceCell<bool>,
}

/// A check height as the search for troughs reads it: its height, n·r there
/// less n·r at the lower endpoint, n, and the listed breakpoint it belongs
/// to (its own value, or either side of it), if any.
#[derive(Debug, Clone, Copy)]
struct Check {
    height_km: f64,
    rise_km: f64,
    n: f64,
    breakpoint_km: Option<f64>,
}

impl Check {
    /// How far (km) n·r at a neighbouring check height must lie above that
    /// here for this to count as lower: [`TROUGH_ROUNDING`] units of
    /// round-off.
    fn margin_km(&self) -> f64 {
        TROUGH_ROUNDING * f64::EPSILON * (self.n - 1.0).abs() * (EARTH_RADIUS_KM + self.height_km)
    }

    /// Whether this check height, between `a` and `b`, is a local minimum of
    /// n·r: none of the three on a listed breakpoint, and n·r here below
    /// that at both by more than the rounding.
    fn is_trough_between(&self, a: &Self, b: &Self) -> bool {
        let clear = [a, self, b].iter().all(|at| at.breakpoint_km.is_none());
        let margin = self.margin_km();
        clear && self.rise_km + margin < a.rise_km && self.rise_km + margin < b.rise_km
    }
}

/// The local minima of n·r and the heights where it stops rising, read from
/// check heights fed by increasing height.
#[derive(Debug, Default)]
struct TroughScan {
    /// The last two check heights fed, the older first.
    before: Option<Check>,
    last: Option<Check>,
    /// Each local minimum, as the heights (km) of the check heights below
    /// it, at it and above it.
    brackets: Vec<[f64; 3]>,
    /// The local maxima of n·r and the listed breakpoints, by height.
    tops_km: Vec<f64>,
}

impl TroughScan {
    /// Takes the next check height up, `at`: a listed breakpoint is a top
    /// and restarts the comparison above it; otherwise the check height
    /// below `at` is a local minimum where it lies below both neighbours by
    /// more than the rounding, and a top where it lies above both.
    fn feed(&mut self, at: Check) {
        if let Some(b_km) = at.breakpoint_km {
            if self.tops_km.last() != Some(&b_km) {
                self.tops_km.push(b_km);
            }
            self.before = None;
            self.last = Some(at);
            return;
        }
        if let (Some(a), Some(m)) = (self.before, self.last) {
            if m.is_trough_between(&a, &at) {
                self.brackets.push([a.height_km, m.height_km, at.height_km]);
            } else if m.breakpoint_km.is_none()
                && a.breakpoint_km.is_none()
                && m.rise_km > a.rise_km + m.margin_km()
                && m.rise_km > at.rise_km + m.margin_km()
            {
                self.tops_km.push(m.height_km);
            }
        }
        self.before = self.last;
        self.last = Some(at);
    }
}

/// Where a column reads the profile at the heights fixed by the profile alone
/// (its listed breakpoints, the boundaries of eq. 15 and its edges), and the
/// values it makes from them alone (the troughs' least values and fits, the
/// bends' fits): from the profile itself, as the exact model does
/// ([`FromProfile`]), or from tables read from it once (`ProfileTables`),
/// which hold the values the profile gives there, bit for bit.  Either way the
/// column, and every result from it, is the same; the tables only read the
/// profile less often.
pub(super) trait Readings: Copy {
    /// The profile's breakpoints as [`VerticalProfile::breakpoints_km`]
    /// lists them.
    fn listed_km<P: VerticalProfile>(self, profile: &P) -> Vec<f64>;

    /// The state at the boundary h_i of eq. 15 for i = `i` (at least 1),
    /// whose height `height_km` the caller has at hand.
    fn boundary<P: VerticalProfile>(
        self,
        profile: &P,
        i: u32,
        height_km: f64,
    ) -> Option<LayerState>;

    /// [`Edge::new`] with these arguments.
    fn edge<P: VerticalProfile>(
        self,
        profile: &P,
        height_km: f64,
        breakpoint: bool,
        listed: bool,
        next_km: f64,
    ) -> Option<Edge>;

    /// `Column::trough_least` for the bracket and the step in `key`, which
    /// `make` computes.
    fn trough_least(
        self,
        key: [f64; 4],
        make: impl FnOnce() -> Option<(Anchor, f64)>,
    ) -> Option<(Anchor, f64)>;

    /// `Column::trough_fit` for the least height, the span and the estimate
    /// in `key`, which `make` computes.
    fn trough_fit(
        self,
        key: [f64; 3],
        make: impl FnOnce() -> Option<TroughFit>,
    ) -> Option<TroughFit>;

    /// `Column::fit_about` for the bend whose least span has its middle at
    /// `centre_km`, which `make` computes.
    fn bend_fit(self, centre_km: f64, make: impl FnOnce() -> Option<BendFit>) -> Option<BendFit>;
}

/// [`Readings`] straight from the profile: the exact model's.
#[derive(Debug, Clone, Copy)]
pub(super) struct FromProfile;

impl Readings for FromProfile {
    fn listed_km<P: VerticalProfile>(self, profile: &P) -> Vec<f64> {
        profile.breakpoints_km()
    }

    fn boundary<P: VerticalProfile>(
        self,
        profile: &P,
        _i: u32,
        height_km: f64,
    ) -> Option<LayerState> {
        state_at(profile, height_km)
    }

    fn edge<P: VerticalProfile>(
        self,
        profile: &P,
        height_km: f64,
        breakpoint: bool,
        listed: bool,
        next_km: f64,
    ) -> Option<Edge> {
        Edge::new(profile, height_km, breakpoint, listed, next_km)
    }

    fn trough_least(
        self,
        _key: [f64; 4],
        make: impl FnOnce() -> Option<(Anchor, f64)>,
    ) -> Option<(Anchor, f64)> {
        make()
    }

    fn trough_fit(
        self,
        _key: [f64; 3],
        make: impl FnOnce() -> Option<TroughFit>,
    ) -> Option<TroughFit> {
        make()
    }

    fn bend_fit(self, _centre_km: f64, make: impl FnOnce() -> Option<BendFit>) -> Option<BendFit> {
        make()
    }
}

/// The boundaries of eq. 15 from the ground `ground_km` above the one
/// numbered `boundary_below`, up to `end_km` and above `lower_km`, each with
/// its index.
fn boundaries_above(
    ground_km: f64,
    boundary_below: u32,
    lower_km: f64,
    end_km: f64,
) -> impl Iterator<Item = (u32, f64)> {
    (boundary_below + 1..)
        .map(move |i| (i, ground_km + eq15_boundary_km(i)))
        .take_while(move |&(_, h)| h <= end_km)
        .filter(move |&(_, h)| h > lower_km)
}

/// The check heights above `lower_km` up to `end_km`: the boundaries of
/// eq. 15 above the one numbered `boundary_below`, then the edge checks, each
/// with the profile's state there (`None` where it has no point), the
/// boundaries' from `readings`.
fn checks_above<'s, P: VerticalProfile, R: Readings + 's>(
    profile: &'s P,
    readings: R,
    edge_checks: &'s [LayerState],
    boundary_below: u32,
    lower_km: f64,
    end_km: f64,
) -> impl Iterator<Item = Option<LayerState>> + 's {
    let boundaries = boundaries_above(profile.surface_km(), boundary_below, lower_km, end_km)
        .map(move |(i, h)| readings.boundary(profile, i, h));
    let edges = edge_checks
        .iter()
        .filter(move |at| at.height_km > lower_km && at.height_km <= end_km)
        .map(|at| Some(*at));
    boundaries.chain(edges)
}

/// The check heights of [`checks_above`] by increasing height, each once: a
/// boundary of eq. 15 at the height of an edge check gives way to it.
fn sorted_checks_above<'s, P: VerticalProfile, R: Readings + 's>(
    profile: &'s P,
    readings: R,
    edge_checks: &'s [LayerState],
    boundary_below: u32,
    lower_km: f64,
    end_km: f64,
) -> impl Iterator<Item = Option<LayerState>> + 's {
    let mut boundaries =
        boundaries_above(profile.surface_km(), boundary_below, lower_km, end_km).peekable();
    let mut edges = edge_checks
        .iter()
        .filter(move |at| at.height_km > lower_km && at.height_km <= end_km)
        .peekable();
    std::iter::from_fn(move || {
        match (
            boundaries.peek().map(|&(_, h)| h),
            edges.peek().map(|at| at.height_km),
        ) {
            (None, None) => None,
            (Some(b), Some(e)) if e <= b => {
                if e == b {
                    boundaries.next();
                }
                edges.next().map(|at| Some(*at))
            }
            (Some(_), _) => boundaries
                .next()
                .map(|(i, h)| readings.boundary(profile, i, h)),
            (None, Some(_)) => edges.next().map(|at| Some(*at)),
        }
    })
}

/// n·r at `h_km` less n·r at `from` (km), in a difference form, for the
/// search for a trough's least value and the fit about it; `None` where the
/// profile has no point.
fn rise_from<P: VerticalProfile>(profile: &P, from: &LayerState, h_km: f64) -> Option<f64> {
    let y = h_km - from.height_km;
    let at = state_at(profile, h_km)?;
    Some(
        (at.refractivity - from.refractivity) * 1e-6 * (EARTH_RADIUS_KM + from.height_km + y)
            + from.refractive_index * y,
    )
}

impl<'a, P: VerticalProfile> Column<'a, P> {
    /// `with_readings`, reading everything from the profile, for the tests.
    #[cfg(test)]
    pub(super) fn new(
        profile: &'a P,
        quadrature: Quadrature,
        lower_km: f64,
        upper_km: f64,
    ) -> Option<Self> {
        Self::with_readings(profile, FromProfile, quadrature, lower_km, upper_km)
    }
}

impl<'a, P: VerticalProfile, R: Readings> Column<'a, P, R> {
    /// The column from `lower_km` (below the top) to `upper_km` (at or above
    /// it).  `None` where the profile has no point or gives a refractivity
    /// that is NaN.
    ///
    /// An endpoint whose own height lies within [`SIDE_ULPS`] units in the
    /// last place of a listed breakpoint where the profile steps
    /// (`Edge::steps`) is moved onto that breakpoint, and the profile there
    /// is read twice, once per side of the jump (`Edge::side_state`).  The
    /// profile's own value on the breakpoint is left unused: it equals one
    /// reading, save where two quantities switch there together.  At the
    /// lower endpoint the climbing rays (0° and above) start from the reading
    /// above and the dipping rays from the reading below: the invariant of
    /// eq. 12, the state G is measured from with the gradient and bow of n
    /// next to it, the depth of the turning point, the search for the grazing
    /// height and everything the solver derives for them from the endpoint
    /// come from it.  A ray reaches an upper endpoint
    /// through the part of the profile below it and ends on the reading
    /// below.  A breakpoint where the profile only changes formula moves no
    /// endpoint, and an endpoint above the top none below it.  A lower
    /// endpoint exactly on such a breakpoint takes the anchor of the side
    /// below for every ray: it has the near forms of the part below, which
    /// the dips read, and none above, as an anchor on the breakpoint has
    /// none there either, so the climbs read what they would from that
    /// anchor (see `totals` for the dips' roots within those near forms).
    ///
    /// The profile's breakpoints, its state at the boundaries of eq. 15 and
    /// its edges come from `readings` (see [`Readings`]): the values the
    /// profile gives there, bit for bit, however they are read.
    pub(super) fn with_readings(
        profile: &'a P,
        readings: R,
        quadrature: Quadrature,
        lower_km: f64,
        upper_km: f64,
    ) -> Option<Self> {
        let (ground_km, top_km) = (profile.surface_km(), profile.top_km());
        // False for NaN as well: a ground outside the contract, or a top
        // above `MAX_TOP_KM`, gives no path.
        if !(ground_km >= 0.0 && ground_km < top_km && top_km <= MAX_TOP_KM) {
            return None;
        }
        // The boundary h_i of eq. 15, taken from the ground.
        let boundary_km = |i: u32| ground_km + eq15_boundary_km(i);
        let edge_heights = |end_km: f64| -> Vec<(f64, bool)> {
            std::iter::once((ground_km, true))
                .chain(quadrature.edges_from_listed(profile, readings, end_km))
                .collect()
        };
        let mut end_km = upper_km.min(top_km);
        let mut heights = edge_heights(end_km);
        let breaks_km: Vec<f64> = heights[1..]
            .iter()
            .filter_map(|&(h, breakpoint)| breakpoint.then_some(h))
            .collect();
        // A listed breakpoint as an edge on its own, whose regime reaches up
        // to the next one or the top, as `listed_edge` builds it.
        let breakpoint_edge = |b_km: f64| {
            let next_km = breaks_km
                .iter()
                .copied()
                .find(|&h| h > b_km)
                .unwrap_or(top_km);
            readings.edge(profile, b_km, true, true, next_km)
        };
        // The listed breakpoint within `SIDE_ULPS` of a height, if any.
        let near = |h_km: f64| {
            breaks_km
                .iter()
                .copied()
                .find(|&b| within_side_ulps(b, h_km))
        };
        // Whether the upper endpoint sits on a breakpoint where the profile
        // steps: its own height, not the top where the legs end for one above
        // it.
        let upper_edge = match near(upper_km) {
            Some(b_km) => Some(breakpoint_edge(b_km)?).filter(Edge::steps),
            None => None,
        };
        let upper_km = upper_edge.map_or(upper_km, |edge| edge.height_km());
        if let Some(b_km) = upper_edge.map(|edge| edge.height_km()) {
            if b_km != end_km {
                end_km = b_km;
                heights = edge_heights(end_km);
            }
        }
        let edges = heights
            .iter()
            .enumerate()
            .take_while(|&(i, &(h, _))| i == 0 || h < end_km)
            .map(|(i, &(h, breakpoint))| {
                let next_km = heights.get(i + 1).map_or(top_km, |&(next, _)| next);
                readings.edge(profile, h, breakpoint, breakpoint && i > 0, next_km)
            })
            .collect::<Option<Vec<_>>>()?;
        // A lower endpoint on a breakpoint where the profile steps: the
        // column's own edge there, or, for a level path, which ends there,
        // one built on its own.
        let lower_edge = match near(lower_km) {
            Some(b_km) => {
                let edge = match edges
                    .iter()
                    .find(|e| e.height_km() == b_km && e.sides.is_some())
                {
                    Some(edge) => *edge,
                    None => breakpoint_edge(b_km)?,
                };
                Some(edge).filter(Edge::steps)
            }
            None => None,
        };
        let (lower, climb_anchor) = match lower_edge {
            Some(edge) => {
                let side = |side: Side| {
                    Anchor::with_state(profile, edge.side_state(side)?, &breaks_km, Some(side))
                };
                (side(Side::Below)?, Some(side(Side::Above)?))
            }
            None => {
                // Exactly on a listed breakpoint where the profile does not
                // step, the anchor stands for the side below it, as the dips'
                // anchor does on a step: it has the near forms of the part
                // below, which the legs of a dip read within their first
                // millimetre, and none above, where an anchor on the
                // breakpoint has none either (see `Anchor::with_state`).
                let on_breakpoint = near(lower_km) == Some(lower_km);
                let mut lower = if on_breakpoint {
                    let state = state_at(profile, lower_km)?;
                    Anchor::with_state(profile, state, &breaks_km, Some(Side::Below))?
                } else {
                    Anchor::new(profile, lower_km, &breaks_km)?
                };
                // The breakpoint that cuts the parabola below the lower
                // endpoint short, if any: where its own value is the part
                // above, whether the profile steps there with the own value
                // in that part or only changes formula there, the parabola
                // takes in the heights that round onto it.
                let cut = edges.iter().rev().find(|e| {
                    e.sides.is_some()
                        && e.height_km() < lower_km
                        && lower_km - e.height_km() == lower.down_span_km
                });
                if let Some(edge) = cut.filter(|e| e.own_value_is_part_above() || !e.steps()) {
                    lower.reach_through(edge.height_km());
                }
                (lower, None)
            }
        };
        let lower_km = lower.height_km();
        let mut edge_checks: Vec<LayerState> = edges
            .iter()
            .flat_map(Edge::checked_states)
            .copied()
            .collect();
        edge_checks.sort_by(|a, b| a.height_km.total_cmp(&b.height_km));
        edge_checks.dedup_by(|later, earlier| later.height_km == earlier.height_km);
        // The last boundary of eq. 15 below the lower endpoint, and the first
        // above it; `continuous_layer_index` inverts eq. 15 up to rounding.
        let mut below_i = (continuous_layer_index(lower_km - ground_km).floor() as u32).max(1);
        while below_i > 1 && boundary_km(below_i) >= lower_km {
            below_i -= 1;
        }
        while boundary_km(below_i + 1) < lower_km {
            below_i += 1;
        }
        let rise_of = |anchor: &Anchor, at: &LayerState| -> Option<f64> {
            let rise = anchor.m_rise(at.height_km - lower_km, at);
            (!rise.is_nan()).then_some(rise)
        };
        // The troughs above the lower endpoint are read from the same check
        // heights, by increasing height from the lower endpoint: first only
        // whether n·r at one lies below that at both neighbours, none of the
        // three standing for a listed breakpoint (as `TroughScan` counts
        // them), which it does nowhere in most profiles, and then, where it
        // does, in full.  A check height that stands for a breakpoint (its
        // own value or a side of it, which lies below its neighbours on the
        // side above a step down) restarts the comparison, as NaN does.
        let mut first_above: Option<Check> = None;
        // The last three of them, the highest last, for the troughs next to
        // the end of the legs (`Column::add_troughs_at_the_end`).
        let mut last_above: [Option<Check>; 3] = [None; 3];
        let endpoint_on_break = climb_anchor.is_some() || near(lower_km).is_some();
        let mut rise_before = f64::NAN;
        let mut rise_last = if endpoint_on_break { f64::NAN } else { 0.0 };
        let mut dips = false;
        // The listed breakpoints by a cursor that moves up with the heights,
        // each as the heights within `SIDE_ULPS` of it (the same test as
        // `within_side_ulps` for heights above 0).
        let window = |j: usize| {
            breaks_km
                .get(j)
                .map_or((f64::INFINITY, f64::INFINITY), |&b| {
                    (nudged(b, -SIDE_ULPS), nudged(b, SIDE_ULPS))
                })
        };
        let mut next_break = 0;
        let (mut break_from_km, mut break_to_km) = window(0);
        // The search for bends reads the boundaries of eq. 15 among the same
        // check heights (see `Lattice`), from the lowest at or above the lower
        // endpoint, which the check heights leave out where it lies on it
        // (the ground, for one), and notes each window of four of them
        // where the slope of n·r across the middle is least (see `Shape`).
        let base = if boundary_km(below_i) < lower_km {
            below_i + 1
        } else {
            below_i // the lower endpoint is at the ground
        };
        // The boundaries up to `end_km` as they stream past: the lowest three,
        // the last four, and the windows among them whose slope is least in
        // the middle (`LeastSlope`), each by the index of its lowest boundary
        // with its four points.
        let mut stream = BoundaryStream::default();
        let expected =
            (continuous_layer_index(end_km - ground_km) - f64::from(base)).max(0.0) + 2.0;
        stream.points.reserve(expected.min(4096.0) as usize);
        if boundary_km(base) == lower_km {
            stream.push(Point {
                height_km: lower_km,
                rise_km: 0.0,
            });
        }
        // Every check height above the lower endpoint that is not an edge
        // check is a boundary of eq. 15, and so is an edge check at the height
        // of the next one (`sorted_checks_above`).
        let mut next_edge_check = edge_checks.partition_point(|at| at.height_km <= lower_km);
        let mut feed = |at: &LayerState, rise_km: f64| {
            let h_km = at.height_km;
            while h_km > break_to_km {
                next_break += 1;
                (break_from_km, break_to_km) = window(next_break);
            }
            let on_break = h_km >= break_from_km;
            let on_boundary = match edge_checks.get(next_edge_check) {
                Some(edge) if edge.height_km == h_km => {
                    next_edge_check += 1;
                    h_km == boundary_km(base + stream.count)
                }
                _ => true,
            };
            if on_boundary {
                stream.push(Point {
                    height_km: h_km,
                    rise_km,
                });
            }
            let check = Check {
                height_km: h_km,
                rise_km,
                n: at.refractive_index,
                breakpoint_km: on_break.then(|| breaks_km[next_break]),
            };
            if first_above.is_none() {
                first_above = Some(check);
            }
            last_above = [last_above[1], last_above[2], Some(check)];
            if on_break {
                (rise_before, rise_last) = (f64::NAN, f64::NAN);
            } else {
                dips |= rise_last < rise_before && rise_last < rise_km;
                (rise_before, rise_last) = (rise_last, rise_km);
            }
        };
        // The least rise over the check heights above the lower endpoint:
        // streamed for the one anchor of most endpoints, and from one
        // evaluation of those heights for both anchors of an endpoint on a
        // step.
        let (least_rise_above_km, climb) = match climb_anchor {
            None => {
                let least =
                    sorted_checks_above(profile, readings, &edge_checks, below_i, lower_km, end_km)
                        .try_fold(f64::INFINITY, |least, at| {
                            let at = at?;
                            let rise_km = rise_of(&lower, &at)?;
                            feed(&at, rise_km);
                            Some(least.min(rise_km))
                        })?;
                (least, None)
            }
            Some(anchor) => {
                let states =
                    sorted_checks_above(profile, readings, &edge_checks, below_i, lower_km, end_km)
                        .collect::<Option<Vec<_>>>()?;
                let least = |anchor: &Anchor| {
                    states.iter().try_fold(f64::INFINITY, |least, at| {
                        Some(least.min(rise_of(anchor, at)?))
                    })
                };
                for at in &states {
                    feed(at, rise_of(&lower, at)?);
                }
                (least(&lower)?, Some((anchor, least(&anchor)?)))
            }
        };
        let rises_above = first_above.is_some_and(|at| above_zero(at.rise_km));
        let checks_below = edge_checks.partition_point(|at| at.height_km < lower_km);
        let first_boundary = if boundary_km(below_i) < lower_km {
            below_i
        } else {
            0 // the lower endpoint is at the ground
        };
        let surface_rise_km = rise_of(&lower, &edges[0].state)?;
        let end_state = match upper_edge {
            Some(edge) => edge.side_state(Side::Below)?,
            None => state_at(profile, end_km)?,
        };
        let below = Below {
            heights_km: Vec::new(),
            rises_km: Vec::new(),
            n: Vec::new(),
            next_boundary: first_boundary,
            next_check: checks_below,
            boundaries: Vec::new(),
        };
        // The highest boundary at or below the lower endpoint, and the
        // lowest window whose top is the highest boundary at or below
        // `end_km`, or that one where the path holds fewer boundaries.
        let lowest_km = boundary_km(base);
        let low_window = if lowest_km == lower_km {
            base
        } else {
            base - 1
        };
        let highest = base + stream.count;
        let least_windows = stream.least_windows(base);
        let high_window = low_window.max(highest.saturating_sub(4));
        let mut panel_bounds_km: Vec<f64> = heights.iter().map(|&(h, _)| h).collect();
        panel_bounds_km.push(top_km);
        let panels_complete_km = quadrature.edges_complete_below_km(ground_km, top_km, end_km);
        let own_above_part_above = edges
            .iter()
            .filter(|edge| edge.sides.is_some() && edge.own_value_above_part_above())
            .map(|edge| (edge.height_km(), edge.rise_above_km))
            .collect();
        let column = Self {
            profile,
            ground_km,
            readings,
            quadrature,
            breaks_km,
            lower,
            climb,
            end_km,
            end_state,
            r_top_km: EARTH_RADIUS_KM + top_km,
            upper_km,
            r_upper_km: EARTH_RADIUS_KM + upper_km,
            edges,
            own_above_part_above,
            edge_checks,
            below: RefCell::new(below),
            surface_rise_km,
            least_rise_above_km,
            boundary_below: below_i,
            above: OnceCell::new(),
            below_anchors: RefCell::new(Vec::new()),
            troughs: RefCell::new(Vec::new()),
            troughs_below: RefCell::new(Vec::new()),
            tops_above_km: OnceCell::new(),
            under_samples: RefCell::new(Vec::new()),
            below_rising: OnceCell::new(),
            rises_above,
            first_above,
            bends: RefCell::new(Vec::new()),
            lattice: RefCell::new(Lattice {
                base,
                in_path: stream.count,
                up: std::mem::take(&mut stream.points),
                examined: 0,
                down_slopes: LeastSlope::default(),
                pending: Vec::new(),
                reach_below: Vec::new(),
            }),
            panel_bounds_km,
            panels_complete_km,
            all_panel_bounds_km: OnceCell::new(),
            ends_rise: [OnceCell::new(), OnceCell::new()],
            falls_above_floor: OnceCell::new(),
        };
        column.start_reading_down();
        let brackets = if dips {
            let scan = column.trough_scan();
            let _ = column.tops_above_km.set(scan.tops_km);
            scan.brackets
        } else {
            Vec::new()
        };
        column.add_troughs_above(brackets);
        column.add_troughs_at_the_end(last_above);
        column.find_bends_about_the_path(&least_windows, low_window, high_window);
        Some(column)
    }

    /// Reads the three lowest boundaries of eq. 15 at or above the lower
    /// endpoint, where the profile has them, as the first spans of the
    /// search for bends below it (`examine_read_below`).
    #[inline(never)]
    fn start_reading_down(&self) {
        let base = self.lattice.borrow().base;
        let points = [
            self.boundary_point(base + 2),
            self.boundary_point(base + 1),
            self.boundary_point(base),
        ];
        if let [Some(top), Some(middle), Some(bottom)] = points {
            let mut lattice = self.lattice.borrow_mut();
            lattice.down_slopes.push(top, middle);
            lattice.down_slopes.push(middle, bottom);
        }
    }

    /// Finds the bends that the legs of any ray from this column may need
    /// beside those below the lower endpoint, which each dipping ray's own
    /// search finds (`find_bends_below`): those that the windows from
    /// `low_window` up to `high_window` show (`least_windows`, those among
    /// them from the lower endpoint up whose slope is least in the middle, and
    /// `low_window` itself), and those found reading on down from `low_window`
    /// where there is a path to climb, and on up from `high_window` below the
    /// top (`read_on_down`, `read_on_up`).
    #[inline(never)]
    fn find_bends_about_the_path(&self, least_windows: &[u32], low_window: u32, high_window: u32) {
        for &j in least_windows {
            self.bend_at(j);
        }
        // `low_window`, where the path holds none of the windows up to it: a
        // window below the lower endpoint is taken once its lowest boundary is
        // read (`take_pending`).
        let (base, in_path) = {
            let lattice = self.lattice.borrow();
            (lattice.base, lattice.in_path)
        };
        if low_window < base {
            let _ = self.boundary_point(low_window);
        } else if in_path < 4 {
            self.examine(low_window);
        }
        if self.end_km > self.lower.height_km() {
            self.read_on_down(low_window);
        }
        if self.end_km < self.profile.top_km() {
            self.read_on_up(high_window);
        }
        self.take_pending();
    }

    /// Finds the bends below the lower endpoint that the legs of a dipping
    /// ray that turns at `bottom_km` may need: those that the windows from
    /// the one whose lowest boundary is the highest at or below `bottom_km` up
    /// to the lower endpoint show, and those found reading on down from that
    /// window (`read_on_down`).  Whichever of them other rays found before,
    /// the heights the legs take about each bend follow from the profile and
    /// their own span alone (see [`Bend`]).
    fn find_bends_below(&self, bottom_km: f64) {
        let j0 = boundary_at_or_below(self.ground_km, bottom_km);
        let _ = self.boundary_point(j0);
        self.read_on_down(j0);
        self.take_pending();
    }

    /// Takes each window whose lowest boundary the column has read below the
    /// lower endpoint for a bend where its slope is least in the middle
    /// (`examine_read_below`), as long as that finds any: finding one reads
    /// on to its reach, and more windows with it.
    fn take_pending(&self) {
        loop {
            self.examine_read_below();
            let pending = std::mem::take(&mut self.lattice.borrow_mut().pending);
            if pending.is_empty() {
                return;
            }
            for j in pending {
                self.bend_at(j);
            }
        }
    }

    /// Notes each window whose lowest boundary the column has read below the
    /// lower endpoint since the last call, and whose slope is least in the
    /// middle (`LeastSlope`), for `take_pending`: one pass down the
    /// boundaries as read, which costs a division and two comparisons each.
    fn examine_read_below(&self) {
        let below = self.below.borrow();
        let mut lattice = self.lattice.borrow_mut();
        let lattice = &mut *lattice;
        let from = lattice.examined;
        if from >= below.boundaries.len() {
            return;
        }
        let mut above = match from.checked_sub(1) {
            Some(k) => below.boundaries.get(k).copied(),
            None => lattice.up.first().copied(),
        };
        for (k, &point) in below.boundaries.iter().enumerate().skip(from) {
            if let Some(above) = above {
                if lattice.down_slopes.push(above, point) {
                    let index = lattice.base - 1 - u32::try_from(k).unwrap_or(0);
                    lattice.pending.push(index);
                }
            }
            above = Some(point);
        }
        lattice.examined = below.boundaries.len();
    }

    /// Reads on down from the window whose lowest boundary is the `start`-th
    /// while each window is within a bend's reach (`within_reach`), from that
    /// one on, each window to be taken for a bend once its lowest boundary is
    /// read (`take_pending`): as far as a listed breakpoint, the ground, or
    /// twice the fixed panel spacing, past which no bend reaches.  A bend
    /// whose reach takes in `start` is met before the reading stops, since
    /// every window between it and `start` is then within its reach.
    fn read_on_down(&self, start: u32) {
        if !self.within_reach_at(start) {
            return;
        }
        let from_km = self.boundary_km(start);
        let mut j = start;
        while j > 1 {
            j -= 1;
            let Some(window) = self.window(j) else {
                break;
            };
            if from_km - window[0].height_km > 2.0 * self.quadrature.panel_km
                || !self.within_reach(&window)
            {
                break;
            }
        }
    }

    /// Reads on up from the window whose lowest boundary is the `start`-th as
    /// `read_on_down` reads on down, above `end_km`.
    fn read_on_up(&self, start: u32) {
        if !self.within_reach_at(start) {
            return;
        }
        let from_km = self.boundary_km(start + 3);
        let mut j = start;
        loop {
            j += 1;
            let Some(window) = self.window(j) else {
                break;
            };
            self.examine(j);
            if window[3].height_km - from_km > 2.0 * self.quadrature.panel_km
                || !self.within_reach(&window)
            {
                break;
            }
        }
    }

    /// Takes the window whose lowest boundary is the `j`-th for a bend
    /// (`bend_at`) where the slope across its middle span is least.
    fn examine(&self, j: u32) {
        if self.window(j).is_some_and(|w| Shape::of(&w).least) {
            self.bend_at(j);
        }
    }

    /// Adds the bend that the window whose lowest boundary is the `j`-th
    /// shows, if it shows one and the column has not found it yet: where the
    /// slope of n·r across its middle span is least and curves there fast
    /// enough for a bend (see [`BEND_SCALE_FRACTION`]), with its reach and
    /// the heights the legs end their panels at about it.
    fn bend_at(&self, j: u32) {
        if self.bends.borrow().iter().any(|bend| bend.window == j) {
            return;
        }
        let Some(window) = self.window(j) else {
            return;
        };
        let shape = Shape::of(&window);
        let panel_km = self.fixed_panel_km(shape.centre_km);
        // Not less for NaN as well.
        if !(shape.least && shape.curvature_km < BEND_SCALE_FRACTION * panel_km) {
            return;
        }
        let (bottom, top) = (
            self.reach_down(j, shape.centre_km, panel_km),
            self.reach_up(j, shape.centre_km, panel_km),
        );
        let (bottom_km, top_km) = (self.boundary_km(bottom), self.boundary_km(top));
        self.bends.borrow_mut().push(Bend {
            window: j,
            centre_km: shape.centre_km,
            least_slope: shape.slope,
            splits_km: bend_splits_km(
                shape.centre_km,
                panel_km,
                self.ground_km,
                self.profile.top_km(),
            ),
            reach_km: (bottom_km, top_km),
            ramps_km: (
                self.boundary_km(bottom + 1) - bottom_km,
                top_km - self.boundary_km(top - 1),
            ),
            fit: OnceCell::new(),
        });
    }

    /// The top of a bend's reach, as the index of a boundary of eq. 15, for
    /// the bend that the window whose lowest boundary is the `bend`-th shows,
    /// with the middle of its least span at `centre_km` in a fixed panel
    /// `panel_km` long: the lowest boundary of the first window above it that
    /// is out of its reach (see [`REACH_SCALE_FRACTION`]), lies more than
    /// `panel_km` above that middle, or does not lie between the same listed
    /// breakpoints.  A window whose lowest boundary lies below that one is
    /// within reach, as is every window between it and the bend, so that
    /// `read_on_down` from it meets the bend.
    fn reach_up(&self, bend: u32, centre_km: f64, panel_km: f64) -> u32 {
        let mut j = bend;
        loop {
            j += 1;
            match self.window(j) {
                Some(window)
                    if window[0].height_km - centre_km <= panel_km
                        && self.within_reach(&window) => {}
                _ => return j,
            }
        }
    }

    /// The bottom of a bend's reach, as the index of a boundary of eq. 15, as
    /// [`reach_up`](Self::reach_up) gives its top: the boundary just above the
    /// top of the first window below the bend that is out of its reach, whose
    /// top lies more than `panel_km` below the middle of its least span, or
    /// that does not lie between the same listed breakpoints (the ground
    /// ends the windows below).  A window whose top lies at or above that
    /// boundary is within reach, as is every window between it and the bend,
    /// so that `read_on_up` from it meets the bend.
    fn reach_down(&self, bend: u32, centre_km: f64, panel_km: f64) -> u32 {
        let mut j = bend;
        while j > 1 {
            j -= 1;
            match self.window(j) {
                Some(window)
                    if centre_km - window[3].height_km <= panel_km
                        && self.within_reach(&window) => {}
                _ => return j + 4,
            }
        }
        // Past the lowest window, whose lowest boundary is h₁ = 0.
        4
    }

    /// Whether the window whose lowest boundary is the `j`-th lies within the
    /// reach of a bend (`within_reach`), where it is a window (`window`):
    /// the shape first, from the boundaries as read, which rules out most
    /// windows at once.
    fn within_reach_at(&self, j: u32) -> bool {
        let base = self.lattice.borrow().base;
        let below = (base - 1).checked_sub(j).map(|k| k as usize);
        if let Some(k) = below {
            match self.lattice.borrow().reach_below.get(k) {
                Some(1) => return false,
                Some(2) => return true,
                _ => {}
            }
        }
        let points = [
            self.boundary_point(j),
            self.boundary_point(j + 1),
            self.boundary_point(j + 2),
            self.boundary_point(j + 3),
        ];
        let reach = match points {
            [Some(a), Some(b), Some(c), Some(d)] => {
                self.within_reach(&[a, b, c, d]) && self.window(j).is_some()
            }
            _ => false,
        };
        if let Some(k) = below {
            let mut lattice = self.lattice.borrow_mut();
            if lattice.reach_below.len() <= k {
                lattice.reach_below.resize(k + 1, 0);
            }
            lattice.reach_below[k] = if reach { 2 } else { 1 };
        }
        reach
    }

    /// Whether the window `window` lies within the reach of a bend: whether
    /// the slope of n·r across it changes on a scale shorter than
    /// [`REACH_SCALE_FRACTION`] of the fixed panel that holds its middle.
    fn within_reach(&self, window: &[Point; 4]) -> bool {
        let shape = Shape::of(window);
        shape.change_km < REACH_SCALE_FRACTION * self.fixed_panel_km(shape.centre_km)
    }

    /// The window of four boundaries of eq. 15 whose lowest is the `j`-th,
    /// by increasing height, each read as the search for bends reads it
    /// ([`Lattice`]); `None` below the ground or at the top, where one of
    /// them lies within [`SIDE_ULPS`] of a listed breakpoint, or where a
    /// listed breakpoint lies between them, since the profile may step or
    /// bend there; and where the profile has no point.
    fn window(&self, j: u32) -> Option<[Point; 4]> {
        if j < 1 {
            return None;
        }
        let (low_km, high_km) = (self.boundary_km(j), self.boundary_km(j + 3));
        // Not below the top for NaN as well.
        if high_km.partial_cmp(&self.profile.top_km()) != Some(std::cmp::Ordering::Less)
            || self.break_near(low_km).is_some()
            || self.break_near(high_km).is_some()
            || self.breaks_km.partition_point(|&b| b < low_km)
                != self.breaks_km.partition_point(|&b| b < high_km)
        {
            return None;
        }
        Some([
            self.boundary_point(j)?,
            self.boundary_point(j + 1)?,
            self.boundary_point(j + 2)?,
            self.boundary_point(j + 3)?,
        ])
    }

    /// The boundary h_i of eq. 15 for i = `i` as the search for bends reads
    /// it, read on first use: those below the lower endpoint as the check
    /// heights there (`check_below`), the others from the profile, with
    /// n·r less n·r at the lower endpoint from its anchor.  `None` below the
    /// ground, at or above the top, and where the profile has no point.
    fn boundary_point(&self, i: u32) -> Option<Point> {
        let base = self.lattice.borrow().base;
        if i >= base {
            let k = (i - base) as usize;
            loop {
                let next = {
                    let lattice = self.lattice.borrow();
                    if let Some(&point) = lattice.up.get(k) {
                        return Some(point);
                    }
                    base + u32::try_from(lattice.up.len()).ok()?
                };
                // Past `end_km`, where the column has read none.
                let height_km = self.boundary_km(next);
                if height_km.partial_cmp(&self.profile.top_km()) != Some(std::cmp::Ordering::Less) {
                    return None;
                }
                let at = self.readings.boundary(self.profile, next, height_km)?;
                let rise_km = self.lower.m_rise(height_km - self.lower.height_km(), &at);
                if rise_km.is_nan() {
                    return None;
                }
                self.lattice
                    .borrow_mut()
                    .up
                    .push(Point { height_km, rise_km });
            }
        } else {
            let k = (base - 1).checked_sub(i)? as usize;
            loop {
                let next = {
                    let below = self.below.borrow();
                    if let Some(&point) = below.boundaries.get(k) {
                        return Some(point);
                    }
                    below.heights_km.len()
                };
                self.check_below(next)?;
            }
        }
    }

    /// The length (km) of the fixed panel that holds `height_km`: from the
    /// fixed edge or listed breakpoint at or below it, the ground among
    /// them, to the next one above it, or the top (see
    /// `Quadrature::edges_km`).  It depends on the profile alone, never on
    /// the call's endpoints.
    fn fixed_panel_km(&self, height_km: f64) -> f64 {
        let (below_km, above_km) = self.panel_around_km(height_km);
        above_km - below_km
    }

    /// The fixed panel edges or listed breakpoints (km) next below
    /// `height_km` and next above it, the ground and the top among them (see
    /// [`fixed_panel_km`](Self::fixed_panel_km)): at or below it, and above
    /// it.
    fn panel_around_km(&self, height_km: f64) -> (f64, f64) {
        let bounds: &[f64] = if height_km < self.panels_complete_km {
            &self.panel_bounds_km
        } else {
            self.all_panel_bounds_km.get_or_init(|| {
                let top_km = self.profile.top_km();
                let mut bounds: Vec<f64> = std::iter::once(self.ground_km)
                    .chain(
                        self.quadrature
                            .edges_with_breaks(&self.breaks_km, self.ground_km, top_km, top_km)
                            .into_iter()
                            .map(|(h, _)| h),
                    )
                    .collect();
                bounds.push(top_km);
                bounds
            })
        };
        let above = bounds.partition_point(|&b| b <= height_km);
        let top_km = self.profile.top_km();
        (
            above.checked_sub(1).map_or(self.ground_km, |k| bounds[k]),
            bounds.get(above).copied().unwrap_or(top_km),
        )
    }

    /// The heights (km) at which a leg from `start_km` up to `end_km` ends its
    /// panels about the bends found so far (see [`Bend`]), in no order: each
    /// bend's heights, moved toward the next fixed panel edge beyond them,
    /// away from its middle, by its weight for the leg
    /// ([`Bend::weight_above`], [`Bend::weight_below`]), those that lie
    /// strictly between the two once moved; none where that weight is 1.
    /// Empty for a profile with no bend, such as the ITU-R P.835-7 ones.
    fn leg_splits_km(&self, start_km: f64, end_km: f64) -> Vec<f64> {
        let bends = self.bends.borrow();
        let mut splits = Vec::new();
        for bend in bends.iter() {
            let (above, below) = (bend.weight_above(start_km), bend.weight_below(end_km));
            for &h_km in &bend.splits_km {
                let (lower_edge_km, upper_edge_km) = self.panel_around_km(h_km);
                let (weight, onto_km) = if h_km > bend.centre_km {
                    (above, upper_edge_km.min(end_km))
                } else {
                    (below, lower_edge_km.max(start_km))
                };
                // Whether the leg takes the height follows from where it has
                // moved to, not from where it lay: a leg that starts in the
                // ramp at the top of the reach, above a height moved up past
                // its start, still ends a panel there, and the height leaves
                // the leg only as the start overtakes it, with a panel of no
                // width; the same for a height moved down at the leg's end.
                let moved_km = h_km + weight * (onto_km - h_km);
                if weight < 1.0 && moved_km > start_km && moved_km < end_km {
                    splits.push(moved_km);
                }
            }
        }
        splits
    }

    /// The fit of n·r about `bend` (see [`BendFit`]): over ±[`BEND_FIT_UNITS`]
    /// layers of eqs. 14 and 15 about the middle of its least span, or over
    /// half the distance to the nearest listed breakpoint, the ground or the
    /// top where that is less, halved until its last terms fall to
    /// [`BEND_FIT_ROUNDING`] units of round-off; `None` where n·r does not
    /// rise across the least span, no span of at least one layer converges,
    /// or the profile has no point.
    fn fit_bend(&self, bend: &Bend) -> Option<BendFit> {
        if !above_zero(bend.least_slope) {
            return None;
        }
        let centre_km = bend.centre_km;
        self.readings
            .bend_fit(centre_km, || self.fit_about(centre_km))
    }

    /// The fit of [`fit_bend`](Self::fit_bend) about `centre_km`, for a bend
    /// across which n·r rises: it depends on the profile and that height
    /// alone (see [`Readings::bend_fit`]).
    pub(super) fn fit_about(&self, centre_km: f64) -> Option<BendFit> {
        let unit_km = eq15_thickness_km(centre_km - self.ground_km);
        let below_km = self
            .breaks_km
            .iter()
            .copied()
            .filter(|&b| b < centre_km)
            .fold(self.ground_km, f64::max);
        let above_km = self
            .breaks_km
            .iter()
            .copied()
            .find(|&b| b > centre_km)
            .unwrap_or_else(|| self.profile.top_km());
        let room_km = 0.5 * (centre_km - below_km).min(above_km - centre_km);
        let centre = state_at(self.profile, centre_km)?;
        let r_km = EARTH_RADIUS_KM + centre_km;
        let tolerance_km =
            BEND_FIT_ROUNDING * f64::EPSILON * (centre.refractive_index - 1.0).abs() * r_km;
        let mut span_km = (BEND_FIT_UNITS * unit_km).min(room_km);
        while span_km >= unit_km {
            let points = BendModel::points_km(span_km);
            let mut values = [0.0; BEND_POINTS];
            for (value, &y) in values.iter_mut().zip(&points) {
                let at = state_at(self.profile, centre_km + y)?;
                *value = (at.refractivity - centre.refractivity) * 1e-6 * (r_km + y)
                    + centre.refractive_index * y;
            }
            let model = BendModel::new(span_km, &values);
            if model.converged(tolerance_km) {
                return Some(BendFit { centre_km, model });
            }
            span_km *= 0.5;
        }
        None
    }

    /// Makes the fit of every bend the column has found (see [`BendFit`]),
    /// as a leg that starts inside one would: for the tables of a caching
    /// provider, which keep them (`ProfileTables`).
    pub(super) fn fit_every_bend(&self) {
        for bend in self.bends.borrow().iter() {
            let _ = bend.fit.get_or_init(|| self.fit_bend(bend));
        }
    }

    /// The fit of the bend whose fit covers `height_km`, where a leg starts
    /// there, if any, made on first use: only for a start within the bend's
    /// reach, below its top, where every ray whose legs start there has met
    /// the bend (see `find_bends_below`), so that whether a leg takes the fit
    /// follows from its start alone.
    fn fit_covering(&self, height_km: f64) -> Option<BendFit> {
        let bends = self.bends.borrow();
        bends.iter().find_map(|bend| {
            let reach_km = BEND_FIT_UNITS * eq15_thickness_km(bend.centre_km - self.ground_km);
            if !(height_km >= bend.reach_km.0 && height_km < bend.reach_km.1)
                || (height_km - bend.centre_km).abs() > reach_km
            {
                return None;
            }
            let fit = bend.fit.get_or_init(|| self.fit_bend(bend)).as_ref()?;
            fit.covers(height_km).then_some(*fit)
        })
    }

    /// The local minima of n·r and the heights where it stops rising, over
    /// the lower endpoint and the check heights above it (see `TroughScan`).
    fn trough_scan(&self) -> TroughScan {
        let lower_km = self.lower.height_km();
        let mut scan = TroughScan::default();
        scan.feed(self.endpoint_check());
        let checks = sorted_checks_above(
            self.profile,
            self.readings,
            &self.edge_checks,
            self.boundary_below,
            lower_km,
            self.end_km,
        );
        for at in checks.flatten() {
            let rise_km = self.lower.m_rise(at.height_km - lower_km, &at);
            scan.feed(Check {
                height_km: at.height_km,
                rise_km,
                n: at.refractive_index,
                breakpoint_km: self.break_near(at.height_km),
            });
        }
        scan
    }

    /// The heights above the lower endpoint where n·r stops rising, and the
    /// listed breakpoints there, by increasing height (see `TroughScan`):
    /// read on first use.
    fn tops_above_km(&self) -> &[f64] {
        self.tops_above_km
            .get_or_init(|| self.trough_scan().tops_km)
    }

    /// The troughs above the lower endpoint, from the `brackets` of their
    /// least n·r that the scan of the check heights above it found (see
    /// `TroughScan`), and one at the lower endpoint itself, where n·r at the
    /// check heights next to it on both sides lies higher.  None for most
    /// profiles, and then no work.
    fn add_troughs_above(&self, mut brackets: Vec<[f64; 3]>) {
        let lower_km = self.lower.height_km();
        // The lower endpoint as a least n·r, between the check heights next
        // to it: the scan saw no check height below it.
        if self.climb.is_none() && self.rises_above {
            if let (Some(below), Some(above)) = (self.check(0), self.first_above) {
                let at = Check {
                    height_km: lower_km,
                    rise_km: 0.0,
                    n: self.lower.state.refractive_index,
                    breakpoint_km: self.break_near(lower_km),
                };
                if at.is_trough_between(&below, &above) {
                    brackets.insert(0, [below.height_km, lower_km, above.height_km]);
                }
            }
        }
        for bracket in brackets {
            self.add_trough_above(bracket, None);
        }
    }

    /// The trough above the lower endpoint whose least n·r lies within
    /// `bracket` (see `make_trough`), with its zone from the height where
    /// n·r stops rising below the bracket's middle (the last of
    /// `tops_above_km` below it, or `floor_below_endpoint`) up to the next
    /// such height above it, or `end_km`; and with the model of n·r about the
    /// least value kept below `model_ceiling_km`, or below that zone's
    /// ceiling for `None`.
    fn add_trough_above(&self, bracket: [f64; 3], model_ceiling_km: Option<f64>) {
        let mid = bracket[1];
        let floor_km = match self.tops_above_km().iter().rev().find(|&&t| t < mid) {
            Some(&t) => Some(t),
            None => self.floor_below_endpoint(),
        };
        let ceiling_km = self
            .tops_above_km()
            .iter()
            .copied()
            .find(|&t| t > mid)
            .unwrap_or(self.end_km);
        let model_ceiling_km = model_ceiling_km.unwrap_or(ceiling_km);
        if let Some(trough) = floor_km.and_then(|floor_km| {
            self.make_trough(bracket, floor_km, ceiling_km, model_ceiling_km, None)
        }) {
            self.troughs.borrow_mut().push(trough);
        }
    }

    /// The troughs whose least n·r lies next to the end of the legs, `end_km`,
    /// below it, with no check height between: where n·r at the end lies
    /// below that at the sample below it (the last check height the scan
    /// read, the lower endpoint, or, for a level path, the first check height
    /// below it) and rises with height at the end (`rises_at_end`), and where
    /// the last sample the scan read lies below n·r at the one before and at
    /// the end, by more than the rounding (`Check::is_trough_between`).
    /// `TroughScan` misses both: it takes a check height as a least value
    /// only between two others, and none lies above such a one inside the
    /// path.  `last_above` holds the last three check heights the scan read,
    /// the highest last.
    ///
    /// The legs end inside these troughs' zones, and a ray that arrives at
    /// the end nearly level passes their least n·r just below it, where
    /// 1/sin φ peaks: the zone's change of variable resolves that peak, as it
    /// does for any trough.  Their model of n·r about the least value may
    /// reach above the end, up to the next listed breakpoint or the top,
    /// since the profile carries on there and the end is no edge of it;
    /// kept below the end, it would span next to nothing where the least
    /// value lies just below the end.  The golden-section search for that
    /// least value, and the step of its second difference, run over the
    /// sample below and, where n·r lies higher there, the one below that,
    /// which keeps the step clear of the rounding where the end lies just
    /// above a check height.  None in a profile whose n·r rises with height
    /// between its breakpoints, such as the ITU-R P.835-7 ones.
    fn add_troughs_at_the_end(&self, last_above: [Option<Check>; 3]) {
        let (lower_km, end_km) = (self.lower.height_km(), self.end_km);
        let mut samples: Vec<Check> = std::iter::once(self.endpoint_check())
            .chain(last_above.into_iter().flatten())
            .collect();
        let last_km = samples.last().map_or(lower_km, |at| at.height_km);
        let appended = end_km > last_km;
        if appended {
            samples.push(Check {
                height_km: end_km,
                rise_km: self.lower.m_rise(end_km - lower_km, &self.end_state),
                n: self.end_state.refractive_index,
                breakpoint_km: self.break_near(end_km),
            });
        }
        let count = samples.len();
        let end = samples[count - 1];
        // The `j`-th sample below the end, reading on below the lower
        // endpoint where the samples above it run out.
        let below = |j: usize| {
            if j < count {
                Some(samples[count - 1 - j])
            } else {
                self.check(j - count)
            }
        };
        // The model's ceiling: the next listed breakpoint above the end, or
        // the top.
        let model_ceiling_km = || {
            self.breaks_km
                .iter()
                .copied()
                .find(|&b| b > end_km)
                .unwrap_or_else(|| self.profile.top_km())
        };
        // The last sample the scan read as a least value, between the one
        // before and the end, which the scan did not read.
        if appended {
            if let (Some(before), Some(last)) = (below(2), below(1)) {
                if last.is_trough_between(&before, &end) {
                    self.add_trough_above(
                        [before.height_km, last.height_km, end_km],
                        Some(model_ceiling_km()),
                    );
                }
            }
        }
        // A least value between the last sample and the end.
        if let Some(last) = below(1) {
            let clear = last.breakpoint_km.is_none() && end.breakpoint_km.is_none();
            if clear && last.rise_km > end.rise_km && self.rises_at_end(end_km) {
                let from = below(2)
                    .filter(|at| at.breakpoint_km.is_none() && at.rise_km > last.rise_km)
                    .unwrap_or(last);
                self.add_trough_above([from.height_km, end_km, end_km], Some(model_ceiling_km()));
            }
        }
    }

    /// The listed breakpoint within [`SIDE_ULPS`] of `height_km`, if any.
    fn break_near(&self, height_km: f64) -> Option<f64> {
        let at = self.breaks_km.partition_point(|&b| b < height_km);
        [at.checked_sub(1), Some(at)]
            .into_iter()
            .flatten()
            .filter_map(|j| self.breaks_km.get(j).copied())
            .find(|&b| within_side_ulps(b, height_km))
    }

    /// The `i`-th check height below the lower endpoint (see
    /// `check_below`) as the search for troughs reads it.
    fn check(&self, i: usize) -> Option<Check> {
        let (height_km, rise_km) = self.check_below(i)?;
        Some(self.check_at(i, height_km, rise_km))
    }

    /// [`check`](Self::check) for the `i`-th check height below the lower
    /// endpoint, found already, at `height_km` with the rise `rise_km`.
    fn check_at(&self, i: usize, height_km: f64, rise_km: f64) -> Check {
        Check {
            height_km,
            rise_km,
            n: self.below.borrow().n[i],
            breakpoint_km: self.break_near(height_km),
        }
    }

    /// The lower endpoint as the search for troughs reads it.
    fn endpoint_check(&self) -> Check {
        let lower_km = self.lower.height_km();
        Check {
            height_km: lower_km,
            rise_km: 0.0,
            n: self.lower.state.refractive_index,
            breakpoint_km: if self.climb.is_some() {
                Some(lower_km)
            } else {
                self.break_near(lower_km)
            },
        }
    }

    /// Where the zone of a trough above the lower endpoint ends below, when
    /// n·r falls from the lower endpoint up to it: the lower endpoint, where
    /// n·r falls below it too or it lies on a breakpoint, and otherwise the
    /// first check height below it where n·r stops rising going down (see
    /// `floor_from`).
    fn floor_below_endpoint(&self) -> Option<f64> {
        let at = self.endpoint_check();
        if let Some(b_km) = at.breakpoint_km {
            return Some(b_km);
        }
        let Some(first) = self.check(0) else {
            return Some(at.height_km); // at the ground
        };
        if let Some(b_km) = first.breakpoint_km {
            return Some(b_km);
        }
        if first.rise_km < 0.0 {
            return Some(at.height_km);
        }
        self.floor_from(0)
    }

    /// From the check height `j` below the lower endpoint, which lies below a
    /// trough, the height (km) where its zone ends below: the first check
    /// height below at which n·r stops rising going down, the listed
    /// breakpoint that the next check height stands for, or the ground.
    fn floor_from(&self, mut j: usize) -> Option<f64> {
        let mut at = self.check(j)?;
        loop {
            let Some(next) = self.check(j + 1) else {
                return Some(at.height_km);
            };
            if let Some(b_km) = next.breakpoint_km {
                return Some(b_km);
            }
            if next.rise_km < at.rise_km {
                return Some(at.height_km);
            }
            (at, j) = (next, j + 1);
        }
    }

    /// From the check height `i` below the lower endpoint, the least n·r of a
    /// trough, the height (km) where its zone ends above: the first check
    /// height above at which n·r stops rising going up, the listed breakpoint
    /// the next one stands for, the lower endpoint, where n·r stops rising
    /// there, and otherwise the first height above it where n·r stops rising
    /// (`tops_above_km`), or `end_km`.
    fn ceiling_from(&self, i: usize) -> Option<f64> {
        let mut at = self.check(i)?;
        let mut j = i;
        while j > 0 {
            let next = self.check(j - 1)?;
            if let Some(b_km) = next.breakpoint_km {
                return Some(b_km);
            }
            if next.rise_km < at.rise_km {
                return Some(at.height_km);
            }
            (at, j) = (next, j - 1);
        }
        let endpoint = self.endpoint_check();
        if let Some(b_km) = endpoint.breakpoint_km {
            return Some(b_km);
        }
        if at.rise_km > 0.0 || !self.rises_above {
            // n·r stops rising at the check height just below the lower
            // endpoint, or at the lower endpoint.
            return Some(if at.rise_km > 0.0 {
                at.height_km
            } else {
                endpoint.height_km
            });
        }
        Some(self.tops_above_km().first().copied().unwrap_or(self.end_km))
    }

    /// The trough whose least n·r lies at the check height `i` below the
    /// lower endpoint, as its index among `troughs`: built on first use, and
    /// `None` where n·r there is no local minimum against the check heights
    /// next to it (the lower endpoint above the first one).
    fn trough_below(&self, i: usize) -> Option<usize> {
        let above = if i == 0 {
            self.endpoint_check()
        } else {
            self.check(i - 1)?
        };
        let (at, below) = (self.check(i)?, self.check(i + 1)?);
        self.trough_at(i, &above, &at, &below)
    }

    /// [`trough_below`](Self::trough_below) for the check height `i` below
    /// the lower endpoint, `at`, between `above` and `below`, read already.
    fn trough_at(&self, i: usize, above: &Check, at: &Check, below: &Check) -> Option<usize> {
        if !at.is_trough_between(above, below) {
            return None;
        }
        if let Some(&(_, index)) = self.troughs_below.borrow().iter().find(|(j, _)| *j == i) {
            return index;
        }
        let index = (|| {
            let floor_km = self.floor_from(i + 1)?;
            let ceiling_km = self.ceiling_from(i)?;
            let trough = self.make_trough(
                [below.height_km, at.height_km, above.height_km],
                floor_km,
                ceiling_km,
                ceiling_km,
                Some(i),
            )?;
            let mut troughs = self.troughs.borrow_mut();
            troughs.push(trough);
            Some(troughs.len() - 1)
        })();
        self.troughs_below.borrow_mut().push((i, index));
        index
    }

    /// The trough whose least n·r lies between the heights `bracket` (km,
    /// increasing: the check heights below, at and above the least one), with
    /// its zone from `floor_km` to `ceiling_km`, and its model of n·r below
    /// `model_ceiling_km` (the zone's ceiling, save for the troughs next to
    /// the end of the legs, see `add_troughs_at_the_end`).  `None` where n·r
    /// curves downward there, or the profile has no point.
    ///
    /// The height of the least n·r, h_m, comes from a golden-section search
    /// on n·r in a difference form, to within the rounding of the profile's
    /// values there (a few 10⁻⁸ km).  About it the model of n·r
    /// ([`TroughModel`]) spans √([`TROUGH_MODEL_RISE_KM`] / a) on either side
    /// (a from a second difference of n·r over steps of [`FIT_STEP_KM`],
    /// 2 m, or less where the bracket is narrower), between the zone's floor
    /// and `model_ceiling_km`, and halves that span while its last
    /// coefficients show it has not converged; the model then gives the
    /// least value itself, its offset from h_m and a.
    fn make_trough(
        &self,
        [lo_km, mid_km, hi_km]: [f64; 3],
        floor_km: f64,
        ceiling_km: f64,
        model_ceiling_km: f64,
        found_at: Option<usize>,
    ) -> Option<Trough> {
        // Half the second derivative of n·r over steps of up to 2 m.
        let step_km = FIT_STEP_KM.min(0.25 * (hi_km - lo_km).min(model_ceiling_km - floor_km));
        let bracket = [lo_km, mid_km, hi_km];
        let (anchor, estimate) = self
            .readings
            .trough_least([lo_km, mid_km, hi_km, step_km], || {
                self.trough_least(bracket, step_km)
            })?;
        let (h_m, centre) = (anchor.height_km(), anchor.state);
        let room_km = 0.5 * (h_m - floor_km).min(model_ceiling_km - h_m);
        let span_km = (TROUGH_MODEL_RISE_KM / estimate).sqrt().min(room_km);
        let TroughFit {
            model,
            least_y_km,
            least_km,
            half_curvature,
            taylor,
        } = self.readings.trough_fit([h_m, span_km, estimate], || {
            self.trough_fit(&anchor, span_km, estimate)
        })?;
        // The splits below the floor, where it is a local maximum of n·r.
        let edge_below_km = self
            .edges
            .iter()
            .map(Edge::height_km)
            .take_while(|&e| e < floor_km)
            .last()
            .unwrap_or(self.ground_km);
        let floor_is_edge = floor_km <= self.ground_km
            || self.break_near(floor_km).is_some()
            || self.edges.iter().any(|e| e.height_km() == floor_km);
        let mut apron_km = Vec::new();
        if !floor_is_edge {
            let mut below_km = 0.125 * (h_m - floor_km);
            while above_zero(below_km) && floor_km - below_km > edge_below_km {
                apron_km.push(floor_km - below_km);
                below_km *= 2.0;
            }
            apron_km.reverse();
        }
        let inner_km: Vec<f64> = (1..16)
            .map(|j| floor_km + (h_m - floor_km) * f64::from(j) / 8.0)
            .filter(|&h| h != h_m && h < ceiling_km)
            .collect();
        // n·r at h_m less n·r at the lower endpoint, from the difference of
        // their refractivities even within the lower endpoint's near forms:
        // those take the curvature of a second difference over metres, which
        // through a layer a few metres thick lies some 10⁻¹³ km off within
        // their millimetre, a large share of G at the least n·r for a ray
        // that passes it nearly level (6 mm at the far end of a level link
        // 10⁻⁷ km above the least n·r of this crate's test profile with an
        // elevated duct, at −0.0003°, against an evaluation in 40-digit
        // arithmetic); the difference rounds by some 10⁻¹⁶ km.
        let lower_km = self.lower.height_km();
        let rise_km = self.lower.m_difference(h_m - lower_km, &centre);
        let climb_rise_km = self
            .climb
            .map(|(climb, _)| climb.m_difference(h_m - lower_km, &centre));
        Some(Trough {
            anchor,
            rise_km,
            climb_rise_km,
            model,
            least_y_km,
            least_km,
            half_curvature,
            taylor,
            floor_km,
            ceiling_km,
            apron_km,
            inner_km,
            found_at,
        })
    }

    /// The least n·r in the bracket `[lo_km, mid_km, hi_km]` (km) for
    /// [`make_trough`](Self::make_trough): the anchor at the height of the
    /// least value a golden-section search finds, and a (half the second
    /// derivative of n·r there) from a second difference over steps of
    /// `step_km`.  It depends on the profile and those heights alone (see
    /// [`Readings::trough_least`]).  `None` where n·r curves downward there,
    /// or the profile has no point.
    fn trough_least(
        &self,
        [lo_km, mid_km, hi_km]: [f64; 3],
        step_km: f64,
    ) -> Option<(Anchor, f64)> {
        let profile = self.profile;
        let mid = state_at(profile, mid_km)?;
        // Golden-section search for the least n·r in the bracket.
        let (mut a, mut b) = (lo_km, hi_km);
        let share = (3.0 - 5.0_f64.sqrt()) / 2.0;
        let (mut x1, mut x2) = (a + share * (b - a), b - share * (b - a));
        let (mut f1, mut f2) = (rise_from(profile, &mid, x1)?, rise_from(profile, &mid, x2)?);
        for _ in 0..200 {
            if !(x1 > a && x2 < b && x1 < x2) {
                break;
            }
            if f1 <= f2 {
                (b, x2, f2) = (x2, x1, f1);
                x1 = a + share * (b - a);
                f1 = rise_from(profile, &mid, x1)?;
            } else {
                (a, x1, f1) = (x1, x2, f2);
                x2 = b - share * (b - a);
                f2 = rise_from(profile, &mid, x2)?;
            }
        }
        let h_m = if f1 <= f2 { x1 } else { x2 };
        let anchor = Anchor::new(profile, h_m, &self.breaks_km)?;
        let centre = anchor.state;
        let estimate = 0.5
            * (rise_from(profile, &centre, h_m + step_km)?
                + rise_from(profile, &centre, h_m - step_km)?)
            / (step_km * step_km);
        if !above_zero(estimate) {
            return None;
        }
        Some((anchor, estimate))
    }

    /// The model of n·r about the least value at `anchor` for
    /// [`make_trough`](Self::make_trough) ([`TroughModel`]), over ±`span_km`
    /// halved until it converges, with `estimate` (a, from
    /// [`trough_least`](Self::trough_least)) where it has no least value of
    /// its own.  It depends on the profile and those values alone (see
    /// [`Readings::trough_fit`]).  `None` where the model curves downward at
    /// its least value, or the profile has no point.
    fn trough_fit(&self, anchor: &Anchor, span_km: f64, estimate: f64) -> Option<TroughFit> {
        let (h_m, centre) = (anchor.height_km(), anchor.state);
        let tolerance_km =
            TROUGH_TAIL * f64::EPSILON * (centre.refractive_index - 1.0).abs() * anchor.radius_km;
        let mut span_km = span_km;
        let model = loop {
            let points = TroughModel::points_km(span_km);
            let mut values = [0.0; TROUGH_POINTS];
            for (value, &y) in values.iter_mut().zip(&points) {
                *value = rise_from(self.profile, &centre, h_m + y)?;
            }
            let model = TroughModel::new(span_km, &values);
            if model.converged(tolerance_km) || span_km <= LINEAR_SPAN_KM {
                break model;
            }
            span_km *= 0.5;
        };
        let (least_y_km, least_km, half_curvature) = model.least().unwrap_or((0.0, 0.0, estimate));
        let taylor = model.taylor(least_y_km);
        if !above_zero(half_curvature) {
            return None;
        }
        Some(TroughFit {
            model,
            least_y_km,
            least_km,
            half_curvature,
            taylor,
        })
    }

    /// The check heights above the lower endpoint up to `end_km`, by
    /// increasing height, with M − M at the lower endpoint and n at each,
    /// evaluated on first use: only the search for the highest dipping ray
    /// reads them.  `None` where the profile has no point or its
    /// refractivity is NaN, which `with_readings` has ruled out already.
    fn above(&self) -> Option<&[Sample]> {
        let samples = self.above.get_or_init(|| {
            let lower_km = self.lower.height_km();
            let mut samples = checks_above(
                self.profile,
                self.readings,
                &self.edge_checks,
                self.boundary_below,
                lower_km,
                self.end_km,
            )
            .map(|at| {
                let at = at?;
                let rise_km = self.lower.m_rise(at.height_km - lower_km, &at);
                (!rise_km.is_nan()).then_some(Sample {
                    height_km: at.height_km,
                    rise_km,
                    n: at.refractive_index,
                })
            })
            .collect::<Option<Vec<_>>>()?;
            samples.sort_by(|a, b| a.height_km.total_cmp(&b.height_km));
            Some(samples)
        });
        samples.as_deref()
    }

    /// The boundary h_i (km) of eq. 15 for i = `i` (at least 1), taken from
    /// the profile's ground: h_1 is the ground.
    fn boundary_km(&self, i: u32) -> f64 {
        self.ground_km + eq15_boundary_km(i)
    }

    /// The profile's ground (km), below which no ray of the column goes.
    pub(super) fn ground_km(&self) -> f64 {
        self.ground_km
    }

    /// The two endpoints (km) as the column places them: an endpoint within
    /// [`SIDE_ULPS`] of a listed breakpoint where the profile steps on that
    /// breakpoint, and every other where it is.
    pub(super) fn endpoints_km(&self) -> (f64, f64) {
        (self.lower.height_km(), self.upper_km)
    }

    /// The anchor that the dipping rays, and every search for them, read at
    /// the lower endpoint: at an endpoint on a listed breakpoint where the
    /// profile steps, the reading below it, which the climbing rays do not
    /// take.
    pub(super) fn dip_anchor(&self) -> &Anchor {
        &self.lower
    }

    /// M at the ground − M at the lower endpoint (km).
    pub(super) fn surface_rise_km(&self) -> f64 {
        self.surface_rise_km
    }

    /// The `i`-th check height below the lower endpoint, counted downward
    /// from 0, with M − M at the lower endpoint (km) there, found and
    /// evaluated on first use: the next lower of the eq. 15 boundaries and
    /// the edge checks (the panel edges, and both sides of each listed
    /// breakpoint).  `None` past the ground, where the profile has no
    /// point, or where its refractivity is NaN.
    fn check_below(&self, i: usize) -> Option<(f64, f64)> {
        {
            let below = self.below.borrow();
            if let (Some(&h), Some(&rise)) = (below.heights_km.get(i), below.rises_km.get(i)) {
                return Some((h, rise));
            }
        }
        self.read_below(i)
    }

    /// [`check_below`](Self::check_below) for a check height not found yet:
    /// finds and evaluates those down to it.
    #[inline(never)]
    fn read_below(&self, i: usize) -> Option<(f64, f64)> {
        let mut below = self.below.borrow_mut();
        while below.heights_km.len() <= i {
            let boundary =
                (below.next_boundary >= 1).then(|| self.boundary_km(below.next_boundary));
            let edge = below
                .next_check
                .checked_sub(1)
                .map(|j| &self.edge_checks[j]);
            let h = match (boundary, edge) {
                (None, None) => return None,
                (Some(b), Some(e)) => b.max(e.height_km),
                (Some(b), None) => b,
                (None, Some(e)) => e.height_km,
            };
            let on_boundary = boundary == Some(h);
            // The index of the boundary at `h`, where `h` is one.
            let index = below.next_boundary;
            if on_boundary {
                below.next_boundary -= 1;
            }
            let at = match edge {
                Some(e) if e.height_km == h => {
                    below.next_check -= 1;
                    *e
                }
                // Not an edge check: a boundary of eq. 15.
                _ => self.readings.boundary(self.profile, index, h)?,
            };
            let rise = self.lower.m_rise(h - self.lower.height_km(), &at);
            if rise.is_nan() {
                return None;
            }
            // The boundaries of eq. 15, in order, for the search for bends.
            if on_boundary {
                below.boundaries.push(Point {
                    height_km: h,
                    rise_km: rise,
                });
            }
            below.heights_km.push(h);
            below.rises_km.push(rise);
            below.n.push(at.refractive_index);
        }
        Some((below.heights_km[i], below.rises_km[i]))
    }

    /// The depth (km) below the lower endpoint of the virtual turning point
    /// of a climb from `anchor` (the lower endpoint's, or, on a step, the
    /// reading above it that the climbs start from) whose M_1 − c is `k_km`:
    /// where G, continued below the lower endpoint within its regime, falls
    /// to 0.
    ///
    /// The regime reaches down to the highest breakpoint at or below the lower
    /// endpoint, or to the ground.  Where G falls to 0 above that floor, the
    /// profile itself continues it, and the depth is the grazing depth of the
    /// ray that leaves at the opposite elevation: the climb is the upper leg of
    /// that dipping ray, and its integrand is smooth up to its end.  That depth
    /// is taken only where it lies at or above the floor; the search for it
    /// (`search_grazing`) finds a root that lies just above a floor whose own
    /// value belongs to the part below, or to neither part, so the floor
    /// itself, the other exact choice, stands in only should the search fail,
    /// which no call through the ITU-R P.835-7 profiles did in this crate's
    /// sweeps.  Where G is above 0 at the floor, it is continued below the
    /// floor with the floor's slope and curvature
    /// ([`Edge::continued_depth_km`]), save where n·r may fall with height
    /// between the floor and the lower endpoint (`falls_above_floor`), as above
    /// a surface duct, whose n·r at the ground lies above n·r higher up: there
    /// G can fall to 0 above the floor all the same, or pass close to it at the
    /// least n·r of a trough, and the search runs over the check heights above
    /// the floor alone (`search_grazing_above`), reading on below a root for a
    /// trough as the dips do.  A root it finds is the depth; with none, the
    /// depth below the floor stands, and the climb still takes the troughs the
    /// search passed, in whose zone it starts (`trough_rays`).  Only the
    /// accuracy depends on this depth: any depth of 0 or more is an exact
    /// change of variable.  Near the endpoint, though, the rule converges only
    /// on a depth close to the turning point's: a root taken from below a step
    /// down, a quarter of a metre deeper than a turning point a few units in
    /// the last place below the endpoint, would put the far end of the climb a
    /// kilometre off (this crate's measurement).
    ///
    /// A lower endpoint on a listed breakpoint is its own floor, and the
    /// climb takes the continuation of the part above it at once, at 0° too
    /// (`depth_above_breakpoint`).  On a breakpoint where the profile steps,
    /// the climbs start from the anchor of the reading above, which lies on
    /// the breakpoint, so this is their case wherever they have a height to
    /// climb.
    ///
    /// With the depth come how many check heights below the lower endpoint
    /// the search for the grazing depth that it may run read (see
    /// `search_grazing`), and the virtual turning point in a trough's frame,
    /// where the search put it there (`ClimbStart`).  The climb at 0°, whose
    /// turning point is the lower endpoint, reads on below it for a trough as
    /// the dips next to 0° do (`trough_under_root`).
    fn climb_depth_km(&self, anchor: &Anchor, k_km: f64) -> ClimbStart {
        let at_depth = |depth_km: f64| ClimbStart {
            depth_km,
            examined: 0,
            turning: None,
        };
        if let Some(depth_km) = self.depth_above_breakpoint(anchor, k_km) {
            return at_depth(depth_km);
        }
        if !above_zero(k_km) {
            let below = self.check(0).filter(|at| !above_zero(at.rise_km));
            let Some(_) = below else {
                return at_depth(0.0);
            };
            let (trough, examined) = self.trough_under_root(0, 0.0);
            return ClimbStart {
                examined,
                turning: trough
                    .and_then(|index| self.turn_in_trough(index, 0.0))
                    .and_then(|grazing| grazing.trough_turn()),
                ..at_depth(0.0)
            };
        }
        let lower_km = anchor.height_km();
        let below = self.edges.partition_point(|e| e.height_km() <= lower_km);
        let floor = self.edges[..below]
            .iter()
            .rev()
            .find(|e| e.breakpoint())
            .unwrap_or(&self.edges[0]);
        let g = |at: &LayerState| anchor.m_rise(at.height_km - lower_km, at) + k_km;
        let below_floor_km = floor.continued_depth_km(g);
        let to_floor_km = lower_km - floor.height_km();
        if below_floor_km <= 0.0 {
            // G of the regime falls to 0 at or above the floor, and so does
            // the grazing depth of the dip at the opposite elevation, which is
            // taken only where it lies there.
            if let Some((grazing, examined)) = self.search_grazing(k_km, Search::CLIMB) {
                if let Some(depth_km) = self
                    .depth_of(&grazing)
                    .filter(|&depth_km| depth_km <= to_floor_km)
                {
                    return ClimbStart {
                        depth_km,
                        examined,
                        turning: grazing.trough_turn(),
                    };
                }
            }
        } else if self.falls_above_floor(anchor, floor) {
            // G is above 0 at the floor, but n·r may fall with height between
            // it and the lower endpoint: G can fall to 0 above the floor, or
            // pass close to it at a trough there.  The search reads the check
            // heights above the floor alone.
            let (grazing, examined) =
                self.search_grazing_above(k_km, Search::CLIMB_ABOVE_FLOOR, floor.height_km());
            let found = grazing.and_then(|grazing| {
                let depth_km = self.depth_of(&grazing)?;
                (depth_km <= to_floor_km).then(|| (depth_km, grazing.trough_turn()))
            });
            return match found {
                Some((depth_km, turning)) => ClimbStart {
                    depth_km,
                    examined,
                    turning,
                },
                None => ClimbStart {
                    examined,
                    ..at_depth(to_floor_km + below_floor_km)
                },
            };
        }
        at_depth(to_floor_km + below_floor_km)
    }

    /// Whether n·r may fall with height somewhere between `floor`, the floor
    /// of the climbs' change of variable (see `climb_depth_km`), and the
    /// lower endpoint, as n·r reads from `anchor` at a few of the boundaries
    /// of eq. 15 between them: the first below the lower endpoint, then the
    /// boundaries 1, 3, 7, 15, … below that one, each gap twice the last,
    /// down to the floor, and the floor itself as the part of the profile
    /// above it meets it.  True where n·r at one of them does not lie below
    /// n·r at the one above it by more than the rounding.  It depends on the
    /// profile and the lower endpoint alone, and is read once per column.
    ///
    /// Where n·r rises with height between the floor and the lower endpoint,
    /// as in the ITU-R P.835-7 profiles between their breakpoints, G of a
    /// climb whose G is above 0 at the floor stays above 0 up to the lower
    /// endpoint, and the climb takes the depth below the floor.  Where it
    /// falls, as through a surface duct, G can reach 0 above the floor, or
    /// pass close to it at the least n·r of a trough there, and the climb
    /// needs the search.  A layer where n·r falls that lies between two of
    /// these boundaries, with n·r at them still decreasing downward, goes
    /// unseen.
    fn falls_above_floor(&self, anchor: &Anchor, floor: &Edge) -> bool {
        *self.falls_above_floor.get_or_init(|| {
            let lower_km = anchor.height_km();
            let floor_km = floor.height_km();
            let rise = |at: &LayerState| anchor.m_rise(at.height_km - lower_km, at);
            let margin = |at: &LayerState| {
                TROUGH_ROUNDING
                    * f64::EPSILON
                    * (at.refractive_index - 1.0).abs()
                    * (EARTH_RADIUS_KM + at.height_km)
            };
            let (mut above_rise, mut gap) = (0.0_f64, 1_u32);
            let mut i = self.boundary_below;
            while i >= 1 {
                let h_km = self.boundary_km(i);
                if h_km <= floor_km || h_km >= lower_km {
                    break;
                }
                let Some(at) = self.readings.boundary(self.profile, i, h_km) else {
                    return false;
                };
                let rise_km = rise(&at);
                // True for NaN as well.
                let below = (rise_km + margin(&at)).partial_cmp(&above_rise);
                if below != Some(std::cmp::Ordering::Less) {
                    return true;
                }
                above_rise = rise_km;
                let Some(next) = i.checked_sub(gap) else {
                    break;
                };
                (i, gap) = (next, 2 * gap);
            }
            let floor_rise = rise(&floor.state) + floor.rise_above_km;
            (floor_rise + margin(&floor.state)).partial_cmp(&above_rise)
                != Some(std::cmp::Ordering::Less)
        })
    }

    /// The troughs (see [`Trough`]) that the legs of a ray cross or start in,
    /// each with the ray's view of it, for a ray whose M_1 − c is `k_km`
    /// (from the climbs' anchor with `climbing`), whose search for its
    /// grazing height read `examined` check heights below the lower
    /// endpoint, which turns in the frame of the trough `turning` (with its
    /// turning point above that trough's least value), and whose legs reach
    /// down to `bottom_km`: every trough above the lower endpoint, and those
    /// below it that the ray's own search passed, where the legs pass their
    /// least n·r or start in the part of their zone above it.  The order of
    /// the calls, and which other rays a column has traced, leave the list as
    /// it is.  `None` where a leg would pass the least n·r of one with G at
    /// or below 0: the ray is ducted there.
    fn trough_rays(
        &self,
        k_km: f64,
        climbing: bool,
        examined: usize,
        turning: Option<(usize, f64)>,
        bottom_km: f64,
    ) -> Option<Vec<TroughRay>> {
        let troughs = self.troughs.borrow();
        let mut rays = Vec::new();
        for (index, trough) in troughs.iter().enumerate() {
            if trough.found_at.is_some_and(|at| at + 1 >= examined) {
                continue; // its search did not pass it
            }
            let g_least_km = trough.g_at_least(k_km, climbing);
            let least_height_km = trough.height_km() + trough.least_y_km;
            let pass = || TroughMap::Pass {
                scale_km: (g_least_km / trough.half_curvature).sqrt(),
            };
            let turn = |turn_km: f64| -> Option<TroughMap> {
                let at = state_at(self.profile, least_height_km + turn_km)?;
                Some(TroughMap::Turn {
                    turn_km,
                    g_turn_km: g_least_km + trough.rise(turn_km, &at),
                })
            };
            let map = match turning {
                Some((at, turn_km)) if at == index => turn(turn_km)?,
                _ if least_height_km >= bottom_km && least_height_km <= self.end_km => {
                    if !above_zero(g_least_km) {
                        return None; // ducted at the least n·r
                    }
                    pass()
                }
                _ if least_height_km < bottom_km && trough.ceiling_km > bottom_km => {
                    if above_zero(g_least_km) {
                        pass()
                    } else if !climbing {
                        continue;
                    } else if g_least_km == 0.0 {
                        TroughMap::Level {
                            from_km: bottom_km - least_height_km,
                        }
                    } else {
                        // The climb's virtual turning point, the grazing height
                        // of the dip at the opposite elevation.
                        let top_km = bottom_km - least_height_km;
                        turn(self.trough_turn(trough, g_least_km, top_km)?)?
                    }
                }
                _ => continue,
            };
            rays.push(TroughRay {
                index,
                g_least_km,
                map,
            });
        }
        Some(rays)
    }

    /// The column's edge at `height_km` where that is a listed breakpoint
    /// (below `end_km`); `None` at any other height.
    fn listed_edge_at(&self, height_km: f64) -> Option<&Edge> {
        self.edges
            .get(self.edges.partition_point(|e| e.height_km() < height_km))
            .filter(|e| e.height_km() == height_km && e.sides.is_some())
    }

    /// The rise (km) from n·r of the listed breakpoint's own value at
    /// `height_km` to n·r of the part of the profile above it, carried down
    /// to it (`Edge::rise_above_km`), where the profile steps with the own
    /// value above that part (`Edge::own_value_above_part_above`), which
    /// makes it negative; 0 at every other height.  It reads the short list
    /// of such breakpoints that `with_readings` keeps, since the search for the
    /// grazing height asks at every check height it passes.
    fn rise_to_part_above_km(&self, height_km: f64) -> f64 {
        self.own_above_part_above
            .iter()
            .find(|&&(b_km, _)| b_km == height_km)
            .map_or(0.0, |&(_, rise_km)| rise_km)
    }

    /// The anchor at the grazing height `height_km`, below the lower
    /// endpoint, where the dipping ray whose M_1 − c is `k_km` levels off, as
    /// the search for it gives that height, by an `f64` depth
    /// (`Grazing::Depth`): the profile's own state there, save on a listed
    /// breakpoint for a ray that turns in the part of the profile above it,
    /// where it is the reading of that part (`Edge::reading`), with the slope
    /// and curvature of that part as its near forms.
    ///
    /// A grazing height lands on a listed breakpoint when the root of eq. 20
    /// lies closer to it than `f64` heights resolve.  A root of the part of
    /// the profile below the breakpoint that lies below it, as close as that,
    /// is taken in the frame of the breakpoint (`Grazing::BelowBreakpoint`),
    /// so the rays given a grazing height on the breakpoint turn at it or
    /// above it, where both of their legs run in the part above.  Where the
    /// profile only changes formula there, that part and the breakpoint's own
    /// value meet, and the ray turns in that part.  Where it steps, the own
    /// value may belong to the part below or to neither part, and so need not
    /// have the value or the gradient of the part above; G of the part the
    /// root belongs to, carried to the breakpoint, is 0 within the rounding of
    /// the search, and G of the other part is off by the whole step, so the
    /// part whose G there is nearer 0 is the ray's (`turns_in_part_above`).  A
    /// leg a few units in the last place long needs the near forms, which an
    /// anchor on the own value lacks (see [`Anchor`]).  With the part above's
    /// reading, the rays on the breakpoint continue those whose grazing height
    /// is the next `f64` up.  The rays of the part below that the search puts
    /// on the breakpoint turn at it within the rounding of the search: where
    /// the own value belongs to the part below and the search, from more than
    /// a millimetre above, reads it by a difference of the refractivities,
    /// which carries that part up to half a unit in the last place above the
    /// breakpoint.  Such a ray starts from the own value, as a ray that turns
    /// on the breakpoint, and ends where the ray of the breakpoint's frame
    /// that turns on it does.  `None` where the profile has no point.
    fn grazing_anchor(&self, height_km: f64, k_km: f64) -> Option<Anchor> {
        match self.listed_edge_at(height_km) {
            Some(edge) if !edge.steps() || self.turns_in_part_above(edge, k_km) => {
                Anchor::with_state(
                    self.profile,
                    edge.reading(Side::Above)?,
                    &self.breaks_km,
                    Some(Side::Above),
                )
            }
            _ => Anchor::new(self.profile, height_km, &self.breaks_km),
        }
    }

    /// Whether the dipping ray whose M_1 − c is `k_km`, with its grazing
    /// height on the listed breakpoint `edge`, turns in the part of the
    /// profile above the breakpoint rather than in the part below: whether
    /// G of the part above, carried down to the breakpoint, lies no farther
    /// from 0 than G of the part below, carried up to it.
    fn turns_in_part_above(&self, edge: &Edge, k_km: f64) -> bool {
        let own_km = self
            .lower
            .m_rise(edge.height_km() - self.lower.height_km(), &edge.state)
            + k_km;
        (own_km + edge.rise_above_km).abs() <= (own_km + edge.rise_below_km).abs()
    }

    /// For a leg that starts at `anchor` exactly on a listed breakpoint, with
    /// M − c of `k_km` there, the depth (km) below the breakpoint of the
    /// virtual turning point of the part of the profile above it, where the
    /// leg runs; `None` for an anchor that is not on one.
    ///
    /// G of that part, carried down to the breakpoint, is G at the
    /// breakpoint's own value plus the step of n·r from that value to the
    /// part above (`Edge::rise_above_km`), and it continues below the
    /// breakpoint as [`Edge::continued_depth_km`] carries it.  From an anchor
    /// on the breakpoint's own value, G there is K.  Where the profile only
    /// changes formula there, that is the depth of a ray whose G is K at the
    /// breakpoint, 0 for a leg that starts level.  Where n·r steps up from the
    /// breakpoint's own value, a ray that leaves the breakpoint level is no
    /// longer level just above it, and a turning point at the breakpoint
    /// would leave the rule an integrand that changes over a few millimetres
    /// at the start of a panel kilometres long.  From an anchor built on a
    /// reading of one side of the breakpoint (`Edge::reading`), G at the
    /// breakpoint's own value differs from K by the step between that side
    /// and the own value, so the part above meets the breakpoint with G equal
    /// to K for the anchor of the reading above, and with the step from the
    /// side below to the side above, plus K, for the anchor of the reading
    /// below, which has no parabola above it and so takes G at the own value
    /// from the difference of the refractivities.
    fn depth_above_breakpoint(&self, anchor: &Anchor, k_km: f64) -> Option<f64> {
        let base_km = anchor.height_km();
        let edge = self.listed_edge_at(base_km)?;
        let g = |at: &LayerState| anchor.m_rise(at.height_km - base_km, at) + k_km;
        // The anchor of the reading above is that side: G there is K itself.
        // Its parabola, which starts at the breakpoint, would give the
        // breakpoint's own value no step, and a difference to that value
        // rounds, which would move a turning point on the breakpoint a hair
        // below it.
        Some(match anchor.side {
            Some(Side::Above) => edge.continued_depth_from(k_km, g),
            _ => edge.continued_depth_km(g),
        })
    }

    /// The totals of the ray that leaves the lower endpoint at the apparent
    /// elevation `elevation_deg` (−90° to 90°), with γ from `gamma`:
    /// § 2.2.1 for φ ≥ 0, the two legs of § 2.2.2 for φ < 0, each by the
    /// integral, and a straight, loss-free ray above the top.
    ///
    /// `None` for a negative elevation from the ground, for a ray that
    /// reaches the ground, for a dipping ray that meets a step of n·r it
    /// cannot level off at, for a ducted ray (G at or below 0 at a node, at
    /// the end of a leg or at a check height above the turning point, either
    /// side of a listed breakpoint included), where the profile has no point,
    /// and for a total that is not finite.
    ///
    /// From a lower endpoint on a listed breakpoint where the profile steps,
    /// a climb (0° and above) starts from the reading above the step and a
    /// dip from the reading below it (see [`Column::with_readings`]), so
    /// `elevation_deg` is measured just above the step for a climb and just
    /// below it for a dip.
    pub(super) fn totals<G: FnMut(&LayerState) -> f64>(
        &self,
        elevation_deg: f64,
        gamma: &mut G,
    ) -> Option<PathTotals> {
        let lower_km = self.lower.height_km();
        let (sin_phi, cos_phi) = sin_cos_deg(elevation_deg);
        let totals = if elevation_deg >= 0.0 {
            let (lower, least_rise_above_km) =
                self.climb.unwrap_or((self.lower, self.least_rise_above_km));
            let k_km = k_of(lower.nr_km, sin_phi, cos_phi);
            if !above_zero(least_rise_above_km + k_km) {
                return None; // ducted at a check height
            }
            let from = self.climb_depth_km(&lower, k_km);
            let climbing = self.climb.is_some();
            let rays = self.trough_rays(k_km, climbing, from.examined, from.turning, lower_km)?;
            let start = LegStart::climb(lower, elevation_deg, from.depth_km);
            let span_km = self.end_km - lower_km;
            let leg = self.leg_through(&start, span_km, self.end_km, gamma, &rays)?;
            self.to_the_endpoint(leg, start.invariant_km)?
        } else {
            if lower_km <= self.ground_km {
                return None; // no ray leaves the ground downward
            }
            let k_km = k_of(self.lower.nr_km, sin_phi, cos_phi);
            let (grazing, examined) = self.search_grazing(k_km, Search::DIP)?;
            let bottom_km = lower_km - self.depth_of(&grazing)?;
            let rays = self.trough_rays(k_km, false, examined, grazing.trough_turn(), bottom_km)?;
            self.find_bends_below(bottom_km);
            // Each leg's start, and the offsets (km) from its anchor at which
            // the two legs end: at the lower endpoint and at `end_km`.
            let (start, down_start, down_span_km, up_span_km) = match grazing {
                Grazing::Depth(depth_km) => {
                    // A grazing height that rounds to the lower endpoint's own
                    // is the endpoint as the dipping rays read it.
                    let at_endpoint = lower_km - depth_km == lower_km;
                    let grazing = if at_endpoint {
                        self.lower
                    } else {
                        self.grazing_anchor(lower_km - depth_km, k_km)?
                    };
                    let level = LegStart {
                        frame_k_km: (!at_endpoint).then_some(k_km),
                        ..LegStart::level(grazing)
                    };
                    // A grazing height on a breakpoint, which a dip too
                    // shallow for `f64` heights to resolve has from a lower
                    // endpoint on one: the leg up runs through the part of
                    // the profile above it.
                    let start = match self.depth_above_breakpoint(&grazing, 0.0) {
                        Some(depth_km) => LegStart { depth_km, ..level },
                        None => level,
                    };
                    // So does the leg down, save from a grazing height at the
                    // lower endpoint's own, which lies in the reading the dips
                    // start from: below a step there, where that leg turns at
                    // its own start.
                    let down_start = if at_endpoint { level } else { start };
                    // From a lower endpoint exactly on a listed breakpoint
                    // where the profile does not step, whose anchor stands for
                    // the side below it (see `with_readings`), a root within
                    // the near forms of that side is traced in the frame of
                    // the breakpoint, from the lower endpoint's own anchor, as
                    // a root just below a breakpoint below it is
                    // (`Grazing::BelowBreakpoint`): G there is the ray's K,
                    // and the legs read G below it on the parabola the search
                    // found the root on.  A grazing anchor a few units in the
                    // last place below the breakpoint would have near forms
                    // up to the breakpoint only, and read G at the endpoint by
                    // a difference of the refractivities, whose rounding, some
                    // 10⁻¹⁶ km, can exceed G there and leave the ray ducted.
                    let on_plain_breakpoint = self.lower.side.is_some() && self.climb.is_none();
                    if on_plain_breakpoint && !at_endpoint && depth_km < self.lower.down_span_km {
                        let start = LegStart::below_breakpoint(self.lower, k_km, depth_km);
                        (start, start, 0.0, self.end_km - lower_km)
                    } else {
                        (
                            start,
                            down_start,
                            depth_km,
                            (self.end_km - lower_km) + depth_km,
                        )
                    }
                }
                Grazing::BelowBreakpoint {
                    edge_index,
                    below_km,
                    g_km,
                } => {
                    let anchor = self.below_anchor(edge_index)?;
                    let start = LegStart::below_breakpoint(anchor, g_km, below_km);
                    let b_km = anchor.height_km();
                    (start, start, lower_km - b_km, self.end_km - b_km)
                }
                Grazing::Trough { index, turn_km } => {
                    let (anchor, g_km, least_y_km) = {
                        let troughs = self.troughs.borrow();
                        let trough = troughs.get(index)?;
                        (
                            trough.anchor,
                            trough.g_at_centre(k_km, false),
                            trough.least_y_km,
                        )
                    };
                    let start = LegStart::in_trough(anchor, g_km, least_y_km + turn_km);
                    let m_km = anchor.height_km();
                    (start, start, lower_km - m_km, self.end_km - m_km)
                }
            };
            let down = self
                .leg_through(&down_start, down_span_km, lower_km, gamma, &rays)?
                .path_totals();
            let up = if self.end_km == lower_km {
                down // a level path: both legs are the same
            } else {
                if !above_zero(self.least_rise_above_km + k_km) {
                    return None; // ducted at a check height
                }
                let leg = self.leg_through(&start, up_span_km, self.end_km, gamma, &rays)?;
                self.to_the_endpoint(leg, start.invariant_km)?
            };
            down.plus(up)
        };
        finite(totals)
    }

    /// The state a leg from `start` reads at a node `offset_km` above its
    /// anchor, at `height_km`: at the height of its anchor, of the lower
    /// endpoint or of `end_km`, the state kept there, which at an endpoint on
    /// a breakpoint where the profile steps is the reading of the side the
    /// leg runs through (a node rounds to such a height on a leg thinner than
    /// a few hundred units in the last place), and on the breakpoint a leg
    /// that turns just below it is traced from, the reading of the side the
    /// node lies on; elsewhere the profile's.  `None` where the profile has
    /// no point.
    fn state_on_leg(&self, start: &LegStart, offset_km: f64, height_km: f64) -> Option<LayerState> {
        if height_km == start.anchor.height_km() {
            match start.anchor.across {
                Some(across) if offset_km > 0.0 => Some(across.reading),
                _ => Some(start.anchor.state),
            }
        } else if height_km == self.lower.height_km() {
            Some(self.lower.state)
        } else if height_km == self.end_km {
            Some(self.end_state)
        } else {
            state_at(self.profile, height_km)
        }
    }

    /// The leg's totals, with the straight part (n = 1) from the top to an
    /// upper endpoint above it added to its central angle: the line whose
    /// lowest point lies the invariant c from the Earth's centre.  The top
    /// lies r_top − c above that point, which is G at the end of the leg, from
    /// the leg's difference form, less n·r − r at the top, (n_top − 1)·r_top,
    /// from the refractivity there: so the line continues the leg's ray to
    /// its last digits, where c itself, a product near R_E, keeps fewer.  The
    /// change of radius from the top to the endpoint is the difference of
    /// their heights.
    fn to_the_endpoint(&self, leg: LegTotals, invariant_km: f64) -> Option<PathTotals> {
        let mut totals = leg.path_totals();
        if self.r_upper_km > self.r_top_km {
            let top_above_lowest_km =
                leg.end_g_km - self.end_state.refractivity * 1e-6 * self.r_top_km;
            totals.central_angle_rad += straight_central_angle(
                invariant_km,
                self.r_top_km,
                top_above_lowest_km,
                self.r_upper_km,
                self.upper_km - self.profile.top_km(),
                StraightRun::Rising,
            )?;
        }
        Some(totals)
    }

    /// Whether n·r clearly rises with height at `height_km`, the lower
    /// endpoint or `end_km` (`false` at any other height): whether the slope
    /// of G going down that the rule for an end where n·r falls reads
    /// (`leg_through`), from G at the end and at three points a third of a
    /// millimetre apart below it, lies below −[`END_RISE_MARGIN`].  It reads
    /// the profile alone, once for each end, so that the legs whose end
    /// segment spans those points (5/3 mm or more) skip reading them; the
    /// margin keeps the rounding of G, which the legs read from their own
    /// anchors, from ever turning the answer.  Where it does rise, and n·r at
    /// the sample below the end lies higher, a least n·r lies between the two:
    /// a trough's (`add_troughs_at_the_end`).  `false` within a millimetre
    /// of the ground, and where a point below the end has no state.
    fn rises_at_end(&self, height_km: f64) -> bool {
        let (index, end) = if height_km - LINEAR_SPAN_KM < self.ground_km {
            return false; // the points would lie below the ground
        } else if height_km == self.lower.height_km() {
            (0, self.lower.state)
        } else if height_km == self.end_km {
            (1, self.end_state)
        } else {
            return false;
        };
        *self.ends_rise[index].get_or_init(|| {
            let near_km = LINEAR_SPAN_KM / 3.0;
            // M at a point less M at the end, with no difference of two
            // numbers near R_E.
            let drop = |j: f64| {
                let to_km = height_km - j * near_km;
                state_at(self.profile, to_km).map(|to| {
                    (to.refractivity - end.refractivity) * 1e-6 * (EARTH_RADIUS_KM + to_km)
                        + end.refractive_index * (to_km - height_km)
                })
            };
            let (Some(g1), Some(g2), Some(g3)) = (drop(1.0), drop(2.0), drop(3.0)) else {
                return false;
            };
            let (d1, d2, d3) = (g1, g2 - 2.0 * g1, g3 - 3.0 * g2 + 3.0 * g1);
            (d1 - 0.5 * d2 + d3 / 3.0) / near_km < -END_RISE_MARGIN
        })
    }

    /// `leg_through` across no trough, for the tests.
    #[cfg(test)]
    pub(super) fn leg<G: FnMut(&LayerState) -> f64>(
        &self,
        start: &LegStart,
        span_km: f64,
        end_height_km: f64,
        gamma: &mut G,
    ) -> Option<LegTotals> {
        self.leg_through(start, span_km, end_height_km, gamma, &[])
    }

    /// One leg from `start` up to `span_km` above its anchor, to
    /// `end_height_km`, the same height given absolutely: from the anchor, or
    /// from the start's offset below it, for a leg that turns just below a
    /// listed breakpoint (`LegStart::from_km`).
    ///
    /// The panels run between the edges strictly inside the leg.  Each is
    /// integrated in its own variable v, h = h_p + v², about the virtual
    /// turning point h_p of the regime it lies in: for the first panel the
    /// start's (0 at a turning point), for a panel above an edge that is not
    /// a breakpoint the same point, and for a panel above a breakpoint the
    /// depth at which G, continued below it, falls to 0.  Every such depth
    /// moves continuously with the ray, and each is an exact change of
    /// variable; they keep the integrand smooth across the panel even where
    /// a kink of the profile lies just above a turning point.  A panel over
    /// which G falls toward a listed breakpoint at its top, as below the
    /// least n·r of a trapping layer that lies on a breakpoint, is
    /// integrated the other way up, h = h_q − v², about the point h_q above
    /// the top where G, continued up from the part below, falls to 0: there
    /// the integrand peaks at the top, next to that least value.  No panel of
    /// a profile whose n·r rises with height below each of its breakpoints,
    /// as in the ITU-R P.835-7 profiles, takes that form.
    ///
    /// `None` where the ray is ducted at a node, at an edge (on either side
    /// of a listed breakpoint too) or at the end, and where the profile has
    /// no point.
    ///
    /// Across the zones of the troughs `rays` (see `trough_rays`), from
    /// where a leg enters a trough's zone to where it leaves it, it is
    /// integrated on panels of the trough's change of variable (`TroughMap`),
    /// [`TROUGH_STEP`] wide in its variable t and ending also at the zone's
    /// own splits and at the edges inside the zone, with G from the trough's
    /// frame: the ray's G at the least n·r plus the trough's model of n·r, or
    /// the differences of the refractivities beyond it (`Trough::rise`).  The
    /// leg is not checked for a duct at the edges inside a zone, where G is
    /// no less than at the least n·r, above 0.
    ///
    /// Elsewhere the panels also end at the heights graded about the bends
    /// the column has found (`leg_splits_km`), and a leg that starts at its
    /// anchor inside a bend's fit takes G there from the fit (`BendFit`).
    ///
    /// A leg that ends where n·r falls with height takes the rule for such an
    /// end: panels about the point above the end where G, continued up, falls
    /// to 0 as well as about the turning point (`two_sided`), ends graded
    /// toward the end from [`END_GRADING_KM`] or more, G next to the end from
    /// a cubic, and the same for each part of the profile below a listed
    /// breakpoint toward which G falls, with [`END_PANEL_MIN_KM`] as the
    /// thinnest part the end's cubic reads (see the comments below).  Where
    /// the slope of G at the end lies within [`END_LEVEL_MARGIN`] below 0 and
    /// G curves up going down, the end takes the rule's limit: no point above
    /// it, the plain panel about the turning point with G next to the end
    /// from the cubic, and the graded ends from the scale of the curvature.
    fn leg_through<G: FnMut(&LayerState) -> f64>(
        &self,
        start: &LegStart,
        span_km: f64,
        end_height_km: f64,
        gamma: &mut G,
        rays: &[TroughRay],
    ) -> Option<LegTotals> {
        // A leg traced from an anchor above its turning point (a negative
        // `from_km`) may end at the anchor itself.
        if span_km <= start.from_km.min(0.0) {
            return Some(LegTotals::empty(start.k_km));
        }
        let base_km = start.anchor.height_km();
        let (k, c) = (start.k_km, start.invariant_km);
        let mut sums = Sums::default();
        // G at a node `y` above the start: from the start's anchor, or, with
        // `frame`, the ray's K from the lower endpoint, in that endpoint's
        // frame (`BREAKPOINT_FRAME_G_KM`).
        let lower_y = self.lower.height_km() - base_km;
        // Where the leg starts at its anchor inside the fit of a bend, G at
        // the heights the fit covers comes from it (see `BendFit`).
        let fit = if start.from_km == 0.0 {
            self.fit_covering(base_km)
        } else {
            None
        };
        let g_in = |frame: Option<f64>, y: f64, at: &LayerState| match (frame, &fit) {
            (Some(k_lower), _) => self.lower.m_rise(y - lower_y, at) + k_lower,
            (None, Some(fit)) if fit.covers(base_km + y) => {
                fit.model.rise(base_km - fit.centre_km, y) + k
            }
            (None, _) => start.anchor.m_rise(y, at) + k,
        };
        let troughs = self.troughs.borrow();
        // Where the panels end, as offsets above the start, by height: the
        // edges strictly between the two ends (a leg shorter than the
        // rounding of its base's height can end where it starts, on an
        // edge), the zones the leg crosses, each from its floor to its
        // ceiling, the splits below their floors, the heights graded about
        // the bends, and, for a leg that ends where n·r falls with height,
        // the heights graded toward its end.
        let first = self
            .edges
            .partition_point(|e| e.height_km() - base_km <= start.from_km);
        let last = self
            .edges
            .partition_point(|e| e.height_km() < end_height_km)
            .max(first);
        let mut edge_stops = self.edges[first..last]
            .iter()
            .map(|edge| ((edge.height_km() - base_km).min(span_km), Stop::Edge(edge)))
            .peekable();
        // The zones and the splits, by height (stable, in the order pushed
        // where they meet); none, and nothing allocated, for a leg that
        // crosses no trough and takes no height graded about a bend.
        let mut zone_stops: Vec<(f64, Stop<'_>)> = Vec::new();
        // The ceilings of the zones the leg crosses, which bound the part of
        // the leg that the rule for an end where n·r falls reads (see below).
        let mut zone_tops_y: Vec<f64> = Vec::new();
        let mut ends_in_zone = false;
        for ray in rays {
            let trough = &troughs[ray.index];
            let from_y = (trough.floor_km - base_km).max(start.from_km);
            let to_y = (trough.ceiling_km - base_km).min(span_km);
            if to_y > from_y {
                zone_stops.push((from_y, Stop::Zone(ray, to_y)));
                zone_tops_y.push(to_y);
                ends_in_zone |= to_y == span_km;
            }
            for &split_km in &trough.apron_km {
                let y = split_km - base_km;
                if y > start.from_km && y < span_km {
                    zone_stops.push((y, Stop::Split));
                }
            }
        }
        // The panel ends about the bends the leg crosses (see `Bend`).
        for split_km in self.leg_splits_km(base_km + start.from_km, end_height_km) {
            let y = split_km - base_km;
            if y > start.from_km && y < span_km {
                zone_stops.push((y, Stop::Split));
            }
        }
        // Every leg ends at the lower endpoint or at `end_km`, whose states
        // are kept.
        let at_end = if end_height_km == self.lower.height_km() {
            self.lower.state
        } else if end_height_km == self.end_km {
            self.end_state
        } else {
            state_at(self.profile, end_height_km)?
        };
        // Where n·r falls with height at the end of the leg, as inside a
        // trapping layer or a strong inversion, G falls toward the end and
        // 1/sin φ peaks there, over a height of about G/s for a ray that
        // arrives nearly level (s the fall of G per km), or √(2G/q) where G
        // curves up going down (q its curvature) and that is less, just below
        // a least n·r.  The leg then runs every panel outside a trough's zone
        // about the point above the end where G, continued up from it, falls
        // to 0 (the rise), as well as about its own turning point
        // (`two_sided`), and ends its panels also at graded heights below the
        // end, from the smaller of those two scales (1 mm at least) down to
        // the next listed breakpoint below, where the profile's own shape
        // across the layer changes G faster than the panels would follow.
        // The slope and curvature of G at the end come from the cubic through
        // G there and at three points below it, a third of a millimetre apart
        // (a fifth of the span to the next listed breakpoint, zone or start
        // below the end, where that is less; the curvature then counts for
        // the square of the share of a third of a millimetre that spacing is,
        // which keeps the rounding of G at those points from ruling it); the
        // rise is where the quadratic they give, continued up, falls to 0
        // (`continued_depth_km`), and grows without bound as the slope falls
        // to 0, where the form tends to the plain panels.  Down to
        // `END_LEVEL_MARGIN` below 0, where G curves up going down, the end
        // takes that limit, with no rise, and keeps the graded heights and
        // the cubic; below that the least n·r lies below the end, and the leg
        // ends in the zone of the trough next to it
        // (`add_troughs_at_the_end`).  Whether the rule applies reads the
        // profile alone, and n·r of the ITU-R P.835-7 profiles rises at every
        // end, so no leg of theirs takes it (`Column::rises_at_end` answers
        // that once for each end).
        //
        // Below the end, the rule stands again at each listed breakpoint
        // toward which G falls from below, as long as the parts below them
        // fall too: each part of the profile between two such breakpoints
        // (the lowest down to the next listed breakpoint, zone or the start)
        // takes the rise and the graded heights of the cubic on the reading
        // of its own top, since a breakpoint may change the slope of n·r, and
        // G at a breakpoint below the end exceeds G at the end by the fall of
        // n·r across the parts above.  The panel just below such a breakpoint
        // is integrated about that breakpoint's own point where G falls to 0,
        // as any panel whose G falls toward a listed breakpoint at its top.
        //
        // Next to the end G is far smaller than the rounding of a difference
        // of the refractivities at `f64` heights, times the slope of n alone,
        // allows for, some 10⁻¹⁶ km: within the span of that cubic, G is read
        // from the cubic instead, whose nodes are the same heights, and which
        // carries their rounding as a smooth function.  Read by the
        // differences, the rays that arrive within 10⁻¹¹ km of level through
        // the test layers of 2 g/m³ of water vapour were up to 0.4 mm off at
        // the far end (this crate's measurement).
        //
        // A listed breakpoint less than `END_PANEL_MIN_KM` below the end, but
        // more than `SIDE_ULPS` units in the last place (a level of a table
        // that the endpoint repeats in another rounding counts as the end),
        // leaves the part of the profile the end stands in too thin for that
        // cubic.  The cubic then stands at the breakpoint, on the reading of
        // the part below it, and the rule reads the part below: its rise, its
        // graded heights and its cubic.  The sliver between the breakpoint
        // and the end is one panel of its own, with G read from the profile,
        // about the point above the end where G falls to 0 on the secant
        // through the sliver, where G falls across it by more than its
        // rounding.
        let g_end = g_in(None, span_km, &at_end);
        // The next listed breakpoint below the offset `y` (bar one within
        // `SIDE_ULPS` of the end), as an offset, and how far below `y` the
        // part of the profile the cubic may read reaches: to that
        // breakpoint, to the ceiling of a zone, or to the start of the leg.
        let reach_below = |y: f64| {
            let edge = self.edges[first..last]
                .iter()
                .rev()
                .filter(|edge| {
                    edge.sides.is_some() && !within_side_ulps(edge.height_km(), end_height_km)
                })
                .find(|edge| edge.height_km() - base_km < y);
            let edge_y = edge.map_or(f64::NEG_INFINITY, |edge| edge.height_km() - base_km);
            let floor_y = zone_tops_y
                .iter()
                .copied()
                .filter(|&top_y| top_y <= y)
                .fold(start.from_km.max(edge_y), f64::max);
            (y - floor_y, edge.filter(|_| floor_y == edge_y))
        };
        // The rule standing at the offset `y_f`, with G there `g_f`, over
        // `width` of the profile's part below it, for the panels up to
        // `top_y`; `None` where that part is too thin, or where n·r does not
        // fall with height at `y_f`, save, with `level_ok`, where its slope
        // lies within `END_LEVEL_MARGIN` of 0 and G curves up going down:
        // there the rule takes its limit as the slope falls to 0, with no
        // point above where G falls to 0 (an infinite rise).
        let frame_at =
            |y_f: f64, g_f: f64, width: f64, top_y: f64, level_ok: bool| -> Option<EndFrame> {
                if width.is_nan() || width < END_PANEL_MIN_KM {
                    return None;
                }
                let near_km = (LINEAR_SPAN_KM / 3.0).min(0.2 * width);
                let g_below = |j: f64| {
                    let y_at = y_f - j * near_km;
                    self.state_on_leg(start, y_at, base_km + y_at)
                        .map(|at| g_in(None, y_at, &at))
                };
                let (g1, g2, g3) = (g_below(1.0)?, g_below(2.0)?, g_below(3.0)?);
                // Forward differences downward from `y_f`, as in
                // `Edge::continued_depth_from`; the slope is that of G going
                // down, above 0 where G falls going up.
                let differences = [
                    g1 - g_f,
                    g2 - 2.0 * g1 + g_f,
                    g3 - 3.0 * g2 + 3.0 * g1 - g_f,
                ];
                let [d1, d2, d3] = differences;
                let slope = (d1 - 0.5 * d2 + d3 / 3.0) / near_km;
                let least_slope = if level_ok { -END_LEVEL_MARGIN } else { 0.0 };
                if !(above_zero(g_f) && slope > least_slope) {
                    return None;
                }
                let share = near_km / (LINEAR_SPAN_KM / 3.0);
                let curvature = share * share * (d2 - d3) / (near_km * near_km);
                let rise_km = if slope > 0.0 {
                    continued_depth_km(g_f, slope, curvature, slope)
                } else if curvature > 0.0 {
                    f64::INFINITY
                } else {
                    return None;
                };
                let kept = rise_km == f64::INFINITY || (y_f + rise_km).is_finite();
                kept.then_some(EndFrame {
                    y_f,
                    top_y,
                    floor_y: y_f - width,
                    g_f,
                    differences,
                    near_km,
                    rise_km,
                    curvature,
                })
            };
        let (end_width, end_edge) = reach_below(span_km);
        // The sliver above a listed breakpoint that close below the end, as
        // its offset and the rise of its own panel, where G falls across it.
        let mut sliver = None;
        // Where the rule stands: at the end, then at each listed breakpoint
        // below it toward which G falls from below, as long as the parts
        // below them fall too, by height, highest first.  Each part of the
        // profile between two such breakpoints (or below the lowest, down to
        // the next listed breakpoint, zone or the start) takes its own rise,
        // and its own heights graded toward its top: a breakpoint may change
        // the slope of n·r, and G there exceeds G at the end by the fall of
        // n·r across the parts above, so the point above it where G,
        // continued up, falls to 0, and the width of the peak of 1/sin φ
        // below it, are that part's own.
        let mut frames: Vec<EndFrame> = Vec::new();
        let mut next_edge = if ends_in_zone {
            None
        } else if end_width >= 5.0 * (LINEAR_SPAN_KM / 3.0) && self.rises_at_end(end_height_km) {
            // n·r rises with height at the end, read once for every leg that
            // ends there: the rule does not apply.
            None
        } else if end_width >= END_PANEL_MIN_KM {
            // G at the lower endpoint is the ray's K, which a leg from its
            // grazing height reads only to the rounding of the differences
            // of the refractivities, some 10⁻¹⁶ km, where n·r falls slowly
            // enough for that to move the far end by millimetres.
            let g_f = start
                .frame_k_km
                .filter(|_| end_height_km == self.lower.height_km())
                .unwrap_or(g_end);
            frames.extend(frame_at(span_km, g_f, end_width, span_km, true));
            end_edge.filter(|_| !frames.is_empty())
        } else if let Some((edge, [_, above])) = end_edge.and_then(|edge| Some((edge, edge.sides?)))
        {
            let (edge_y, y_above) = (edge.height_km() - base_km, above.height_km - base_km);
            let fall_km = g_in(None, y_above, &above) - g_end;
            let rounding_km = STEP_ROUNDING
                * f64::EPSILON
                * (at_end.refractivity * 1e-6 * (EARTH_RADIUS_KM + end_height_km)
                    + span_km.abs()
                    + base_km.abs()
                    + g_end.abs());
            let sliver_rise_km = (fall_km > rounding_km && span_km > y_above)
                .then(|| g_end * (span_km - y_above) / fall_km);
            sliver = Some((edge_y, sliver_rise_km));
            Some(edge)
        } else {
            None
        };
        while let Some((edge, [below, _])) = next_edge.and_then(|edge| Some((edge, edge.sides?))) {
            let (edge_y, y_below) = (edge.height_km() - base_km, below.height_km - base_km);
            let (width, edge_below) = reach_below(edge_y);
            let Some(frame) = frame_at(
                y_below,
                g_in(None, y_below, &below),
                width - (edge_y - y_below),
                edge_y,
                false,
            ) else {
                break;
            };
            frames.push(frame);
            next_edge = edge_below;
        }
        #[cfg(test)]
        if END_RULE_OFF.with(std::cell::Cell::get) {
            frames.clear();
            sliver = None;
        }
        for end in &frames {
            // From the smaller of the rise and the curvature's scale, 1 mm at
            // least, down to the part's floor: as n·r stops falling, the rise
            // grows without bound, and where G does not curve up too, the
            // heights move down out of the part, each where its panel has no
            // width.  The panel below a breakpoint still reads G at its
            // bottom (`Stop::Graded`), where G falls toward the breakpoint.
            let curvature_km = if end.curvature > 0.0 {
                (2.0 * end.g_f / end.curvature).sqrt()
            } else {
                f64::INFINITY
            };
            for below_km in graded_depths_km(end.rise_km, curvature_km, end.y_f - end.floor_y) {
                zone_stops.push((end.y_f - below_km, Stop::Graded));
            }
        }
        // The part of the rule a panel up to the offset `to_y` lies in; the
        // end's, below the parts that fall.
        let frame_below = |to_y: f64| {
            let index = frames.partition_point(|end| end.floor_y >= to_y);
            frames
                .get(index)
                .filter(|end| to_y <= end.top_y)
                .or_else(|| frames.first().filter(|end| end.y_f == span_km))
        };
        // One panel of `width` (km) from the offset `end_y` (km above the
        // start), about a virtual point `offset` (km) beyond that end: with
        // `dir` 1 the panel runs up from `end_y`, about a turning point that
        // far below it, h = h_p + v²; with `dir` −1 it runs down from
        // `end_y`, its top, about a point that far above it, h = h_q − v²,
        // for a panel whose G falls toward a listed breakpoint at its top.
        // The sign is exact, so each form is the same sum as written out.
        let panel = |sums: &mut Sums,
                     gamma: &mut G,
                     frame: Option<f64>,
                     end: &EndFrame,
                     end_y: f64,
                     width: f64,
                     offset: f64,
                     dir: f64| {
            let v_end = offset.sqrt();
            // v − v_end over the panel, written width / (√(o + w) + √o).
            let span_t = width / ((offset + width).sqrt() + v_end);
            let (mid, half) = (0.5 * span_t, 0.5 * span_t);
            for &(x, w) in self.quadrature.half_rule {
                for t in [mid - half * x, mid + half * x] {
                    let y = end_y + dir * t * (2.0 * v_end + t);
                    let at = self.state_on_leg(start, y, base_km + y)?;
                    let g = match end.cubic(y) {
                        Some(g) => g,
                        None => g_in(frame, y, &at),
                    };
                    if !above_zero(g) {
                        return None; // ducted, or NaN
                    }
                    let root = (g * (2.0 * c + g)).sqrt();
                    let jacobian = 2.0 * (v_end + t);
                    // dh / sin φ per unit of t, times the weight.
                    let path = half * w * jacobian * (c + g) / root;
                    sums.attenuation += path * gamma(&at);
                    sums.excess += path * at.refractivity * 1e-6;
                    sums.psi += half * w * jacobian * c / (root * (start.anchor.radius_km + y));
                }
            }
            Some(())
        };
        // One panel of `width` (km) from the offset `from_y` (km above the
        // start) about two virtual points at once: a turning point `depth`
        // below its bottom, as `panel` takes it with `dir` 1, and a point
        // `rise` above its top where G, continued up from the top, falls to
        // 0, for a panel over which G falls toward the end of the leg.  With
        // u the height above the lower point and L = depth + width + rise,
        // u = L·sin²θ, dh = L·sin 2θ dθ: next to either point G is about
        // proportional to its distance from it, and so to sin²θ or cos²θ,
        // which leaves a smooth integrand in θ at both ends of the panel.  As
        // `rise` grows without bound, the form becomes `panel`'s.
        let two_sided = |sums: &mut Sums,
                         gamma: &mut G,
                         frame: Option<f64>,
                         end: &EndFrame,
                         from_y: f64,
                         width: f64,
                         depth: f64,
                         rise: f64| {
            let l = depth + width + rise;
            let theta_from = (depth / l).sqrt().asin();
            // θ_to − θ_from, from its sine, width over the sum
            // √((depth + width)(width + rise)) + √(rise·depth), which
            // subtracts nothing.
            let span_t = (width
                / (((depth + width) * (width + rise)).sqrt() + (rise * depth).sqrt()))
            .asin();
            let theta_to = theta_from + span_t;
            let to_y = from_y + width;
            let (mid, half) = (0.5 * span_t, 0.5 * span_t);
            for &(x, w) in self.quadrature.half_rule {
                for t in [mid - half * x, mid + half * x] {
                    let theta = theta_from + t;
                    // The offset from the nearer end of the panel, in a form
                    // that keeps its digits there: u − depth is
                    // L·sin(θ − θ_from)·sin(θ + θ_from), and depth + width − u
                    // is L·sin(θ_to − θ)·sin(θ_to + θ).
                    let y = if t <= mid {
                        from_y + l * t.sin() * (theta + theta_from).sin()
                    } else {
                        to_y - l * (span_t - t).sin() * (theta_to + theta).sin()
                    };
                    let at = self.state_on_leg(start, y, base_km + y)?;
                    let g = match end.cubic(y) {
                        Some(g) => g,
                        None => g_in(frame, y, &at),
                    };
                    if !above_zero(g) {
                        return None; // ducted, or NaN
                    }
                    let root = (g * (2.0 * c + g)).sqrt();
                    let jacobian = l * (2.0 * theta).sin();
                    let path = half * w * jacobian * (c + g) / root;
                    sums.attenuation += path * gamma(&at);
                    sums.excess += path * at.refractivity * 1e-6;
                    sums.psi += half * w * jacobian * c / (root * (start.anchor.radius_km + y));
                }
            }
            Some(())
        };
        // The panels of a trough's zone from the offset `from_y` to `to_y`
        // (km above the start).
        let zone = |sums: &mut Sums, gamma: &mut G, ray: &TroughRay, from_y: f64, to_y: f64| {
            let trough = &troughs[ray.index];
            let m_km = trough.height_km();
            // Offsets above the start less this are heights above h_m.
            let shift_km = m_km - base_km;
            let y0 = trough.least_y_km;
            let (u_from, u_to) = (from_y - shift_km - y0, to_y - shift_km - y0);
            let t_to = ray.map.t_of(u_to);
            let step = self.quadrature.trough_step();
            let mut t_from = ray.map.t_of(u_from);
            // The panels end at the multiples of the step, at the zone's
            // inner splits, at the column's panel edges inside the zone, so
            // that no panel in t spans more than one of the column's, and at
            // t_to.
            let mut splits: Vec<f64> = trough
                .inner_km
                .iter()
                .copied()
                .chain(self.edges.iter().map(Edge::height_km))
                .map(|h| h - m_km - y0)
                .filter(|&u| u > u_from && u < u_to)
                .map(|u| ray.map.t_of(u))
                .collect();
            splits.sort_by(f64::total_cmp);
            let mut splits = splits.into_iter().peekable();
            let mut multiple = (t_from / step).floor();
            while t_from < t_to {
                while multiple * step <= t_from {
                    multiple += 1.0;
                }
                while splits.next_if(|&t| t <= t_from).is_some() {}
                let t_split = splits.peek().copied().unwrap_or(t_to);
                let t_next = (multiple * step).min(t_split).min(t_to);
                let (mid, half) = (0.5 * (t_from + t_next), 0.5 * (t_next - t_from));
                for &(x, w) in self.quadrature.half_rule {
                    for t in [mid - half * x, mid + half * x] {
                        let (u, dy_dt) = ray.map.at(t);
                        let y = y0 + u;
                        let at = self.state_on_leg(start, y + shift_km, m_km + y)?;
                        let g = match ray.map {
                            TroughMap::Turn { turn_km, g_turn_km }
                                if u <= 0.5 * trough.model.span_km =>
                            {
                                g_turn_km + trough.rise_above_turn(turn_km, t)
                            }
                            _ => ray.g_least_km + trough.rise(u, &at),
                        };
                        if !above_zero(g) {
                            return None; // ducted, or NaN
                        }
                        let root = (g * (2.0 * c + g)).sqrt();
                        let path = half * w * dy_dt * (c + g) / root;
                        sums.attenuation += path * gamma(&at);
                        sums.excess += path * at.refractivity * 1e-6;
                        sums.psi += half * w * dy_dt * c / (root * (trough.anchor.radius_km + y));
                    }
                }
                t_from = t_next;
            }
            Some(())
        };
        zone_stops.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut zone_stops = zone_stops.into_iter().peekable();
        // The two merged by height, an edge first where a zone starts at it.
        let stops = std::iter::from_fn(|| match (edge_stops.peek(), zone_stops.peek()) {
            (Some(edge), Some(zone)) if zone.0 < edge.0 => zone_stops.next(),
            (Some(_), _) => edge_stops.next(),
            (None, _) => zone_stops.next(),
        });
        // A panel from `from_y` up to `to_y` about the turning point `depth`
        // below it (`panel`), and, for a leg that ends where n·r falls with
        // height, also about the point above the end where G falls to 0
        // (`two_sided`): for the sliver above a breakpoint just below the
        // end, the point on its own secant, and below it the rule's.
        let plain = |sums: &mut Sums,
                     gamma: &mut G,
                     frame: Option<f64>,
                     from_y: f64,
                     to_y: f64,
                     depth: f64| {
            let rise = match sliver {
                Some((edge_y, rise)) if from_y >= edge_y => {
                    rise.map(|rise| (NO_FRAME, (span_km - to_y).max(0.0) + rise))
                }
                _ => frame_below(to_y).map(|end| (end, (end.y_f - to_y).max(0.0) + end.rise_km)),
            };
            match rise {
                // The limit of the form as the rise grows without bound: the
                // plain panel, with G next to the end from the cubic.
                Some((end, rise)) if rise == f64::INFINITY => {
                    panel(sums, gamma, frame, end, from_y, to_y - from_y, depth, 1.0)
                }
                Some((end, rise)) => {
                    two_sided(sums, gamma, frame, end, from_y, to_y - from_y, depth, rise)
                }
                None => panel(
                    sums,
                    gamma,
                    frame,
                    NO_FRAME,
                    from_y,
                    to_y - from_y,
                    depth,
                    1.0,
                ),
            }
        };
        let (mut from_y, mut depth) = (start.from_km, start.depth_km);
        // G at the bottom of the next panel, where known: the start's, then
        // each edge's own value, or G at a height graded toward the end; NaN
        // past a zone or any other split.
        let mut g_from = if start.from_km == 0.0 { k } else { 0.0 };
        let mut end_zone = None;
        // Past a listed breakpoint where G nears 0, the lower endpoint's
        // frame, for the rest of the leg.
        let mut frame = None;
        for (y, stop) in stops {
            let edge = match stop {
                Stop::Zone(ray, to_y) => {
                    if y > from_y {
                        plain(&mut sums, gamma, frame, from_y, y, depth)?;
                    }
                    zone(&mut sums, gamma, ray, y.max(from_y), to_y)?;
                    depth += to_y - from_y;
                    from_y = to_y;
                    g_from = f64::NAN;
                    end_zone = (to_y == span_km).then_some(ray);
                    continue;
                }
                Stop::Split | Stop::Graded => {
                    if y > from_y {
                        plain(&mut sums, gamma, frame, from_y, y, depth)?;
                        depth += y - from_y;
                        from_y = y;
                        end_zone = None;
                        g_from = match stop {
                            Stop::Graded => {
                                let at = self.state_on_leg(start, y, base_km + y)?;
                                g_in(frame, y, &at)
                            }
                            _ => f64::NAN,
                        };
                    }
                    continue;
                }
                Stop::Edge(edge) => edge,
            };
            if y < from_y {
                continue; // inside a zone
            }
            if y > from_y {
                // Where G falls toward a listed breakpoint at the top of the
                // panel, as it does below the least n·r of a trapping layer
                // that lies on a level of a table, 1/sin φ peaks at the top:
                // the substitution runs about the point above the top where G,
                // continued up from the part of the profile below, falls to
                // 0.  Its slope and curvature at the top come from the cubic
                // through G there (the reading of that part, 4 units in the
                // last place below) and at three points below it, spaced
                // about as far as G, carried on up at the panel's mean slope,
                // would reach 0 above the top, between 1 mm and the spacing
                // of an edge's points.
                let falling = edge.sides.and_then(|[below, _]| {
                    let y_top = below.height_km - base_km;
                    let g_top = g_in(frame, y_top, &below);
                    if !(above_zero(g_top) && g_top < g_from && y_top > from_y) {
                        return None;
                    }
                    let secant = (g_from - g_top) / (y_top - from_y);
                    let a = (g_top / secant)
                        .max(LINEAR_SPAN_KM)
                        .min(FIT_STEP_KM.min(0.2 * (y_top - from_y)));
                    let g_below = |j: f64| {
                        let y_at = y_top - j * a;
                        self.state_on_leg(start, y_at, base_km + y_at)
                            .map(|at| g_in(frame, y_at, &at))
                    };
                    let (g1, g2, g3) = (g_below(1.0)?, g_below(2.0)?, g_below(3.0)?);
                    // Forward differences downward from the top, as in
                    // `Edge::continued_depth_from`; the slope is that of G
                    // going down, above 0 where G falls going up.
                    let (d1, d2, d3) = (
                        g1 - g_top,
                        g2 - 2.0 * g1 + g_top,
                        g3 - 3.0 * g2 + 3.0 * g1 - g_top,
                    );
                    let slope = (d1 - 0.5 * d2 + d3 / 3.0) / a;
                    (slope > 0.0).then(|| {
                        let rise = continued_depth_km(g_top, slope, (d2 - d3) / (a * a), slope);
                        (rise - (y - y_top)).max(0.0)
                    })
                });
                match falling {
                    Some(rise) => {
                        panel(&mut sums, gamma, frame, NO_FRAME, y, y - from_y, rise, -1.0)?
                    }
                    None => plain(&mut sums, gamma, frame, from_y, y, depth)?,
                }
            }
            // For the legs from a grazing height, G at a step where it nears
            // 0 in the start's frame is read in the lower endpoint's, from
            // here on (`BREAKPOINT_FRAME_G_KM`).
            if frame.is_none() && start.frame_k_km.is_some() && edge.breakpoint() && edge.steps() {
                let near =
                    |y_at: f64, at: &LayerState| g_in(None, y_at, at) < BREAKPOINT_FRAME_G_KM;
                let side_near = edge
                    .sides
                    .iter()
                    .flatten()
                    .any(|at| near(at.height_km - base_km, at));
                if side_near || near(y, &edge.state) {
                    frame = start.frame_k_km;
                }
            }
            let g_on = |y_at: f64, at: &LayerState| g_in(frame, y_at, at);
            let g = g_on(y, &edge.state);
            if !above_zero(g) {
                return None; // ducted at the edge
            }
            g_from = g;
            // Both sides of a listed breakpoint, where a step of the profile
            // can put G at or below 0 over a height too thin for any node.
            for at in edge.sides.iter().flatten() {
                let y_at = at.height_km - base_km;
                if y_at > start.from_km && y_at <= span_km && !above_zero(g_on(y_at, at)) {
                    return None; // ducted just below or above the breakpoint
                }
            }
            depth = if edge.breakpoint() {
                let g_at = |at: &LayerState| g_on(at.height_km - base_km, at);
                match start.anchor.step_across_km() {
                    // The breakpoint of an anchor that carries its near forms
                    // across it: G just above it is K plus the step of n·r
                    // between the two readings, as the leg reads it there.
                    Some(step_km) if y == 0.0 => edge.continued_depth_from(step_km + k, g_at),
                    _ => edge.continued_depth_km(g_at),
                }
            } else {
                // The regime carries on: the same virtual turning point.
                depth + (y - from_y)
            };
            from_y = y;
            end_zone = None;
        }
        // Read in the lower endpoint's frame, the leg ends at its end height
        // to the unit in the last place: `span_km` is the depth the search
        // found, and the start, the grazing height as an `f64`, is rounded.
        // Where the ray passes a breakpoint that close to level, the part of
        // the leg past it adds a central angle that grows as the square root
        // of its length.
        let span_km = if frame.is_some() {
            end_height_km - base_km
        } else {
            span_km
        };
        if span_km > from_y {
            plain(&mut sums, gamma, frame, from_y, span_km, depth)?;
            end_zone = None;
        }
        // G at the end: in the frame of a trough whose zone the leg ends in.
        let g_end = match end_zone {
            Some(ray) => {
                let trough = &troughs[ray.index];
                let u = span_km - (trough.height_km() - base_km) - trough.least_y_km;
                ray.g_least_km + trough.rise(u, &at_end)
            }
            None => g_in(frame, span_km, &at_end),
        };
        if !above_zero(g_end) {
            return None;
        }
        let end_elevation_rad = (g_end * (2.0 * c + g_end)).sqrt().atan2(c);
        let Sums {
            attenuation,
            excess,
            psi,
        } = sums;
        Some(LegTotals {
            attenuation_db: attenuation,
            excess_path_length_km: excess,
            central_angle_rad: psi,
            bending_rad: start.elevation_rad - end_elevation_rad + psi,
            end_g_km: g_end,
        })
    }

    /// The depth (km) below the lower endpoint of the grazing height of the
    /// dipping ray whose M_1 − c is `k_km`: `search_grazing` without the
    /// frames of the breakpoints, the search a climb's virtual turning point
    /// takes too (`climb_depth_km`), for the tests.
    #[cfg(test)]
    pub(super) fn grazing_depth_km(&self, k_km: f64) -> Option<f64> {
        self.depth_of(&self.search_grazing(k_km, Search::DEPTH)?.0)
    }

    /// The depth (km) below the lower endpoint of the turning point that
    /// `grazing` stands for: the depth itself, or, for a turning point in a
    /// breakpoint's frame or in a trough's, the depth below the lower
    /// endpoint of the same root.
    fn depth_of(&self, grazing: &Grazing) -> Option<f64> {
        match *grazing {
            Grazing::Depth(depth_km) => Some(depth_km),
            Grazing::BelowBreakpoint {
                edge_index,
                below_km,
                ..
            } => {
                let b_km = self.edges.get(edge_index)?.height_km();
                Some((self.lower.height_km() - b_km) + below_km)
            }
            Grazing::Trough { index, turn_km } => {
                let troughs = self.troughs.borrow();
                let trough = troughs.get(index)?;
                Some((self.lower.height_km() - trough.height_km()) - (trough.least_y_km + turn_km))
            }
        }
    }

    /// The bends the column has found (see [`Bend`]), each as the middle
    /// (km) of its least span, its reach and the ramps at its ends (km), for
    /// the tests.
    #[cfg(test)]
    pub(super) fn bend_reaches_km(&self) -> Vec<BendReach> {
        self.bends
            .borrow()
            .iter()
            .map(|bend| (bend.centre_km, bend.reach_km, bend.ramps_km))
            .collect()
    }

    /// The heights (km) graded about each bend the column has found, where
    /// they lie before any leg moves them (see [`Bend`]), in the order of
    /// `bend_reaches_km`, for the tests.
    #[cfg(test)]
    pub(super) fn bend_heights_km(&self) -> Vec<Vec<f64>> {
        self.bends
            .borrow()
            .iter()
            .map(|bend| bend.splits_km.clone())
            .collect()
    }

    /// How many bends (see [`Bend`]) the column has found about the path,
    /// as it is built, for the tests.
    #[cfg(test)]
    pub(super) fn bend_count(&self) -> usize {
        self.bends.borrow().len()
    }

    /// How many bends the column has found once the dipping ray whose
    /// M_1 − c is `k_km` has searched below the lower endpoint, for the
    /// tests; `None` where the ray has no grazing height.
    #[cfg(test)]
    pub(super) fn dip_bend_count(&self, k_km: f64) -> Option<usize> {
        let (grazing, _) = self.search_grazing(k_km, Search::DIP)?;
        self.find_bends_below(self.lower.height_km() - self.depth_of(&grazing)?);
        Some(self.bend_count())
    }

    /// Where the dipping ray whose M_1 − c is `k_km` levels off, as its legs
    /// take it: `search_grazing` with the frames of the breakpoints and of the
    /// troughs, for the tests.
    #[cfg(test)]
    pub(super) fn grazing(&self, k_km: f64) -> Option<Grazing> {
        Some(self.search_grazing(k_km, Search::DIP)?.0)
    }

    /// The grazing height of eq. 20 for the ray whose M_1 − c is `k_km`, as
    /// `search` asks for it ([`Search`]): the depth d = h_1 − h_G (km) below
    /// the lower endpoint, from F(d) = M(h_1 − d) − c = 0 in its difference
    /// form, F(d) = (M(h_1 − d) − M_1) + K, or the turning point in the frame
    /// of a listed breakpoint or of a trough (`Grazing`); with how many of the
    /// check heights below the lower endpoint it read, from the first: the
    /// troughs a ray's legs take are those above the lower endpoint and those
    /// its own search passed (see `trough_rays`).
    ///
    /// The ray descends from h_1 until n·r first falls to c, so h_G is the
    /// first root going down (§ 2.2.2: the height decreases from the station
    /// to the grazing height).  The check heights below h_1, taken downward,
    /// bracket it: the first at which F ≤ 0 and the one above it (or h_1).
    /// Inside the bracket, bisection finds the root, on the geometric mean
    /// while the ends differ by more than a factor of 4, to the resolution
    /// of `f64` relative to the depth, however small; the result is the
    /// shallower end, where the ray still clears.
    ///
    /// A listed breakpoint's own value is a check height, but where the
    /// profile steps it can belong to the part of the profile below the
    /// breakpoint, or to neither part, with n·r above that of the part above
    /// (`Edge::own_value_above_part_above`).  There F of the part above,
    /// carried down to the breakpoint (`Edge::rise_above_km`), counts first:
    /// where it is at or below 0 while F at the own value is above 0, the
    /// part above reaches the invariant between the breakpoint and the check
    /// height above it, 4 units in the last place up, and bisection finds the
    /// root there, reading the profile only above the breakpoint.  A search
    /// that read on below would take a root of the part below instead: a
    /// quarter of a metre under the 15 km step of the ITU-R P.835-7 seasonal
    /// profile at 45° in summer, where the water vapour ends, for a ray that
    /// levels off within 10⁻¹⁴ km above it (this crate's measurement).
    /// Where the own value is the part above, or the profile only changes
    /// formula there, and the lower endpoint's near forms reach down to the
    /// breakpoint, every height that rounds onto it reads those near forms
    /// (`Anchor::reach_through`), so that a root of that part within half a
    /// unit in the last place of the breakpoint is found where it lies.
    ///
    /// `None` when F stays above 0 at every check height down to the ground
    /// (the ray reaches the ground first), unless it is within
    /// [`SURFACE_ROUNDING`] of 0 there, which is the grazing height at the
    /// ground; when the bracket closes on a step of the profile rather than a
    /// root (see `depth_between`); and where the profile has no point.
    ///
    /// With `Search::frames`, a root that lies below a listed breakpoint,
    /// within the span of the near forms of the part of the profile below it
    /// (1 mm, or less where the next breakpoint down is nearer), is found in
    /// the frame of that breakpoint (`Grazing::BelowBreakpoint`).
    ///
    /// In the frame of the lower endpoint the search reads the part of the
    /// profile below a breakpoint by differences of the refractivities at
    /// `f64` heights, which round by some 10⁻¹⁶ km near 10 km and move a root
    /// by up to a tenth of a unit in the last place of its height; and the
    /// legs of a ray whose grazing height is an `f64` start at that height,
    /// up to half a unit from the ray's turning point, which puts the
    /// breakpoint just above them up to half a unit nearer to or farther from
    /// the turning point than it is.  Where the profile steps there, the
    /// part of a leg between the turning point and the step adds a central
    /// angle that grows as the square root of their distance, and both
    /// errors would move the far end by millimetres between neighbouring
    /// `f64` elevations (from 5 units in the last place above the ITU-R
    /// P.835-7 global profile's steps up, up to 41 mm, this crate's
    /// measurement).
    ///
    /// In the frame of the breakpoint the root is solved in G of the part
    /// below, carried up to the breakpoint, G_b = F at the breakpoint's own
    /// value plus `Edge::rise_below_km`, and continued below it on the
    /// parabola of the anchor that stands for that side (`below_anchor`):
    /// its depth under the breakpoint, however small, keeps every digit, and
    /// the legs start there and cross the breakpoint where it lies.
    /// Where G_b is not above 0 the part below does not reach the ray's
    /// invariant at the breakpoint, and where G stays above 0 over the span
    /// the root lies deeper: the search goes on as it would without the
    /// frame.
    ///
    /// As the search passes the check heights downward, a check height where
    /// n·r is a local minimum against its neighbours is a trough's
    /// ([`Trough`]).  Where the ray's invariant lies above the trough's least
    /// n·r, the ray turns in the part of its zone above the least value,
    /// between it and the check height above it, where n·r stayed above the
    /// invariant: the check heights, spaced as the boundaries of eq. 15
    /// are, may leave out the thin span where the ray runs below it.  That
    /// root is solved in the trough's frame (`Grazing::Trough`).  Where the
    /// search finds a root between two check heights as usual, it reads on
    /// below while n·r stays at or below the invariant, as far below as the
    /// first panel above the root reaches up (`trough_under_root`): where n·r
    /// rises back above the invariant there, a trough lies just below the
    /// root, and the root, which lies in the part of its zone above the least
    /// value, is solved in its frame too.  Only with `Search::troughs_under`:
    /// the climbs, which take the depth of the root as the turning point of
    /// their change of variable alone (`climb_depth_km`), do without that
    /// search.
    ///
    /// Before any check height, a trough above the lower endpoint whose least
    /// n·r lies below it, above the first check height below it (one of
    /// `add_troughs_above` or `add_troughs_at_the_end`), is read first: where
    /// the ray's invariant lies above that least n·r, n·r falls to the
    /// invariant between the two, and the ray turns there, in the trough's
    /// frame, although n·r at every check height lies above the invariant.
    fn search_grazing(&self, k_km: f64, search: Search) -> Option<(Grazing, usize)> {
        let (grazing, examined) = self.search_grazing_above(k_km, search, f64::NEG_INFINITY);
        Some((grazing?, examined))
    }

    /// [`search_grazing`](Self::search_grazing) over the check heights above
    /// `stop_km` alone: `None` for the grazing height where F stays above 0
    /// at every one of them (or the profile has no point), with how many of
    /// them it read either way, so that a climb takes the troughs the search
    /// passed (see `trough_rays`).  Where `stop_km` lies below the ground, it
    /// is `search_grazing` itself.
    fn search_grazing_above(
        &self,
        k_km: f64,
        search: Search,
        stop_km: f64,
    ) -> (Option<Grazing>, usize) {
        let Search {
            frames,
            troughs_under: under,
        } = search;
        let lower_km = self.lower.height_km();
        // A trough above the lower endpoint whose least n·r lies below it,
        // above the first check height below it: where the ray's invariant
        // lies above that least n·r, the ray turns between the two.
        let turning = {
            let troughs = self.troughs.borrow();
            troughs
                .iter()
                .enumerate()
                .filter(|(_, trough)| {
                    trough.found_at.is_none()
                        && trough.height_km() + trough.least_y_km < lower_km
                        && !above_zero(trough.g_at_least(k_km, false))
                })
                .max_by(|(_, a), (_, b)| a.height_km().total_cmp(&b.height_km()))
                .map(|(index, _)| index)
        };
        if let Some(index) = turning {
            return (self.turn_in_trough(index, k_km), 0);
        }
        // The depth and F at the shallower end of the bracket so far.
        let mut shallower = (0.0, k_km);
        // The listed breakpoints below the lower endpoint are those before
        // this index, taken downward as the check heights pass them.
        let mut next_break = self.breaks_km.partition_point(|&b| b < lower_km);
        let mut examined = 0;
        // n·r less n·r at the lower endpoint at the two check heights above
        // this one, the lower endpoint first.
        let (mut before, mut last) = (f64::NAN, 0.0_f64);
        for i in 0.. {
            let Some((h, rise)) = self.check_below(i) else {
                break; // past the ground
            };
            if h <= stop_km {
                return (None, examined);
            }
            examined = i + 1;
            // A trough at the check height above this one: where the ray's
            // invariant lies above its least n·r, the ray turns above it.
            // Read in full only where n·r there lies below both neighbours.
            if last < before && last < rise {
                let above = if i == 1 {
                    Some(self.endpoint_check())
                } else {
                    self.check(i - 2)
                };
                let (Some(above), Some(middle)) = (above, self.check(i - 1)) else {
                    return (None, examined);
                };
                let here = self.check_at(i, h, rise);
                if let Some(index) = self.trough_at(i - 1, &above, &middle, &here) {
                    let g_least_km = {
                        let troughs = self.troughs.borrow();
                        let trough = &troughs[index];
                        trough.g_at_least(k_km, false)
                    };
                    if !above_zero(g_least_km) {
                        return (self.turn_in_trough(index, k_km), examined);
                    }
                }
            }
            (before, last) = (last, rise);
            let depth_km = lower_km - h;
            let f = rise + k_km;
            // A listed breakpoint where the profile steps with its own value
            // above the part of the profile above it: where F of that part,
            // carried down to it, is at or below 0 while F at the own value
            // is above 0, the root lies in the part above, between the
            // breakpoint and the check height above it, and the search must
            // not read on below.
            if f > 0.0 && !above_zero(f + self.rise_to_part_above_km(h)) {
                if let Some(depth_km) = self.depth_between(k_km, shallower, depth_km, nudged(h, 1))
                {
                    return (Some(Grazing::Depth(depth_km)), examined);
                }
            }
            if f > 0.0 {
                shallower = (depth_km, f);
                if frames {
                    while next_break > 0 && self.breaks_km[next_break - 1] > h {
                        next_break -= 1;
                    }
                    let on_break = next_break > 0 && self.breaks_km[next_break - 1] == h;
                    if let Some(found) =
                        on_break.then(|| self.root_below_breakpoint(h, f)).flatten()
                    {
                        return (Some(found), examined);
                    }
                }
            } else {
                let (trough, examined) = if under {
                    self.trough_under_root(i, k_km)
                } else {
                    (None, examined)
                };
                if let Some(index) = trough {
                    return (self.turn_in_trough(index, k_km), examined);
                }
                let depth_km = self.depth_between(k_km, shallower, depth_km, self.ground_km);
                return (depth_km.map(Grazing::Depth), examined);
            }
        }
        let rise = self.surface_rise_km();
        let rounding = SURFACE_ROUNDING * f64::EPSILON * (k_km + rise.abs());
        let at_ground = (lower_km > self.ground_km && rise + k_km <= rounding)
            .then_some(Grazing::Depth(lower_km - self.ground_km));
        (at_ground, examined)
    }

    /// For the check height `i` below the lower endpoint, the first at or
    /// below which n·r has fallen to a ray's invariant (F = n·r − c at or
    /// below 0, with M_1 − c = `k_km`): the trough just below the root, if
    /// the check heights below show one, and how many of them the search has
    /// read.
    ///
    /// It reads on down while F stays at or below 0, and stops at a listed
    /// breakpoint, which bounds every trough's zone, and once it lies as far
    /// below check height `i` as the first panel edge above check height
    /// i − 1 (or the lower endpoint) lies above it: a trough farther down
    /// leaves that panel's rule nearly as accurate as a profile with none
    /// (see [`LayeredAtmosphere`](super::LayeredAtmosphere)).  Where F rises
    /// above 0 again first, n·r has a least value between, the trough's.
    ///
    /// First, though, it reads F only at heights below check height `i`
    /// that lie twice as far down each, from the spacing of the check
    /// heights there: where F stays at or below 0 at all of them, as it does
    /// wherever n·r only rises with height, it reads no check height below
    /// `i`.  A trough whose part where F is above 0 again lies between two
    /// of those heights, narrower than a quarter of its depth below `i`, can
    /// go unseen.
    fn trough_under_root(&self, i: usize, k_km: f64) -> (Option<usize>, usize) {
        // Where every check height below has been read and n·r rises going
        // down nowhere from this one on, no trough lies below it (see below).
        if let Some(rising) = self.below_rising.get() {
            if rising.partition_point(|&m| m < i) == rising.len() {
                return (None, i + 1);
            }
        }
        let lower_km = self.lower.height_km();
        let Some(at) = self.check(i) else {
            return (None, i + 1);
        };
        let upper_km = if i == 0 {
            lower_km
        } else {
            self.check_below(i - 1).map_or(lower_km, |(h, _)| h)
        };
        let next_edge_km = self
            .edges
            .iter()
            .map(Edge::height_km)
            .find(|&e| e > upper_km)
            .unwrap_or(self.end_km)
            .max(upper_km);
        let limit_km = at.height_km - (next_edge_km - at.height_km);
        let floor_km = self
            .breaks_km
            .iter()
            .copied()
            .filter(|&b| b < at.height_km)
            .fold(limit_km.max(self.ground_km), f64::max);
        // Where every check height below has been read, F can rise above 0
        // again at one only where n·r rises going down between two of them,
        // from this one down to the floor: where it nowhere does, the walk
        // below would find no trough, and neither need the heights between.
        if let Some(rising) = self.below_rising.get() {
            let next = rising.get(rising.partition_point(|&m| m < i));
            let within = next
                .and_then(|&m| self.check_below(m + 1))
                .is_some_and(|(h_km, _)| h_km >= floor_km);
            if !within {
                return (None, i + 1);
            }
        }
        // n·r less n·r at the lower endpoint at those heights, read once
        // per check height `i`: the rays whose roots share it share them.
        let highest_km = {
            let mut samples = self.under_samples.borrow_mut();
            let at_i = match samples.iter().position(|(j, _)| *j == i) {
                Some(at_i) => at_i,
                None => {
                    let mut rises = Vec::new();
                    let mut below_km = (upper_km - at.height_km).max(f64::EPSILON * at.height_km);
                    loop {
                        let h_km = at.height_km - below_km;
                        if h_km < floor_km {
                            break;
                        }
                        let Some(state) = state_at(self.profile, h_km) else {
                            break;
                        };
                        rises.push(self.lower.m_rise(h_km - lower_km, &state));
                        below_km *= 2.0;
                    }
                    samples.push((i, rises.iter().copied().fold(f64::NEG_INFINITY, f64::max)));
                    samples.len() - 1
                }
            };
            samples[at_i].1
        };
        if !above_zero(highest_km + k_km) {
            return (None, i + 1);
        }
        let (mut least, mut least_rise) = (i, at.rise_km);
        for j in i + 1.. {
            let Some(next) = self.check(j) else {
                return (None, j);
            };
            if next.breakpoint_km.is_some() || next.height_km < limit_km {
                return (None, j + 1);
            }
            if above_zero(next.rise_km + k_km) {
                return (self.trough_below(least), j + 1);
            }
            if next.rise_km < least_rise {
                (least, least_rise) = (j, next.rise_km);
            }
        }
        (None, i + 1)
    }

    /// The turning point, in the frame of the trough `index`, of the ray
    /// whose M_1 − c is `k_km` and whose invariant lies above the trough's
    /// least n·r: the height above that least value where G = n·r − c, from
    /// the trough's model or the differences of the refractivities beyond
    /// it, rises to 0 (`trough_turn`).
    fn turn_in_trough(&self, index: usize, k_km: f64) -> Option<Grazing> {
        let troughs = self.troughs.borrow();
        let trough = troughs.get(index)?;
        let g_least_km = trough.g_at_least(k_km, false);
        let top_km = trough.ceiling_km - trough.height_km() - trough.least_y_km;
        let turn_km = self.trough_turn(trough, g_least_km, top_km)?;
        Some(Grazing::Trough { index, turn_km })
    }

    /// The height (km) above the least value of the model of `trough` where
    /// G = `g_least_km` + (n·r − its least value) rises to 0, going up from
    /// that least value to `top_km` above it: by bisection, to the
    /// resolution of `f64`, the higher end, where G is above 0.  `None` where
    /// G is above 0 at the least value, or not above 0 at `top_km`, or the
    /// profile has no point.
    fn trough_turn(&self, trough: &Trough, g_least_km: f64, top_km: f64) -> Option<f64> {
        let g = |u_km: f64| -> Option<f64> {
            let y_km = trough.least_y_km + u_km;
            let at = if y_km.abs() <= trough.model.span_km {
                trough.anchor.state
            } else {
                state_at(self.profile, trough.height_km() + y_km)?
            };
            Some(g_least_km + trough.rise(u_km, &at))
        };
        let (mut lo, mut hi) = (0.0, top_km);
        if above_zero(g_least_km) || !above_zero(g(hi)?) {
            return None;
        }
        for _ in 0..MAX_DEPTH_STEPS {
            let mid = lo + 0.5 * (hi - lo);
            if !(mid > lo && mid < hi) {
                break;
            }
            if above_zero(g(mid)?) {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        Some(hi)
    }

    /// For the check height `height_km` below the lower endpoint, where F of
    /// a ray is `f_km`, above 0: where it is a listed breakpoint's own value
    /// and the ray's root lies below the breakpoint within the span of the
    /// near forms of the part below, that root in the breakpoint's frame
    /// (see `search_grazing`); `None` elsewhere.
    ///
    /// The root is found by bisection on the depth under the breakpoint, on
    /// the geometric mean while the ends differ by more than a factor of 4,
    /// to the resolution of `f64` relative to that depth, and the result is
    /// the shallower end, where the ray still clears; or the deeper end,
    /// should the bisection close on the breakpoint itself, where the
    /// shallower end stays at a depth of 0.
    fn root_below_breakpoint(&self, height_km: f64, f_km: f64) -> Option<Grazing> {
        let edge_index = self.edges.partition_point(|e| e.height_km() < height_km);
        let at = self.edges.get(edge_index)?;
        if at.height_km() != height_km || at.sides.is_none() {
            return None;
        }
        // G of the part above and of the part below, each carried to the
        // breakpoint: that of the own value where the profile does not step
        // (`Edge::reading`).
        let (g_above_km, g_below_km) = if at.steps() {
            (f_km + at.rise_above_km, f_km + at.rise_below_km)
        } else {
            (f_km, f_km)
        };
        if !(above_zero(g_above_km) && above_zero(g_below_km)) {
            return None;
        }
        let anchor = self.below_anchor(edge_index)?;
        // The legs start from G of the part below, and cross the breakpoint
        // with that G plus the step of n between the anchor's two readings,
        // a difference of two refractivities (`Anchor::with_part_above`).
        // Where n·r steps down going up, G of the part above is the smaller:
        // next to the jump there it lies within the rounding of 0, and that
        // difference would round it to 0 or below for some of the rays that
        // the search lets through the part above.  There G below is taken as
        // G above less the step, so that the legs read G above as the search
        // found it, and no less than a unit in the last place above the step
        // (G above of that unit, some 4 × 10⁻²⁵ km next to 47 km, where G
        // above a few times 10⁻¹⁹ km moves the far end by 0.1 mm).
        let step_km = anchor.step_across_km()?;
        let g_km = if step_km < 0.0 {
            (g_above_km - step_km).max(nudged(-step_km, 1))
        } else {
            g_below_km
        };
        let crosses =
            above_zero(anchor.m_rise(0.0, &at.state) + g_km) && above_zero(step_km + g_km);
        if !crosses {
            return None;
        }
        let g = |below_km: f64| anchor.m_rise_below(-below_km) + g_km;
        let span_km = anchor.down_span_km;
        if !above_zero(span_km) || g(span_km) > 0.0 {
            return None; // the root lies deeper, or nowhere near
        }
        // As `depth_between`: first G_b/4, where G has only fallen by G_b if
        // M falls four times as fast as r.
        let (lo, _, hi) = bisect_depth((0.0, g_km), span_km, g_km / 4.0, |below_km| {
            Some(g(below_km))
        })?;
        Some(Grazing::BelowBreakpoint {
            edge_index,
            below_km: if lo > 0.0 { lo } else { hi },
            g_km,
        })
    }

    /// The anchor that stands for the side below the column's edge
    /// `edge_index`, a listed breakpoint: the reading of the part of the
    /// profile below it (`Edge::reading`), with that part's slope and
    /// curvature as its near forms below it, and those of the part above
    /// carried across it (`Anchor::with_part_above`), built at most once per
    /// column.  `None` for an edge that is not listed, and where the profile
    /// has no point.
    fn below_anchor(&self, edge_index: usize) -> Option<Anchor> {
        let known = self
            .below_anchors
            .borrow()
            .iter()
            .find(|&&(i, _)| i == edge_index)
            .map(|&(_, anchor)| anchor);
        if let Some(anchor) = known {
            return anchor;
        }
        let edge = self.edges.get(edge_index)?;
        let side = |side: Side| {
            Anchor::with_state(
                self.profile,
                edge.reading(side)?,
                &self.breaks_km,
                Some(side),
            )
        };
        let anchor = side(Side::Below)
            .zip(side(Side::Above))
            .map(|(below, above)| below.with_part_above(&above));
        self.below_anchors.borrow_mut().push((edge_index, anchor));
        anchor
    }

    /// The root of F in (`shallower.0`, `deeper_km`], where F is
    /// `shallower.1`, above 0, at the first and at or below 0 at the second,
    /// with the profile read no lower than `floor_km`: the ground, or, for a
    /// root in the part of the profile above a listed breakpoint whose own
    /// value belongs to another part, the first height above the breakpoint,
    /// so that a trial depth whose height rounds onto it reads the part
    /// above.
    ///
    /// `None` when F at the shallower end of the converged bracket is above
    /// [`ROOT_ROUNDING`] units of round-off: F jumps across 0 there, at a
    /// step of the profile where n·r falls by more than F going down, and no
    /// height has n·r equal to the ray's invariant.  The ray that runs level
    /// just above such a step has another invariant, and so another
    /// elevation; eq. 20 has no root for this one.
    fn depth_between(
        &self,
        k_km: f64,
        (shallower_km, f_shallower): (f64, f64),
        deeper_km: f64,
        floor_km: f64,
    ) -> Option<f64> {
        let lower_km = self.lower.height_km();
        let f = |depth_km: f64| -> Option<f64> {
            let at = state_at(self.profile, (lower_km - depth_km).max(floor_km))?;
            Some(self.lower.m_rise(-depth_km, &at) + k_km)
        };
        // From a shallow end of 0, first try K/4, where G has only fallen by
        // K if M falls four times as fast as r: a lower end for the
        // geometric mean however small the depth is.
        let (lo, f_lo, hi) = bisect_depth((shallower_km, f_shallower), deeper_km, k_km / 4.0, f)?;
        // The size of the terms of F: the depth, the height (whose rounding
        // moves n), M − c, and n·r − r at the lower endpoint (the size of
        // n·r's rounding).
        let terms_km = lo
            + (lower_km - lo).max(0.0)
            + k_km.abs()
            + self.lower.radius_km * (self.lower.state.refractive_index - 1.0).abs();
        if f_lo > ROOT_ROUNDING * f64::EPSILON * terms_km {
            return None; // a step, not a root
        }
        Some(if lo > 0.0 { lo } else { hi })
    }

    /// Every check height below the lower endpoint, downward, with M − M at
    /// the lower endpoint there, evaluating those not yet found; `None`
    /// where the profile has no point or its refractivity is NaN.
    fn all_below(&self) -> Option<Vec<Sample>> {
        if !self.read_all_below() {
            return None;
        }
        let below = self.below.borrow();
        Some(
            (0..below.heights_km.len())
                .map(|i| Sample {
                    height_km: below.heights_km[i],
                    rise_km: below.rises_km[i],
                    n: below.n[i],
                })
                .collect(),
        )
    }

    /// Reads every check height below the lower endpoint (see
    /// [`all_below`](Self::all_below)), and notes where n·r rises going
    /// down among them (`below_rising`); `false` where the profile has no
    /// point or its refractivity is NaN.
    pub(super) fn read_all_below(&self) -> bool {
        if self.below_rising.get().is_some() {
            return true;
        }
        let mut i = 0;
        while self.check_below(i).is_some() {
            i += 1;
        }
        let below = self.below.borrow();
        if below.next_check > 0 || below.next_boundary > 0 {
            return false; // stopped before the ground
        }
        let rises = &below.rises_km;
        let rising = (0..rises.len().saturating_sub(1))
            .filter(|&j| rises[j] < rises[j + 1])
            .collect();
        let _ = self.below_rising.set(rising);
        true
    }

    /// A listed breakpoint at `b_km` as an edge: the column's own, or, for
    /// one at the lower endpoint's height that is also where the legs end
    /// (a level path), one built here.  `None` where the profile has no
    /// point.
    fn listed_edge(&self, b_km: f64) -> Option<Edge> {
        if let Some(edge) = self.listed_edge_at(b_km) {
            return Some(*edge);
        }
        let next_km = self
            .breaks_km
            .iter()
            .copied()
            .find(|&h| h > b_km)
            .unwrap_or_else(|| self.profile.top_km());
        self.readings.edge(self.profile, b_km, true, true, next_km)
    }

    /// For a listed breakpoint `edge` below the lower endpoint, the drop K
    /// (km) of the ray whose invariant is n·r of the part of the profile above
    /// it, carried down to it (`Edge::rise_above_km`), with the size (km) of the
    /// terms that drop is built from: n·r of the breakpoint's own value less
    /// M_1, and the step from that value to the part above.
    fn part_above_drop_km(&self, edge: &Edge) -> (f64, f64) {
        let own_km = self
            .lower
            .m_rise(edge.height_km() - self.lower.height_km(), &edge.state);
        (
            -(own_km + edge.rise_above_km),
            own_km.abs() + edge.rise_above_km.abs(),
        )
    }

    /// For a listed breakpoint `edge` below the lower endpoint where the
    /// profile steps (`Edge::steps`) and n·r steps up going up
    /// (`Edge::step_km`), adds to `marks` the last ray above the step that
    /// the search for the highest dipping ray tries, and returns the drop K
    /// (km) at which the step gap starts: that ray's, or `k_above_km`, the
    /// drop of the ray at the check height above the breakpoint (just short
    /// of the least n·r at the check heights from there up to the lower
    /// endpoint), where it adds none.  `k_edge_km` is the drop of the ray
    /// whose invariant is n·r of the part below, carried up to the
    /// breakpoint; a ray is added only short of it.  (`dip_marks` has made
    /// the ray at `k_above_km` a mark already.)
    ///
    /// The last ray is the deepest that the integral traces from the part of
    /// the profile above the breakpoint: one that levels off on the
    /// breakpoint, where it takes that part's reading
    /// (`Column::grazing_anchor`), whose drop `step_up_drop_km` gives.  The
    /// rays between it and the ray at the check height level off in that
    /// part too, and ψ changes monotonically across them, so the scan needs
    /// no other trial ray there and finds no extremum of ψ to search.
    ///
    /// Only where it can matter: by an estimate that reads the profile
    /// alone, the rays that level off between the breakpoint and the check
    /// height reach farther than the ray at the check height by more than
    /// [`STEP_UP_REACH_KM`].  Near the lower endpoint's level the central
    /// angle of a leg grows as √K, so a ray that levels off Δh deeper, with K
    /// larger by Δh times the slope of n·r, reaches about Δh·√(r_1 / (2K))
    /// farther on each of its two legs, whatever that slope; a leg that
    /// climbs on past the lower endpoint gains less.  With Δh the span from
    /// the `f64` below the breakpoint to the check height (the rays that the
    /// search puts on the breakpoint can level off up to half a unit in the
    /// last place below it) and K at its least, `k_above_km`, that is the
    /// estimate.  Within [`LINEAR_SPAN_KM`] above the breakpoint of any step
    /// up, the ray is tried whatever the estimate: there the rays that level
    /// off next to the breakpoint are the only ones above the step that reach
    /// a band of ranges under 10 µm wide.  This crate swept that band from
    /// 1 µm to 3.2 mm above each of the 38 steps up of the ITU-R P.835-7
    /// profiles (level links, 50 ranges from 1 mm beyond the farthest of the
    /// other rays above the step to 1 mm beyond the ray on the breakpoint,
    /// 130 450 ranges in all).  Within 1 mm above the step, a scan that left
    /// the ray out returned a ray that dips through the step at 30 700 ranges
    /// above the steps whose breakpoint takes the value of the part above,
    /// and at 9 550 above the nine others (5 950 above the global profile's
    /// steps, 3 600 above 10 km in its winter profiles at 30° to 52.5°),
    /// with no other change.
    fn step_up_marks(
        &self,
        edge: &Edge,
        k_above_km: f64,
        k_edge_km: f64,
        marks: &mut Vec<DipMark>,
    ) -> f64 {
        if !(edge.steps() && edge.step_km() > 0.0) {
            return k_above_km;
        }
        let Some(k_km) = self.step_up_drop_km(edge, k_above_km) else {
            return k_above_km;
        };
        let k_km = k_km.max(k_above_km);
        if !(k_km > k_above_km && k_km < k_edge_km) {
            return k_above_km;
        }
        marks.push(DipMark::plain(k_km));
        k_km
    }

    /// The drop K (km) of the ray that `step_up_marks` tries next to the step
    /// up at `edge`, where the estimate or the distance from the breakpoint
    /// calls for it: the deepest ray that the search for the grazing height
    /// puts on the breakpoint, or on the lowest `f64` height above it, as a
    /// ray of the part of the profile above it.  `None` where both leave it
    /// out, or the profile has no point.
    ///
    /// - Where the breakpoint's own value lies above both parts
    ///   (`Edge::own_value_above_part_above`), the search reads the part above
    ///   carried down first, and a ray whose invariant lies past n·r of that
    ///   part, carried down (`part_above_drop_km`), finds no root.  The ray
    ///   lies short of that value by [`STEP_UP_ROUNDING`] units of round-off
    ///   of the terms of its drop.
    /// - Where the own value is the part below, a root in the part above
    ///   closer to the breakpoint than half a unit in the last place is put
    ///   on it; below the breakpoint the search reads the part below.  The
    ///   ray levels off just above the breakpoint, by [`STEP_UP_ROUNDING`]
    ///   units of round-off of its depth below the lower endpoint.
    /// - Where the own value is the part above, the search reads that part
    ///   at every height that rounds onto the breakpoint, down to half a unit
    ///   in the last place below it, and puts a root there on the
    ///   breakpoint.  The ray levels off at that half unit below it, short of
    ///   it by the same margin.
    ///
    /// Past these rays the search puts a ray within its rounding at the same
    /// depth, or finds no root.  The drop of the last two is M_1 − M at their
    /// depth, with the reading of the part above on the breakpoint
    /// (`Edge::side_state`), as the search evaluates it there.
    fn step_up_drop_km(&self, edge: &Edge, k_above_km: f64) -> Option<f64> {
        let [_, check] = edge.sides?;
        let b_km = edge.height_km();
        let span_km = check.height_km - nudged(b_km, -1);
        let reach_km = span_km * (2.0 * self.lower.radius_km / k_above_km).sqrt();
        // A NaN, from a drop at or below 0, does not rule the ray out.
        let far = reach_km > STEP_UP_REACH_KM || reach_km.is_nan();
        let near = self.lower.height_km() - b_km <= LINEAR_SPAN_KM;
        if !(far || near) {
            return None;
        }
        if edge.own_value_above_part_above() {
            let (carried_km, terms_km) = self.part_above_drop_km(edge);
            let rounding_km = f64::EPSILON * (terms_km + carried_km.abs());
            return Some(carried_km - STEP_UP_ROUNDING * rounding_km);
        }
        let below_km = if edge.own_value_is_part_above() {
            0.5 * (b_km - nudged(b_km, -1))
        } else {
            0.0
        };
        let depth_km = (self.lower.height_km() - b_km) + below_km;
        let clear_km = depth_km - STEP_UP_ROUNDING * f64::EPSILON * depth_km;
        Some(-self.lower.m_rise(-clear_km, &edge.side_state(Side::Above)?))
    }

    /// For a listed breakpoint at `b_km` below the lower endpoint where n·r
    /// steps up going up, the drop K (km) of the deepest ray of the part of
    /// the profile above it that the search for the highest dipping ray tries
    /// (`step_up_marks`, where its step gap starts) and the drop of the ray
    /// that levels off where the part below meets it, where the gap ends, as
    /// `dip_marks` finds them; `None` where n·r does not step up there, or
    /// the profile has no point.
    pub(super) fn step_up_gap_km(&self, b_km: f64) -> Option<(f64, f64)> {
        let below = self.all_below()?;
        let lower_km = self.lower.height_km();
        let edge = self.listed_edge(b_km)?;
        // As `dip_marks` reads them.
        let k_edge = -(self.lower.m_rise(b_km - lower_km, &edge.state) + edge.rise_below_km);
        let least_above = -below
            .iter()
            .filter(|at| at.height_km > b_km)
            .fold(0.0_f64, |least, at| least.min(at.rise_km));
        let k_above = if above_zero(least_above) {
            nudged(least_above, -SIDE_ULPS)
        } else {
            least_above
        };
        // Not a step up for NaN as well.
        (k_edge > k_above).then(|| {
            let gap_from_km = self.step_up_marks(&edge, k_above, k_edge, &mut Vec::new());
            (gap_from_km, k_edge)
        })
    }

    /// Whether the dipping ray whose M_1 − c is `k_km` levels off below the
    /// listed breakpoint at `b_km`, as the search for its grazing height
    /// finds it; `None` where it has no grazing height.
    pub(super) fn levels_off_below(&self, k_km: f64, b_km: f64) -> Option<bool> {
        let (grazing, _) = self.search_grazing(k_km, Search::DIP)?;
        let depth_km = self.depth_of(&grazing)?;
        Some(self.lower.height_km() - depth_km < b_km)
    }

    /// Whether a trough lies above the lower endpoint (see [`Trough`]), or a
    /// least n·r of the same kind on a listed breakpoint there
    /// (`least_on_a_breakpoint_above`): the climbs whose invariant exceeds its
    /// least n·r turn below it, and those just short of that pass it nearly
    /// level and reach far.
    pub(super) fn traps_climbs(&self) -> bool {
        self.troughs
            .borrow()
            .iter()
            .any(|trough| trough.found_at.is_none())
            || self.least_on_a_breakpoint_above()
    }

    /// Whether n·r has a local minimum on a listed breakpoint above the lower
    /// endpoint, up to where the legs end, where the profile only changes
    /// slope, as on the level of a table below which n·r falls with height
    /// and above which it rises: the own value of the breakpoint lies below
    /// n·r at the check heights next to it on either side (the lower
    /// endpoint's own for the first), leaving out the sides of each listed
    /// breakpoint, which lie within the rounding of its own value where it
    /// does not step.  A trough needs a least value between breakpoints, so
    /// such a corner is none; it leaves ψ finite, but just below 0° the
    /// dipping rays pass it nearly level as the climbs do, and ψ can peak
    /// there.  Never so in a profile whose n·r rises with height on both sides
    /// of each breakpoint, as in the ITU-R P.835-7 profiles.
    fn least_on_a_breakpoint_above(&self) -> bool {
        let Some(above) = self.above() else {
            return false;
        };
        let lower = Sample {
            height_km: self.lower.height_km(),
            rise_km: 0.0,
            n: self.lower.state.refractive_index,
        };
        let kept = std::iter::once(lower).chain(above.iter().copied().filter(|at| {
            self.break_near(at.height_km)
                .is_none_or(|b_km| b_km == at.height_km)
        }));
        let (mut before, mut middle): (Option<Sample>, Option<Sample>) = (None, None);
        for at in kept {
            if let (Some(a), Some(m)) = (before, middle) {
                let corner = m.rise_km < a.rise_km
                    && m.rise_km < at.rise_km
                    && self
                        .listed_edge_at(m.height_km)
                        .is_some_and(|edge| !edge.steps());
                if corner {
                    return true;
                }
            }
            (before, middle) = (middle, Some(at));
        }
        false
    }

    /// The invariant drops K = M_1 − c (km) that the search for the highest
    /// dipping ray tries besides its even steps, the step gaps among them,
    /// and the largest drop it scans to.  `None` when no dipping ray can
    /// level off above the ground (M_1 at or below n·r at every check height
    /// below the lower endpoint), or where the profile has no point.
    ///
    /// The largest drop is that of the ray whose invariant is the least n·r
    /// at the check heights below the lower endpoint: the ground's where
    /// n·r rises with height, the lowest dipping ray of the solver.  The
    /// marks:
    ///
    /// - for every listed breakpoint b at or below the lower endpoint (below
    ///   it, where the lower endpoint is on a breakpoint where the profile
    ///   steps: the dipping rays start in its side below and meet its step
    ///   only on their way up, and the marks it would give lie within the
    ///   rounding of 0: leaving it out costs a quarter of a trace less per
    ///   call, on average, over this crate's sweep of such endpoints, and
    ///   changes no result), the ray that levels off at its side below
    ///   ([`SIDE_ULPS`] below it) and the one whose invariant is the least
    ///   n·r at the check heights from b up to the lower endpoint.  A
    ///   descending ray whose invariant lies strictly between the two meets
    ///   no root of eq. 20 above b, save within the 4 units in the last place
    ///   just above it, and finds n·r below its invariant just below b: the
    ///   jump of n·r there leaves it no grazing height.  Where the second drop
    ///   is below the first, n·r steps up at b, and the drops between the two
    ///   are a step gap, which the scan does not search.  Where the profile
    ///   steps there (`Edge::steps`), the rays that level off within those
    ///   units above b, and, where b's own value is the part above, within
    ///   half a unit in the last place below b, are rays of the part above,
    ///   the deepest of those that turn above the step; from a lower endpoint
    ///   a few units in the last place above b they are most of them, and
    ///   those next to b reach farthest.  The scan tries them like any others,
    ///   with the deepest that the integral traces from the part above, one
    ///   that levels off on b, as a further mark (`step_up_marks`), and the
    ///   step gap runs from it to the ray that levels off at b's side below.
    ///   The drops inside the gap have no grazing height, save next to b
    ///   within the rounding that the search for it allows, where they level
    ///   off on b and are traced as that deepest ray.  Where, by an estimate
    ///   that reads the profile alone, those rays can reach no more than
    ///   [`STEP_UP_REACH_KM`] beyond the ray just short of the least n·r
    ///   above b (and the lower endpoint lies more than [`LINEAR_SPAN_KM`]
    ///   above b), and where b only changes formula, the step gap runs from
    ///   that ray.
    ///   Where n·r steps down at a b below the lower endpoint instead, also
    ///   the ray just past the jump of ψ there, which dips through the step,
    ///   and the jump, which the scan does not search across.  Where the
    ///   profile steps at b (`Edge::steps`), the rays whose invariant lies
    ///   between n·r of the part of the profile above b, carried down to b,
    ///   and the least n·r at the check heights above b level off just above
    ///   b.  The scan searches them like any others, with the last of them,
    ///   whose invariant is that carried value, as a further mark, and the
    ///   jump runs from that ray to the one past the jump, [`JUMP_ROUNDING`]
    ///   units of round-off beyond it.  Elsewhere the jump runs from the ray
    ///   just short of the least n·r above b to the one 4 units in the last
    ///   place of K beyond it;
    /// - where some ray is ducted at a check height above the lower endpoint,
    ///   the ray just short of the least n·r there, 4 units in the last place
    ///   of K beyond it, the first that clears every such height;
    /// - below the lower endpoint, the rays that level off where n·r has a
    ///   local minimum at the check heights (the top of a trapping layer),
    ///   and where its slope has one (the strongest gradient of a layer),
    ///   over spans of at least [`MIN_SECANT_KM`].
    ///
    /// The rays just beyond a minimum of n·r, which pass it nearly level,
    /// reach ever farther as their invariant approaches it, and those just
    /// beyond the jump next to a step down reach far and then less far as
    /// they dip deeper; the marks there and at the ray that just clears the
    /// least n·r above the lower endpoint are flagged, for the scan to search
    /// below them.
    ///
    /// Not every mark changes which ray the scan finds.  Over this crate's
    /// sweep of 28 764 calls next to the breakpoints of the ITU-R P.835-7
    /// profiles, leaving out the step gaps, or not stopping the scan at them,
    /// left every result as it was but raised the mean number of traces by
    /// half or by a third; leaving out the ray that levels off at a
    /// breakpoint's side below kept every ray but changed the last bits of
    /// 2 % of the results, since the scan then solves another bracket about
    /// the same root.
    pub(super) fn dip_marks(&self) -> Option<DipMarks> {
        let below = self.all_below()?;
        let least = below
            .iter()
            .fold(self.surface_rise_km, |least, at| least.min(at.rise_km));
        let largest_km = -least;
        if !above_zero(largest_km) {
            return None;
        }
        let lower_km = self.lower.height_km();
        let mut marks = Vec::new();
        let mut gaps = Vec::new();
        let mut jumps = Vec::new();
        let sided = self.climb.is_some();
        for &b_km in self
            .breaks_km
            .iter()
            .filter(|&&b| b < lower_km || (b == lower_km && !sided))
        {
            let edge = self.listed_edge(b_km)?;
            let [side, _] = edge.sides?;
            let k_side = -self.lower.m_rise(side.height_km - lower_km, &side);
            // The part of the profile below b, carried up to b: the rays
            // whose invariant is just below its n·r there level off within
            // the last units in the last place below b.
            let k_edge = -(self.lower.m_rise(b_km - lower_km, &edge.state) + edge.rise_below_km);
            // The least n·r above b up to the lower endpoint, whose own
            // M − M_1 is 0; b's own value, which may belong to either side,
            // stays out.  A ray whose invariant is that n·r levels off on a
            // check height, where its G is 0, which counts as ducted: the
            // mark is a few units in the last place of K short of it.
            let least_above = -below
                .iter()
                .filter(|at| at.height_km > b_km)
                .fold(0.0_f64, |least, at| least.min(at.rise_km));
            let k_above = if above_zero(least_above) {
                nudged(least_above, -SIDE_ULPS)
            } else {
                least_above
            };
            for k in [k_above, k_edge, k_side] {
                if above_zero(k) && k <= largest_km {
                    marks.push(DipMark::plain(k));
                }
            }
            if k_edge > k_above {
                // A step up: the rays whose drop lies between `k_above` and
                // that of the last ray the integral traces from the part of
                // the profile above b level off in that part, within the
                // units in the last place next to b.  The scan tries them
                // like any others, with the last of them as a mark, and the
                // step gap runs from it.  Where they can reach no farther
                // than the ray at `k_above` by more than `STEP_UP_REACH_KM`,
                // and where b only changes formula, the gap runs from
                // `k_above`.
                let gap_from_km = self.step_up_marks(&edge, k_above, k_edge, &mut marks);
                gaps.push((gap_from_km, k_edge));
            } else if b_km < lower_km && above_zero(least_above) && least_above < largest_km {
                // A step down: the rays just beyond `least_above` dip through
                // the step and level off below it, at once far from where the
                // ray just short of it levels off, so ψ jumps there.  Beyond
                // the jump ψ falls before it rises again, and can pass ψ*
                // between this mark and the next trial elevation: flagged.
                // Where the profile steps at b, the rays whose invariant lies
                // between n·r of the part of the profile above b, carried
                // down to b, and `least_above` level off just above b, as
                // `search_grazing` finds them whether b's own value belongs
                // to that part or lies above it.  They are ordinary rays, the
                // deepest of those that turn above the step, and from a
                // lower endpoint a few units in the last place above b they
                // are most of them, so the scan tries them like any other,
                // with the last of them as a mark, and skips only the jump
                // past them, by the margin of `JUMP_ROUNDING`.
                let (gap_from_km, k_jump) = if edge.steps() {
                    let (carried_km, terms_km) = self.part_above_drop_km(&edge);
                    let past_km = least_above.max(carried_km);
                    let rounding_km = f64::EPSILON * (terms_km + past_km);
                    marks.push(DipMark::plain(past_km));
                    (past_km, past_km + JUMP_ROUNDING * rounding_km)
                } else {
                    (k_above, nudged(least_above, SIDE_ULPS))
                };
                marks.push(DipMark::suspect(k_jump));
                gaps.push((gap_from_km, k_jump));
                jumps.push((gap_from_km, b_km));
            }
        }
        let k_ducted = -self.least_rise_above_km;
        if above_zero(k_ducted) && k_ducted < largest_km {
            marks.push(DipMark::suspect(nudged(k_ducted, 4)));
        }
        // The heights below the lower endpoint where n·r, or its slope, has a
        // local minimum at the check heights, spans of at least
        // [`MIN_SECANT_KM`] apart: the top of a trapping layer and the
        // strongest gradient of a layer, near which the rays that level off
        // reach farthest.
        let mut kept: Vec<Sample> = Vec::new();
        let endpoint = Sample {
            height_km: lower_km,
            rise_km: 0.0,
            n: self.lower.state.refractive_index,
        };
        for at in below.iter().rev().copied().chain([endpoint]) {
            let far_enough = kept
                .last()
                .is_none_or(|last| at.height_km - last.height_km >= MIN_SECANT_KM);
            if far_enough || at.height_km == lower_km {
                kept.push(at);
            }
        }
        let slope = |j: usize| {
            (kept[j + 1].rise_km - kept[j].rise_km) / (kept[j + 1].height_km - kept[j].height_km)
        };
        for j in 1..kept.len().saturating_sub(1) {
            let lowest_m =
                kept[j].rise_km < kept[j - 1].rise_km && kept[j].rise_km < kept[j + 1].rise_km;
            let weakest_slope =
                j + 1 < kept.len() - 1 && slope(j) < slope(j - 1) && slope(j) < slope(j + 1);
            let k_km = -kept[j].rise_km;
            if (lowest_m || weakest_slope) && above_zero(k_km) && k_km <= largest_km {
                marks.push(DipMark {
                    k_km,
                    suspect_below: lowest_m,
                    pole: false,
                });
            }
        }
        // The troughs among the check heights below the lower endpoint: where
        // n·r at one lies below that at both neighbours, as `trough_below`
        // then checks in full.
        // So are those above it whose least n·r lies below the lower
        // endpoint's: the dips just beyond it pass it on their way up, and
        // those short of it are ducted under it.
        let lower_rise = |i: usize| if i == 0 { 0.0 } else { below[i - 1].rise_km };
        let below_lower: Vec<usize> = (0..below.len().saturating_sub(1))
            .filter(|&i| {
                below[i].rise_km < lower_rise(i) && below[i].rise_km < below[i + 1].rise_km
            })
            .filter_map(|i| self.trough_below(i))
            .collect();
        let troughs = self.troughs.borrow();
        let poles = troughs
            .iter()
            .enumerate()
            .filter(|(index, trough)| trough.found_at.is_none() || below_lower.contains(index))
            .filter_map(|(_, trough)| {
                let k_km = -(trough.rise_km + trough.least_km);
                (above_zero(k_km) && k_km <= largest_km).then_some(k_km)
            })
            .collect();
        drop(troughs);
        Some(DipMarks {
            largest_km,
            marks,
            gaps,
            jumps,
            poles,
        })
    }

    /// Whether ψ, the central angle at which a dipping ray reaches the upper
    /// endpoint's height, is sure to change strictly with the elevation for
    /// the rays that level off above `floor`: every ray from the lower
    /// endpoint's own level down to the one whose K is `floor_k_km` (the
    /// lowest dipping ray, which levels off at the ground, for `None`).
    /// Where it is, no two of those rays reach the same ψ, so a ray of them
    /// that joins the endpoints has no other above it.
    ///
    /// With M = n·r and g = n / (dM/dh), the rate at which ψ changes with the
    /// invariant c is, for each leg from the grazing height up to where it
    /// ends at M_e, −g(M_e) / √(M_e² − c²) + ∫ dg / √(M² − c²) over the heights
    /// the leg passes (dg the change of g along them, a jump counted at its
    /// height).  So ψ falls strictly as c rises, and grows as the ray dips
    /// deeper, when, sampled over spans of at least [`MIN_SECANT_KM`] between
    /// the check heights:
    ///
    /// - M rises with height from the lowest grazing height to where the
    ///   upper leg ends, so that every such ray has a grazing height and no
    ///   such ray is ducted, save for steps down of n·r above the lower
    ///   endpoint that stay above M_1;
    /// - below the lower endpoint, where both legs run, g does not grow with
    ///   height (by more than [`G_ROUNDING`]) and n·r does not step, since a
    ///   step would leave some rays with no grazing height;
    /// - above it, where only the upper leg runs, the growth of g (its
    ///   increases, those across the listed breakpoints and across the top of
    ///   the profile, above which n = 1 and g = 1, included), plus a bound on
    ///   what each step down of n·r adds, stays below [`G_GROWTH_SHARE`] of g
    ///   at the lower endpoint, whose own term −g(M_1) / √(M_1² − c²) from the
    ///   lower leg outweighs every such term, 1 / √(M² − c²) being largest at
    ///   M_1.
    ///
    /// A step at the lower endpoint's own height counts as one below it, so
    /// the test fails from an endpoint on a breakpoint where the profile
    /// steps, whose dipping rays cross the step on their way up to a higher
    /// endpoint.
    ///
    /// This is this crate's sufficient test, up to the rounding slack
    /// [`G_ROUNDING`] it allows below the endpoint, and a sampled one: a layer
    /// thinner than the spacing of the check heights can go unseen, as it can
    /// for a duct.  It reads only the profile at the check heights, which the
    /// search for the grazing heights has evaluated already, and traces no
    /// ray.  Two of its terms are there for profiles unlike the ITU-R
    /// P.835-7 ones and decided nothing on the paths this crate checked,
    /// through those and through its test profiles: the one for the top of
    /// the profile (g there is above 1 wherever n falls with height), and the
    /// refusal of a span where M falls above the lower endpoint, which those
    /// paths also failed through the growth of g next to it.
    pub(super) fn dips_are_monotone(&self, floor_k_km: Option<f64>) -> bool {
        self.monotone_groups(floor_k_km, false).is_some()
    }

    /// Whether ψ changes strictly with the elevation within each group of the
    /// dipping rays that level off above `floor` (as for
    /// [`dips_are_monotone`](Self::dips_are_monotone)), where the listed
    /// breakpoints below the lower endpoint at which n·r steps up with height
    /// split those rays into groups: with those breakpoints (km), by
    /// decreasing height, where it does; `None` where it does not.
    ///
    /// Next to a step up at b below the lower endpoint the rays fall into
    /// three: those that level off above b, which never meet the step; those
    /// whose invariant lies inside the step, which have no grazing height
    /// (save the ones the search for it puts on b); and those that level off
    /// below b and pass the step on both legs.  Within each group the terms
    /// of `dips_are_monotone` apply to the heights its legs pass, and the step
    /// adds −g_−/√(M_−² − c²) + g_+/√(M_+² − c²) to the rate at which ψ changes
    /// with c for each leg that passes it (g falls to 0 and recovers across
    /// the jump of M from M_− to M_+), which is no more than
    /// (g_+ − g_−)/√(M_+² − c²), and so no more than 0 where g does not grow
    /// across the step, which the test checks as it does between any two
    /// spans below the lower endpoint.  So where the test holds with the
    /// steps up let through, ψ is monotone within each group, and its largest
    /// value in a group is that of the group's deepest ray, the one that
    /// levels off on b from the part of the profile above it.  From a lower
    /// endpoint on a breakpoint where the profile steps, whose dips start
    /// from the reading below the step, only the leg up to a higher upper
    /// endpoint crosses the step, as a step above the lower endpoint would be
    /// crossed: a step up adds no more than the growth of g across it, which
    /// the test counts above the endpoint, and a step down puts n·r above the
    /// breakpoint below that at the endpoint, so the test fails.
    pub(super) fn dips_are_monotone_by_groups(&self, floor_k_km: Option<f64>) -> Option<Vec<f64>> {
        self.monotone_groups(floor_k_km, true)
    }

    /// The test of [`dips_are_monotone`](Self::dips_are_monotone) (`by_groups`
    /// false) and of
    /// [`dips_are_monotone_by_groups`](Self::dips_are_monotone_by_groups)
    /// (true): `None` where it fails, and the steps up that split the rays
    /// into groups where it holds (none for the first).
    fn monotone_groups(&self, floor_k_km: Option<f64>, by_groups: bool) -> Option<Vec<f64>> {
        let lower_km = self.lower.height_km();
        let mut samples = self.all_below()?;
        // The deepest check height that matters: the first at or below the
        // lowest grazing height that also lies a span below the endpoint.
        let floor_km = match floor_k_km {
            None => 0.0,
            Some(k) => {
                let mut reached = false;
                samples
                    .iter()
                    .find(|at| {
                        reached |= at.rise_km + k <= 0.0;
                        reached && at.height_km <= lower_km - MIN_SECANT_KM
                    })
                    .map_or(0.0, |at| at.height_km)
            }
        };
        samples.retain(|at| at.height_km >= floor_km);
        samples.reverse();
        samples.push(Sample {
            height_km: lower_km,
            rise_km: 0.0,
            n: self.lower.state.refractive_index,
        });
        let above = self.above()?;
        samples.extend(above.iter().copied());
        if self.end_km > lower_km && samples.last().is_some_and(|at| at.height_km < self.end_km) {
            samples.push(Sample {
                height_km: self.end_km,
                rise_km: self.lower.m_rise(self.end_km - lower_km, &self.end_state),
                n: self.end_state.refractive_index,
            });
        }
        // The listed breakpoints above the floor that the legs pass or start
        // on: up to where they end, and the lower endpoint's own height.
        let breakpoints = self
            .breaks_km
            .iter()
            .filter(|&&b| b > floor_km && (b < self.end_km || b <= lower_km))
            .map(|&b| self.listed_edge(b))
            .collect::<Option<Vec<Edge>>>()?;
        let m_1 = self.lower.nr_km;
        // What a step down of n·r at a height above the lower endpoint, from
        // `rise_down` below it to `rise_up` above it (km, M − M_1), adds to
        // the growth of g at most, for g just below it: g·(M_−² − M_+²) /
        // (2(M_+² − M_1²)); `None` where M_+ is not above M_1, where rays
        // near the lower endpoint's level are ducted.
        let step_down_share = |g: f64, rise_down: f64, rise_up: f64| -> Option<f64> {
            above_zero(rise_up).then(|| {
                g * (rise_down - rise_up) * (2.0 * m_1 + rise_down + rise_up)
                    / (2.0 * rise_up * (2.0 * m_1 + rise_up))
            })
        };

        let mut steps_up_km = Vec::new();
        // A lower endpoint on a breakpoint where the profile steps: its dips
        // start from the reading below the step.
        let sided = self.climb.is_some();
        let mut next_breakpoint = breakpoints.iter().peekable();
        let mut kept: Option<Sample> = None;
        let mut g_previous: Option<f64> = None;
        let mut least_g_below = f64::INFINITY;
        let mut g_at_endpoint: Option<f64> = None;
        let mut growth = 0.0;
        for at in samples {
            // The listed breakpoints passed on the way to this height: a new
            // run of samples starts beyond each, and its step is checked.
            while let Some(edge) = next_breakpoint.next_if(|e| e.height_km() <= at.height_km) {
                let b_km = edge.height_km();
                let step_km = edge.step_km();
                // With `by_groups`, a step up below the lower endpoint splits
                // the rays into groups, and one at the lower endpoint's own
                // height, where the dips start below it, lies above them.
                let own = by_groups && sided && b_km == lower_km;
                if b_km <= lower_km && !own {
                    if step_km != 0.0 {
                        if !(by_groups && b_km < lower_km && step_km > 0.0 && edge.steps()) {
                            return None;
                        }
                        steps_up_km.push(b_km);
                    }
                } else if step_km < 0.0 {
                    let Some([down, up]) = edge.sides else {
                        return None; // not reached: `listed_edge` gives both sides
                    };
                    let rise =
                        |side: &LayerState| self.lower.m_rise(side.height_km - lower_km, side);
                    let share =
                        g_previous.and_then(|g| step_down_share(g, rise(&down), rise(&up)))?;
                    growth += share;
                }
                kept = None;
            }
            if breakpoints.iter().any(|e| e.height_km() == at.height_km) {
                continue; // a breakpoint's own value, on either side of it
            }
            let Some(from) = kept else {
                kept = Some(at);
                continue;
            };
            let span_km = at.height_km - from.height_km;
            if span_km < MIN_SECANT_KM {
                if at.height_km == lower_km {
                    kept = Some(at); // the runs below and above meet here
                }
                continue;
            }
            let slope = (at.rise_km - from.rise_km) / span_km;
            if !above_zero(slope) {
                return None; // M falls with height, or NaN
            }
            let g = 0.5 * (from.n + at.n) / slope;
            if at.height_km <= lower_km {
                if g > (1.0 + G_ROUNDING) * least_g_below {
                    return None;
                }
                least_g_below = least_g_below.min(g);
                g_at_endpoint = Some(g);
            } else if let Some(before) = g_previous {
                growth += (g - before).max(0.0);
            }
            g_previous = Some(g);
            kept = Some(at);
        }
        if self.r_upper_km > self.r_top_km {
            // Above the top n = 1: M = r and g = 1, after a step of n·r from
            // n_top·r_top down to r_top.
            let g = g_previous?;
            let rise_down = self.lower.m_rise(self.end_km - lower_km, &self.end_state);
            let rise_up = (self.r_top_km - self.lower.radius_km)
                - (self.lower.state.refractive_index - 1.0) * self.lower.radius_km;
            if rise_up < rise_down {
                growth += step_down_share(g, rise_down, rise_up)?;
            } else if !above_zero(rise_up) {
                return None;
            }
            growth += (1.0 - g).max(0.0);
        }
        let holds = g_at_endpoint.is_some_and(|g| growth < G_GROWTH_SHARE * g);
        steps_up_km.reverse();
        holds.then_some(steps_up_km)
    }
}

/// Where a dipping ray levels off, as `Column::search_grazing` finds it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum Grazing {
    /// The depth (km) of the grazing height below the lower endpoint, whose
    /// `f64` height the ray's legs start from, level.
    Depth(f64),
    /// A turning point `below_km` (km) below the listed breakpoint that is
    /// the column's edge `edge_index`, less than the span of the near forms
    /// of the part of the profile below it, for a ray whose G = M − c at that
    /// part's reading of the breakpoint is `g_km`: the legs start there, in
    /// the frame of the breakpoint.
    BelowBreakpoint {
        /// The index of the breakpoint among the column's edges.
        edge_index: usize,
        /// The depth (km) of the turning point below the breakpoint.
        below_km: f64,
        /// G (km) of the part below, carried up to the breakpoint.
        g_km: f64,
    },
    /// A turning point in the zone of a trough above its least n·r, for a ray
    /// whose invariant lies above that least value (see [`Trough`]): the
    /// legs start there, in the frame of the trough.
    Trough {
        /// The index of the trough among the column's.
        index: usize,
        /// The height (km) of the turning point above the model's least
        /// value.
        turn_km: f64,
    },
}

impl Grazing {
    /// For a turning point in a trough's frame, the trough's index and the
    /// height (km) of the turning point above its least value.
    fn trough_turn(&self) -> Option<(usize, f64)> {
        match *self {
            Self::Trough { index, turn_km } => Some((index, turn_km)),
            _ => None,
        }
    }
}

/// What [`Column::dip_marks`] gives the search for the highest dipping ray.
#[derive(Debug, Clone, PartialEq)]
pub(super) struct DipMarks {
    /// The largest invariant drop K = M_1 − c (km) of a dipping ray that can
    /// level off above the ground.
    pub(super) largest_km: f64,
    /// The rays that level off at the sides of a listed breakpoint, next to
    /// a step up or a step down there, at a minimum of n·r or of its slope
    /// below the lower endpoint, or that just clear the least n·r above it.
    pub(super) marks: Vec<DipMark>,
    /// The spans of drops the scan does not search, each as the drops (km)
    /// at its upper and at its lower side: the step gaps, from the last ray
    /// the scan tries above a step up to the ray that levels off at its side
    /// below, and the jumps of ψ next to a step down, from the last ray the
    /// scan tries above the step to the ray just past the jump.
    ///
    /// The drops inside a step gap have no grazing height, save within the
    /// rounding that the search for it allows next to the breakpoint, and
    /// those are traced as the ray that levels off on the breakpoint, from
    /// the part of the profile above it: the deepest ray tried above the
    /// step, or one that ends where it does.  Where the gap runs from the ray
    /// at the check height above the breakpoint, it also holds the rays that
    /// level off between the two, left out where they can reach no more than
    /// `STEP_UP_REACH_KM` beyond that ray (see `Column::step_up_marks`).
    pub(super) gaps: Vec<(f64, f64)>,
    /// The drops (km) at which the least n·r of a trough (see [`Trough`]) is
    /// the ray's invariant, for each trough below the lower endpoint and
    /// each above it whose least n·r lies below n·r there: the rays on
    /// either side pass it nearly level, turning just above it or passing
    /// just below its invariant (above the lower endpoint, only the latter,
    /// the others being ducted), and reach ever farther toward it.  The scan
    /// closes in on each from both sides (`highest_dip`).
    pub(super) poles: Vec<f64>,
    /// For each jump of ψ next to a step down among `gaps`, the drop (km) at
    /// its upper side and the height (km) of the breakpoint: the scan looks
    /// for the first ray past the jump, the one that levels off just below
    /// the breakpoint, where the ray at the jump's lower side falls short of
    /// ψ* (`highest_dip`).  The rays past the jump reach the farther the
    /// nearer they pass level to the breakpoint's side above, as the square
    /// root of G there.
    pub(super) jumps: Vec<(f64, f64)>,
}

/// One ray that the search for the highest dipping ray tries besides its
/// even steps.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) struct DipMark {
    /// Its invariant drop K = M_1 − c (km).
    pub(super) k_km: f64,
    /// Whether the rays just below it (the next larger drops) may reach far
    /// farther than it, or fall back past ψ* before the next trial ray: those
    /// that pass a minimum of n·r nearly level, below or above the lower
    /// endpoint, and those just beyond the jump next to a step down.
    pub(super) suspect_below: bool,
    /// Whether this is a pole (see `DipMarks::poles`).
    pub(super) pole: bool,
}

impl DipMark {
    /// A mark with nothing to search below it.
    pub(super) fn plain(k_km: f64) -> Self {
        Self {
            k_km,
            suspect_below: false,
            pole: false,
        }
    }

    /// A pole (see `DipMarks::poles`).
    pub(super) fn pole(k_km: f64) -> Self {
        Self {
            pole: true,
            ..Self::plain(k_km)
        }
    }

    /// A mark below which the scan searches.
    fn suspect(k_km: f64) -> Self {
        Self {
            suspect_below: true,
            ..Self::plain(k_km)
        }
    }
}

/// Whether `x` is above 0: false for 0, for anything below and for NaN, so
/// that a NaN in G, K or a rise counts as a ray the method does not cover.
pub(super) fn above_zero(x: f64) -> bool {
    x > 0.0
}

#[cfg(test)]
mod tests {
    use super::{
        BEND_POINTS, BendModel, Column, Edge, Quadrature, SIDE_ULPS, TroughMap, graded_depths_km,
        nudged,
    };
    use crate::atmosphere::{ProfilePoint, VerticalProfile};
    use crate::p676::TabulatedProfile;

    /// Every level that a `TabulatedProfile` lists is a breakpoint where
    /// the profile only changes slope: `Edge::steps` is false there, the
    /// rises of n·r from its own value to both sides are 0, and a lower
    /// endpoint 3 units in the last place from a level keeps its own height.
    /// The tables: a sounding with an inversion of 5.8 K and 9.5 g/m³ over
    /// 20 m (across which n·r falls with height by 29 km per km at its foot
    /// and 11 at its top, against a rise of about 0.8 km per km below it),
    /// water vapour that ends at a dry level and starts again above it, and
    /// 400 levels with noise in T, P and ρ.
    ///
    /// **Why:** the layered model moves an endpoint within [`SIDE_ULPS`] of
    /// a breakpoint where the profile steps onto it, reads the two sides
    /// there, and starts its climbs and its dips from different readings; a
    /// level of a table, where n·r is continuous and only its slope changes,
    /// must not be taken for one.  An interpolation with a jump at the
    /// levels fails here: water vapour held at the moist level's value up to
    /// the dry one, or put to 0 across the whole interval, makes n·r step by
    /// some 160 m at a level of the second table.
    #[test]
    fn a_level_of_a_table_is_no_step() {
        let level = |t: f64, p: f64, rho: f64| ProfilePoint {
            temperature_k: t,
            pressure_hpa: p,
            water_vapour_density_g_m3: rho,
        };
        let sounding = TabulatedProfile::new(
            vec![0.0, 0.3, 0.8, 0.82, 1.2, 3.0, 8.0],
            vec![
                level(298.0, 1_013.0, 18.0),
                level(295.5, 978.0, 16.8),
                level(291.2, 922.0, 15.5),
                level(297.0, 920.0, 6.0),
                level(295.5, 877.0, 4.2),
                level(283.0, 700.0, 2.2),
                level(248.0, 355.0, 0.25),
            ],
        )
        .unwrap();
        let dry_between = TabulatedProfile::new(
            vec![0.0, 2.0, 4.0, 6.0, 8.0],
            vec![
                level(290.0, 1_000.0, 8.0),
                level(275.0, 790.0, 4.0),
                level(262.0, 610.0, 0.0),
                level(248.0, 470.0, 0.0),
                level(236.0, 360.0, 1.0),
            ],
        )
        .unwrap();
        // 400 levels to 20 km, with noise of ±0.3 K, ±0.02 % and ±5 %.
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut noise = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (state >> 11) as f64 / (1_u64 << 53) as f64 * 2.0 - 1.0
        };
        let heights: Vec<f64> = (0..400).map(|j| 0.05 * f64::from(j)).collect();
        let points = heights
            .iter()
            .map(|&h| {
                level(
                    288.15 - 6.5 * h + 0.3 * noise(),
                    1_013.25 * (-h / 7.6).exp() * (1.0 + 2e-4 * noise()),
                    7.5 * (-h / 2.0).exp() * (1.0 + 0.05 * noise()),
                )
            })
            .collect();
        let noisy = TabulatedProfile::new(heights, points).unwrap();
        for (name, table) in [
            ("sounding", &sounding),
            ("dry between", &dry_between),
            ("noisy", &noisy),
        ] {
            let listed = table.breakpoints_km();
            assert_eq!(listed.len(), table.level_count() - 2, "{name}");
            for (j, &b_km) in listed.iter().enumerate() {
                let next_km = table.heights_km()[j + 2];
                let edge = Edge::new(table, b_km, true, true, next_km).unwrap();
                assert!(!edge.steps(), "{name}: {b_km} km steps");
                assert_eq!(
                    (edge.rise_above_km, edge.rise_below_km),
                    (0.0, 0.0),
                    "{name}: {b_km} km"
                );
                for ulps in [-(SIDE_ULPS - 1), SIDE_ULPS - 1] {
                    let lower_km = nudged(b_km, ulps);
                    let column =
                        Column::new(table, Quadrature::STANDARD, lower_km, lower_km + 1.0).unwrap();
                    assert_eq!(column.endpoints_km().0, lower_km, "{name}: {b_km} km");
                }
            }
        }
    }

    /// `ChebyshevFit::rise`, the rise of a fit from one height to another by
    /// the recurrence of the differences of the Chebyshev polynomials: for the
    /// fit of degree 32 of a bend, to a smooth step 20 m wide over a span of
    /// ±40 m, rises of a tenth to all of the span from a third of the span
    /// below the centre to a third above equal the difference of the fit's
    /// values to 10⁻¹³ of the largest value, and rises of 10⁻¹² to 10⁻⁴ of the
    /// span equal the sum of the fit's Taylor series about the lower height,
    /// the first two terms of which alone keep their digits there, to 10⁻¹²
    /// of the rise.
    ///
    /// **Why:** the legs that start inside a bend's fit take G from this rise,
    /// a rise of a millimetre in a span of tens of metres next to the turning
    /// point among them.  A recurrence that drove the differences with
    /// T_k(x) where T_k(x + δ) belongs, or left that term out, gives the rise
    /// of another polynomial; the difference of two values of the series
    /// rounds by a unit of their size, which next to the turning point is a
    /// large share of G.
    #[test]
    fn the_rise_of_a_fit_keeps_its_digits() {
        let span_km = 0.04;
        let step = |y: f64| 0.3 * y + 0.038 / (1.0 + (y / 0.02).exp());
        let values: [f64; BEND_POINTS] =
            std::array::from_fn(|j| step(BendModel::points_km(span_km)[j]));
        let fit = BendModel::new(span_km, &values);
        let largest_km = values.iter().fold(0.0_f64, |a, v| a.max(v.abs()));
        for from in [-1.0 / 3.0, 0.0, 1.0 / 3.0] {
            let from_km = from * span_km;
            for share in [0.1, 0.3, 0.6, 1.0] {
                let rise_km = share * span_km;
                let got = fit.rise(from_km, rise_km);
                let values_km = fit.value(from_km + rise_km) - fit.value(from_km);
                assert!(
                    (got - values_km).abs() <= 1e-13 * largest_km,
                    "{from_km} + {rise_km}: {got:e} against {values_km:e}"
                );
            }
            let taylor = fit.taylor(from_km);
            for exponent in -12..=-4 {
                let rise_km = 10_f64.powi(exponent) * span_km;
                let series: f64 = taylor
                    .iter()
                    .enumerate()
                    .skip(1)
                    .rev()
                    .fold(0.0, |sum, (k, &term)| sum + term * rise_km.powi(k as i32));
                let got = fit.rise(from_km, rise_km);
                assert!(
                    (got / series - 1.0).abs() <= 1e-12,
                    "{from_km} + {rise_km}: {got:e} against {series:e}"
                );
            }
        }
    }

    /// Each change of variable a leg takes across a trough's zone
    /// (`TroughMap`: u = s·sinh t, u_G·cosh t and u_0·eᵗ) inverts: from 10⁻³
    /// to 20 in t, `t_of` gives back t from the height `at` gives, to 10⁻⁹
    /// of t (the rounding of u − u_G next to the turning point of the
    /// second); and up to t = 5, du/dt, which weights the nodes, meets the
    /// identity of each map: (du/dt)² − u² = s², u² − (du/dt)² = u_G² and
    /// du/dt = u, to 10⁻⁹.
    ///
    /// **Why:** a leg integrates each zone between the t of its ends and of
    /// its splits, found by `t_of`, while its nodes take their heights from
    /// `at`; an inverse that is off puts the panels over the wrong span of
    /// heights.  Taking acosh(1 + w) as asinh(√(w·(1 + w))), for one, moves
    /// the central angle of the rays that turn just above the elevated duct
    /// of the tests by up to 12 % (this crate's measurement), and a finer
    /// rule, which shares the maps, repeats such an error.  A du/dt that is
    /// off weights every node of the zone wrongly, in both rules alike.
    #[test]
    fn the_changes_of_variable_about_a_trough_invert() {
        let maps = [
            TroughMap::Pass { scale_km: 3e-4 },
            TroughMap::Turn {
                turn_km: 2e-3,
                g_turn_km: 0.0,
            },
            TroughMap::Level { from_km: 1e-4 },
        ];
        for map in maps {
            for t in [1e-3, 0.1, 1.0, 5.0, 20.0] {
                let (u_km, du_dt) = map.at(t);
                let back = map.t_of(u_km);
                assert!((back - t).abs() <= 1e-9 * t, "{map:?} at {t}: {back}");
                let (identity, expected) = match map {
                    TroughMap::Pass { scale_km } => {
                        (du_dt * du_dt - u_km * u_km, scale_km * scale_km)
                    }
                    TroughMap::Turn { turn_km, .. } => {
                        (u_km * u_km - du_dt * du_dt, turn_km * turn_km)
                    }
                    TroughMap::Level { .. } => (du_dt, u_km),
                };
                if t <= 5.0 {
                    assert!(
                        (identity / expected - 1.0).abs() <= 1e-9,
                        "{map:?} at {t}: {identity:e} against {expected:e}"
                    );
                }
            }
        }
    }

    /// Over a table whose lowest level, its ground, lies at 1.5 km, the
    /// column counts the boundaries of eq. 15 and the fixed panel edges from
    /// the ground: the check heights below a lower endpoint at 2 km fall
    /// strictly from the highest boundary below it, counted from the ground,
    /// to the ground itself, and include 1.5 km plus the 10 cm and 20.1 cm
    /// of eq. 15; nothing below the ground is read.  The fixed edges include
    /// the halvings 187.5 m and 375 m above the ground and 6 km above it,
    /// 7.5 km.  Over the same levels shifted down to 0 km, the fixed edges
    /// are the same ones, 1.5 km lower.
    ///
    /// **Why:** § 5 item 5 puts the start of the layers at the height of the
    /// surface, where the layers of eq. 14 are 10 cm thick, and the check
    /// heights and the halved panels near the ground are there to resolve
    /// what lies just above the ground, as a surface duct does.  Counted from
    /// mean sea level, the check heights next to a ground at 1.5 km lie some
    /// 15 m apart, and the halved panels sit below it, where the table has
    /// no state.  A column whose panel edges, lattice of eq. 15, halvings or
    /// multiples of the panel spacing, or merge of the edges with the
    /// breakpoints, counted from sea level would fail these comparisons.
    #[test]
    fn the_boundaries_and_the_panel_edges_count_from_the_ground() {
        use super::eq15_boundary_km;
        let rows = |shift_km: f64| -> TabulatedProfile {
            let heights: Vec<f64> = [1.5, 2.3, 3.0, 5.0, 10.0, 20.0, 40.0]
                .iter()
                .map(|h| h - shift_km)
                .collect();
            let points = [
                (287.0, 845.0, 6.0),
                (282.0, 770.0, 4.3),
                (277.0, 701.0, 3.1),
                (264.0, 540.0, 1.2),
                (231.0, 265.0, 0.1),
                (217.0, 55.0, 0.0),
                (250.0, 3.0, 0.0),
            ]
            .map(|(t, p, rho)| ProfilePoint {
                temperature_k: t,
                pressure_hpa: p,
                water_vapour_density_g_m3: rho,
            });
            TabulatedProfile::new(heights, points.to_vec()).unwrap()
        };
        let (raised, at_sea) = (rows(0.0), rows(1.5));
        assert_eq!(raised.surface_km(), 1.5);
        let column = Column::new(&raised, Quadrature::STANDARD, 2.0, 2.0).unwrap();
        let mut below = Vec::new();
        for i in 0.. {
            match column.check_below(i) {
                Some((h, _)) => below.push(h),
                None => break,
            }
        }
        assert_eq!(*below.last().unwrap(), 1.5);
        assert!(below.windows(2).all(|w| w[0] > w[1]), "{below:?}");
        let highest_boundary = (1..)
            .map(|i| 1.5 + eq15_boundary_km(i))
            .take_while(|&h| h < 2.0)
            .last()
            .unwrap();
        assert!(below[0] < 2.0 && below.contains(&highest_boundary));
        for i in [2, 3] {
            assert!(below.contains(&(1.5 + eq15_boundary_km(i))), "{i}");
        }
        let edges: Vec<f64> = Quadrature::STANDARD
            .edges_km(&raised, 40.0)
            .into_iter()
            .map(|(h, _)| h)
            .collect();
        for edge in [1.5 + 0.1875, 1.5 + 0.375, 1.5 + 6.0] {
            assert!(edges.contains(&edge), "{edge} in {edges:?}");
        }
        assert!(edges.iter().all(|&h| h > 1.5));
        let sea_edges: Vec<f64> = Quadrature::STANDARD
            .edges_km(&at_sea, 38.5)
            .into_iter()
            .map(|(h, _)| h)
            .collect();
        for edge in [0.1875, 0.375, 6.0] {
            assert!(sea_edges.contains(&edge), "{edge} in {sea_edges:?}");
        }
    }

    /// The depths at which the panels of a leg that ends where n·r falls
    /// with height end move continuously with the rise and the scale of the
    /// curvature: for either from 10⁻⁶ to 10 km (the other far larger), one
    /// larger by 10⁻¹² of itself moves every depth by no more than 2 × 10⁻¹²
    /// of itself, and the count of depths above the floor changes only where
    /// the deepest lies within that of the floor; the first depth is the
    /// smaller of the two, but never less than 1 mm.
    ///
    /// **Why:** a panel end that jumped between two neighbouring rays would
    /// step the far end, which has to move smoothly with the elevation and
    /// the endpoints.  Depths rounded to powers of two, or to a grid, would
    /// step as the rise crosses a value, and move the far end of level links
    /// through `ElevatedDuct` by 90 µm between endpoint heights 10 m apart.
    #[test]
    fn the_graded_depths_move_continuously_with_the_first() {
        let span_km = 0.5;
        let mut first_km = 1e-6;
        while first_km < 10.0 {
            let moved_km = first_km * (1.0 + 1e-12);
            for (a, b) in [
                (
                    graded_depths_km(first_km, 1e3, span_km).collect::<Vec<f64>>(),
                    graded_depths_km(moved_km, 1e3, span_km).collect::<Vec<f64>>(),
                ),
                (
                    graded_depths_km(1e3, first_km, span_km).collect(),
                    graded_depths_km(1e3, moved_km, span_km).collect(),
                ),
            ] {
                for (x, y) in a.iter().zip(&b) {
                    assert!(
                        (y / x - 1.0).abs() <= 2e-12,
                        "{first_km} km: {x} against {y}"
                    );
                }
                if a.len() != b.len() {
                    let longer = if a.len() > b.len() { &a } else { &b };
                    let deepest = longer.last().copied().unwrap_or(0.0);
                    assert!(
                        (deepest / span_km - 1.0).abs() < 1e-11,
                        "{first_km} km: {longer:?}"
                    );
                }
                assert!(a.iter().all(|&d| d < span_km));
                if first_km < span_km {
                    assert_eq!(a[0], first_km.max(1e-6));
                }
            }
            first_km *= 1.037;
        }
        assert_eq!(graded_depths_km(1e-9, 1e3, 1.0).next(), Some(1e-6));
    }
}
