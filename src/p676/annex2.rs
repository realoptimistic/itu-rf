//! ITU-R P.676-13 Annex 2 Part 1 — oxygen equivalent-height coefficients.
//!
//! # The data file is not distributed with this crate
//!
//! Annex 2 eq. 31 obtains h_o by interpolating four frequency-dependent
//! coefficients from a data file that P.676-13 Annex 2 § 1.1 describes as "an
//! integral part of this Recommendation". No part of the Recommendation may be
//! reproduced without written permission of the ITU, so this crate ships the
//! parser and the lookup — which are its own code — and not the data.
//!
//! Obtain `R11010000020001TXTM.txt` from the ITU at
//! <https://www.itu.int/oth/R1101000002/en>, the address that P.676-13
//! Annex 2 § 1.1 gives for the data files, and load it with
//! [`ClearAirAtmosphere::with_annex2_data`](super::ClearAirAtmosphere::with_annex2_data).
//!
//! The file is whitespace-separated rows of five values:
//! `f_ghz  a_o  b_o  c_o  d_o`, covering 1–350 GHz in 0.5 GHz steps plus an
//! additional row at the 118.75 GHz oxygen resonance.

use std::fmt;
use std::io::BufRead;

/// Parsed Annex 2 Part 1 coefficient table, sorted by frequency.
#[derive(Debug, Clone)]
pub struct Annex2Coefficients {
    /// Rows of `[f_ghz, a_o, b_o, c_o, d_o]`, ascending in `f_ghz`.
    rows: Vec<[f64; 5]>,
}

/// Why an Annex 2 Part 1 data file could not be loaded.
///
/// Later releases may add variants, and fields to
/// [`Malformed`](Self::Malformed): the enum and that variant are
/// `#[non_exhaustive]`. Outside this crate, a `match` on it therefore needs a
/// wildcard arm, and a pattern for `Malformed` ends in `..`, as below; that
/// variant can be matched there but not built.
///
/// ```
/// use itu_rf::p676::{Annex2Error, ClearAirAtmosphere};
///
/// // A row of four values, where the file has five (invented numbers).
/// match ClearAirAtmosphere::with_annex2_data("10.0 1.0 0.01 0.001\n".as_bytes()) {
///     Err(Annex2Error::Malformed { line, .. }) => assert_eq!(line, 1),
///     Err(other) => panic!("another error: {other}"),
///     Ok(_) => panic!("a short row accepted"),
/// }
/// ```
#[derive(Debug)]
#[non_exhaustive]
pub enum Annex2Error {
    /// The underlying reader failed.
    Io(std::io::Error),
    /// A line did not hold five whitespace-separated floating-point values.
    #[non_exhaustive]
    Malformed {
        /// 1-based line number within the file.
        line: usize,
        /// What was wrong with it.
        detail: String,
    },
    /// The file parsed but held no usable rows.
    Empty,
}

impl fmt::Display for Annex2Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Io(e) => write!(f, "reading Annex 2 Part 1 data: {e}"),
            Self::Malformed { line, detail } => {
                write!(f, "Annex 2 Part 1 data, line {line}: {detail}")
            }
            Self::Empty => f.write_str("Annex 2 Part 1 data contained no rows"),
        }
    }
}

impl std::error::Error for Annex2Error {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            Self::Io(e) => Some(e),
            _ => None,
        }
    }
}

impl From<std::io::Error> for Annex2Error {
    fn from(e: std::io::Error) -> Self {
        Self::Io(e)
    }
}

/// Pins `#[non_exhaustive]` on `Annex2Error` and on its `Malformed` variant from
/// outside the crate, where doctests are compiled and the attribute binds: each
/// `compile_fail` block differs from the compiling block before it in one thing
/// only, so it fails for that reason alone. The first leaves out the wildcard
/// arm: without the attribute on the enum the `match` would be exhaustive and
/// the block would compile. The second drops the `..` from the pattern that
/// binds both fields of `Malformed`: without the attribute on the variant, a
/// pattern naming all its fields would need no `..`, and the block would
/// compile. Not part of the public surface.
///
/// Rustdoc checks the error code after `compile_fail` only on a nightly
/// toolchain; on stable a block passes whatever error stops it. So each
/// block differs from its compiling twin in one place only, and
/// `cargo +nightly test --doc --all-features NonExhaustivePins` also checks
/// the codes.
///
/// ```
/// use itu_rf::p676::Annex2Error;
///
/// fn kind(error: &Annex2Error) -> u8 {
///     match error {
///         Annex2Error::Io(_) => 0,
///         Annex2Error::Malformed { .. } => 1,
///         Annex2Error::Empty => 2,
///         _ => 3,
///     }
/// }
/// ```
///
/// ```compile_fail,E0004
/// use itu_rf::p676::Annex2Error;
///
/// fn kind(error: &Annex2Error) -> u8 {
///     match error {
///         Annex2Error::Io(_) => 0,
///         Annex2Error::Malformed { .. } => 1,
///         Annex2Error::Empty => 2,
///     }
/// }
/// ```
///
/// ```
/// use itu_rf::p676::Annex2Error;
///
/// fn malformed(error: &Annex2Error) -> Option<(usize, &str)> {
///     match error {
///         Annex2Error::Malformed { line, detail, .. } => Some((*line, detail.as_str())),
///         _ => None,
///     }
/// }
/// ```
///
/// ```compile_fail,E0638
/// use itu_rf::p676::Annex2Error;
///
/// fn malformed(error: &Annex2Error) -> Option<(usize, &str)> {
///     match error {
///         Annex2Error::Malformed { line, detail } => Some((*line, detail.as_str())),
///         _ => None,
///     }
/// }
/// ```
#[cfg(doctest)]
struct NonExhaustivePins;

impl Annex2Coefficients {
    /// Parse rows of `f_ghz a_o b_o c_o d_o` from `reader`.
    ///
    /// Blank lines are skipped. Rows are sorted by frequency on load, so the
    /// 118.75 GHz entry lands in its correct position regardless of where the
    /// file lists it.
    ///
    /// # Errors
    ///
    /// [`Annex2Error::Malformed`] on a line that is not five parseable floats,
    /// [`Annex2Error::Empty`] if no rows were found, [`Annex2Error::Io`] on a
    /// reader failure.
    pub fn from_reader(reader: impl BufRead) -> Result<Self, Annex2Error> {
        let mut rows = Vec::new();

        for (i, line) in reader.lines().enumerate() {
            let line = line?;
            let trimmed = line.trim();
            if trimmed.is_empty() {
                continue;
            }

            let mut row = [0.0_f64; 5];
            let mut seen = 0_usize;
            for field in trimmed.split_whitespace() {
                if seen == 5 {
                    seen += 1;
                    break;
                }
                row[seen] = field.parse::<f64>().map_err(|e| Annex2Error::Malformed {
                    line: i + 1,
                    detail: format!("field {}: {e}", seen + 1),
                })?;
                seen += 1;
            }
            if seen != 5 {
                return Err(Annex2Error::Malformed {
                    line: i + 1,
                    detail: format!("expected 5 values, found {seen}"),
                });
            }
            rows.push(row);
        }

        if rows.is_empty() {
            return Err(Annex2Error::Empty);
        }
        rows.sort_by(|a, b| a[0].total_cmp(&b[0]));
        Ok(Self { rows })
    }

    /// Number of coefficient rows loaded.
    pub fn len(&self) -> usize {
        self.rows.len()
    }

    /// Whether the table holds no rows. Never true for a value returned by
    /// [`from_reader`](Self::from_reader), which rejects an empty file.
    pub fn is_empty(&self) -> bool {
        self.rows.is_empty()
    }

    /// Oxygen equivalent height h_o (km) via Annex 2 Part 1.
    ///
    /// Binary-searches the table on column 0 (f_ghz), linearly interpolates
    /// columns 1–4, then evaluates eq. 31:
    /// `h_o = a_o + b_o·T_K + c_o·p_total_hpa + d_o·ρ_ws`
    ///
    /// Queries outside the tabulated range clamp to the nearest end row rather
    /// than extrapolating.
    pub(super) fn oxygen_equivalent_height(
        &self,
        f_ghz: f64,
        t_k: f64,
        p_total_hpa: f64,
        rho_ws: f64,
    ) -> f64 {
        let table = &self.rows;
        let n = table.len();

        // Find insertion point: first index where table frequency ≥ f_ghz.
        let idx = table.partition_point(|row| row[0] < f_ghz);

        let (a_o, b_o, c_o, d_o) = if idx == 0 {
            let r = &table[0];
            (r[1], r[2], r[3], r[4])
        } else if idx >= n {
            let r = &table[n - 1];
            (r[1], r[2], r[3], r[4])
        } else {
            let lo = &table[idx - 1];
            let hi = &table[idx];
            let t = (f_ghz - lo[0]) / (hi[0] - lo[0]);
            (
                lo[1] + t * (hi[1] - lo[1]),
                lo[2] + t * (hi[2] - lo[2]),
                lo[3] + t * (hi[3] - lo[3]),
                lo[4] + t * (hi[4] - lo[4]),
            )
        };

        // Annex 2 eq. 31 — T_s in Kelvin, p_s = total barometric pressure.
        a_o + b_o * t_k + c_o * p_total_hpa + d_o * rho_ws
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::atmosphere::AtmosphericConditions;
    use approx::assert_abs_diff_eq;

    /// Load the Annex 2 Part 1 table from the path in `ITU_P676_ANNEX2_DATA`.
    ///
    /// The file is not distributed with this crate (see `NOTICE`), so these
    /// tests skip when the variable is unset. CI runs them unset; a developer
    /// with their own ITU download gets the real coverage by exporting it.
    fn load_table() -> Option<Annex2Coefficients> {
        let path = std::env::var("ITU_P676_ANNEX2_DATA").ok()?;
        let file = std::fs::File::open(&path)
            .unwrap_or_else(|e| panic!("ITU_P676_ANNEX2_DATA={path}: {e}"));
        Some(
            Annex2Coefficients::from_reader(std::io::BufReader::new(file))
                .unwrap_or_else(|e| panic!("parsing {path}: {e}")),
        )
    }

    /// What `AtmosphericConditions::default()` returns: this crate's own
    /// 1 013.25 hPa, 15 °C and 60 % RH.
    fn defaults() -> AtmosphericConditions {
        AtmosphericConditions::default()
    }

    /// A malformed row is rejected with the offending line number. The rows
    /// are synthetic.
    ///
    /// **Why:** a parser that skipped the row instead would load a short
    /// table and interpolate across the gap without a word, and one that
    /// counted lines from 0 would point the caller at line 1.
    #[test]
    fn rejects_malformed_row() {
        let data = "10.0 1.0 2.0 3.0 4.0\n10.5 1.0 not_a_number 0.0 0.0\n";
        let err = Annex2Coefficients::from_reader(data.as_bytes())
            .expect_err("a non-numeric field must be rejected");
        match err {
            Annex2Error::Malformed { line, .. } => assert_eq!(line, 2),
            other => panic!("expected Malformed, got {other:?}"),
        }
    }

    /// A row with too few columns is rejected. The row is synthetic.
    ///
    /// **Why:** the parser fills a zeroed five-value row; one that accepted a
    /// short line would keep zeros for the missing coefficients, a
    /// plausible-looking row that silently drops terms of eq. 31.
    #[test]
    fn rejects_short_row() {
        let err = Annex2Coefficients::from_reader("10.0 1.0 2.0\n".as_bytes())
            .expect_err("a 3-column row must be rejected");
        assert!(matches!(err, Annex2Error::Malformed { line: 1, .. }));
    }

    /// A file with only blank lines is `Annex2Error::Empty`.
    ///
    /// **Why:** an empty table accepted here would make the lookup index a
    /// row that does not exist and panic on the first slant path, far from
    /// the load that caused it.
    #[test]
    fn rejects_empty_file() {
        assert!(matches!(
            Annex2Coefficients::from_reader("\n  \n".as_bytes()),
            Err(Annex2Error::Empty)
        ));
    }

    /// Rows are sorted on load, so the 118.75 GHz entry lands in position even
    /// when the file lists it out of order.  The rows are synthetic.
    ///
    /// **Why:** the lookup's binary search assumes ascending frequencies.  A
    /// parser that kept the file order would select the wrong row here, and
    /// with the real file would interpolate across the 118.75 GHz entry.
    #[test]
    fn sorts_rows_on_load() {
        let data = "2.0 1.0 0.0 0.0 0.0\n1.0 2.0 0.0 0.0 0.0\n";
        let t = Annex2Coefficients::from_reader(data.as_bytes()).expect("parses");
        assert_eq!(t.len(), 2);
        // At 1 GHz the a_o of the row that was listed second must be selected.
        assert_abs_diff_eq!(
            t.oxygen_equivalent_height(1.0, 0.0, 0.0, 0.0),
            2.0,
            epsilon = 1e-12
        );
    }

    /// `ClearAirAtmosphere::with_annex2_data` end to end, on three invented
    /// rows (not taken from the ITU file): a slant path from 1 km to 11 km
    /// over 20 km at 10.25 GHz gets the loss of
    /// `with_oxygen_equivalent_height(h_o)`, where h_o is eq. 31 with the
    /// coefficients a quarter of the way from the 10 GHz row to the 11 GHz
    /// row, the temperature in kelvin, the total pressure at the lower
    /// endpoint and ρ_ws from the Magnus formula.  A
    /// `CachingClearAirAtmosphere` wrapping the same model gives the same
    /// loss.
    ///
    /// **Why:** the tests on the ITU file skip unless it is supplied, so this
    /// is the only test that takes h_o from an Annex 2 table.  Every
    /// coefficient is nonzero, so each argument of eq. 31 counts: passing 0
    /// for ρ_ws, the temperature in °C, the dry or the sea-level pressure, or
    /// interpolating in the wrong pair of rows changes h_o and so the loss,
    /// and a cache that dropped the table would return `None`.
    #[test]
    fn with_annex2_data_uses_eq_31_on_slant_paths() {
        use crate::atmosphere::RfAtmosphereProvider;
        use crate::p676::{CachingClearAirAtmosphere, ClearAirAtmosphere};
        use crate::units::{Frequency, gigahertz};
        use approx::assert_relative_eq;

        let rows = "10.0 1.0 0.01 0.001 0.02\n\
                    11.0 2.0 0.006 0.003 0.1\n\
                    12.0 0.5 0.012 0.002 0.05\n";
        let c = defaults();
        let (low_m, high_m, range_m) = (1_000.0, 11_000.0, 20_000.0);
        let f = Frequency::new::<gigahertz>(10.25);

        let t_k = c.temperature_c + 273.15;
        let e_s = 6.1078 * (17.27 * c.temperature_c / (c.temperature_c + 237.3)).exp();
        let rho = 216.7 * c.relative_humidity * e_s / t_k;
        let p_total = c.pressure_hpa * (-low_m / 8_500.0_f64).exp();
        let quarter = |lo: f64, hi: f64| lo + 0.25 * (hi - lo);
        let h_o = quarter(1.0, 2.0)
            + quarter(0.01, 0.006) * t_k
            + quarter(0.001, 0.003) * p_total
            + quarter(0.02, 0.1) * rho;

        let table = ClearAirAtmosphere::with_annex2_data(rows.as_bytes()).expect("parses");
        let got = table
            .one_way_loss(f, low_m, high_m, range_m, &c)
            .expect("the table supplies h_o");
        let want = ClearAirAtmosphere::with_oxygen_equivalent_height(h_o)
            .one_way_loss(f, low_m, high_m, range_m, &c)
            .expect("a fixed h_o");
        assert_relative_eq!(got.0, want.0, max_relative = 1e-12);

        let cached = CachingClearAirAtmosphere::wrapping(table);
        assert_eq!(
            cached.one_way_loss(f, low_m, high_m, range_m, &c),
            Some(got)
        );
    }

    /// Oxygen equivalent height from the Part 1 data table at 10 GHz, in this
    /// crate's default conditions (1 013.25 hPa, 15 °C, 60 % RH):
    /// h_o ≈ 5.0 km ± 0.2 km.
    ///
    /// Why: h_o is not computed analytically — it is read from the 700-row
    /// Annex 2 Part 1 data file via binary search and linear interpolation, then
    /// evaluated through a four-coefficient linear formula
    /// (a_o + b_o·T_K + c_o·p + d_o·ρ). An off-by-one in `partition_point`,
    /// a wrong column index, or a missing Kelvin conversion (T_C vs T_K) would
    /// all produce h_o values far from 5 km. Since h_o is the scale height
    /// multiplier in the path integral, a 20 % error here propagates directly
    /// to a 20 % error in every O₂ path loss — this test is the primary
    /// sanity check for the table-lookup pipeline.
    #[test]
    fn h_o_10ghz_default_conditions() {
        let Some(table) = load_table() else {
            eprintln!("skipped: set ITU_P676_ANNEX2_DATA to the Part 1 data file");
            return;
        };
        let c = defaults();
        let t_k = c.temperature_c + 273.15;
        let e_s = 6.1078 * (17.27 * c.temperature_c / (c.temperature_c + 237.3)).exp();
        let e = c.relative_humidity * e_s;
        let rho = 216.7 * e / t_k;
        let p_tot = c.pressure_hpa; // h_o takes the *total* barometric pressure
        let h = table.oxygen_equivalent_height(10.0, t_k, p_tot, rho);
        assert_abs_diff_eq!(h, 5.0, epsilon = 0.2);
    }

    /// Querying h_o at 10.25 GHz (midpoint between the 0.5 GHz grid points 10.0
    /// and 10.5 GHz) returns a value that lies between the two grid-point values.
    ///
    /// Why: the Part 1 data file has 0.5 GHz spacing, so any off-grid query requires
    /// linear interpolation. The interpolation uses `partition_point` to locate
    /// the bracket and then computes `t = (f − lo) / (hi − lo)`. An
    /// off-by-one in the bracket selection (using index `idx` instead of
    /// `idx − 1` as the lower bound) would extrapolate outside the interval,
    /// producing a value visibly outside `[h_o(10), h_o(10.5)]`. This test
    /// catches that class of error without requiring knowledge of the exact
    /// interpolated value.
    #[test]
    fn h_o_interpolation_monotone() {
        let Some(table) = load_table() else {
            eprintln!("skipped: set ITU_P676_ANNEX2_DATA to the Part 1 data file");
            return;
        };
        let c = defaults();
        let t_k = c.temperature_c + 273.15;
        let e_s = 6.1078 * (17.27 * c.temperature_c / (c.temperature_c + 237.3)).exp();
        let e = c.relative_humidity * e_s;
        let rho = 216.7 * e / t_k;
        let p_tot = c.pressure_hpa; // h_o takes the *total* barometric pressure
        let h10 = table.oxygen_equivalent_height(10.0, t_k, p_tot, rho);
        let h1025 = table.oxygen_equivalent_height(10.25, t_k, p_tot, rho);
        let h105 = table.oxygen_equivalent_height(10.5, t_k, p_tot, rho);
        let lo = h10.min(h105);
        let hi = h10.max(h105);
        assert!(
            h1025 >= lo - 1e-4 && h1025 <= hi + 1e-4,
            "h_o(10.25) = {h1025:.4} not between h_o(10) = {h10:.4} and h_o(10.5) = {h105:.4}"
        );
    }

    /// At the 118.75 GHz O₂ resonance line the Part 1 coefficient `a_o = −55.5`,
    /// producing an h_o sharply different from the value at 117 GHz, below the
    /// resonance.
    ///
    /// Why: the 118.75 GHz entry is a special non-uniform grid point inserted
    /// into the data file precisely because the strong O₂ absorption line creates
    /// a sharp discontinuity in h_o. If this row were accidentally dropped while
    /// parsing, or sorted to the wrong position in the loaded table, the lookup
    /// would silently interpolate over the resonance and produce a physically
    /// wrong h_o for any 118–119 GHz link. This test guards the full
    /// parse → sort → binary-search → evaluate
    /// round trip for that special row without requiring exact knowledge of the
    /// h_o value.
    #[test]
    fn h_o_118_75ghz_resonance_dip() {
        let Some(table) = load_table() else {
            eprintln!("skipped: set ITU_P676_ANNEX2_DATA to the Part 1 data file");
            return;
        };
        let c = defaults();
        let t_k = c.temperature_c + 273.15;
        let e_s = 6.1078 * (17.27 * c.temperature_c / (c.temperature_c + 237.3)).exp();
        let e = c.relative_humidity * e_s;
        let rho = 216.7 * e / t_k;
        let p_tot = c.pressure_hpa; // h_o takes the *total* barometric pressure
        let h_117 = table.oxygen_equivalent_height(117.0, t_k, p_tot, rho);
        let h_118_75 = table.oxygen_equivalent_height(118.75, t_k, p_tot, rho);
        assert!(
            (h_118_75 - h_117).abs() > 0.5,
            "Expected resonance feature at 118.75 GHz: h_o(117) = {h_117:.3}, h_o(118.75) = {h_118_75:.3}"
        );
    }
}
