//! Coefficient tables for ITU-R P.838-3.
//!
//! | Constant | Source | Contents |
//! |---|---|---|
//! | [`K_H_GAUSS`], [`K_H_M`], [`K_H_C`] | P.838-3 Table 1 | `k_H` regression coefficients |
//! | [`K_V_GAUSS`], [`K_V_M`], [`K_V_C`] | P.838-3 Table 2 | `k_V` regression coefficients |
//! | [`ALPHA_H_GAUSS`], [`ALPHA_H_M`], [`ALPHA_H_C`] | P.838-3 Table 3 | `α_H` regression coefficients |
//! | [`ALPHA_V_GAUSS`], [`ALPHA_V_M`], [`ALPHA_V_C`] | P.838-3 Table 4 | `α_V` regression coefficients |
//!
//! # Layout
//!
//! Each Gaussian-sum row is `[a_j, b_j, c_j]`.
//!
//! `k_H` and `k_V` use **4 Gaussian terms** (Tables 1–2).
//! `α_H` and `α_V` use **5 Gaussian terms** (Tables 3–4).
//!
//! `log₁₀(k) = Σ a_j·exp(−((log₁₀f − b_j)/c_j)²) + m·log₁₀f + c`
//! `α        = Σ a_j·exp(−((log₁₀f − b_j)/c_j)²) + m·log₁₀f + c`
//!
//! # Attribution
//!
//! These are regression coefficients published by the International
//! Telecommunication Union in Recommendation ITU-R P.838-3 (03/2005),
//! Tables 1–4, reproduced here with attribution for the sole purpose of
//! implementing that Recommendation. See the `NOTICE` file at the repository
//! root for the full statement.

// The values in this file are transcribed verbatim from the P.838-3 tables.
// Rounding them to the nearest f64-representable value would technically
// discard digits — but those digits are exactly what f64 stores anyway.
// Suppress the lint rather than silently alter spec-mandated constants.
#![allow(clippy::excessive_precision)]

// ---------------------------------------------------------------------------
// Table 1 — k_H (horizontal polarisation)
// ---------------------------------------------------------------------------

/// Gaussian sum terms [a_j, b_j, c_j] for log₁₀(k_H).
pub(super) static K_H_GAUSS: [[f64; 3]; 4] = [
    [-5.33980, -0.10008, 1.13098],
    [-0.35351, 1.26970, 0.45400],
    [-0.23789, 0.86036, 0.15354],
    [-0.94158, 0.64552, 0.16817],
];
/// Linear term m_k for log₁₀(k_H).
pub(super) const K_H_M: f64 = -0.18961;
/// Constant term c_k for log₁₀(k_H).
pub(super) const K_H_C: f64 = 0.71147;

// ---------------------------------------------------------------------------
// Table 2 — k_V (vertical polarisation)
// ---------------------------------------------------------------------------

/// Gaussian sum terms [a_j, b_j, c_j] for log₁₀(k_V).
pub(super) static K_V_GAUSS: [[f64; 3]; 4] = [
    [-3.80595, 0.56934, 0.81061],
    [-3.44965, -0.22911, 0.51059],
    [-0.39902, 0.73042, 0.11899],
    [0.50167, 1.07319, 0.27195],
];
/// Linear term m_k for log₁₀(k_V).
pub(super) const K_V_M: f64 = -0.16398;
/// Constant term c_k for log₁₀(k_V).
pub(super) const K_V_C: f64 = 0.63297;

// ---------------------------------------------------------------------------
// Table 3 — α_H (horizontal polarisation)
// ---------------------------------------------------------------------------

/// Gaussian sum terms [a_j, b_j, c_j] for α_H.
pub(super) static ALPHA_H_GAUSS: [[f64; 3]; 5] = [
    [-0.14318, 1.82442, -0.55187],
    [0.29591, 0.77564, 0.19822],
    [0.32177, 0.63773, 0.13164],
    [-5.37610, -0.96230, 1.47828],
    [16.1721, -3.29980, 3.43990],
];
/// Linear term m_α for α_H.
pub(super) const ALPHA_H_M: f64 = 0.67849;
/// Constant term c_α for α_H.
pub(super) const ALPHA_H_C: f64 = -1.95537;

// ---------------------------------------------------------------------------
// Table 4 — α_V (vertical polarisation)
// ---------------------------------------------------------------------------

/// Gaussian sum terms [a_j, b_j, c_j] for α_V.
pub(super) static ALPHA_V_GAUSS: [[f64; 3]; 5] = [
    [-0.07771, 2.33840, -0.76284],
    [0.56727, 0.95545, 0.54039],
    [-0.20238, 1.14520, 0.26809],
    [-48.2991, 0.791669, 0.116226],
    [48.5833, 0.791459, 0.116479],
];
/// Linear term m_α for α_V.
pub(super) const ALPHA_V_M: f64 = -0.053739;
/// Constant term c_α for α_V.
pub(super) const ALPHA_V_C: f64 = 0.83433;
