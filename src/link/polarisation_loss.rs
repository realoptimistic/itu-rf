//! Polarisation mismatch loss — power reduction from TX/RX antenna misalignment.
//!
//! **Not an ITU-R model.** This is the generic antenna
//! polarisation-efficiency relation from standard antenna theory; no
//! P-series Recommendation defines it. It is included so that a link
//! budget can account for a mismatched pair without a second crate.
//!
//! ## Formula
//!
//! For two linearly polarised waves with tilt angles τ₁ and τ₂:
//!
//! ```text
//! L_pol = −20 · log₁₀(|cos(τ₁ − τ₂)|)   [dB]
//! ```
//!
//! | TX \ RX | Linear | Circular (same hand) | Circular (opposite hand) |
//! |---|---|---|---|
//! | **Linear** | `−20·log₁₀(\|cos Δτ\|)` | 3.01 dB | 3.01 dB |
//! | **Circular (same hand)** | 3.01 dB | 0 dB | ∞ dB |
//! | **Circular (opposite hand)** | 3.01 dB | ∞ dB | 0 dB |

use crate::polarisation::Polarisation;
use crate::units::Decibel;

/// Polarisation mismatch loss between transmit and receive antennas.
///
/// Returns the received power reduction in dB due to polarisation misalignment.
/// A matched pair returns `Decibel(0.0)`; an orthogonal pair returns
/// `Decibel(f64::INFINITY)`.
///
/// ```rust
/// use itu_rf::prelude::*;
/// use itu_rf::units::Decibel;
///
/// // Perfect match — no loss.
/// let loss = polarisation_mismatch_loss(Polarisation::Vertical, Polarisation::Vertical);
/// assert_eq!(loss, Decibel(0.0));
///
/// // H vs 45° slant — 3 dB.
/// let loss = polarisation_mismatch_loss(Polarisation::Horizontal, Polarisation::linear_deg(45.0));
/// assert!((loss.0 - 3.0103).abs() < 1e-3);
/// ```
pub fn polarisation_mismatch_loss(tx: Polarisation, rx: Polarisation) -> Decibel {
    match (tx.as_linear(), rx.as_linear()) {
        // Both linear — apply the cos(Δτ) formula.
        (Some(a), Some(b)) => {
            // In f64, cos(π/2) is ~6.1e-17 rather than 0, so H against V
            // would come out as a finite 324 dB. A |cos| below 1e-6, beyond
            // 120 dB of mismatch, is taken as orthogonal.
            let cos_theta = (a.tilt_rad() - b.tilt_rad()).cos().abs();
            if cos_theta < 1e-6 {
                Decibel(f64::INFINITY)
            } else {
                Decibel(-20.0 * cos_theta.log10())
            }
        }
        // Both circular — equal handedness matches, opposite rejects.
        (None, None) => {
            if tx == rx {
                Decibel(0.0)
            } else {
                Decibel(f64::INFINITY)
            }
        }
        // One linear, one circular → 3.01 dB regardless of tilt.
        _ => Decibel(10.0_f64 * 2.0_f64.log10()),
    }
}

#[cfg(test)]
mod tests {
    use approx::assert_abs_diff_eq;

    use super::*;
    use crate::polarisation::Polarisation;

    fn loss(tx: Polarisation, rx: Polarisation) -> f64 {
        polarisation_mismatch_loss(tx, rx).0
    }

    /// Same-handedness circular: zero loss.
    ///
    /// **Why:** a handedness test written `!=`, or both circular cases sent to
    /// the linear/circular arm, would give ∞ or 3.01 dB for a matched pair.
    #[test]
    fn same_circular_handedness_is_zero_db() {
        assert_eq!(
            loss(Polarisation::LeftCircular, Polarisation::LeftCircular),
            0.0
        );
        assert_eq!(
            loss(Polarisation::RightCircular, Polarisation::RightCircular),
            0.0
        );
    }

    /// Opposite-handedness circular: complete rejection (∞ dB).
    ///
    /// **Why:** an implementation that took every circular pair as matched, or
    /// as half-matched, would return 0 or 3.01 dB; both orders are checked,
    /// so an arm written for one order only fails too.
    #[test]
    fn opposite_circular_handedness_is_infinite() {
        assert!(loss(Polarisation::LeftCircular, Polarisation::RightCircular).is_infinite());
        assert!(loss(Polarisation::RightCircular, Polarisation::LeftCircular).is_infinite());
    }

    /// Circular vs any linear polarisation: always 3.01 dB, regardless of
    /// linear tilt angle and regardless of handedness.
    ///
    /// **Why:** half the power of a circular wave couples into a linear
    /// antenna at any tilt.  Giving the circular wave a tilt and using the
    /// linear formula would make the loss depend on the tilt, and a match arm
    /// for (circular, linear) alone would miss the reverse order.
    #[test]
    fn circular_vs_linear_is_3db() {
        let expected = 10.0_f64 * 2.0_f64.log10();
        for circ in [Polarisation::LeftCircular, Polarisation::RightCircular] {
            for lin in [
                Polarisation::Horizontal,
                Polarisation::Vertical,
                Polarisation::linear_deg(45.0),
            ] {
                assert_abs_diff_eq!(loss(circ, lin), expected, epsilon = 1e-4);
                assert_abs_diff_eq!(loss(lin, circ), expected, epsilon = 1e-4);
            }
        }
    }

    /// Matched linear polarisation: zero loss.
    ///
    /// **Why:** cos 0 = 1; sin in place of cos, or a loss taken from one
    /// antenna's tilt alone, would give ∞ or a nonzero loss, at least for the
    /// 37° pair.
    #[test]
    fn matched_linear_is_zero_db() {
        assert_abs_diff_eq!(
            loss(Polarisation::Horizontal, Polarisation::Horizontal),
            0.0,
            epsilon = 1e-5
        );
        assert_abs_diff_eq!(
            loss(Polarisation::Vertical, Polarisation::Vertical),
            0.0,
            epsilon = 1e-5
        );
        let tau = Polarisation::linear_deg(37.0);
        assert_abs_diff_eq!(loss(tau, tau), 0.0, epsilon = 1e-5);
    }

    /// Orthogonal linear polarisations (H ⊥ V): complete rejection (∞ dB).
    ///
    /// **Why:** in `f64`, cos(π/2) is about 6·10⁻¹⁷, not 0, so without the
    /// orthogonality threshold H against V comes out as a finite 324 dB
    /// instead of the `+∞` a link budget relies on.
    #[test]
    fn orthogonal_linear_is_infinite() {
        assert!(loss(Polarisation::Horizontal, Polarisation::Vertical).is_infinite());
        assert!(loss(Polarisation::Vertical, Polarisation::Horizontal).is_infinite());
    }

    /// 45° tilt mismatch from horizontal: 3.01 dB — same as circular vs linear.
    ///
    /// **Why:** pins the 20·log₁₀|cos Δτ| form between its end points, where
    /// 10·log₁₀|cos Δτ| gives 1.51 dB and 20·log₁₀ cos²Δτ 6.02 dB.
    #[test]
    fn linear_45deg_mismatch_is_3db() {
        let expected = 10.0_f64 * 2.0_f64.log10();
        let slant = Polarisation::linear_deg(45.0);
        assert_abs_diff_eq!(
            loss(Polarisation::Horizontal, slant),
            expected,
            epsilon = 1e-4
        );
    }

    /// `Horizontal` ≡ `Linear(0 rad)`, `Vertical` ≡ `Linear(π/2 rad)` —
    /// the named convenience variants produce identical loss values.
    ///
    /// **Why:** H and V carry their tilts implicitly.  A tilt of 90 taken as
    /// radians for V, or H and V swapped, would make the named variants
    /// disagree with `Linear` at the same tilt.
    #[test]
    fn named_variants_match_equivalent_linear() {
        let lin0 = Polarisation::linear_rad(0.0);
        let lin_pi_2 = Polarisation::linear_rad(std::f64::consts::FRAC_PI_2);

        // Both H⊥V and Linear(0)⊥Linear(π/2) should give infinity.
        assert!(loss(Polarisation::Horizontal, Polarisation::Vertical).is_infinite());
        assert!(loss(lin0, lin_pi_2).is_infinite());
        assert_abs_diff_eq!(loss(Polarisation::Horizontal, lin0), 0.0, epsilon = 1e-4);
        assert_abs_diff_eq!(loss(Polarisation::Vertical, lin_pi_2), 0.0, epsilon = 1e-4);
    }

    /// Loss is symmetric: mismatch_loss(tx, rx) == mismatch_loss(rx, tx).
    ///
    /// **Why:** a mismatch has no direction.  A match arm that covered only
    /// (circular, linear) and not the reverse, or a formula that read one
    /// argument's tilt twice, would give the swapped pair a different loss.
    #[test]
    fn loss_is_symmetric() {
        let pairs = [
            (Polarisation::LeftCircular, Polarisation::Horizontal),
            (Polarisation::RightCircular, Polarisation::Vertical),
            (Polarisation::Horizontal, Polarisation::linear_rad(0.3)),
            (Polarisation::LeftCircular, Polarisation::RightCircular),
        ];
        for (a, b) in pairs {
            let ab = loss(a, b);
            let ba = loss(b, a);
            // approx cannot compare ∞ == ∞ (∞ − ∞ = NaN), so check separately.
            if ab.is_infinite() {
                assert!(
                    ba.is_infinite(),
                    "expected symmetric infinity for {a:?}/{b:?}"
                );
            } else {
                assert_abs_diff_eq!(ab, ba, epsilon = 1e-5);
            }
        }
    }

    /// Every named `Polarisation` variant must produce a finite, non-NaN
    /// loss (or a clean `INFINITY`) when paired with `Horizontal` — no
    /// `unreachable!` regression and no NaN leakage from the linear /
    /// circular dispatch.
    ///
    /// **Why:** pins the exhaustiveness contract of the
    /// `as_linear`-driven match in `polarisation_mismatch_loss`.  If a
    /// future variant is added to `Polarisation` without updating
    /// `as_linear`, this test surfaces the gap as a `NaN` or a panic
    /// rather than letting it ship as silent garbage.
    #[test]
    fn every_variant_pairs_with_horizontal() {
        for p in [
            Polarisation::LeftCircular,
            Polarisation::RightCircular,
            Polarisation::Horizontal,
            Polarisation::Vertical,
            Polarisation::linear_deg(37.0),
        ] {
            let l = polarisation_mismatch_loss(p, Polarisation::Horizontal);
            assert!(!l.0.is_nan(), "{p:?} produced NaN");
        }
    }
}
