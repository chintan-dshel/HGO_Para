"""
output_metrics.py — Output scalar metrics from HGO stress-strain curves.

All metrics evaluated on the Cauchy stress returned by hgo_uniaxial_stress.
Computation is fully vectorised: O(N * n_grid) array operations with no Python loop
except the transition_strain zero-crossing detection.
"""

import numpy as np
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))
from stage7.hgo_analytical import hgo_uniaxial_stress   # noqa: E402

# ── Metric catalogue ────────────────────────────────────────────────────────

METRIC_NAMES = [
    "stress_at_1pct",
    "stress_at_2pct",
    "stress_at_3pct",
    "stress_at_4pct",
    "linear_modulus",
    "curve_area",
    "transition_strain",
]

METRIC_LABELS = [
    "s(1%)",
    "s(2%)",
    "s(3%)",
    "s(4%)",
    "E_tan",
    "Area",
    "eps_tr",
]

# Fine evaluation grid for integral and second-derivative metrics
_N_GRID = 500
_EPS_GRID = np.linspace(0.0, 0.04, _N_GRID)
_DEPS     = _EPS_GRID[1] - _EPS_GRID[0]          # uniform spacing


def compute_all_metrics(X_physical: np.ndarray) -> dict:
    """
    Evaluate all 7 output metrics for every row of X_physical.

    Uses numpy broadcasting for the stress evaluations:
      _EPS_GRID reshaped to (n_grid, 1) broadcasts against parameter arrays of
      shape (n_samples,) to produce a (n_grid, n_samples) stress matrix in one
      vectorised call.

    Parameters
    ----------
    X_physical : ndarray, shape (N_samples, 4)
        Columns: c (Pa), k1 (Pa), k2 (-), kappa (-).

    Returns
    -------
    dict mapping metric_name -> ndarray of shape (N_samples,)
    """
    c, k1, k2, kappa = (X_physical[:, i] for i in range(4))
    _ = len(c)

    # ── Point evaluations (vectorised over parameter dimension) ────────────
    s1  = hgo_uniaxial_stress(0.01, c, k1, k2, kappa)
    s2  = hgo_uniaxial_stress(0.02, c, k1, k2, kappa)
    s3  = hgo_uniaxial_stress(0.03, c, k1, k2, kappa)
    s4  = hgo_uniaxial_stress(0.04, c, k1, k2, kappa)

    linear_modulus = (s4 - s2) / 0.02   # Pa, tangent slope over 2–4%

    # ── Full curve for integral and second-derivative metrics ──────────────
    # Broadcasting: eps_col (n_grid, 1) × params (n_samples,) → (n_grid, n_samples)
    eps_col = _EPS_GRID[:, None]
    sigma_mat = hgo_uniaxial_stress(eps_col, c, k1, k2, kappa)  # (n_grid, n_samples)

    curve_area = np.trapezoid(sigma_mat, _EPS_GRID, axis=0)      # (n_samples,)

    # ── Transition strain: first zero crossing of d²σ/dε² ──────────────────
    # d2[i, :] = second derivative at _EPS_GRID[i+1] (central-difference based)
    d2 = np.diff(sigma_mat, n=2, axis=0) / _DEPS**2             # (n_grid-2, n_samples)
    eps_d2 = _EPS_GRID[1:-1]                                     # midpoints, len n_grid-2

    transition_strain = _find_first_zero_crossing(d2, eps_d2, fallback=0.04)

    return {
        "stress_at_1pct":    s1,
        "stress_at_2pct":    s2,
        "stress_at_3pct":    s3,
        "stress_at_4pct":    s4,
        "linear_modulus":    linear_modulus,
        "curve_area":        curve_area,
        "transition_strain": transition_strain,
    }


def _find_first_zero_crossing(d2: np.ndarray, eps_d2: np.ndarray,
                               fallback: float = 0.04) -> np.ndarray:
    """
    For each sample (column of d2), find the first strain where d²σ/dε² = 0.

    Uses linear interpolation between the two grid points that straddle the
    crossing. Returns `fallback` for samples with no crossing in range.

    Parameters
    ----------
    d2 : ndarray, shape (n_grid-2, n_samples)
    eps_d2 : ndarray, shape (n_grid-2,)
    fallback : float

    Returns
    -------
    ndarray, shape (n_samples,)
    """
    n_samples = d2.shape[1]
    result = np.full(n_samples, fallback)

    # Sign matrix: +1 / -1 / 0
    signs = np.sign(d2)                              # (n_grid-2, n_samples)
    diffs = np.diff(signs, axis=0)                   # (n_grid-3, n_samples) ≠ 0 at crossings

    for j in range(n_samples):
        cross_rows = np.where(diffs[:, j] != 0)[0]
        if len(cross_rows) == 0:
            continue
        i = cross_rows[0]
        # Linear interpolation: t in [0,1] where d2 crosses zero
        d_lo, d_hi = d2[i, j], d2[i + 1, j]
        if d_hi == d_lo:
            result[j] = eps_d2[i]
        else:
            t = -d_lo / (d_hi - d_lo)
            result[j] = eps_d2[i] + t * (eps_d2[i + 1] - eps_d2[i])

    return result


if __name__ == "__main__":
    # Quick sanity check on canonical parameters
    X_test = np.array([[5e5, 5e7, 20.0, 0.1]])
    m = compute_all_metrics(X_test)
    print("Canonical params (c=0.5 MPa, k1=50 MPa, k2=20, kappa=0.1):")
    for name, label in zip(METRIC_NAMES, METRIC_LABELS):
        v = m[name][0]
        unit = "Pa" if "stress" in name or "modulus" in name or "area" in name else ""
        print(f"  {label:10s} = {v:.4g} {unit}")
