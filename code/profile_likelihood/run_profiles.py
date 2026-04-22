"""
run_profiles.py — Orchestrate Stage 9 profile likelihood runs.

For each of 3 reference curves:
  - 1D profiles: 4 parameters x 40 grid points
  - 2D profile:  c x k1 on 25x25 grid

Saves results to 05_results/stage9/.
"""

import os
import sys
import time
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import chi2 as chi2_dist

sys.path.insert(0, str(Path(__file__).parent.parent))

from stage9.profile_likelihood import profile_1d, profile_2d
from stage9.reference_curves   import ALL_CURVES

OUT_DIR = r"D:\AI_Projects\research\05_results\stage9"

PARAM_NAMES = {0: "c", 1: "k1", 2: "k2", 3: "kappa"}

# ── Parameter bounds (physical units) ────────────────────────────────────────
BOUNDS_DICT = {
    0: (1e5,  5e6),        # c     [Pa]
    1: (1e6,  2e9),        # k1    [Pa]
    2: (0.1,  2000.0),     # k2    [-]
    3: (0.0,  1.0 / 3.0),  # kappa [-]
}

# ── Profile grids ─────────────────────────────────────────────────────────────
N_GRID_1D = 40
N_GRID_2D = 25

PARAM_GRIDS = {
    0: np.logspace(np.log10(1e5),  np.log10(5e6),   N_GRID_1D),
    1: np.logspace(np.log10(1e6),  np.log10(2e9),   N_GRID_1D),
    2: np.logspace(np.log10(0.1),  np.log10(2000.0),N_GRID_1D),
    3: np.linspace(0.0, 1.0 / 3.0, N_GRID_1D),
}

C_GRID_2D  = np.logspace(np.log10(1e5),  np.log10(5e6), N_GRID_2D)
K1_GRID_2D = np.logspace(np.log10(1e6),  np.log10(2e9), N_GRID_2D)


# ── Confidence interval computation ──────────────────────────────────────────

def _interp_bound(pvals, rss, threshold, side):
    """Find where rss crosses threshold from below (side='lo') or above (side='hi')."""
    below  = np.isfinite(rss) & (rss <= threshold)
    if not np.any(below):
        return np.nan, True
    idxs = np.where(below)[0]
    if side == "lo":
        idx = idxs[0]
        if idx == 0:
            return pvals[0], True
        d = rss[idx] - rss[idx - 1]
        t = (threshold - rss[idx - 1]) / d if d != 0 else 0.0
        return pvals[idx - 1] + t * (pvals[idx] - pvals[idx - 1]), False
    else:
        idx = idxs[-1]
        if idx == len(rss) - 1:
            return pvals[-1], True
        d = rss[idx + 1] - rss[idx]
        t = (threshold - rss[idx]) / d if d != 0 else 1.0
        return pvals[idx] + t * (pvals[idx + 1] - pvals[idx]), False


def compute_ci(df_profile, n_data, n_total_params=4):
    """
    Compute 95% chi-squared and 10% relative CI bounds from a 1D profile.

    Parameters
    ----------
    df_profile : DataFrame with columns param_value, min_rss
    n_data     : int, number of data points in the reference curve
    n_total_params : int, total model params at full fit (default 4)

    Returns
    -------
    dict with keys: rss_min, sigma2_eff, thresh_chisq, thresh_rel,
                    ci_chisq_{lo,hi}, ci_chisq_{lo,hi}_censored,
                    ci_rel_{lo,hi},   ci_rel_{lo,hi}_censored
    """
    rss   = df_profile["min_rss"].values.copy()
    pvals = df_profile["param_value"].values

    rss_min = float(np.nanmin(rss[np.isfinite(rss)])) if np.any(np.isfinite(rss)) else np.nan
    if np.isnan(rss_min):
        return {k: np.nan for k in [
            "rss_min", "sigma2_ef", "thresh_chisq", "thresh_rel",
            "ci_chisq_lo", "ci_chisq_hi", "ci_rel_lo", "ci_rel_hi",
        ]}

    dof        = max(n_data - n_total_params, 1)
    sigma2_eff = rss_min / dof

    thresh_chisq = rss_min + chi2_dist.ppf(0.95, df=1) * sigma2_eff
    thresh_rel   = rss_min * 1.10

    lo_c, lo_c_cens = _interp_bound(pvals, rss, thresh_chisq, "lo")
    hi_c, hi_c_cens = _interp_bound(pvals, rss, thresh_chisq, "hi")
    lo_r, lo_r_cens = _interp_bound(pvals, rss, thresh_rel,   "lo")
    hi_r, hi_r_cens = _interp_bound(pvals, rss, thresh_rel,   "hi")

    return {
        "rss_min":              rss_min,
        "sigma2_ef":           sigma2_eff,
        "thresh_chisq":         thresh_chisq,
        "thresh_rel":           thresh_rel,
        "ci_chisq_lo":          lo_c, "ci_chisq_lo_censored": lo_c_cens,
        "ci_chisq_hi":          hi_c, "ci_chisq_hi_censored": hi_c_cens,
        "ci_rel_lo":            lo_r, "ci_rel_lo_censored":   lo_r_cens,
        "ci_rel_hi":            hi_r, "ci_rel_hi_censored":   hi_r_cens,
    }


def _ci_width(lo, hi, log_param):
    """Width = hi/lo ratio for log-spaced params; hi-lo for kappa."""
    if np.isnan(lo) or np.isnan(hi):
        return np.nan
    if log_param:
        return hi / lo if lo > 0 else np.nan
    return hi - lo


# ── Main runner ───────────────────────────────────────────────────────────────

def run_all_profiles(n_restarts=3):
    os.makedirs(OUT_DIR, exist_ok=True)

    ci_rows   = []
    t_total   = time.time()
    fallback_used = False

    for curve_fn in ALL_CURVES:
        strain, stress, curve_name = curve_fn()
        n_data = len(strain)
        if "fallback" in curve_name:
            fallback_used = True
            print("\n[!] Experimental fallback used — Greene 2020 not digitized.")

        print(f"\n{'='*60}", flush=True)
        print(f"  Curve: {curve_name}  (n={n_data})", flush=True)
        print(f"{'='*60}", flush=True)

        # ── 1D profiles ───────────────────────────────────────────────────────
        t0 = time.time()
        for pidx in range(4):
            pname = PARAM_NAMES[pidx]
            print(f"\n  [1D] profiling {pname} ...", flush=True)
            df = profile_1d(
                pidx, PARAM_GRIDS[pidx], strain, stress,
                BOUNDS_DICT, n_restarts=n_restarts, seed=pidx * 100, verbose=True,
            )
            csv_path = os.path.join(OUT_DIR, f"{curve_name}_profile_{pname}.csv")
            df.to_csv(csv_path, index=False)

            ci = compute_ci(df, n_data)
            for thresh in ("chisq", "rel"):
                lo   = ci[f"ci_{thresh}_lo"]
                hi   = ci[f"ci_{thresh}_hi"]
                lcen = ci[f"ci_{thresh}_lo_censored"]
                hcen = ci[f"ci_{thresh}_hi_censored"]
                w    = _ci_width(lo, hi, pidx in {0, 1, 2})
                ci_rows.append({
                    "curve":       curve_name,
                    "param":       pname,
                    "threshold":   thresh,
                    "rss_min":     ci["rss_min"],
                    "ci_lo":       lo,
                    "ci_hi":       hi,
                    "ci_lo_cens":  lcen,
                    "ci_hi_cens":  hcen,
                    "ci_width":    w,
                })

        print(f"\n  1D profiles done in {time.time()-t0:.1f}s", flush=True)

        # ── 2D profile (c x k1) ───────────────────────────────────────────────
        print(f"\n  [2D] profiling c x k1 ({N_GRID_2D}x{N_GRID_2D} = {N_GRID_2D**2} cells) ...",
              flush=True)
        t0 = time.time()
        residual_2d = profile_2d(
            (0, 1), C_GRID_2D, K1_GRID_2D, strain, stress,
            BOUNDS_DICT, n_restarts=n_restarts, seed=999, verbose=True,
        )
        np.save(os.path.join(OUT_DIR, f"{curve_name}_profile_2d.npy"), residual_2d)
        np.save(os.path.join(OUT_DIR, "c_grid_2d.npy"),  C_GRID_2D)
        np.save(os.path.join(OUT_DIR, "k1_grid_2d.npy"), K1_GRID_2D)
        print(f"  2D profile done in {time.time()-t0:.1f}s", flush=True)

    # ── Save CI summary ───────────────────────────────────────────────────────
    df_ci = pd.DataFrame(ci_rows)
    df_ci.to_csv(os.path.join(OUT_DIR, "stage9_ci_summary.csv"), index=False)
    print(f"\nTotal wall time: {time.time()-t_total:.1f}s", flush=True)
    print(f"Fallback experimental used: {fallback_used}", flush=True)

    return df_ci, fallback_used


def print_ci_table(df_ci):
    print("\n=== CONFIDENCE INTERVAL SUMMARY (chi-squared 95%) ===")
    sub = df_ci[df_ci["threshold"] == "chisq"][
        ["curve", "param", "ci_lo", "ci_hi", "ci_width", "ci_lo_cens", "ci_hi_cens"]
    ].copy()
    print(sub.to_string(index=False))

    print("\n=== CONFIDENCE INTERVAL SUMMARY (10% relative) ===")
    sub = df_ci[df_ci["threshold"] == "rel"][
        ["curve", "param", "ci_lo", "ci_hi", "ci_width", "ci_lo_cens", "ci_hi_cens"]
    ].copy()
    print(sub.to_string(index=False))


if __name__ == "__main__":
    df_ci, fallback = run_all_profiles(n_restarts=3)
    print_ci_table(df_ci)
