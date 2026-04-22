"""
recovery_experiment.py — Full parameter-recovery experiment suite.

Design:
  Factor 1 — data sparsity : n_points in {5, 10, 20, 50, 100}
  Factor 2 — noise         : none | 2% relative | 5% relative  (3 conditions)
  Factor 3 — true params   : 20 LHS draws from full parameter space
  Factor 4 — initial guess : 5 random starts per (truth, condition)

Total: 5 × 3 × 20 × 5 = 1500 experiments.

Results saved to:
  05_results/stage7_recovery_results.csv
  05_results/stage7_recovery_results.pkl
"""

import time
import numpy as np
import pandas as pd

from .hgo_param_ranges import PARAM_RANGES
from .synthetic_data import generate_synthetic_curve
from .inverse_id import identify_hgo_params


# ── Experimental factors ────────────────────────────────────────────────────

N_POINTS_LIST = [5, 10, 20, 50, 100]

NOISE_CONDITIONS = [
    {"noise_type": "none",              "noise_level": 0.00},
    {"noise_type": "gaussian_relative", "noise_level": 0.02},
    {"noise_type": "gaussian_relative", "noise_level": 0.05},
]

N_TRUTHS = 20
N_STARTS = 5
LHS_SEED = 42


# ── Latin Hypercube sampling ────────────────────────────────────────────────

def sample_lhs_params(n_samples=N_TRUTHS, seed=LHS_SEED):
    """
    Draw n_samples parameter sets via Latin Hypercube Sampling.

    Log-uniform for c, k1, k2; linear-uniform for kappa.
    Returns list of dicts with keys 'c', 'k1', 'k2', 'kappa'.
    """
    try:
        from pyDOE3 import lhs
        X = lhs(4, samples=n_samples, criterion="maximin", seed=seed)
    except Exception:
        rng = np.random.RandomState(seed)
        X   = rng.random((n_samples, 4))

    pr = PARAM_RANGES
    sets = []
    for row in X:
        c     = np.exp(np.log(pr["c"]["min"])     + row[0] * np.log(pr["c"]["max"]     / pr["c"]["min"]))
        k1    = np.exp(np.log(pr["k1"]["min"])    + row[1] * np.log(pr["k1"]["max"]    / pr["k1"]["min"]))
        k2    = np.exp(np.log(pr["k2"]["min"])    + row[2] * np.log(pr["k2"]["max"]    / pr["k2"]["min"]))
        kappa = pr["kappa"]["min"] + row[3] * (pr["kappa"]["max"] - pr["kappa"]["min"])
        sets.append({"c": c, "k1": k1, "k2": k2, "kappa": kappa})

    return sets


# ── Single-experiment runner ────────────────────────────────────────────────

def _random_initial_guess(seed):
    """Draw one random initial guess, log-uniform for c/k1/k2, linear for kappa."""
    pr  = PARAM_RANGES
    rng = np.random.RandomState(seed)
    c0     = np.exp(rng.uniform(np.log(pr["c"]["min"]),  np.log(pr["c"]["max"])))
    k1_0   = np.exp(rng.uniform(np.log(pr["k1"]["min"]), np.log(pr["k1"]["max"])))
    k2_0   = np.exp(rng.uniform(np.log(pr["k2"]["min"]), np.log(pr["k2"]["max"])))
    kp0    = rng.uniform(pr["kappa"]["min"], pr["kappa"]["max"])
    return (c0, k1_0, k2_0, kp0)


# ── Full experiment loop ────────────────────────────────────────────────────

def run_all_experiments(strain_max=0.04, verbose=True):
    """
    Run the complete 1500-experiment recovery study.

    Returns
    -------
    pd.DataFrame
        One row per experiment. Columns: true params, conditions,
        initial guess, fitted params, per-parameter errors, diagnostics.
    """
    true_param_sets = sample_lhs_params()

    records  = []
    n_total  = len(N_POINTS_LIST) * len(NOISE_CONDITIONS) * N_TRUTHS * N_STARTS
    n_done   = 0
    t_start  = time.time()

    for np_idx, n_pts in enumerate(N_POINTS_LIST):
        for nc_idx, noise_cond in enumerate(NOISE_CONDITIONS):
            for t_idx, true_params in enumerate(true_param_sets):

                # Reproducible noise seed: unique per (truth, sparsity, noise_cond)
                noise_seed = t_idx * 10_000 + np_idx * 1_000 + nc_idx * 100

                strain_data, stress_data = generate_synthetic_curve(
                    true_params,
                    n_points=n_pts,
                    strain_max=strain_max,
                    noise_type=noise_cond["noise_type"],
                    noise_level=noise_cond["noise_level"],
                    random_seed=noise_seed,
                )

                for s_idx in range(N_STARTS):
                    # Reproducible initial-guess seed: unique per run
                    init_seed   = 50_000 + t_idx * 10_000 + np_idx * 1_000 + nc_idx * 100 + s_idx
                    init_guess  = _random_initial_guess(init_seed)

                    result = identify_hgo_params(
                        strain_data, stress_data,
                        initial_guess=init_guess,
                    )
                    fp = result["fitted_params"]

                    # Per-parameter relative errors (absolute for kappa)
                    def _rel_err(fit, true):
                        if abs(true) > 1e-15:
                            return (fit - true) / true
                        return np.nan

                    records.append({
                        # ground truth
                        "truth_idx":   t_idx,
                        "c_true":      true_params["c"],
                        "k1_true":     true_params["k1"],
                        "k2_true":     true_params["k2"],
                        "kappa_true":  true_params["kappa"],
                        # experimental conditions
                        "n_points":    n_pts,
                        "noise_type":  noise_cond["noise_type"],
                        "noise_level": noise_cond["noise_level"],
                        "noise_seed":  noise_seed,
                        # initial guess
                        "start_idx":   s_idx,
                        "init_c":      init_guess[0],
                        "init_k1":     init_guess[1],
                        "init_k2":     init_guess[2],
                        "init_kappa":  init_guess[3],
                        # fitted parameters
                        "c_fit":       fp["c"],
                        "k1_fit":      fp["k1"],
                        "k2_fit":      fp["k2"],
                        "kappa_fit":   fp["kappa"],
                        # errors
                        "err_c":       _rel_err(fp["c"],     true_params["c"]),
                        "err_k1":      _rel_err(fp["k1"],    true_params["k1"]),
                        "err_k2":      _rel_err(fp["k2"],    true_params["k2"]),
                        "err_kappa":   fp["kappa"] - true_params["kappa"],  # absolute
                        # diagnostics
                        "rss":         result["residual_sum_squared"],
                        "status":      result["convergence_status"],
                        "n_eval":      result["n_evaluations"],
                        "success":     result["success"],
                    })

                    n_done += 1
                    if verbose and n_done % 150 == 0:
                        elapsed = time.time() - t_start
                        rate    = n_done / elapsed
                        eta     = (n_total - n_done) / rate
                        print(f"  {n_done}/{n_total}  ({100*n_done/n_total:.0f}%)  "
                              f"elapsed {elapsed:.0f}s  ETA {eta:.0f}s")

    elapsed = time.time() - t_start
    if verbose:
        print(f"\nDone. {n_total} experiments in {elapsed:.1f}s "
              f"({elapsed/n_total*1000:.1f} ms/experiment)")

    return pd.DataFrame(records)


# ── Entry point ─────────────────────────────────────────────────────────────

if __name__ == "__main__":
    import os

    OUT_DIR = r"D:\AI_Projects\research\05_results"
    os.makedirs(OUT_DIR, exist_ok=True)

    print(f"Running {len(N_POINTS_LIST)*len(NOISE_CONDITIONS)*N_TRUTHS*N_STARTS} experiments...")
    df = run_all_experiments(verbose=True)

    csv_path = os.path.join(OUT_DIR, "stage7_recovery_results.csv")
    pkl_path = os.path.join(OUT_DIR, "stage7_recovery_results.pkl")
    df.to_csv(csv_path, index=False)
    df.to_pickle(pkl_path)
    print(f"Saved: {csv_path}")
    print(f"Saved: {pkl_path}")
    print(f"DataFrame shape: {df.shape}")
    print(f"Success rate: {df['success'].mean()*100:.1f}%")
