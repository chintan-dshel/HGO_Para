"""
sobol_analysis.py — Sobol index computation and storage.

Computes first-order (S1), total-order (ST), and second-order (S2) Sobol indices
for each output metric using SALib's Saltelli estimator with bootstrap confidence
intervals.
"""

import os
import time
import numpy as np
import pandas as pd
from SALib.analyze import sobol as sobol_analyze

from .sobol_sampling import PROBLEM, PARAM_NAMES_ASCII, generate_samples
from .output_metrics import compute_all_metrics, METRIC_NAMES

OUT_DIR = r"D:\AI_Projects\research\05_results"


def run_sobol_analysis(
    X_physical: np.ndarray,
    metric_arrays: dict,
    num_resamples: int = 1000,
    conf_level: float = 0.95,
    seed: int = 42,
    problem_override: dict = None,
) -> tuple:
    """
    Compute Sobol indices for all output metrics.

    Parameters
    ----------
    X_physical : ndarray, shape (N_total, 4)
        Saltelli samples in physical units (used only for shape check).
    metric_arrays : dict
        {metric_name: ndarray(N_total)} from compute_all_metrics.
    num_resamples : int
        Bootstrap resamples for confidence intervals (1000 for stable CIs).
    conf_level : float
        Confidence level for intervals.
    seed : int
        Bootstrap random seed for reproducibility.

    Returns
    -------
    df_st : pd.DataFrame
        First- and total-order indices indexed by (metric, param).
        Columns: S1, S1_conf, ST, ST_conf.
    df_s2 : pd.DataFrame
        Second-order interaction indices indexed by (metric, param_pair).
        Columns: S2, S2_conf, param1, param2.
    """
    records_st = []
    records_s2 = []
    problem     = problem_override if problem_override is not None else PROBLEM
    n_params    = problem["num_vars"]
    param_names = PARAM_NAMES_ASCII

    for metric_name in METRIC_NAMES:
        Y = metric_arrays[metric_name]

        # Skip metrics with near-zero variance (e.g. transition_strain is constant
        # at 0.04 for all HGO parameter combinations in the 0-4% range — the model
        # is always convex there, so this metric carries no sensitivity information).
        if np.std(Y) < 1e-10 * (np.abs(np.mean(Y)) + 1e-30):
            print(f"  [{metric_name}] constant output (std={np.std(Y):.2e}) — "
                  f"skipping Sobol analysis, setting indices to NaN")
            _ = [np.nan] * n_params
            for i, pname in enumerate(param_names):
                records_st.append({
                    "metric": metric_name, "param": pname,
                    "S1": np.nan, "S1_conf": np.nan,
                    "ST": np.nan, "ST_conf": np.nan,
                })
            for i in range(n_params):
                for j in range(i + 1, n_params):
                    records_s2.append({
                        "metric": metric_name,
                        "param1": param_names[i], "param2": param_names[j],
                        "pair":   f"{param_names[i]}-{param_names[j]}",
                        "S2": np.nan, "S2_conf": np.nan,
                    })
            continue

        Si = sobol_analyze.analyze(
            problem, Y,
            calc_second_order=True,
            num_resamples=num_resamples,
            conf_level=conf_level,
            print_to_console=False,
            seed=seed,
        )

        # First- and total-order indices
        for i, pname in enumerate(param_names):
            records_st.append({
                "metric":  metric_name,
                "param":   pname,
                "S1":      float(Si["S1"][i]),
                "S1_conf": float(Si["S1_conf"][i]),
                "ST":      float(Si["ST"][i]),
                "ST_conf": float(Si["ST_conf"][i]),
            })

        # Second-order indices — upper triangle only
        for i in range(n_params):
            for j in range(i + 1, n_params):
                records_s2.append({
                    "metric":  metric_name,
                    "param1":  param_names[i],
                    "param2":  param_names[j],
                    "pair":    f"{param_names[i]}-{param_names[j]}",
                    "S2":      float(Si["S2"][i, j]),
                    "S2_conf": float(Si["S2_conf"][i, j]),
                })

    df_st = pd.DataFrame(records_st)
    df_s2 = pd.DataFrame(records_s2)
    return df_st, df_s2


def run_and_save(N: int = 1024) -> tuple:
    """
    Full pipeline: sample → evaluate → analyse → save.

    Returns
    -------
    df_st, df_s2, metric_arrays, X_physical
    """
    os.makedirs(OUT_DIR, exist_ok=True)

    print(f"Generating Sobol samples  (N={N}, total={N*10:,}) ...", flush=True)
    t0 = time.time()
    X_physical = generate_samples(N=N)
    print(f"  Sampling done in {time.time()-t0:.2f}s", flush=True)

    print("Evaluating output metrics ...", flush=True)
    t0 = time.time()
    metric_arrays = compute_all_metrics(X_physical)
    print(f"  Metrics done in {time.time()-t0:.2f}s", flush=True)

    print("Computing Sobol indices (bootstrap CI, 1000 resamples) ...", flush=True)
    t0 = time.time()
    df_st, df_s2 = run_sobol_analysis(X_physical, metric_arrays)
    print(f"  Analysis done in {time.time()-t0:.2f}s", flush=True)

    # Save
    st_path  = os.path.join(OUT_DIR, "stage8_sobol_indices.csv")
    s2_path  = os.path.join(OUT_DIR, "stage8_sobol_s2_indices.csv")
    df_st.to_csv(st_path,  index=False)
    df_s2.to_csv(s2_path,  index=False)
    print(f"Saved: {st_path}")
    print(f"Saved: {s2_path}")

    return df_st, df_s2, metric_arrays, X_physical


if __name__ == "__main__":
    df_st, df_s2, _, _ = run_and_save(N=1024)

    print("\n=== FIRST-ORDER (S1) ===")
    pivot = df_st.pivot(index="param", columns="metric", values="S1").round(3)
    print(pivot.to_string())

    print("\n=== TOTAL-ORDER (ST) ===")
    pivot = df_st.pivot(index="param", columns="metric", values="ST").round(3)
    print(pivot.to_string())

    print("\n=== TOP 10 SECOND-ORDER INTERACTIONS (across all metrics) ===")
    top = df_s2.nlargest(10, "S2")[["metric", "pair", "S2", "S2_conf"]]
    print(top.to_string(index=False))
