"""
sobol_sampling.py — Sobol sample generation for HGO global sensitivity analysis.

c, k1, k2 are sampled log-uniformly (their natural parameter space spans orders of
magnitude). kappa is sampled linearly on [0, 1/3]. SALib receives log-space bounds
for the first three parameters; physical values are recovered by exp() transform
before model evaluation.

The Sobol indices (S1, ST, S2) are therefore with respect to log-uniform input
distributions, which is the correct interpretation for these parameters.
"""

import numpy as np
from SALib.sample import sobol as sobol_sample

# ── Problem definition (log-space for c, k1, k2; linear for kappa) ────────────

PROBLEM = {
    "num_vars": 4,
    "names":    ["c", "k1", "k2", "kappa"],      # display names
    "bounds":   [
        [np.log(1e5),  np.log(5e6)  ],   # log(c)     Pa,  log-uniform
        [np.log(1e6),  np.log(2e9)  ],   # log(k1)    Pa,  log-uniform
        [np.log(0.1),  np.log(2000) ],   # log(k2)    —,   log-uniform
        [0.0,          1.0 / 3.0    ],   # kappa       —,  linear-uniform
    ],
    # Notes for downstream use
    "_log_params": [0, 1, 2],   # column indices that need exp() transform
}

PARAM_DISPLAY_NAMES = ["c",  "k₁", "k₂", "κ"]   # c, k₁, k₂, κ
PARAM_NAMES_ASCII   = ["c",  "k1",       "k2",       "kappa"]   # safe for filenames


def generate_samples(N: int = 1024) -> np.ndarray:
    """
    Generate Saltelli quasi-random Sobol samples.

    Parameters
    ----------
    N : int
        Base sample size. Total evaluations = N * (2 * num_vars + 2) = N * 10.
        N=1024 → 10,240 model evaluations; sufficient for converged 4-parameter Sobol.

    Returns
    -------
    X_physical : ndarray, shape (N*10, 4)
        Each row is (c, k1, k2, kappa) in physical units (Pa / dimensionless).
        c, k1, k2 have been exp()-transformed from the log-space Saltelli samples.
    """
    X_log = sobol_sample.sample(PROBLEM, N, calc_second_order=True, seed=42)   # (N*10, 4)

    X_physical = X_log.copy()
    for col in PROBLEM["_log_params"]:
        X_physical[:, col] = np.exp(X_log[:, col])
    # kappa column (3) is already linear — no transform needed

    return X_physical


if __name__ == "__main__":
    X = generate_samples(N=1024)
    print(f"Sample shape: {X.shape}  (expected 10240 x 4)")
    print(f"c   range: [{X[:,0].min():.3g}, {X[:,0].max():.3g}] Pa")
    print(f"k1  range: [{X[:,1].min():.3g}, {X[:,1].max():.3g}] Pa")
    print(f"k2  range: [{X[:,2].min():.3g}, {X[:,2].max():.3g}]")
    print(f"kap range: [{X[:,3].min():.4f}, {X[:,3].max():.4f}]")
