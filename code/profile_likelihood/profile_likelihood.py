"""
profile_likelihood.py — 1D and 2D profile likelihood for HGO identifiability.

Profile likelihood for parameter theta_i: fix theta_i at a grid of values,
re-optimise remaining parameters against a reference curve, record RSS at each
grid point. Sharp minima -> well-identified; broad valleys -> non-identifiable.

Log-space optimisation for c, k1, k2 (indices 0, 1, 2); kappa (index 3) linear.
"""

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))
from stage7.hgo_analytical import hgo_uniaxial_stress

LOG_PARAMS   = frozenset([0, 1, 2])
PARAM_NAMES  = {0: "c", 1: "k1", 2: "k2", 3: "kappa"}


# ── Internal helpers ──────────────────────────────────────────────────────────

def _residuals_fn(x_t, free_indices, fixed_dict, strain, stress):
    """Residual vector (relative) for least_squares; free params in transformed space."""
    params = [0.0] * 4
    for pi, val in fixed_dict.items():
        params[pi] = val
    for k, fi in enumerate(free_indices):
        params[fi] = np.exp(x_t[k]) if fi in LOG_PARAMS else x_t[k]
    sigma = hgo_uniaxial_stress(strain, *params)
    ref   = np.maximum(np.abs(stress), 1e3)
    return (sigma - stress) / ref


def _make_bounds_transformed(free_indices, bounds_dict):
    lb, ub = [], []
    for fi in free_indices:
        lo, hi = bounds_dict[fi]
        if fi in LOG_PARAMS:
            lb.append(np.log(lo)); ub.append(np.log(hi))
        else:
            lb.append(lo);         ub.append(hi)
    return lb, ub


def _optimize_free(free_indices, fixed_dict, bounds_dict, strain, stress, n_restarts, rng):
    """
    Optimise free parameters with specified parameters held constant.

    Returns
    -------
    best_rss : float
    best_params : dict  {param_index: value} for all 4 params
    n_successful : int  number of restarts that converged (status > 0)
    """
    if not free_indices:
        params = [0.0] * 4
        for pi, v in fixed_dict.items():
            params[pi] = v
        rss = np.sum(_residuals_fn([], [], fixed_dict, strain, stress) ** 2
                     if False else
                     ((hgo_uniaxial_stress(strain, *params) - stress) /
                      np.maximum(np.abs(stress), 1e3)) ** 2)
        return rss, dict(fixed_dict), 1

    lb, ub = _make_bounds_transformed(free_indices, bounds_dict)
    best_rss    = np.inf
    best_params = None
    n_success   = 0

    for _ in range(n_restarts):
        p0 = [rng.uniform(lo, hi) for lo, hi in zip(lb, ub)]
        try:
            res = least_squares(
                _residuals_fn, p0,
                args=(free_indices, fixed_dict, strain, stress),
                bounds=(lb, ub), method="trf",
                ftol=1e-10, xtol=1e-10, gtol=1e-10, max_nfev=5000,
            )
            rss = float(np.sum(res.fun ** 2))
            if rss < best_rss:
                best_rss = rss
                p_phys = dict(fixed_dict)
                for k, fi in enumerate(free_indices):
                    p_phys[fi] = float(np.exp(res.x[k]) if fi in LOG_PARAMS else res.x[k])
                best_params = p_phys
            if res.status > 0:
                n_success += 1
        except Exception:
            pass

    if best_params is None:
        best_rss    = np.inf
        best_params = {**fixed_dict, **{fi: np.nan for fi in free_indices}}

    return best_rss, best_params, n_success


# ── Public API ────────────────────────────────────────────────────────────────

def profile_1d(param_index, param_values, reference_strain, reference_stress,
               bounds_dict, n_restarts=3, seed=0, verbose=True):
    """
    1D profile likelihood for a single HGO parameter.

    Parameters
    ----------
    param_index : int
        Parameter to profile: 0=c, 1=k1, 2=k2, 3=kappa.
    param_values : array-like
        Grid of physical values at which to fix the profiled parameter.
    reference_strain, reference_stress : array-like
        Reference (strain, stress) curve in SI units.
    bounds_dict : dict
        {param_index: (lo_physical, hi_physical)} for all 4 parameters.
    n_restarts : int
        Random restarts for the inner least-squares optimisation.
    seed : int
        RNG seed for reproducibility.
    verbose : bool
        Print progress.

    Returns
    -------
    pd.DataFrame
        Columns: param_value, min_rss, n_restarts_successful,
                 best_c, best_k1, best_k2, best_kappa.
    """
    rng          = np.random.default_rng(seed)
    strain       = np.asarray(reference_strain, dtype=float)
    stress       = np.asarray(reference_stress, dtype=float)
    free_indices = [i for i in range(4) if i != param_index]
    pname        = PARAM_NAMES[param_index]

    records = []
    for idx, val in enumerate(param_values):
        if verbose and idx % 10 == 0:
            print(f"  profile_1d [{pname}]: {idx+1}/{len(param_values)}", flush=True)
        fixed_dict = {param_index: float(val)}
        rss, best, n_ok = _optimize_free(
            free_indices, fixed_dict, bounds_dict, strain, stress, n_restarts, rng
        )
        records.append({
            "param_value":           float(val),
            "min_rss":               rss,
            "n_restarts_successful": n_ok,
            "best_c":                best.get(0, np.nan),
            "best_k1":               best.get(1, np.nan),
            "best_k2":               best.get(2, np.nan),
            "best_kappa":            best.get(3, np.nan),
        })

    return pd.DataFrame(records)


def profile_2d(param_indices, param_grid_i, param_grid_j,
               reference_strain, reference_stress,
               bounds_dict, n_restarts=3, seed=0, verbose=True):
    """
    2D profile likelihood for a pair of HGO parameters.

    Parameters
    ----------
    param_indices : tuple of 2 ints
        Indices of the two parameters to profile jointly (e.g., (0, 1) for c, k1).
    param_grid_i, param_grid_j : array-like
        1D physical-value grids for the first and second profiled parameters.
    reference_strain, reference_stress : array-like
    bounds_dict : dict
    n_restarts : int
    seed : int
    verbose : bool

    Returns
    -------
    residual_2d : ndarray, shape (len(param_grid_i), len(param_grid_j))
        Minimum RSS at each (param_i, param_j) grid point.
        residual_2d[i, j] corresponds to (param_grid_i[i], param_grid_j[j]).
    """
    rng          = np.random.default_rng(seed)
    strain       = np.asarray(reference_strain, dtype=float)
    stress       = np.asarray(reference_stress, dtype=float)
    pi, pj       = param_indices
    free_indices = [k for k in range(4) if k not in param_indices]

    ni, nj       = len(param_grid_i), len(param_grid_j)
    residual_2d  = np.full((ni, nj), np.inf)
    total        = ni * nj
    done         = 0

    for i, vi in enumerate(param_grid_i):
        for j, vj in enumerate(param_grid_j):
            fixed_dict = {pi: float(vi), pj: float(vj)}
            rss, _, _  = _optimize_free(
                free_indices, fixed_dict, bounds_dict, strain, stress, n_restarts, rng
            )
            residual_2d[i, j] = rss
            done += 1
            if verbose and done % 50 == 0:
                print(f"  profile_2d: {done}/{total}", flush=True)

    return residual_2d
