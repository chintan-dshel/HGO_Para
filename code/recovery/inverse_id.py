"""
inverse_id.py — Inverse parameter identification for HGO constitutive model.

Fits all four HGO parameters (c, k1, k2, kappa) to measured stress-strain data
using trust-region least squares (scipy TRF). Optimizes c, k1, k2 in log-space
to handle the order-of-magnitude variation across the parameter space; kappa is
kept linear because it has a finite, bounded range [0, 1/3].

Residuals are normalized by the local stress magnitude (relative residuals) to
weight all strain levels equally, preventing high-strain points from dominating.
"""

import numpy as np
from scipy.optimize import least_squares

from .hgo_analytical import hgo_uniaxial_stress
from .hgo_param_ranges import PARAM_RANGES


def identify_hgo_params(
    strain_data,
    stress_data,
    bounds=None,
    initial_guess=None,
    log_scale=True,
):
    """
    Recover HGO parameters from stress-strain data.

    Parameters
    ----------
    strain_data : ndarray
        Engineering strain values.
    stress_data : ndarray
        Cauchy stress values (Pa), possibly with noise.
    bounds : dict or None
        {'c': (min, max), 'k1': (min, max), 'k2': (min, max), 'kappa': (min, max)}.
        Defaults to PARAM_RANGES bounds.
    initial_guess : tuple or None
        (c, k1, k2, kappa) in physical units. Defaults to geometric mean of bounds
        for log-scale params, midpoint for kappa.
    log_scale : bool
        If True, optimize log(c), log(k1), log(k2) and linear kappa.
        Strongly recommended: c, k1, k2 span several orders of magnitude.

    Returns
    -------
    dict with keys:
        fitted_params  : dict {'c', 'k1', 'k2', 'kappa'} in physical units (Pa / -)
        residual_sum_squared : float, sum of squared relative residuals
        convergence_status   : int, scipy least_squares status code (>0 = success)
        n_evaluations        : int, number of function evaluations
        success              : bool
    """
    if bounds is None:
        bounds = {k: (v["min"], v["max"]) for k, v in PARAM_RANGES.items()}

    cb   = bounds["c"]
    k1b  = bounds["k1"]
    k2b  = bounds["k2"]
    kpb  = bounds["kappa"]

    # Normalisation floor: 1 kPa avoids division by zero at strain=0
    _STRESS_FLOOR = 1e3

    if log_scale:
        lb = [np.log(cb[0]),  np.log(k1b[0]),  np.log(k2b[0]),  kpb[0]]
        ub = [np.log(cb[1]),  np.log(k1b[1]),  np.log(k2b[1]),  kpb[1]]

        if initial_guess is None:
            p0 = [(a + b) * 0.5 for a, b in zip(lb, ub)]
        else:
            c0, k10, k20, kp0 = initial_guess
            p0 = [np.log(c0), np.log(k10), np.log(k20), float(kp0)]

        def _residuals(p):
            c     = np.exp(p[0])
            k1    = np.exp(p[1])
            k2    = np.exp(p[2])
            kappa = p[3]
            sigma = hgo_uniaxial_stress(strain_data, c, k1, k2, kappa)
            ref   = np.maximum(np.abs(stress_data), _STRESS_FLOOR)
            return (sigma - stress_data) / ref

        def _unpack(x):
            return np.exp(x[0]), np.exp(x[1]), np.exp(x[2]), x[3]

    else:
        lb = [cb[0],  k1b[0],  k2b[0],  kpb[0]]
        ub = [cb[1],  k1b[1],  k2b[1],  kpb[1]]

        if initial_guess is None:
            p0 = [(a + b) * 0.5 for a, b in zip(lb, ub)]
        else:
            p0 = list(initial_guess)

        def _residuals(p):
            sigma = hgo_uniaxial_stress(strain_data, *p)
            ref   = np.maximum(np.abs(stress_data), _STRESS_FLOOR)
            return (sigma - stress_data) / ref

        def _unpack(x):
            return tuple(x)

    try:
        result = least_squares(
            _residuals, p0,
            bounds=(lb, ub),
            method="trf",
            ftol=1e-12,
            xtol=1e-12,
            gtol=1e-12,
            max_nfev=10_000,
        )
        c_fit, k1_fit, k2_fit, kp_fit = _unpack(result.x)

        return {
            "fitted_params":          {"c": c_fit, "k1": k1_fit, "k2": k2_fit, "kappa": kp_fit},
            "residual_sum_squared":   float(np.sum(result.fun ** 2)),
            "convergence_status":     int(result.status),
            "n_evaluations":          int(result.nfev),
            "success":                bool(result.status > 0),
        }

    except Exception as exc:
        return {
            "fitted_params":          {"c": np.nan, "k1": np.nan, "k2": np.nan, "kappa": np.nan},
            "residual_sum_squared":   np.inf,
            "convergence_status":     -1,
            "n_evaluations":          0,
            "success":                False,
            "error":                  str(exc),
        }


if __name__ == "__main__":
    from .hgo_param_ranges import CANONICAL_PARAMS
    from .synthetic_data import generate_synthetic_curve

    strain, stress = generate_synthetic_curve(CANONICAL_PARAMS, n_points=50)
    result = identify_hgo_params(strain, stress)

    fp = result["fitted_params"]
    print("Recovery from clean 50-point curve:")
    for k in ("c", "k1", "k2", "kappa"):
        true = CANONICAL_PARAMS[k]
        fit  = fp[k]
        err  = (fit - true) / true * 100 if abs(true) > 1e-12 else (fit - true)
        print(f"  {k:6s}: true={true:.4g}  fit={fit:.4g}  err={err:+.2f}%")
    print(f"  status={result['convergence_status']}  nfev={result['n_evaluations']}")
    print(f"  RSS={result['residual_sum_squared']:.3e}")
    print("PASS" if result["success"] else "WARNING: did not converge")
