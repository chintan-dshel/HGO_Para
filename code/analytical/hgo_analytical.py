"""
hgo_analytical.py — Analytical HGO constitutive model for uniaxial tension.

Holzapfel-Gasser-Ogden (2006) strain energy with dispersion:

    W = c(I1 - 3) + (k1/2k2)[exp(k2*(I4* - 1)^2) - 1]

    I4* = kappa*I1 + (1 - 3*kappa)*I4       (modified fiber invariant)
    I1  = lambda^2 + 2/lambda               (incompressible uniaxial)
    I4  = lambda^2                          (fiber aligned with loading axis)
    lambda = 1 + strain                     (axial stretch)

Cauchy stress (33-component, traction-free lateral):

    sigma = 2*(c + kappa*Psi)*(lambda^2 - 1/lambda)
            + 2*(1 - 3*kappa)*Psi*lambda^2

    Psi = k1*(I4* - 1)*exp(k2*(I4* - 1)^2)   [fiber only active when I4* > 1]

Units: stress in Pa, strain dimensionless.
"""

import numpy as np


def hgo_uniaxial_stress(strain, c, k1, k2, kappa):
    """
    Cauchy stress for HGO material in uniaxial tension.

    Assumes incompressible, transversely isotropic material with one fiber
    family aligned with the loading axis (M = [0, 0, 1]). Uses the modified
    fiber invariant I4* = kappa*I1 + (1-3*kappa)*I4 (Gasser-Ogden-Holzapfel
    2006) to account for fiber dispersion.

    Parameters
    ----------
    strain : float or ndarray
        Engineering strain (dimensionless), ε = ΔL / L₀.
    c : float
        Neo-Hookean matrix stiffness (Pa). Cauchy stress at small strain ≈ 6c*ε.
    k1 : float
        Fiber stiffness (Pa). Scales the exponential fiber term.
    k2 : float
        Fiber nonlinearity (dimensionless). Higher k2 = sharper toe-to-heel transition.
    kappa : float
        Fiber dispersion [0, 1/3]. kappa=0: perfectly aligned fibers.
        kappa=1/3: fully isotropic fiber distribution.

    Returns
    -------
    float or ndarray
        Axial Cauchy stress (Pa). Zero at zero strain; monotonically increasing
        for positive strain with c > 0, k1 > 0, k2 > 0.

    Notes
    -----
    First Piola-Kirchhoff (engineering) stress = Cauchy / lambda.
    Stage 6 post-processor used first PK; convert with sigma_pk = sigma / (1 + strain).
    """
    strain = np.asarray(strain, dtype=float)
    lam    = 1.0 + strain

    I1  = lam**2 + 2.0 / lam                            # I1 for incompressible uniaxial
    I4s = kappa * I1 + (1.0 - 3.0 * kappa) * lam**2    # modified I4*

    # Fiber active only when I4* > 1 (no compressive fiber response)
    I4s_m1 = np.where(I4s > 1.0, I4s - 1.0, 0.0)
    Psi    = k1 * I4s_m1 * np.exp(k2 * I4s_m1**2)

    sigma = (2.0 * (c + kappa * Psi) * (lam**2 - 1.0 / lam)
             + 2.0 * (1.0 - 3.0 * kappa) * Psi * lam**2)
    return sigma


def hgo_curve(strain_array, params):
    """
    Convenience wrapper: evaluate HGO stress over a strain array.

    Parameters
    ----------
    strain_array : ndarray
        Strain values.
    params : tuple or dict
        If tuple: (c, k1, k2, kappa).
        If dict: keys 'c', 'k1', 'k2', 'kappa'.

    Returns
    -------
    ndarray
        Cauchy stress array (Pa).
    """
    if isinstance(params, dict):
        return hgo_uniaxial_stress(strain_array, **params)
    return hgo_uniaxial_stress(strain_array, *params)


if __name__ == "__main__":
    # Verification against Stage 6 analytical benchmark.
    #
    # Stage 6 post-processor used first Piola-Kirchhoff (engineering) stress:
    #   P = 2c*(lambda - lambda^{-2}) + 2k1*lambda*(lambda^2-1)*exp(k2*(lambda^2-1)^2)
    # and reported P_HGO = 2055.11 kPa at the TH frame nearest to ε=1%
    # (actual frame ε ≈ 0.996%, not exactly 0.01).
    #
    # This module returns Cauchy stress; first PK = Cauchy / lambda.
    # At exactly ε=1.0%, lambda=1.01, first PK ≈ Cauchy / 1.01.

    c, k1, k2, kappa = 0.5e6, 50.0e6, 20.0, 0.0
    eps = 0.01

    sigma_cauchy = float(hgo_uniaxial_stress(eps, c, k1, k2, kappa))
    lam          = 1.0 + eps
    sigma_pk     = sigma_cauchy / lam          # first PK (matches Stage 6 formula)

    # Reference: first PK at exactly ε=0.01, computed analytically
    # P_matrix = 2c(lambda - lambda^{-2}) = 2*0.5e6*(1.01 - 1/1.01^2) = 29703.9 Pa
    # P_fiber  = 2k1*lambda*(lambda^2-1)*exp(k2*(lambda^2-1)^2) = 2046580 Pa
    # P_total  = 2076284 Pa
    ref_pk = 2076284.0  # Pa, first PK at ε=0.01 exactly

    err_pct = abs(sigma_pk - ref_pk) / ref_pk * 100.0

    print("HGO uniaxial stress at eps=1%, kappa=0, c=0.5 MPa, k1=50 MPa, k2=20:")
    print(f"  Cauchy stress:        {sigma_cauchy/1e3:8.2f} kPa")
    print(f"  First PK stress:      {sigma_pk/1e3:8.2f} kPa")
    print(f"  Reference (1st PK):   {ref_pk/1e3:8.2f} kPa  (analytic, eps=0.01 exact)")
    print("  Stage 6 benchmark:     2055.11 kPa  (1st PK, TH frame at eps~0.996%)")
    print(f"  Error vs reference:   {err_pct:.3f}%")
    print()

    assert err_pct < 0.01, f"Formula error: {err_pct:.4f}% vs reference (should be < 0.01%)"

    # Also confirm Stage 6 consistency: at ε=0.996%, first PK should be ~2055 kPa
    stage6_eps = 0.00996
    stage6_pk  = float(hgo_uniaxial_stress(stage6_eps, c, k1, k2, kappa)) / (1.0 + stage6_eps)
    stage6_err = abs(stage6_pk - 2055110.0) / 2055110.0 * 100.0
    print(f"  At eps=0.996% (Stage 6 frame), first PK = {stage6_pk/1e3:.2f} kPa")
    print(f"  vs Stage 6 reported 2055.11 kPa -> {stage6_err:.2f}% difference")
    assert stage6_err < 1.0, f"Stage 6 consistency check failed: {stage6_err:.2f}%"

    print()
    print("PASS — formula verified against Stage 6 analytical benchmark")
