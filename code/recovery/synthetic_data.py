"""
synthetic_data.py — Synthetic HGO stress-strain curve generator.
"""

import numpy as np
from .hgo_analytical import hgo_uniaxial_stress


def generate_synthetic_curve(
    params,
    n_points,
    strain_max=0.04,
    noise_type=None,
    noise_level=0.0,
    random_seed=None,
):
    """
    Generate a synthetic HGO stress-strain curve with optional noise.

    Parameters
    ----------
    params : dict or tuple
        HGO parameters. Dict with keys 'c', 'k1', 'k2', 'kappa', or
        tuple (c, k1, k2, kappa).
    n_points : int
        Number of strain points, evenly spaced from 0 to strain_max.
    strain_max : float
        Maximum engineering strain (default 0.04 = 4%).
    noise_type : str or None
        'none' or None : clean data
        'gaussian_absolute' : additive Gaussian noise with std = noise_level (Pa)
        'gaussian_relative' : multiplicative noise, std = noise_level * |stress|
    noise_level : float
        Noise amplitude. Ignored when noise_type is None or 'none'.
        For 'gaussian_relative': 0.02 = clean experiment, 0.05 = typical experiment.
    random_seed : int or None
        Seed for reproducibility.

    Returns
    -------
    strain_array : ndarray, shape (n_points,)
        Engineering strain values.
    stress_array : ndarray, shape (n_points,)
        Cauchy stress values (Pa), with noise if requested.
    """
    strain_array = np.linspace(0.0, strain_max, n_points)

    if isinstance(params, dict):
        stress_clean = hgo_uniaxial_stress(strain_array, **params)
    else:
        stress_clean = hgo_uniaxial_stress(strain_array, *params)

    if noise_type in (None, "none") or noise_level == 0.0:
        return strain_array, stress_clean.copy()

    rng = np.random.RandomState(random_seed)

    if noise_type == "gaussian_absolute":
        noise = rng.normal(0.0, noise_level, size=strain_array.shape)
    elif noise_type == "gaussian_relative":
        noise = rng.normal(0.0, noise_level * np.abs(stress_clean), size=strain_array.shape)
    else:
        raise ValueError(
            f"Unknown noise_type '{noise_type}'. "
            "Use None, 'none', 'gaussian_absolute', or 'gaussian_relative'."
        )

    return strain_array, stress_clean + noise


if __name__ == "__main__":
    from .hgo_param_ranges import CANONICAL_PARAMS

    strain, stress = generate_synthetic_curve(CANONICAL_PARAMS, n_points=20)
    print(f"Clean curve ({len(strain)} points, strain 0–{strain[-1]*100:.1f}%):")
    print(f"  stress[0] = {stress[0]:.1f} Pa (should be 0)")
    print(f"  stress[-1] = {stress[-1]/1e3:.1f} kPa at ε={strain[-1]*100:.1f}%")

    strain_n, stress_n = generate_synthetic_curve(
        CANONICAL_PARAMS, n_points=20,
        noise_type="gaussian_relative", noise_level=0.05, random_seed=0
    )
    snr = stress[-1] / (0.05 * stress[-1])
    print(f"\n5% relative noise: SNR at max strain = {snr:.1f}")
    print("PASS")
