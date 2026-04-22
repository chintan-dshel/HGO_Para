"""
reference_curves.py — Reference stress-strain curves for Stage 9 profile likelihood.

Three curves:
  1. synthetic_clean   — canonical HGO parameters, no noise (n=50, 0-4% strain)
  2. synthetic_noisy   — canonical HGO parameters + 2% relative Gaussian noise
  3. experimental      — fallback synthetic with distinct "plausible experimental"
                         parameters (Greene 2020 figure not digitized in this run;
                         see note below). Flagged in run output.

Greene 2020 note:
  PMC7105874, Fig. 3, rat tail fascicle, slow loading rate (~10 MPa/s).
  The original digitized CSV would live at greene_2020_digitized.csv.
  Columns required: strain (dimensionless), stress_Pa (Pa).
  Cite: Greene et al. (2020) Frontiers in Physiology, DOI:10.3389/fphys.2020.00219.
"""

import numpy as np
import pandas as pd
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).parent.parent))
from stage7.hgo_analytical import hgo_uniaxial_stress

# Canonical HGO parameters (Stage 7)
CANONICAL = {"c": 5e5, "k1": 5e7, "k2": 20.0, "kappa": 0.10}

# Fallback "experimental" parameters — plausible rat tail tendon fascicle,
# distinct from canonical to probe different identifiability characteristics:
# lower matrix stiffness, stiffer/sharper-rising fibers, more aligned (low kappa).
FALLBACK_EXPERIMENTAL = {"c": 2e5, "k1": 1.5e8, "k2": 8.0, "kappa": 0.06}

N_POINTS  = 50
STRAIN_MAX = 0.04
STRAIN    = np.linspace(0.0, STRAIN_MAX, N_POINTS)

_DIR = Path(__file__).parent


def get_synthetic_clean():
    """Noise-free curve from canonical HGO parameters."""
    p = CANONICAL
    stress = hgo_uniaxial_stress(STRAIN, p["c"], p["k1"], p["k2"], p["kappa"])
    return STRAIN.copy(), stress.copy(), "synthetic_clean"


def get_synthetic_noisy(noise_level=0.02, seed=42):
    """Canonical HGO parameters + 2% relative Gaussian noise."""
    strain, stress_clean, _ = get_synthetic_clean()
    rng   = np.random.default_rng(seed)
    sigma = noise_level * np.max(stress_clean)
    noise = rng.normal(0.0, sigma, size=stress_clean.shape)
    return strain, stress_clean + noise, "synthetic_noisy"


def get_experimental():
    """
    Load Greene 2020 digitized data if available, else use fallback.

    Returns
    -------
    strain : ndarray
    stress : ndarray  (Pa)
    name   : str      'experimental_digitized' or 'experimental_fallback'
    """
    csv_path = _DIR / "greene_2020_digitized.csv"
    if csv_path.exists():
        df = pd.read_csv(csv_path)
        return df["strain"].values, df["stress_Pa"].values, "experimental_digitized"

    # Fallback: plausible experimental curve with 5% relative noise
    p = FALLBACK_EXPERIMENTAL
    stress_clean = hgo_uniaxial_stress(STRAIN, p["c"], p["k1"], p["k2"], p["kappa"])
    rng   = np.random.default_rng(99)
    sigma = 0.05 * np.max(stress_clean)
    noise = rng.normal(0.0, sigma, size=stress_clean.shape)
    return STRAIN.copy(), stress_clean + noise, "experimental_fallback"


ALL_CURVES = [get_synthetic_clean, get_synthetic_noisy, get_experimental]
