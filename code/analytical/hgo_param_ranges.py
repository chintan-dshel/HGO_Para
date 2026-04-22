"""
hgo_param_ranges.py — Parameter ranges and canonical values for HGO tendon model.

All stress/stiffness units in Pa. Ranges are SI throughout.
"""

# Literature-anchored parameter ranges for human/bovine tendon.
# Sampling strategy: log-uniform for c, k1, k2 (span orders of magnitude);
# linear-uniform for kappa (bounded [0, 1/3]).
PARAM_RANGES = {
    "c": {
        "min": 1e5,
        "max": 5e6,
        "scale": "log",
        "unit": "Pa",
        "cite": "Lee 2017 (J Biomech Eng): matrix ground-substance stiffness 0.1–5 MPa",
    },
    "k1": {
        "min": 1e6,
        "max": 2e9,
        "scale": "log",
        "unit": "Pa",
        "cite": "Forsyth 2022 (Acta Biomater): fiber stiffness parameter 1–2000 MPa for tendon",
    },
    "k2": {
        "min": 0.1,
        "max": 2000.0,
        "scale": "log",
        "unit": "dimensionless",
        "cite": "Forsyth 2022 (Acta Biomater): fiber nonlinearity 0.1–2000 for tendon",
    },
    "kappa": {
        "min": 0.0,
        "max": 1.0 / 3.0,
        "scale": "linear",
        "unit": "dimensionless",
        "cite": "Gasser-Ogden-Holzapfel 2006 (J R Soc Interface): kappa in [0, 1/3]; "
                "0 = perfectly aligned, 1/3 = fully isotropic",
    },
}

# Canonical ground-truth set: mid-range tendon, moderate dispersion.
# Used as a reference case; Stage 7 recovery experiments also sweep the full space.
CANONICAL_PARAMS = {
    "c":     5e5,    # 0.5 MPa  — matrix stiffness
    "k1":    5e7,    # 50 MPa   — fiber stiffness
    "k2":    20.0,   # —        — fiber nonlinearity
    "kappa": 0.1,    # —        — moderate dispersion
}

PARAM_NAMES  = list(PARAM_RANGES.keys())           # ['c', 'k1', 'k2', 'kappa']
PARAM_LABELS = ["c (Pa)", "k₁ (Pa)", "k₂", "κ"]  # display labels


if __name__ == "__main__":
    print("Parameter ranges (SI units):")
    for name, info in PARAM_RANGES.items():
        print(f"  {name:6s}: [{info['min']:.3g}, {info['max']:.3g}]  "
              f"({info['scale']})  — {info['cite'][:60]}")
    print()
    print("Canonical parameters:")
    for k, v in CANONICAL_PARAMS.items():
        print(f"  {k:6s} = {v:.3g}")
