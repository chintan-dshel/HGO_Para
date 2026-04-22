# Synthetic Data

Synthetic stress-strain curves are generated programmatically from HGO
ground-truth parameters during each analysis stage. They are not stored here
because they can be exactly reproduced from the code and fixed random seeds.

To regenerate:

```bash
python code/reproduce_all.py --skip-sobol
```

This runs Stage 7 (recovery) and Stage 9a (profile likelihood on synthetic
data), which generate synthetic curves internally. The random seeds are fixed
in `recovery/recovery_experiment.py` (LHS_SEED=42) and
`profile_likelihood/run_profiles.py`, ensuring exact reproducibility.

## Parameter space

Synthetic parameters are drawn via Latin Hypercube Sampling from:

| Parameter | Range | Distribution |
|-----------|-------|--------------|
| c | 0.1–5 MPa | Log-uniform |
| k1 | 1–2000 MPa | Log-uniform |
| k2 | 0.1–2000 | Log-uniform |
| kappa | 0–1/3 | Linear-uniform |
