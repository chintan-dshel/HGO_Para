# Extended Methodology Notes

## 1. HGO constitutive model

The Holzapfel-Gasser-Ogden (HGO) strain energy density for an incompressible,
transversely isotropic material with one preferred fibre direction:

    Psi = c(I1 - 3) + (k1 / 2k2) * [exp(k2 * (kappa*I1 + (1-3*kappa)*I4* - 1)^2) - 1]

where I4* = max(I4, 1) (fibres only bear load in tension), kappa in [0, 1/3]
governs fibre dispersion (0 = fully aligned, 1/3 = isotropic).

In all study stages we fix kappa = 0 (fully aligned fibres), reducing to:

    Psi = c(I1 - 3) + (k1 / 2k2) * [exp(k2 * (I4 - 1)^2) - 1]

### Uniaxial closed-form Cauchy stress

For uniaxial tension with stretch lambda = 1 + epsilon:

    I1 = lambda^2 + 2/lambda
    I4 = lambda^2  (fibres parallel to loading axis)

    sigma_Cauchy = 2*c*(lambda^2 - 1/lambda) + 2*k1*(lambda^2 - 1)*exp(k2*(lambda^2-1)^2) * lambda^2

First Piola-Kirchhoff (engineering stress):
    P = sigma_Cauchy / lambda

## 2. Data processing — Goh 2018

### Gauge length
Constant L0 = 7.0 mm for all specimens per the paper ("7 mm length samples").
Confirmed by checking that computed strains at the stated 4% endpoint corresponded
to ~0.28 mm displacement, consistent with the apparatus range.

### Reference displacement
D0 = first displacement reading per specimen (specimen just taken taut). This
zero-shifts the displacement axis before converting to strain. This choice is
standard for soft-tissue tensile testing where toe-region data before taut is
discarded.

### Area calculation
Cross-sectional area assumed circular:
    A = pi * (d_um * 1e-6 / 2)^2
where d_um is the diameter from mechprop.xls (measured optically per Goh 2018).

### Filter criteria
| Criterion | Threshold | Rationale |
|-----------|-----------|-----------|
| Strain range | >= 4% | Fitting requires data to at least the upper bound |
| Data density | >= 20 points in 0-4% | Avoids fitting to sparsely sampled curves |
| Monotonicity | <= 0.5% stress-range drop in 0-4% | Excludes specimens with artefactual unloading |

269 specimens across 8 age groups -> 183 pass all criteria.

### Representative subset for profile likelihood
16 specimens selected: 2 per age group (highest n_points_in_range), covering
1.6–35.3 months. This balances computational cost (~30 min on 4 cores) against
age-group coverage for the identifiability analysis.

## 3. Parameter recovery (Stage 7)

### Parameter space
Ground-truth parameter sets span physiological range:
- c: 0.01–5 MPa (matrix stiffness)
- k1: 1–500 MPa (fibre stiffness)
- k2: 1–200 (dimensionless exponential nonlinearity)

### Optimisation
scipy.optimize.least_squares with 'trf' (trust-region reflective) method.
Log-parameterisation: theta = [log(c), log(k1), log(k2)] for unconstrained
optimisation with positivity constraint implicitly enforced.
5 random starts per experiment to mitigate local minima.

### Noise model
Gaussian additive noise on stress: sigma_noise = noise_fraction * max(stress).
Three noise fractions tested: 0%, 1%, 5%.

### Identifiability metric
A parameter is considered "recovered" if |log(estimate) - log(truth)| < 0.1
(~10% relative error, equivalent to < 1 log10 decade).

## 4. Sobol sensitivity (Stage 8)

SALib library, Saltelli sampling scheme.
N = 1024 base samples -> 1024 * (2D + 2) = 18,432 model evaluations for D=7 outputs.
Outputs: stress at 1%, 2%, 3%, 4% strain; initial tangent stiffness; curvature
parameter; stress ratio (4%/1%).

Second-order indices S2 computed to assess c-k1 interaction.

## 5. Profile likelihood (Stage 9)

### Method
Fix one parameter on a grid of 50 values spanning 3 log-decades around the MLE.
Re-optimise the remaining 2 parameters (inner loop: 5 starts, 'trf').
Profile ΔL(θ_i) = RSS_profile(θ_i) - RSS_MLE.

95% confidence interval: ΔL <= chi2(1, 0.95) = 3.84 (Wilks' theorem).

### 2D profiles
25×25 grid (c vs k1) with k2 optimised out.
Used to visualise the diagonal ridge in (c, k1) space that drives non-identifiability.

### Synthetic data
Same ground-truth sets as Stage 7. 500-point stress-strain curves (0-4% strain).
Noise fraction 1% (moderate, representative of experimental variability).

### Goh 2018 profiles
MLE obtained per specimen (5 starts, best). Profile grid anchored at MLE.
Goh CI CSV columns: specimen_id, param, ci_low, ci_high (log10 scale).

## 6. FE verification (Stage 10E)

### Model
Single solid element (8-node hexahedron), 1 × 1 × 1 mm reference configuration.
Uniaxial compression boundary conditions to induce tension in fibre direction.
LAW42 (Ogden hyperelastic) for matrix: alpha1=2, mu1=2c (μ=2c ensures dW/dI1=c).
25 truss elements for fibres: cross-sectional area = A0/25, oriented along z-axis.
Quasi-static: verified by KE/IE < 5% throughout loading.

### Stress extraction
FE first PK stress = d(IE)/d(DZ) / A0, where IE is internal energy and DZ is
z-displacement, extracted from the time-history (TH) output.

### Pass criteria
|error| < 1% at engineering strains 1%, 2%, 3%, 4% vs analytical first PK.
All 6 parameter sets pass. Maximum error: ~0.3%.

## 7. Figures

| Figure | Description | Source data |
|--------|-------------|-------------|
| Fig 1 | HGO stress-strain family (sensitivity to c, k1, k2) | Analytical |
| Fig 2 | Goh 2018 specimen distribution + representative curves | goh2018/processed/ |
| Fig 3 | Sobol S1 and ST heatmap | stage8_sobol_indices.csv |
| Fig 4 | Sobol S2 second-order indices | stage8_sobol_s2_indices.csv |
| Fig 5 | Parameter recovery accuracy (noise levels) | stage7_recovery_results.csv |
| Fig 6 | Profile likelihood 1D: c, k1, k2 for 3 specimens | stage9/profile_*.csv |
| Fig 7 | Profile likelihood 2D: c vs k1 ridge heatmap | stage9/*.npy |
| Fig 8 | Goh 2018 profile CIs across age groups | stage9/goh_specimen_cis.csv |
| Fig 9 | FE vs analytical first PK stress, 6 parameter sets | stage10e TH CSVs |
