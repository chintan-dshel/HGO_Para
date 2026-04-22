# Goh et al. 2018 — Mouse Tail Tendon Fascicle Mechanics

**Original dataset DOI:** https://doi.org/10.6084/m9.figshare.5640664.v2
**Original paper:** Goh K-L et al. (2018) Scientific Data 5:180140
**License:** CC BY 4.0 (inherited)

## Contents of this directory

| Path | Description |
|------|-------------|
| `raw/` | Raw load-displacement `.txt` files (183 specimens, tab-delimited) |
| `processed/` | Converted engineering stress-strain CSV files (one per specimen) |
| `metadata.csv` | Per-specimen metadata: age, diameter, filter metrics |

## Subsetting rationale

The original dataset contains 269 fascicle specimens across 8 age groups
(1.6 – 35.3 months). We retained the **183 specimens** that satisfy all three
quality criteria used in our study:

1. **Strain range ≥ 4%** — specimen reached our fitting upper bound
2. **≥ 20 data points** in the 0–4% strain window (adequate sampling density)
3. **Monotonic** stress-strain response in the 0–4% range (tolerance: 0.5% of
   stress range, to accommodate minor measurement noise)

Excluded specimens: 86 total (short-range or non-monotonic).
For the full 269-specimen dataset, download from the original figshare DOI above.

## File format

### raw/*.txt
Tab-delimited, 3 header rows, columns:
- Column 4 (0-indexed): displacement (mm)
- Column 5 (0-indexed): load (g)

### processed/*_processed.csv
Two columns: `strain` (engineering, dimensionless), `stress_Pa` (engineering, Pa)

Conversion:
- Gauge length L₀ = 7.0 mm (constant; paper: "7 mm length samples")
- Reference displacement D₀ = first displacement reading (specimen just taut)
- strain = (D − D₀) / L₀
- force_N = load_g × 9.80665 × 10⁻³
- area_m² = π × (diameter_μm × 10⁻⁶ / 2)²
- stress_Pa = force_N / area_m²

### metadata.csv
Columns: `specimen_id`, `mouse_id`, `age_group`, `age_months`, `diameter_um`,
`area_m2`, `n_points_in_range`, `max_strain_in_data`, `stress_at_4pct_Pa`

## Citation

If you use this subset, please cite both the original dataset:

> Goh K-L, Meakin JR, Hukins DWL (2018). Ageing changes in the mechanical
> properties of mouse tail tendon fascicles. Scientific Data 5:180140.
> https://doi.org/10.1038/sdata.2018.140

and this study (see top-level CITATION.cff).
