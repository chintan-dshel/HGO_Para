# Zenodo Upload Form — Draft Content

Fill this in at https://zenodo.org/uploads/new before uploading the deposit ZIP.

---

## Upload type
Dataset + Software (select "Dataset" as primary, add "Software" as resource type)

## Title
Identifiability of Holzapfel-Gasser-Ogden Constitutive Parameters from Uniaxial Tensile Testing of Mouse Tail Tendon Fascicles: Code, Data, and Results

## Authors / Creators
[Add each author in order]
- Family name: [surname]
  Given name: [given name]
  Affiliation: [institution]
  ORCID: [if available]

## Description (paste into Zenodo's description field)

This dataset contains all code, experimental data, and computational results for
the identifiability study of Holzapfel-Gasser-Ogden (HGO) hyperelastic constitutive
parameters from uniaxial tensile testing of mouse tail tendon fascicles.

**Contents:**
- Python source code for all analysis stages (Sobol sensitivity, parameter recovery,
  profile likelihood, OpenRadioss FE verification, figure generation)
- 183-specimen subset of Goh et al. (2018) mouse tail tendon fascicle data
  (CC BY 4.0, original DOI: 10.6084/m9.figshare.5640664.v2), including raw
  load-displacement files and converted stress-strain CSVs
- All computed results: Sobol indices, recovery experiment outcomes, profile
  likelihood confidence intervals for 16 Goh specimens
- All 9 publication figures (PNG and PDF, 300 DPI)
- Manuscript (Word format)

**Key findings:** The HGO matrix parameter c is structurally non-identifiable
from uniaxial tensile data alone when fibres dominate the response; a diagonal
ridge in (c, k1) space produces near-equivalent fits across multiple parameter
combinations. Profile likelihood confidence intervals confirm unbounded c in
~75% of Goh 2018 specimens.

**Reproduce all results** (excluding OpenRadioss FE runs):
```
conda env create -f environment.yml && conda activate hgo-study
python code/reproduce_all.py
```

See README.md for full documentation.

## Version
1.0.0

## Language
English

## Keywords (enter each separately in Zenodo's keyword field)
- tendon mechanics
- Holzapfel-Gasser-Ogden model
- hyperelastic constitutive model
- parameter identifiability
- profile likelihood
- Sobol sensitivity analysis
- mouse tail tendon fascicle
- uniaxial tension
- structural non-identifiability
- OpenRadioss
- finite element verification

## License
Creative Commons Attribution 4.0 International (CC BY 4.0)

## Access right
Open Access

## Related identifiers

| Relation | Identifier | Scheme | Resource type |
|----------|-----------|--------|---------------|
| IsSupplementTo | [paper DOI once published] | DOI | Journal article |
| IsSourceOf | 10.6084/m9.figshare.5640664.v2 | DOI | Dataset (Goh 2018 original) |
| References | 10.1038/sdata.2018.140 | DOI | Journal article (Goh 2018 paper) |
| References | 10.1016/j.jmbbm.2020.103771 | DOI | Journal article (Greene 2020) |

## Communities
- biomechanics (if applicable)
- open-research-europe (if applicable)

## Notes / Additional information (optional)
This study uses a subset of the Goh et al. (2018) dataset redistributed under
CC BY 4.0 with attribution. The full 269-specimen dataset is available at
https://doi.org/10.6084/m9.figshare.5640664.v2. OpenRadioss (open-source FE
solver) is required only for Stage 10E FE verification; pre-computed results
are included. All other stages run with standard Python scientific libraries.

## Funding (if applicable)
[Add grant numbers and funding agencies]

---

## Before uploading

Checklist:
- [ ] Replace all [Author names] placeholders in CITATION.cff and README.md
- [ ] Add actual paper DOI to related identifiers once published
- [ ] Replace zenodo.XXXXXXX placeholder DOIs with real Zenodo DOI (get from
      Zenodo's "reserve DOI" feature before upload)
- [ ] Verify deposit size < 50 GB (current: ~8 MB, well within limit)
- [ ] ZIP the zenodo_deposit/ folder: zip -r hgo_identifiability_v1.0.0.zip zenodo_deposit/
- [ ] Upload the ZIP to Zenodo
- [ ] After upload: copy the real DOI back into CITATION.cff and README.md,
      then update the deposit (Zenodo allows editing metadata after publish)
