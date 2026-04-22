"""
goh_2018_loader.py — Load and convert Goh et al. 2018 mouse tail tendon fascicle data.

Source: https://doi.org/10.6084/m9.figshare.5640664.v2  (CC BY 4.0)
Paper:  Goh et al. (2018) Scientific Data 5:180140

Converts raw load-displacement (grams, mm) to engineering stress-strain (Pa, dimensionless)
using per-specimen diameter from mechprop.xls and L0 = 7.0 mm gauge length.
"""

import re
import zipfile
import numpy as np
import pandas as pd
from pathlib import Path

RAW_DIR = Path(r"D:\AI_Projects\research\01_literature\datasets\goh_2018")

# Physical gauge length (mm) — constant for all specimens (paper: "7 mm length samples")
L0_MM = 7.0

# Age group lookup: zip file stem -> (age_months, label)
AGE_MAP = {
    "mtt01": (1.6,  "1.6 months"),
    "mtt02": (2.6,  "2.6 months"),
    "mtt04": (4.0,  "4.0 months"),
    "mtt11": (11.5, "11.5 months"),
    "mtt23": (23.0, "23.0 months"),
    "mtt29": (29.0, "29.0 months"),
    "mtt31": (31.5, "31.5 months"),
    "mtt35": (35.3, "35.3 months"),
}

_TRUNC_RE = re.compile(r"_trunc\d*$")


def _base_stem(filename: str) -> str:
    """Strip path, .txt extension, and any _trunc[N] suffix."""
    stem = Path(filename).stem          # removes .txt
    stem = _TRUNC_RE.sub("", stem)      # removes _trunc, _trunc1, _trunc2 ...
    return stem


def load_diameter_table(raw_dir: Path = RAW_DIR) -> dict:
    """
    Load per-specimen diameter from mechprop.xls "Fascicle diameters" sheet.

    Returns
    -------
    dict : {base_stem -> {"age_group": str, "mouse_id": str, "diameter_um": float}}
    """
    xls_path = raw_dir / "mechprop.xls"
    import xlrd
    wb  = xlrd.open_workbook(str(xls_path))
    sh  = wb.sheet_by_name("Fascicle diameters")
    table = {}
    for r in range(1, sh.nrows):
        age_group  = sh.cell_value(r, 0)
        mouse_id   = sh.cell_value(r, 1)
        file_name  = sh.cell_value(r, 2)
        diam_um    = sh.cell_value(r, 3)
        if file_name and diam_um:
            table[str(file_name).strip()] = {
                "age_group":  str(age_group).strip(),
                "mouse_id":   str(mouse_id).strip(),
                "diameter_um": float(diam_um),
            }
    return table


def _parse_txt(content_bytes: bytes) -> tuple:
    """
    Parse one raw tab-delimited specimen file.

    Returns
    -------
    d_mm : ndarray   displacement in mm
    load_g : ndarray load in grams
    """
    lines = content_bytes.decode("utf-8", errors="replace").splitlines()
    d_mm, load_g = [], []
    for line in lines[3:]:            # skip 3 header rows
        parts = line.strip().split("\t")
        if len(parts) < 5 or not parts[0]:
            continue
        try:
            d_mm.append(float(parts[3]))
            load_g.append(float(parts[4]))
        except ValueError:
            continue
    return np.asarray(d_mm), np.asarray(load_g)


def _to_stress_strain(d_mm: np.ndarray, load_g: np.ndarray,
                       diameter_um: float, l0_mm: float = L0_MM) -> tuple:
    """
    Convert raw (d_mm, load_g) to (strain, stress_Pa).

    Gauge length L0 = l0_mm (default 7.0 mm, physical specimen length).
    Reference displacement D0 = first displacement reading (specimen just taut).
    Strain = (D - D0) / L0.
    Stress = Force (N) / Cross-section area (m^2).
    """
    d0        = d_mm[0]
    strain    = (d_mm - d0) / l0_mm                    # dimensionless
    force_n   = load_g * 9.80665e-3                    # grams -> Newtons
    radius_m  = (diameter_um * 1e-6) / 2.0
    area_m2   = np.pi * radius_m ** 2
    stress_pa = force_n / area_m2                      # Pa
    return strain, stress_pa


def load_all_specimens(raw_dir: Path = RAW_DIR,
                       strain_max: float = 0.04) -> pd.DataFrame:
    """
    Load every specimen from the Goh 2018 ZIP files and convert to stress-strain.

    Parameters
    ----------
    raw_dir : Path
        Directory containing mttNN.zip files and mechprop.xls.
    strain_max : float
        Upper strain limit to trim curves to (default 0.04 = 4%).

    Returns
    -------
    pd.DataFrame — one row per specimen, columns:
        specimen_id, mouse_id, age_group, age_months, diameter_um, area_m2,
        strain_array, stress_Pa_array,
        n_points_in_range, max_strain_in_data, stress_at_4pct (Pa or NaN),
        is_monotonic, passes_filter, filter_reason
    """
    diam_table = load_diameter_table(raw_dir)
    records    = []

    for zip_stem, (age_months, age_label) in AGE_MAP.items():
        zip_path = raw_dir / f"{zip_stem}.zip"
        if not zip_path.exists():
            continue
        with zipfile.ZipFile(zip_path) as zf:
            txt_names = [n for n in zf.namelist()
                         if n.endswith(".txt") and not n.startswith("__MACOSX")]
            for fname in sorted(txt_names):
                stem = _base_stem(fname)
                # Require matching diameter entry
                if stem not in diam_table:
                    continue
                meta = diam_table[stem]

                with zf.open(fname) as fh:
                    raw = fh.read()
                d_mm, load_g = _parse_txt(raw)
                if len(d_mm) < 5:
                    continue

                diam_um  = meta["diameter_um"]
                area_m2  = np.pi * ((diam_um * 1e-6) / 2.0) ** 2
                strain, stress = _to_stress_strain(d_mm, load_g, diam_um)

                # Trim to [0, strain_max]
                mask = (strain >= 0.0) & (strain <= strain_max)
                s_trim  = strain[mask]
                st_trim = stress[mask]

                # Metrics
                max_strain       = float(strain.max())
                n_in_range       = int(mask.sum())
                stress_at_4pct   = (float(np.interp(strain_max, strain, stress))
                                    if max_strain >= strain_max else np.nan)

                # Monotonicity check in trimmed range: allow tiny drops (< 0.5% of max)
                is_mono = True
                if len(st_trim) > 1:
                    tol = 0.005 * (st_trim.max() - st_trim.min() + 1e3)
                    drops = np.diff(st_trim)
                    is_mono = bool(np.all(drops >= -tol))

                # Filter
                reason = ""
                if max_strain < strain_max:
                    reason = f"max_strain={max_strain:.3f} < {strain_max}"
                elif n_in_range < 20:
                    reason = f"only {n_in_range} points in 0-{strain_max*100:.0f}%"
                elif not is_mono:
                    reason = "non-monotonic in 0-4% range"

                records.append({
                    "specimen_id":     stem,
                    "mouse_id":        meta["mouse_id"],
                    "age_group":       age_label,
                    "age_months":      age_months,
                    "diameter_um":     diam_um,
                    "area_m2":         area_m2,
                    "strain_array":    s_trim,
                    "stress_Pa_array": st_trim,
                    "n_points_in_range": n_in_range,
                    "max_strain_in_data": max_strain,
                    "stress_at_4pct_Pa":  stress_at_4pct,
                    "is_monotonic":    is_mono,
                    "passes_filter":   reason == "",
                    "filter_reason":   reason,
                })

    return pd.DataFrame(records)


def select_representative_subset(df: pd.DataFrame,
                                  n_per_age_group: int = 2) -> pd.DataFrame:
    """
    Select up to n_per_age_group passing specimens per age group.

    Within each age group, prefer specimens with more data points in 0-4% range
    (best sampling density). Ties broken by specimen_id alphabetically.

    Returns subset DataFrame (filtered, with passes_filter=True).
    """
    passing = df[df["passes_filter"]].copy()
    selected = (
        passing
        .sort_values(["age_months", "n_points_in_range"], ascending=[True, False])
        .groupby("age_group", sort=False)
        .head(n_per_age_group)
        .reset_index(drop=True)
    )
    return selected
