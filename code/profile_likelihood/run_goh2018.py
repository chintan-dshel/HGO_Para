"""
run_goh2018.py — Stage 9 extension: profile likelihood on Goh 2018 real specimens.

Pipeline:
  1. Load and filter all specimens from the Goh 2018 dataset
  2. Summary plot of usable curves (goh_2018_curves.png)
  3. Select representative subset spanning age range
  4. Run 1D + 2D profile likelihood on each selected specimen
  5. Aggregate CI widths -> box-whisker figure (goh_2018_ci_boxplot.png)
  6. Print CI summary table
"""

import os
import sys
import time
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.cm as cm
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))

from stage9.goh_2018_loader  import load_all_specimens, select_representative_subset
from stage9.profile_likelihood import profile_1d, profile_2d
from stage9.run_profiles      import (BOUNDS_DICT, PARAM_GRIDS,
                                       C_GRID_2D, K1_GRID_2D,
                                       compute_ci, _ci_width)

OUT_DIR   = r"D:\AI_Projects\research\05_results\stage9"
PARAM_NAMES = {0: "c", 1: "k1", 2: "k2", 3: "kappa"}
LOG_PARAM_IDX = {0, 1, 2}


# ── Summary curve plot ────────────────────────────────────────────────────────

def plot_specimen_curves(df_pass: pd.DataFrame, out_dir: str = OUT_DIR):
    age_groups  = sorted(df_pass["age_months"].unique())
    cmap        = cm.get_cmap("plasma", len(age_groups))
    color_map   = {ag: cmap(i) for i, ag in enumerate(age_groups)}

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.set_title(f"Goh 2018 — all usable specimens ({len(df_pass)} curves), colored by age group",
                 fontsize=11)
    plotted_labels = set()
    for _, row in df_pass.iterrows():
        ag    = row["age_months"]
        col   = color_map[ag]
        label = row["age_group"] if ag not in plotted_labels else None
        plotted_labels.add(ag)
        ax.plot(row["strain_array"] * 100, row["stress_Pa_array"] / 1e6,
                color=col, lw=0.8, alpha=0.7, label=label)

    ax.set_xlabel("Engineering strain (%)", fontsize=10)
    ax.set_ylabel("Cauchy stress (MPa)", fontsize=10)
    ax.set_xlim(0, 4)
    ax.set_ylim(bottom=0)
    ax.legend(fontsize=8, loc="upper left", ncol=2)
    ax.grid(True, alpha=0.2)
    plt.tight_layout()
    path = os.path.join(out_dir, "goh_2018_curves.png")
    plt.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path}")


# ── Per-specimen profile likelihood ───────────────────────────────────────────

def run_specimen_profiles(df_subset: pd.DataFrame,
                           n_restarts: int = 3,
                           out_dir: str = OUT_DIR) -> pd.DataFrame:
    """
    Run 1D + 2D profiles for each selected specimen. Save CSVs and NPYs.

    Returns DataFrame of CI bounds, one row per (specimen, param, threshold).
    """
    os.makedirs(out_dir, exist_ok=True)
    ci_rows = []

    for _, row in df_subset.iterrows():
        sid    = row["specimen_id"]
        strain = row["strain_array"]
        stress = row["stress_Pa_array"]
        n_data = len(strain)
        print(f"\n  Specimen: {sid}  ({row['age_group']}, d={row['diameter_um']:.1f} um,"
              f" n={n_data})", flush=True)

        # 1D profiles
        for pidx in range(4):
            pname = PARAM_NAMES[pidx]
            df_p  = profile_1d(
                pidx, PARAM_GRIDS[pidx], strain, stress,
                BOUNDS_DICT, n_restarts=n_restarts,
                seed=pidx * 100, verbose=False,
            )
            csv_path = os.path.join(out_dir, f"goh_{sid}_profile_{pname}.csv")
            df_p.to_csv(csv_path, index=False)

            ci = compute_ci(df_p, n_data)
            for thresh in ("chisq", "rel"):
                lo  = ci[f"ci_{thresh}_lo"]
                hi  = ci[f"ci_{thresh}_hi"]
                w   = _ci_width(lo, hi, pidx in LOG_PARAM_IDX)
                ci_rows.append({
                    "specimen_id": sid,
                    "age_months":  row["age_months"],
                    "age_group":   row["age_group"],
                    "param":       pname,
                    "threshold":   thresh,
                    "rss_min":     ci["rss_min"],
                    "ci_lo":       lo,
                    "ci_hi":       hi,
                    "ci_lo_cens":  ci[f"ci_{thresh}_lo_censored"],
                    "ci_hi_cens":  ci[f"ci_{thresh}_hi_censored"],
                    "ci_width":    w,
                })

        # 2D c-k1 profile
        print("    2D profile c x k1 ...", flush=True)
        res2d = profile_2d(
            (0, 1), C_GRID_2D, K1_GRID_2D, strain, stress,
            BOUNDS_DICT, n_restarts=n_restarts, seed=999, verbose=False,
        )
        np.save(os.path.join(out_dir, f"goh_{sid}_profile_2d.npy"), res2d)

    df_ci = pd.DataFrame(ci_rows)
    df_ci.to_csv(os.path.join(out_dir, "goh_2018_ci_all.csv"), index=False)
    return df_ci


# ── CI box-whisker plot ───────────────────────────────────────────────────────

def plot_ci_boxplot(df_ci: pd.DataFrame, out_dir: str = OUT_DIR):
    sub   = df_ci[df_ci["threshold"] == "chisq"].copy()
    params = ["c", "k1", "k2", "kappa"]

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.set_title("Goh 2018 real specimens — 95% chi-sq CI widths across selected specimens\n"
                 "(ratio hi/lo for c, k1, k2; absolute for kappa)", fontsize=10)

    positions = np.arange(len(params))
    for pi, pname in enumerate(params):
        col_sub = sub[sub["param"] == pname]["ci_width"].dropna()
        widths  = col_sub.values
        if len(widths) == 0:
            continue
        _ = ax.boxplot(widths, positions=[pi], widths=0.5,
                        patch_artist=True,
                        boxprops=dict(facecolor="#4C72B0", alpha=0.6),
                        medianprops=dict(color="black", linewidth=2),
                        flierprops=dict(marker="o", markersize=4, alpha=0.5))

    ax.set_xticks(positions)
    ax.set_xticklabels(["c (ratio)", "k1 (ratio)", "k2 (ratio)", "kappa (abs)"],
                       fontsize=10)
    ax.set_ylabel("CI width", fontsize=10)
    ax.set_yscale("log")
    ax.axhline(1.0, color="gray", ls="--", lw=0.7, alpha=0.5,
               label="width = 1 (point estimate)")
    ax.legend(fontsize=9)
    ax.grid(True, axis="y", alpha=0.2)
    plt.tight_layout()
    path = os.path.join(out_dir, "goh_2018_ci_boxplot.png")
    plt.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path}")


# ── Main ─────────────────────────────────────────────────────────────────────

def run(n_restarts: int = 3):
    os.makedirs(OUT_DIR, exist_ok=True)
    t0 = time.time()

    # 1. Load
    print("Loading all specimens ...", flush=True)
    df_all = load_all_specimens()
    n_all  = len(df_all)
    n_pass = df_all["passes_filter"].sum()
    print(f"  Total specimens: {n_all}  |  Passing filter: {n_pass}", flush=True)
    print(f"  Rejected: {n_all - n_pass}")
    if n_all - n_pass > 0:
        rej = df_all[~df_all["passes_filter"]][["specimen_id", "filter_reason"]]
        print(rej.to_string(index=False))

    df_pass = df_all[df_all["passes_filter"]].copy()

    # 2. Summary curve plot
    print("\nPlotting summary curves ...", flush=True)
    plot_specimen_curves(df_pass)

    # 3. Select subset
    df_sub = select_representative_subset(df_pass, n_per_age_group=2)
    print(f"\nSelected {len(df_sub)} specimens for profile likelihood:")
    for _, r in df_sub.iterrows():
        print(f"  {r['specimen_id']:25s}  {r['age_group']:14s}"
              f"  d={r['diameter_um']:.1f} um  n={r['n_points_in_range']} pts")

    # 4. Run profiles
    print(f"\nRunning profiles ({len(df_sub)} specimens x 4 params x {len(PARAM_GRIDS[0])} pts "
          f"+ {len(C_GRID_2D)}x{len(K1_GRID_2D)} 2D) ...", flush=True)
    df_ci = run_specimen_profiles(df_sub, n_restarts=n_restarts)

    # 5. Box-whisker plot
    plot_ci_boxplot(df_ci)

    # 6. Summary table
    print(f"\nTotal wall time: {time.time()-t0:.1f}s", flush=True)
    _print_summary(df_ci)

    # Save dataset summary now we have counts
    _write_dataset_summary(df_all, df_pass, df_sub)

    return df_all, df_pass, df_sub, df_ci


def _print_summary(df_ci: pd.DataFrame):
    sub = df_ci[df_ci["threshold"] == "chisq"]
    print("\n=== CI WIDTH SUMMARY (chi-squared 95%, across all selected specimens) ===")
    print(f"{'param':8s} {'median':>10s} {'IQR_lo':>10s} {'IQR_hi':>10s}"
          f" {'n_censored':>10s}")
    for pname in ["c", "k1", "k2", "kappa"]:
        w = sub[sub["param"] == pname]["ci_width"].dropna()
        lo_cens = sub[sub["param"] == pname]["ci_lo_cens"].sum()
        hi_cens = sub[sub["param"] == pname]["ci_hi_cens"].sum()
        n_cens  = int(lo_cens + hi_cens)
        if len(w) == 0:
            print(f"  {pname:8s} — no data")
            continue
        med  = np.nanmedian(w)
        q25  = np.nanpercentile(w, 25)
        q75  = np.nanpercentile(w, 75)
        print(f"  {pname:8s} {med:10.3g} {q25:10.3g} {q75:10.3g} {n_cens:10d}")


def _write_dataset_summary(df_all, df_pass, df_sub):
    lines = [
        "# Goh 2018 Dataset — Ingestion Summary",
        "",
        f"Total specimens found in ZIPs: {len(df_all)}",
        f"Specimens passing filter (max_strain>=4%, n>=20, monotonic): {len(df_pass)}",
        f"Specimens rejected: {len(df_all) - len(df_pass)}",
        f"Specimens selected for profile likelihood: {len(df_sub)}",
        "",
        "## Age group breakdown (passing specimens)",
    ]
    for ag, grp in df_pass.groupby("age_group"):
        lines.append(f"  {ag}: {len(grp)} specimens, "
                     f"stress at 4% range {grp['stress_at_4pct_Pa'].min()/1e6:.2f}"
                     f"–{grp['stress_at_4pct_Pa'].max()/1e6:.2f} MPa")
    lines += [
        "",
        "## Selected specimens",
    ]
    for _, r in df_sub.iterrows():
        lines.append(f"  {r['specimen_id']}  {r['age_group']}  "
                     f"d={r['diameter_um']:.1f} um  n={r['n_points_in_range']} pts  "
                     f"stress@4%={r['stress_at_4pct_Pa']/1e6:.2f} MPa")
    lines += [
        "",
        "## Conversion parameters",
        f"  Gauge length L0 = {7.0} mm (physical specimen length from paper)",
        "  Engineering strain = (D_mm - D_mm[0]) / L0",
        "  Cross-section = pi * (d_um * 1e-6 / 2)^2  m^2",
        "  Force (N) = Load (grams) * 9.80665e-3",
        "  Stress (Pa) = Force / Area",
    ]
    path = Path(r"D:\AI_Projects\research\01_literature\datasets\goh_2018\dataset_summary.md")
    path.write_text("\n".join(lines), encoding="utf-8")
    print(f"Saved: {path}")


if __name__ == "__main__":
    run(n_restarts=3)
