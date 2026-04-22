"""
plots.py — Stage 9 profile likelihood visualisation.

Outputs to 05_results/stage9/:
  {curve}_profiles_1d.png       — 4-panel 1D profile per reference curve (3 files)
  {curve}_profile_2d.png        — 2D c-k1 heatmap per reference curve (3 files)
  stage9_ci_summary.png         — CI width summary across curves and parameters
"""

import os
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))
from stage9.reference_curves   import CANONICAL, FALLBACK_EXPERIMENTAL
from stage9.run_profiles       import OUT_DIR, compute_ci

PARAM_NAMES  = {0: "c", 1: "k1", 2: "k2", 3: "kappa"}
PARAM_LABELS = {
    "c":     "c  (Pa)",
    "k1":    "k1  (Pa)",
    "k2":    "k2  (–)",
    "kappa": "kappa  (–)",
}
LOG_PARAM  = {"c", "k1", "k2"}
CURVE_TITLES = {
    "synthetic_clean":        "Synthetic clean (canonical params)",
    "synthetic_noisy":        "Synthetic noisy (2% relative noise)",
    "experimental_digitized": "Experimental — Greene 2020 digitized",
    "experimental_fallback":  "Experimental fallback (plausible alt. params)",
}
TRUE_PARAMS = {
    "synthetic_clean":  CANONICAL,
    "synthetic_noisy":  CANONICAL,
    "experimental_digitized": None,
    "experimental_fallback":  FALLBACK_EXPERIMENTAL,
}

THRESH_COLORS = {"chisq": "#1f77b4", "rel": "#ff7f0e"}
THRESH_LABELS = {
    "chisq": "chi-sq 95% CI",
    "rel":   "10% rel. CI",
}


# ── 1D profiles ──────────────────────────────────────────────────────────────

def plot_1d_profiles(curve_name, out_dir=OUT_DIR):
    n_data = 50  # reference curve length

    fig, axes = plt.subplots(1, 4, figsize=(18, 4))
    fig.suptitle(f"1D profile likelihood — {CURVE_TITLES.get(curve_name, curve_name)}",
                 fontsize=11)

    true_p = TRUE_PARAMS.get(curve_name)

    for pidx, ax in enumerate(axes):
        pname = PARAM_NAMES[pidx]
        csv   = os.path.join(out_dir, f"{curve_name}_profile_{pname}.csv")
        if not os.path.exists(csv):
            ax.set_title(f"{pname} — no data"); continue

        df  = pd.read_csv(csv)
        rss = df["min_rss"].values
        pv  = df["param_value"].values

        # Normalise so minimum = 1 for readability
        rss_min = np.nanmin(rss[np.isfinite(rss)]) if np.any(np.isfinite(rss)) else 1.0
        rss_norm = rss / rss_min if rss_min > 0 else rss

        ci = compute_ci(df, n_data)

        # Profile curve
        ax.plot(pv, rss_norm, "k-", lw=1.5, zorder=3)
        ax.set_ylim(bottom=0.9, top=min(np.nanmax(rss_norm[np.isfinite(rss_norm)]) * 1.05, 20))

        # Threshold lines and CI shading
        for thresh_key in ("chisq", "rel"):
            th_col   = THRESH_COLORS[thresh_key]
            thresh   = ci[f"thresh_{thresh_key}"]
            if rss_min > 0:
                thresh_norm = thresh / rss_min
            else:
                thresh_norm = thresh
            ax.axhline(thresh_norm, color=th_col, lw=0.9, ls="--",
                       label=THRESH_LABELS[thresh_key], alpha=0.8)

            lo = ci[f"ci_{thresh_key}_lo"]
            hi = ci[f"ci_{thresh_key}_hi"]
            if np.isfinite(lo) and np.isfinite(hi):
                ax.axvspan(lo, hi, alpha=0.10, color=th_col)

        # True value marker
        if true_p is not None:
            tv = true_p[pname]
            ax.axvline(tv, color="green", lw=1.2, ls="-", label="true value", zorder=5)

        # Axes
        if pname in LOG_PARAM:
            ax.set_xscale("log")
        ax.set_xlabel(PARAM_LABELS[pname], fontsize=9)
        ax.set_ylabel("RSS / RSS_min" if pidx == 0 else "", fontsize=9)
        ax.set_title(pname, fontsize=10)
        ax.grid(True, alpha=0.2)
        if pidx == 0:
            ax.legend(fontsize=7, loc="upper right")

    plt.tight_layout()
    path = os.path.join(out_dir, f"{curve_name}_profiles_1d.png")
    plt.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path}")


# ── 2D profile heatmap ───────────────────────────────────────────────────────

def plot_2d_profile(curve_name, out_dir=OUT_DIR):
    npy_path = os.path.join(out_dir, f"{curve_name}_profile_2d.npy")
    if not os.path.exists(npy_path):
        print(f"  [skip] 2D profile not found for {curve_name}"); return

    R     = np.load(npy_path)              # shape (n_c, n_k1)
    c_g   = np.load(os.path.join(out_dir, "c_grid_2d.npy"))
    k1_g  = np.load(os.path.join(out_dir, "k1_grid_2d.npy"))

    rss_min = np.nanmin(R[np.isfinite(R)]) if np.any(np.isfinite(R)) else 1.0
    R_norm  = R / rss_min if rss_min > 0 else R
    R_norm  = np.clip(R_norm, 1.0, 1e4)

    fig, ax = plt.subplots(figsize=(6, 5))
    ax.set_title(
        f"2D profile likelihood — c vs k1\n{CURVE_TITLES.get(curve_name, curve_name)}",
        fontsize=10,
    )

    # Heatmap on log-log grid using pcolormesh
    C_m, K1_m = np.meshgrid(c_g, k1_g, indexing="ij")
    pcm = ax.pcolormesh(
        C_m, K1_m, np.log10(R_norm),
        cmap="YlOrRd", shading="auto",
        vmin=0, vmax=np.log10(np.nanmax(R_norm[np.isfinite(R_norm)])),
    )
    plt.colorbar(pcm, ax=ax, label="log10(RSS / RSS_min)")

    # Contour at chi-squared threshold (RSS_norm = 1 + 3.841/(n-4))
    n_data = 50
    sigma2 = rss_min / max(n_data - 4, 1)
    from scipy.stats import chi2 as chi2_dist
    thresh_norm = (rss_min + chi2_dist.ppf(0.95, df=2) * sigma2) / rss_min
    ax.contour(C_m, K1_m, R_norm, levels=[thresh_norm],
               colors=["blue"], linewidths=1.2, linestyles="--")

    # True value marker
    true_p = TRUE_PARAMS.get(curve_name)
    if true_p is not None:
        ax.plot(true_p["c"], true_p["k1"], "g*", markersize=12,
                label="true value", zorder=5)
        ax.legend(fontsize=9)

    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("c  (Pa)", fontsize=10)
    ax.set_ylabel("k1  (Pa)", fontsize=10)

    plt.tight_layout()
    path = os.path.join(out_dir, f"{curve_name}_profile_2d.png")
    plt.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path}")


# ── CI summary ───────────────────────────────────────────────────────────────

def plot_ci_summary(out_dir=OUT_DIR):
    csv = os.path.join(out_dir, "stage9_ci_summary.csv")
    if not os.path.exists(csv):
        print("  [skip] CI summary CSV not found"); return

    df  = pd.read_csv(csv)
    sub = df[df["threshold"] == "chisq"].copy()

    curves = sub["curve"].unique()
    params = ["c", "k1", "k2", "kappa"]
    x      = np.arange(len(params))
    w      = 0.22
    colors = ["#4C72B0", "#DD8452", "#55A868"]

    fig, ax = plt.subplots(figsize=(9, 4.5))
    ax.set_title("95% chi-squared CI width by parameter and reference curve\n"
                 "(ratio hi/lo for log params; absolute for kappa)", fontsize=10)

    for ci, (curve, col) in enumerate(zip(curves, colors)):
        cv = sub[sub["curve"] == curve]
        widths = []
        for pname in params:
            row = cv[cv["param"] == pname]
            widths.append(float(row["ci_width"].values[0]) if len(row) else np.nan)

        # For kappa (linear param), width is absolute — normalise by range for visual
        widths_plot = widths.copy()
        if not np.isnan(widths_plot[3]):
            widths_plot[3] = widths_plot[3] / (1.0 / 3.0)   # fraction of full range

        bars = ax.bar(x + ci * w, widths_plot, w, color=col, alpha=0.8,
                      label=curve.replace("_", " "))
        # Mark censored bars with hatching
        for bi, (pname, wd) in enumerate(zip(params, widths)):
            row = sub[(sub["curve"] == curve) & (sub["param"] == pname)]
            if len(row) and (row["ci_lo_cens"].values[0] or row["ci_hi_cens"].values[0]):
                bars[bi].set_hatch("///")
                bars[bi].set_edgecolor("black")

    ax.set_xticks(x + w)
    ax.set_xticklabels(["c (ratio)", "k1 (ratio)", "k2 (ratio)", "kappa (frac. range)"],
                       fontsize=10)
    ax.set_ylabel("CI width (hi/lo ratio or frac. range)", fontsize=9)
    ax.set_yscale("log")
    ax.axhline(1.0, color="gray", ls="--", lw=0.7, alpha=0.5)
    ax.legend(fontsize=9)
    ax.grid(True, axis="y", alpha=0.2)
    # Hatching legend
    from matplotlib.patches import Patch
    ax.legend(
        handles=list(ax.legend_.legend_handles) + [
            Patch(facecolor="white", hatch="///", edgecolor="black", label="censored (edge of grid)")
        ],
        fontsize=8, loc="upper right",
    )

    plt.tight_layout()
    path = os.path.join(out_dir, "stage9_ci_summary.png")
    plt.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path}")


# ── Main ─────────────────────────────────────────────────────────────────────

def generate_all_plots(out_dir=OUT_DIR):
    curves = [
        "synthetic_clean",
        "synthetic_noisy",
    ]
    # Detect which experimental curve was used
    if os.path.exists(os.path.join(out_dir, "experimental_digitized_profile_c.csv")):
        curves.append("experimental_digitized")
    elif os.path.exists(os.path.join(out_dir, "experimental_fallback_profile_c.csv")):
        curves.append("experimental_fallback")

    for curve in curves:
        print(f"\nPlotting: {curve}")
        plot_1d_profiles(curve, out_dir)
        plot_2d_profile(curve, out_dir)

    plot_ci_summary(out_dir)


if __name__ == "__main__":
    generate_all_plots()
