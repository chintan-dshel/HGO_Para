"""
plots.py — Sobol sensitivity visualisation for Stage 8.

Plots generated (all to 05_results/):
  1. stage8_sobol_bars.png       — S1 and ST bar chart per parameter per metric
  2. stage8_sobol_st_heatmap.png — ST heatmap: parameters x metrics
  3. stage8_sobol_s2_heatmap.png — S2 interaction matrix for linear_modulus
  4. stage8_s1_vs_st_scatter.png — S1 vs ST scatter; points below diagonal = interaction-driven
"""

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

OUT_DIR = r"D:\AI_Projects\research\05_results"

# Parameter display order and labels
PARAM_ORDER  = ["c", "k1", "k2", "kappa"]
PARAM_LABELS = {"c": "c", "k1": "k1", "k2": "k2", "kappa": "kappa"}

# Metric display labels (short)
METRIC_SHORT = {
    "stress_at_1pct":   "s(1%)",
    "stress_at_2pct":   "s(2%)",
    "stress_at_3pct":   "s(3%)",
    "stress_at_4pct":   "s(4%)",
    "linear_modulus":   "E_tan",
    "curve_area":       "Area",
    "transition_strain":"eps_tr",
}
METRIC_ORDER = list(METRIC_SHORT.keys())

PARAM_COLORS = {
    "c":     "#4C72B0",
    "k1":    "#DD8452",
    "k2":    "#55A868",
    "kappa": "#C44E52",
}


def _load(out_dir: str = OUT_DIR):
    df_st = pd.read_csv(os.path.join(out_dir, "stage8_sobol_indices.csv"))
    df_s2 = pd.read_csv(os.path.join(out_dir, "stage8_sobol_s2_indices.csv"))
    return df_st, df_s2


# ── Plot 1: Bar chart S1 and ST per metric ──────────────────────────────────

def plot_sobol_bars(df_st: pd.DataFrame, out_dir: str = OUT_DIR):
    """
    7 subplots (one per metric). Each subplot: grouped bars for 4 parameters
    showing S1 (solid) and ST (hatched). Error bars = 95% CI.
    """
    metrics = METRIC_ORDER
    n_met   = len(metrics)
    fig, axes = plt.subplots(1, n_met, figsize=(20, 4), sharey=False)
    fig.suptitle("Sobol indices S1 (first-order) and ST (total) by output metric", fontsize=12)

    x       = np.arange(len(PARAM_ORDER))
    w       = 0.35

    for ax, metric in zip(axes, metrics):
        sub = df_st[df_st["metric"] == metric].set_index("param")

        for pi, pname in enumerate(PARAM_ORDER):
            row    = sub.loc[pname] if pname in sub.index else None
            s1     = row["S1"]      if row is not None else 0.0
            s1c    = row["S1_conf"] if row is not None else 0.0
            st     = row["ST"]      if row is not None else 0.0
            stc    = row["ST_conf"] if row is not None else 0.0
            col    = PARAM_COLORS[pname]

            ax.bar(pi - w/2, max(s1, 0), w, color=col, alpha=0.85,
                   yerr=s1c, capsize=3, error_kw={"linewidth": 0.8})
            ax.bar(pi + w/2, max(st, 0), w, color=col, alpha=0.40,
                   hatch="///", edgecolor=col, linewidth=0.8,
                   yerr=stc, capsize=3, error_kw={"linewidth": 0.8})

        ax.set_title(METRIC_SHORT[metric], fontsize=10)
        ax.set_xticks(x)
        ax.set_xticklabels([PARAM_LABELS[p] for p in PARAM_ORDER], fontsize=9)
        ax.set_ylim(bottom=0)
        ax.axhline(1.0, color="gray", lw=0.6, ls="--", alpha=0.5)
        ax.grid(True, axis="y", alpha=0.25)
        if metric == metrics[0]:
            ax.set_ylabel("Sobol index", fontsize=9)

    # Legend
    legend_handles = [
        Patch(facecolor="gray", alpha=0.85,               label="S1 (first-order)"),
        Patch(facecolor="gray", alpha=0.40, hatch="///",  label="ST (total-order)"),
    ]
    fig.legend(handles=legend_handles, loc="lower center", ncol=2,
               bbox_to_anchor=(0.5, -0.06), fontsize=9)

    plt.tight_layout()
    path = os.path.join(out_dir, "stage8_sobol_bars.png")
    plt.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path}")


# ── Plot 2: ST heatmap across all metrics ───────────────────────────────────

def plot_st_heatmap(df_st: pd.DataFrame, out_dir: str = OUT_DIR):
    """
    Rows = parameters, columns = metrics. Cell colour = ST value.
    Annotated with ST value (±CI).
    """
    mat    = np.zeros((len(PARAM_ORDER), len(METRIC_ORDER)))
    ci_mat = np.zeros_like(mat)

    for i, pname in enumerate(PARAM_ORDER):
        for j, metric in enumerate(METRIC_ORDER):
            row = df_st[(df_st["param"] == pname) & (df_st["metric"] == metric)]
            if len(row):
                mat[i, j]    = float(row["ST"].values[0])
                ci_mat[i, j] = float(row["ST_conf"].values[0])

    fig, ax = plt.subplots(figsize=(10, 3.5))
    im = ax.imshow(mat, aspect="auto", cmap="YlOrRd", vmin=0, vmax=1)
    plt.colorbar(im, ax=ax, label="ST (total-order Sobol index)")

    ax.set_xticks(range(len(METRIC_ORDER)))
    ax.set_xticklabels([METRIC_SHORT[m] for m in METRIC_ORDER], fontsize=10)
    ax.set_yticks(range(len(PARAM_ORDER)))
    ax.set_yticklabels([PARAM_LABELS[p] for p in PARAM_ORDER], fontsize=10)
    ax.set_title("Total-order Sobol indices ST: parameters x output metrics", fontsize=11)

    for i in range(len(PARAM_ORDER)):
        for j in range(len(METRIC_ORDER)):
            v  = mat[i, j]
            ci = ci_mat[i, j]
            ax.text(j, i, f"{v:.2f}\n±{ci:.2f}",
                    ha="center", va="center", fontsize=7,
                    color="black" if v < 0.6 else "white")

    plt.tight_layout()
    path = os.path.join(out_dir, "stage8_sobol_st_heatmap.png")
    plt.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path}")


# ── Plot 3: S2 interaction heatmap for linear_modulus ───────────────────────

def plot_s2_heatmap(df_s2: pd.DataFrame, metric: str = "linear_modulus",
                    out_dir: str = OUT_DIR):
    """
    4x4 symmetric matrix of S2 second-order interaction indices.
    Annotated with S2 values; diagonal = 0.
    """
    n = len(PARAM_ORDER)
    mat    = np.zeros((n, n))
    ci_mat = np.zeros((n, n))

    sub = df_s2[df_s2["metric"] == metric]
    for i in range(n):
        for j in range(i + 1, n):
            row = sub[(sub["param1"] == PARAM_ORDER[i]) &
                       (sub["param2"] == PARAM_ORDER[j])]
            if len(row):
                v = float(row["S2"].values[0])
                c = float(row["S2_conf"].values[0])
                mat[i, j] = mat[j, i] = v
                ci_mat[i, j] = ci_mat[j, i] = c

    fig, ax = plt.subplots(figsize=(5, 4.5))
    im = ax.imshow(mat, aspect="equal", cmap="Blues",
                   vmin=0, vmax=max(mat.max(), 0.05))
    plt.colorbar(im, ax=ax, label="S2 (second-order Sobol index)")

    labels = [PARAM_LABELS[p] for p in PARAM_ORDER]
    ax.set_xticks(range(n));  ax.set_xticklabels(labels, fontsize=11)
    ax.set_yticks(range(n));  ax.set_yticklabels(labels, fontsize=11)
    ax.set_title(f"Second-order interactions S2\nOutput: {metric}", fontsize=10)

    for i in range(n):
        for j in range(n):
            v  = mat[i, j]
            ci = ci_mat[i, j]
            txt = f"{v:.3f}\n±{ci:.3f}" if i != j else "—"
            ax.text(j, i, txt, ha="center", va="center", fontsize=8,
                    color="black" if v < 0.4 else "white")

    plt.tight_layout()
    path = os.path.join(out_dir, "stage8_sobol_s2_heatmap.png")
    plt.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path}")


# ── Plot 4: S1 vs ST scatter ─────────────────────────────────────────────────

def plot_s1_vs_st(df_st: pd.DataFrame, out_dir: str = OUT_DIR):
    """
    Each point = (metric, parameter) combination.
    x = S1, y = ST.  Points below the S1=ST diagonal indicate that a parameter's
    influence is mostly through interactions with other parameters.
    Colour by parameter; marker shape by parameter.
    """
    markers = {"c": "o", "k1": "s", "k2": "^", "kappa": "D"}

    fig, ax = plt.subplots(figsize=(6, 5.5))
    lim = 1.05

    # S1 = ST diagonal
    ax.plot([0, lim], [0, lim], "k--", lw=0.9, alpha=0.5, label="S1 = ST")
    ax.fill_between([0, lim], [0, lim], [0, 0],
                    alpha=0.04, color="gray", label="interaction region")

    for pname in PARAM_ORDER:
        sub  = df_st[df_st["param"] == pname]
        s1   = sub["S1"].clip(lower=0).values
        st   = sub["ST"].clip(lower=0).values
        s1c  = sub["S1_conf"].values
        stc  = sub["ST_conf"].values
        col  = PARAM_COLORS[pname]
        mk   = markers[pname]

        ax.errorbar(
            s1, st, xerr=s1c, yerr=stc,
            fmt=mk, color=col, markersize=7, alpha=0.85,
            elinewidth=0.7, capsize=2,
            label=PARAM_LABELS[pname],
        )

    ax.set_xlim(-0.02, lim)
    ax.set_ylim(-0.02, lim)
    ax.set_xlabel("S1 (first-order Sobol index)", fontsize=10)
    ax.set_ylabel("ST (total-order Sobol index)", fontsize=10)
    ax.set_title("S1 vs ST: points below diagonal are interaction-driven\n"
                 "(each point = one parameter × one output metric)", fontsize=10)
    ax.legend(fontsize=9, loc="upper left")
    ax.grid(True, alpha=0.25)
    ax.set_aspect("equal")

    plt.tight_layout()
    path = os.path.join(out_dir, "stage8_s1_vs_st_scatter.png")
    plt.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path}")


# ── Main ─────────────────────────────────────────────────────────────────────

def generate_all_plots(df_st: pd.DataFrame = None, df_s2: pd.DataFrame = None,
                       out_dir: str = OUT_DIR):
    if df_st is None or df_s2 is None:
        df_st, df_s2 = _load(out_dir)
    os.makedirs(out_dir, exist_ok=True)
    plot_sobol_bars(df_st, out_dir)
    plot_st_heatmap(df_st, out_dir)
    plot_s2_heatmap(df_s2, out_dir=out_dir)
    plot_s1_vs_st(df_st, out_dir)


if __name__ == "__main__":
    generate_all_plots()
