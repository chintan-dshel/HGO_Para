"""
plots.py — Diagnostic plots for Stage 7 parameter-recovery experiments.

Plots generated:
  1. stage7_recovery_vs_npoints.png  — per-parameter error vs data sparsity (clean)
  2. stage7_recovery_vs_noise.png    — per-parameter error vs noise level (n=50)
  3. stage7_pairwise_scatter.png     — 4×4 pairwise error scatter (clean, n=50)
  4. stage7_convergence_rate.png     — fraction of starts converging to global min
"""

import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

OUT_DIR = r"D:\AI_Projects\research\05_results"

# Parameters to plot and their display strings
PARAMS    = ["c", "k1", "k2", "kappa"]
ERR_COLS  = ["err_c", "err_k1", "err_k2", "err_kappa"]
LABELS    = ["c", "k₁", "k₂", "κ"]
ERR_YLABS = ["Relative error", "Relative error", "Relative error", "Absolute error"]

_CMAP20   = plt.cm.tab20


def _load(pkl_path=None):
    if pkl_path is None:
        pkl_path = os.path.join(OUT_DIR, "stage7_recovery_results.pkl")
    return pd.read_pickle(pkl_path)


# ── Helpers ─────────────────────────────────────────────────────────────────

def _boxplot_errors(ax, data_groups, positions, labels, err_col, ylabel, title):
    """Draw box-whisker of errors at given positions."""
    _ = ax.boxplot(
        data_groups, positions=positions, widths=0.6,
        patch_artist=True, showfliers=True,
        flierprops=dict(marker=".", markersize=2, alpha=0.4),
        medianprops=dict(color="black", linewidth=1.5),
        boxprops=dict(facecolor="steelblue", alpha=0.6),
        whiskerprops=dict(linewidth=1.0),
        capprops=dict(linewidth=1.0),
    )
    ax.axhline(0, color="k", linewidth=0.8, linestyle="--", alpha=0.5)
    ax.set_xticks(positions)
    ax.set_xticklabels(labels, fontsize=9)
    ax.set_ylabel(ylabel, fontsize=9)
    ax.set_title(title, fontsize=10)
    ax.grid(True, axis="y", alpha=0.3)


# ── Plot 1: Recovery accuracy vs n_points (clean data) ─────────────────────

def plot_recovery_vs_npoints(df, out_dir=OUT_DIR):
    clean = df[(df["noise_type"] == "none") | (df["noise_level"] == 0.0)].copy()

    N_POINTS_LIST = sorted(clean["n_points"].unique())
    fig, axes = plt.subplots(1, 4, figsize=(14, 4))
    fig.suptitle("Parameter recovery accuracy vs data sparsity (clean data)", fontsize=11)

    for ax, err_col, label, ylab in zip(axes, ERR_COLS, LABELS, ERR_YLABS):
        groups = [clean.loc[clean["n_points"] == n, err_col].dropna().values
                  for n in N_POINTS_LIST]
        _boxplot_errors(ax, groups, list(range(len(N_POINTS_LIST))),
                        [str(n) for n in N_POINTS_LIST],
                        err_col, ylab, label)
        ax.set_xlabel("n_points", fontsize=9)

    plt.tight_layout()
    path = os.path.join(out_dir, "stage7_recovery_vs_npoints.png")
    plt.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path}")


# ── Plot 2: Recovery accuracy vs noise level (n_points = 50) ───────────────

def plot_recovery_vs_noise(df, out_dir=OUT_DIR):
    sub = df[df["n_points"] == 50].copy()

    # Build ordered noise labels
    conds = [
        ("none",              0.00, "clean"),
        ("gaussian_relative", 0.02, "2% noise"),
        ("gaussian_relative", 0.05, "5% noise"),
    ]

    fig, axes = plt.subplots(1, 4, figsize=(14, 4))
    fig.suptitle("Parameter recovery accuracy vs noise level (n_points = 50)", fontsize=11)

    for ax, err_col, label, ylab in zip(axes, ERR_COLS, LABELS, ERR_YLABS):
        groups = []
        tick_labels = []
        for nt, nl, lbl in conds:
            if nt == "none":
                mask = (sub["noise_type"] == "none") | (sub["noise_level"] == 0.0)
            else:
                mask = (sub["noise_type"] == nt) & (sub["noise_level"] == nl)
            groups.append(sub.loc[mask, err_col].dropna().values)
            tick_labels.append(lbl)

        _boxplot_errors(ax, groups, list(range(len(conds))),
                        tick_labels, err_col, ylab, label)
        ax.set_xlabel("Noise condition", fontsize=9)

    plt.tight_layout()
    path = os.path.join(out_dir, "stage7_recovery_vs_noise.png")
    plt.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path}")


# ── Plot 3: Pairwise error scatter (noise-free, n_points = 50) ─────────────

def plot_pairwise_scatter(df, out_dir=OUT_DIR):
    """
    4×4 grid: diagonal = histogram of per-parameter relative error (log ratio);
    off-diagonal = scatter of log-error_i vs log-error_j, coloured by truth_idx.

    Diagonal structure in off-diagonal panels = parameter trade-off / confounding.
    """
    sub = df[
        ((df["noise_type"] == "none") | (df["noise_level"] == 0.0))
        & (df["n_points"] == 50)
    ].copy()

    # Build log-error columns (log ratio for c/k1/k2, absolute for kappa)
    sub["lerr_c"]     = np.log10(sub["c_fit"]  / sub["c_true"])
    sub["lerr_k1"]    = np.log10(sub["k1_fit"] / sub["k1_true"])
    sub["lerr_k2"]    = np.log10(sub["k2_fit"] / sub["k2_true"])
    sub["lerr_kappa"] = sub["kappa_fit"] - sub["kappa_true"]

    err_cols  = ["lerr_c", "lerr_k1", "lerr_k2", "lerr_kappa"]
    ax_labels = ["log₁₀(c_fit/c_true)", "log₁₀(k₁_fit/k₁_true)",
                 "log₁₀(k₂_fit/k₂_true)", "κ_fit − κ_true"]

    n_truths = sub["truth_idx"].nunique()
    colors   = [_CMAP20(i / max(n_truths - 1, 1)) for i in range(n_truths)]

    fig, axes = plt.subplots(4, 4, figsize=(12, 12))
    fig.suptitle("Pairwise parameter-error scatter (clean data, n_points=50)\n"
                 "Diagonal: error distribution  |  Off-diagonal: error correlations",
                 fontsize=11)

    for i in range(4):
        for j in range(4):
            ax = axes[i, j]
            col_x = err_cols[j]
            col_y = err_cols[i]

            if i == j:
                # Diagonal: histogram of error for this parameter
                ax.hist(sub[col_x].dropna(), bins=25, color="steelblue",
                        alpha=0.7, edgecolor="none")
                ax.axvline(0, color="r", linewidth=1.0, linestyle="--")
                ax.set_xlabel(ax_labels[i], fontsize=7)
                ax.set_ylabel("Count", fontsize=7)
            else:
                # Off-diagonal: scatter, coloured by truth_idx
                for t_idx, grp in sub.groupby("truth_idx"):
                    c = colors[int(t_idx) % len(colors)]
                    ax.scatter(grp[col_x], grp[col_y],
                               color=c, s=8, alpha=0.7, linewidths=0)
                ax.axhline(0, color="gray", linewidth=0.5, linestyle="--")
                ax.axvline(0, color="gray", linewidth=0.5, linestyle="--")
                if j == 0:
                    ax.set_ylabel(ax_labels[i], fontsize=7)
                if i == 3:
                    ax.set_xlabel(ax_labels[j], fontsize=7)

            ax.tick_params(labelsize=6)

    plt.tight_layout()
    path = os.path.join(out_dir, "stage7_pairwise_scatter.png")
    plt.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path}")


# ── Plot 4: Convergence rate vs condition ───────────────────────────────────

def plot_convergence_rate(df, out_dir=OUT_DIR, rss_threshold=2.0):
    """
    Fraction of the 5 random starts that converge to the global minimum,
    aggregated across 20 truth sets, stratified by n_points and noise condition.

    A run "found the global min" if:
      (a) scipy status > 0  (converged), AND
      (b) rss ≤ rss_threshold × min(rss) among all starts for the same
          (truth_idx, n_points, noise_type, noise_level) group.
    """
    # Mark global-minimum finders
    group_keys = ["truth_idx", "n_points", "noise_type", "noise_level"]
    df2 = df.copy()
    df2["min_rss"] = df2.groupby(group_keys)["rss"].transform("min")
    df2["found_best"] = (
        df2["success"]
        & (df2["rss"] <= rss_threshold * df2["min_rss"])
    )

    # Convergence rate per (n_points, noise condition, truth)
    conv = (df2.groupby(group_keys + ["start_idx"])  # unique runs
               .first()
               .reset_index()
               .groupby(group_keys)["found_best"]
               .mean()
               .reset_index()
               .rename(columns={"found_best": "conv_rate"})
    )

    # Average over truth_idx
    conv_agg = (conv.groupby(["n_points", "noise_type", "noise_level"])["conv_rate"]
                    .mean()
                    .reset_index())

    N_POINTS_LIST = sorted(conv_agg["n_points"].unique())
    conds = [
        ("none",              0.00, "clean"),
        ("gaussian_relative", 0.02, "2% noise"),
        ("gaussian_relative", 0.05, "5% noise"),
    ]
    noise_colors = ["steelblue", "darkorange", "tomato"]

    fig, ax = plt.subplots(figsize=(8, 4))
    x      = np.arange(len(N_POINTS_LIST))
    width  = 0.25

    for ci, (nt, nl, lbl) in enumerate(conds):
        if nt == "none":
            mask = (conv_agg["noise_type"] == "none") | (conv_agg["noise_level"] == 0.0)
        else:
            mask = (conv_agg["noise_type"] == nt) & (conv_agg["noise_level"] == nl)
        sub = conv_agg[mask].set_index("n_points").reindex(N_POINTS_LIST)
        rates = sub["conv_rate"].fillna(0).values
        ax.bar(x + (ci - 1) * width, rates, width,
               label=lbl, color=noise_colors[ci], alpha=0.8)

    ax.set_xlabel("n_points", fontsize=10)
    ax.set_ylabel("Convergence rate (fraction of 5 starts)", fontsize=10)
    ax.set_title(f"Convergence rate (RSS ≤ {rss_threshold:.0f}× global min)", fontsize=11)
    ax.set_xticks(x)
    ax.set_xticklabels([str(n) for n in N_POINTS_LIST])
    ax.set_ylim(0, 1.05)
    ax.axhline(1.0, color="gray", linewidth=0.8, linestyle="--", alpha=0.5)
    ax.legend(fontsize=9)
    ax.grid(True, axis="y", alpha=0.3)

    plt.tight_layout()
    path = os.path.join(out_dir, "stage7_convergence_rate.png")
    plt.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path}")


# ── Main ─────────────────────────────────────────────────────────────────────

def generate_all_plots(df=None):
    os.makedirs(OUT_DIR, exist_ok=True)
    if df is None:
        df = _load()
    plot_recovery_vs_npoints(df)
    plot_recovery_vs_noise(df)
    plot_pairwise_scatter(df)
    plot_convergence_rate(df)


if __name__ == "__main__":
    generate_all_plots()
