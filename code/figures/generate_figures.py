"""generate_figures.py — Generate all 9 publication figures for the HGO identifiability study.

Outputs to figures/ (PNG, 300 DPI). Run from repo root or via code/reproduce_all.py.
"""

import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from pathlib import Path

REPO_ROOT = Path(__file__).parent.parent.parent
RESULTS   = REPO_ROOT / "results"
STAGE9    = RESULTS / "stage9_profile_likelihood"
STAGE10E  = RESULTS / "stage10e_fe_runs"
OUT       = REPO_ROOT / "figures"
OUT.mkdir(exist_ok=True)

sys.path.insert(0, str(REPO_ROOT / "code"))
from analytical.hgo_analytical import hgo_uniaxial_stress

# ── publication style ─────────────────────────────────────────────────────────
plt.rcParams.update({
    "font.family":       "serif",
    "font.size":         9,
    "axes.titlesize":    9,
    "axes.labelsize":    9,
    "xtick.labelsize":   8,
    "ytick.labelsize":   8,
    "legend.fontsize":   8,
    "figure.dpi":        150,
    "savefig.dpi":       300,
    "savefig.bbox":      "tight",
    "lines.linewidth":   1.4,
})

PARAM_COLORS = {"c": "#1f77b4", "k1": "#ff7f0e", "k2": "#2ca02c", "kappa": "#d62728"}
PARAM_LABELS = {"c": r"$c$", "k1": r"$k_1$", "k2": r"$k_2$", "kappa": r"$\kappa$"}
METRIC_LABELS = {
    "stress_at_1pct":    r"$\sigma$(1%)",
    "stress_at_2pct":    r"$\sigma$(2%)",
    "stress_at_3pct":    r"$\sigma$(3%)",
    "stress_at_4pct":    r"$\sigma$(4%)",
    "linear_modulus":    "Lin. modulus",
    "curve_area":        "Curve area",
    "transition_strain": "Toe–lin. trans.",
}

RUN_PARAMS = [
    {"run": "run01", "c": 0.5e6, "k1": 50e6,  "k2": 20,  "label": "Run 1 (canonical)"},
    {"run": "run02", "c": 0.1e6, "k1": 50e6,  "k2": 20,  "label": "Run 2 (low c)"},
    {"run": "run03", "c": 5.0e6, "k1": 50e6,  "k2": 20,  "label": "Run 3 (high c)"},
    {"run": "run04", "c": 0.5e6, "k1": 10e6,  "k2": 20,  "label": "Run 4 (low k₁)"},
    {"run": "run05", "c": 0.5e6, "k1": 200e6, "k2": 20,  "label": "Run 5 (high k₁)"},
    {"run": "run06", "c": 0.5e6, "k1": 50e6,  "k2": 200, "label": "Run 6 (high k₂)"},
]

LZ   = 10e-3
A0   = 1e-6
CHI2 = 3.84


# ── helpers ───────────────────────────────────────────────────────────────────

def save(fig, name):
    path = OUT / name
    fig.savefig(path)
    plt.close(fig)
    print(f"  Saved {path.name}")


def load_profile_1d(param, condition):
    f = STAGE9 / f"synthetic_{condition}_profile_{param}.csv"
    return pd.read_csv(f)


def extract_fe_curve(run):
    # build name like run01 -> r01
    rnum = run.replace("run", "r")
    csv = STAGE10E / run / f"s10e_{rnum}T01.csv"
    df  = pd.read_csv(csv)
    df.columns = [c.strip().strip('"') for c in df.columns]
    IE  = df["INTERNAL ENERGY"].values
    DZ_cols = [c for c in df.columns if "var 25" in c]
    DZ  = df[DZ_cols[0]].values
    mask = np.diff(DZ, prepend=-1.0) > 1e-12
    IE, DZ = IE[mask], DZ[mask]
    eps      = DZ / LZ
    sigma_fe = np.gradient(IE, DZ) / A0
    return eps, sigma_fe


def hgo_first_pk(eps, c, k1, k2, kappa=0.0):
    lam    = 1.0 + eps
    cauchy = hgo_uniaxial_stress(eps, c, k1, k2, kappa)
    return cauchy / lam


# ── Figure 1: HGO stress components ──────────────────────────────────────────

def fig01():
    c, k1, k2, kappa = 0.5e6, 50e6, 20.0, 0.1
    eps = np.linspace(0, 0.045, 400)
    # Cauchy: total, matrix (neo-Hookean), fiber
    sigma_total  = hgo_uniaxial_stress(eps, c, k1, k2, kappa)
    sigma_matrix = hgo_uniaxial_stress(eps, c, k1=0.0, k2=1.0, kappa=0.0)
    sigma_fiber  = sigma_total - sigma_matrix

    fig, axes = plt.subplots(1, 2, figsize=(8, 3.5))

    # Panel A: all contributions (kPa)
    ax = axes[0]
    ax.plot(eps * 100, sigma_total  / 1e3, "k-",  lw=1.8, label="Total")
    ax.plot(eps * 100, sigma_matrix / 1e3, "b--", lw=1.2, label="Matrix (neo-Hookean)")
    ax.plot(eps * 100, sigma_fiber  / 1e3, "r:",  lw=1.2, label="Fiber (exponential)")
    ax.set_xlabel("Engineering strain (%)")
    ax.set_ylabel("Cauchy stress (kPa)")
    ax.set_title("(a)  Stress decomposition")
    ax.legend()
    ax.set_xlim(0, 4.5)
    ax.set_ylim(bottom=0)
    ax.grid(True, alpha=0.3)

    # Panel B: matrix fraction of total
    ax2 = axes[1]
    frac = sigma_matrix / sigma_total * 100
    frac[sigma_total < 1.0] = np.nan
    ax2.plot(eps[1:] * 100, frac[1:], "b-", lw=1.8)
    ax2.axhline(5, color="gray", lw=0.8, ls="--", label="5% level")
    ax2.set_xlabel("Engineering strain (%)")
    ax2.set_ylabel("Matrix fraction of total stress (%)")
    ax2.set_title("(b)  Matrix relative contribution")
    ax2.set_xlim(0, 4.5)
    ax2.set_ylim(0, 55)
    ax2.legend()
    ax2.grid(True, alpha=0.3)
    ax2.text(0.97, 0.97,
             f"$c$={c/1e6:.1f} MPa,  $k_1$={k1/1e6:.0f} MPa\n"
             f"$k_2$={k2:.0f},  $\\kappa$={kappa}",
             transform=ax2.transAxes, va="top", ha="right", fontsize=8,
             bbox=dict(boxstyle="round,pad=0.3", fc="white", alpha=0.8))

    fig.suptitle("HGO uniaxial stress decomposition — canonical parameter set", fontsize=9, y=1.01)
    plt.tight_layout()
    save(fig, "fig01_hgo_components.png")


# ── Figure 2: FE mesh schematic ───────────────────────────────────────────────

def fig02():
    fig = plt.figure(figsize=(7, 4))
    ax  = fig.add_subplot(111, projection="3d")

    # Mesh dimensions: 4 × 4 × 8 elements, LX=LY=1mm, LZ=10mm
    nx, ny, nz = 4, 4, 8
    dx, dy, dz = 1.0, 1.0, 10.0  # mm

    # Draw mesh grid lines on all 3 visible faces
    xs = np.linspace(0, dx, nx + 1)
    ys = np.linspace(0, dy, ny + 1)
    zs = np.linspace(0, dz, nz + 1)
    lw_mesh = 0.5
    col_mesh = "steelblue"

    # Front face (y = 0): z-x grid
    for z in zs:
        ax.plot([0, dx], [0, 0], [z, z], c=col_mesh, lw=lw_mesh)
    for x in xs:
        ax.plot([x, x], [0, 0], [0, dz], c=col_mesh, lw=lw_mesh)

    # Right face (x = dx): z-y grid
    for z in zs:
        ax.plot([dx, dx], [0, dy], [z, z], c=col_mesh, lw=lw_mesh)
    for y in ys:
        ax.plot([dx, dx], [y, y], [0, dz], c=col_mesh, lw=lw_mesh)

    # Top face (z = dz): x-y grid
    for x in xs:
        ax.plot([x, x], [0, dy], [dz, dz], c=col_mesh, lw=lw_mesh)
    for y in ys:
        ax.plot([0, dx], [y, y], [dz, dz], c=col_mesh, lw=lw_mesh)

    # Bottom face outline
    ax.plot([0, dx, dx, 0, 0], [0, 0, dy, dy, 0], [0, 0, 0, 0, 0], "k-", lw=1.2)

    # Fiber bars along z (one per spring, 5×5=25 positions, but show subset for clarity)
    xf = np.linspace(0.1, 0.9, 5)
    yf = np.linspace(0.1, 0.9, 5)
    for xfi in xf:
        for yfi in yf:
            ax.plot([xfi, xfi], [yfi, yfi], [0, dz], "r-", lw=0.6, alpha=0.5)

    # Bottom BC arrows (constrained in z)
    for xi in [0.25, 0.75]:
        for yi in [0.25, 0.75]:
            ax.quiver(xi, yi, 0, 0, 0, -0.8, color="green", arrow_length_ratio=0.4, lw=1)

    # Top loading arrow
    ax.quiver(0.5, 0.5, dz, 0, 0, 1.5, color="darkred", arrow_length_ratio=0.25, lw=2)
    ax.text(0.5, 0.5, dz + 2.2, r"$u_z(t)$", color="darkred", ha="center", fontsize=9)

    # Labels
    ax.text(dx + 0.05, dy / 2, 0, "1 mm", ha="left", va="center", fontsize=8)
    ax.text(dx / 2, dy + 0.05, 0, "1 mm", ha="center", va="bottom", fontsize=8)
    ax.text(dx + 0.1, 0, dz / 2, "10 mm", ha="left", va="center", fontsize=8)

    # Legend proxies
    mesh_p  = mpatches.Patch(color=col_mesh, label="HEXA8 elements (4×4×8 = 128)")
    fiber_p = mpatches.Patch(color="red", label="Fiber trusses (5×5 = 25)", alpha=0.5)
    bc_p    = mpatches.Patch(color="green", label=r"Bottom BC ($u_z = 0$)")
    ax.legend(handles=[mesh_p, fiber_p, bc_p], loc="upper left", fontsize=7)

    ax.set_xlabel("X (mm)", fontsize=8)
    ax.set_ylabel("Y (mm)", fontsize=8)
    ax.set_zlabel("Z (mm)", fontsize=8)
    ax.set_title("Material-point simulator: 4×4×8 HEXA8 mesh + 25 fiber trusses", fontsize=9)
    ax.view_init(elev=22, azim=-60)
    ax.set_xlim(0, dx); ax.set_ylim(0, dy); ax.set_zlim(0, dz + 1)
    plt.tight_layout()
    save(fig, "fig02_fe_mesh_schematic.png")


# ── Figure 3: Sobol bar chart ─────────────────────────────────────────────────

def fig03():
    df = pd.read_csv(RESULTS / "stage8_sobol_indices.csv")
    metrics  = list(METRIC_LABELS.keys())
    params   = ["c", "k1", "k2", "kappa"]
    n_m, n_p = len(metrics), len(params)
    x = np.arange(n_m)
    w = 0.18

    fig, axes = plt.subplots(1, 2, figsize=(12, 4), sharey=False)

    for ax_idx, (index_col, title, ylim) in enumerate([
        ("S1",  r"First-order index $S_1$",    [0, 1.0]),
        ("ST",  r"Total-order index $S_T$",     [0, 1.0]),
    ]):
        ax = axes[ax_idx]
        for pi, param in enumerate(params):
            sub = df[df["param"] == param].set_index("metric")
            vals  = [sub.loc[m, index_col] if m in sub.index else 0 for m in metrics]
            errs  = [sub.loc[m, index_col + "_conf"] if m in sub.index else 0 for m in metrics]
            offset = (pi - n_p / 2 + 0.5) * w
            _ = ax.bar(x + offset, vals, w * 0.9, label=PARAM_LABELS[param],
                          color=PARAM_COLORS[param], yerr=errs, capsize=2,
                          error_kw={"elinewidth": 0.8, "capthick": 0.8})
        ax.set_xticks(x)
        ax.set_xticklabels([METRIC_LABELS[m] for m in metrics], rotation=30, ha="right")
        ax.set_ylabel(title)
        ax.set_ylim(ylim)
        ax.axhline(0, color="k", lw=0.5)
        ax.legend(loc="upper right", ncol=2)
        ax.grid(True, axis="y", alpha=0.3)
        ax.set_title(f"({chr(97+ax_idx)})  {title}")

    fig.suptitle("Sobol sensitivity indices — HGO parameters across 7 output metrics", y=1.02)
    plt.tight_layout()
    save(fig, "fig03_sobol_bars.png")


# ── Figure 4: S1 vs ST scatter + S2 heatmap ──────────────────────────────────

def fig04():
    df    = pd.read_csv(RESULTS / "stage8_sobol_indices.csv")
    df_s2 = pd.read_csv(RESULTS / "stage8_sobol_s2_indices.csv")

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))

    # Panel A: S1 vs ST scatter for all (param, metric)
    ax = axes[0]
    params = ["c", "k1", "k2", "kappa"]
    for param in params:
        sub = df[df["param"] == param]
        ax.scatter(sub["S1"], sub["ST"],
                   c=PARAM_COLORS[param], label=PARAM_LABELS[param],
                   s=55, zorder=4, edgecolors="white", linewidth=0.5)
    # Diagonal reference line
    lims = [-0.02, 1.05]
    ax.plot(lims, lims, "k--", lw=0.8, alpha=0.5, label="$S_T = S_1$ (no interaction)")
    ax.set_xlabel(r"First-order index $S_1$")
    ax.set_ylabel(r"Total-order index $S_T$")
    ax.set_xlim(*lims); ax.set_ylim(*lims)
    ax.legend(loc="upper left", markerscale=1.0)
    ax.set_title(r"(a)  $S_1$ vs $S_T$ — gap = interaction contribution")
    ax.grid(True, alpha=0.3)

    # Annotate kappa cluster
    kap = df[df["param"] == "kappa"]
    ax.annotate(r"$\kappa$: large gap", xy=(kap["S1"].mean(), kap["ST"].mean()),
                xytext=(0.15, 0.5), arrowprops=dict(arrowstyle="->", lw=0.8),
                fontsize=8, color=PARAM_COLORS["kappa"])

    # Panel B: S2 heatmap for stress_at_1pct (4×4 matrix)
    ax2 = axes[1]
    _ = [("c","k1"),("c","k2"),("c","kappa"),
                 ("k1","k2"),("k1","kappa"),("k2","kappa")]
    labels = [r"$c$", r"$k_1$", r"$k_2$", r"$\kappa$"]
    S2_mat = np.zeros((4, 4))
    sub_s2 = df_s2[df_s2["metric"] == "stress_at_1pct"]
    name_to_idx = {"c": 0, "k1": 1, "k2": 2, "kappa": 3}
    for _, row in sub_s2.iterrows():
        i, j = name_to_idx[row["param1"]], name_to_idx[row["param2"]]
        S2_mat[i, j] = S2_mat[j, i] = max(0, row["S2"])
    np.fill_diagonal(S2_mat, np.nan)

    im = ax2.imshow(S2_mat, cmap="Blues", vmin=0, vmax=0.4, aspect="equal")
    ax2.set_xticks(range(4)); ax2.set_yticks(range(4))
    ax2.set_xticklabels(labels); ax2.set_yticklabels(labels)
    for i in range(4):
        for j in range(4):
            if not np.isnan(S2_mat[i, j]):
                ax2.text(j, i, f"{S2_mat[i,j]:.2f}", ha="center", va="center",
                         fontsize=9, color="black" if S2_mat[i,j] < 0.2 else "white")
    plt.colorbar(im, ax=ax2, fraction=0.046, pad=0.04, label=r"$S_2$ (second-order index)")
    ax2.set_title(r"(b)  Second-order indices — $\sigma$(1%) output")

    fig.suptitle("Sobol sensitivity — interaction structure", y=1.02)
    plt.tight_layout()
    save(fig, "fig04_sobol_interaction.png")


# ── Figure 5: Recovery pairwise scatter ──────────────────────────────────────

def fig05():
    df = pd.read_csv(RESULTS / "stage7_recovery_results.csv")
    sub = df[(df["noise_level"] == 0.02) & (df["n_points"] == 50) & df["success"]]

    params  = ["c", "k1", "k2", "kappa"]
    err_cols = {"c": "err_c", "k1": "err_k1", "k2": "err_k2", "kappa": "err_kappa"}
    err_labels = {
        "c":     r"$c$ rel. error",
        "k1":    r"$k_1$ rel. error",
        "k2":    r"$k_2$ rel. error",
        "kappa": r"$\kappa$ abs. error",
    }

    fig, axes = plt.subplots(4, 4, figsize=(9, 9))

    for ri, row_p in enumerate(params):
        for ci, col_p in enumerate(params):
            ax = axes[ri][ci]
            if ri == ci:
                # Diagonal: histogram
                vals = sub[err_cols[row_p]].clip(-5, 5) if row_p != "kappa" else sub[err_cols[row_p]].clip(-0.4, 0.4)
                ax.hist(vals, bins=25, color=PARAM_COLORS[row_p], alpha=0.7, edgecolor="none")
                ax.axvline(0, color="k", lw=0.8, ls="--")
                ax.set_xlabel(err_labels[row_p], fontsize=7)
            else:
                ex = sub[err_cols[col_p]]
                ey = sub[err_cols[row_p]]
                # Clip for display
                if col_p != "kappa":
                    ex = ex.clip(-5, 5)
                if row_p != "kappa":
                    ey = ey.clip(-5, 5)
                ax.scatter(ex, ey, s=6, alpha=0.4, c="dimgray", rasterized=True)
                ax.axhline(0, color="k", lw=0.5, ls=":")
                ax.axvline(0, color="k", lw=0.5, ls=":")
            ax.tick_params(labelsize=6)
            if ci == 0:
                ax.set_ylabel(err_labels[row_p], fontsize=7)
            if ri == 3:
                ax.set_xlabel(err_labels[col_p], fontsize=7)

    fig.suptitle(
        r"Parameter recovery error scatter — 2% noise, $n=50$ data points"
        "\n(clipped for display; c–k₁ off-diagonal shows negative correlation = trade-off degeneracy)",
        fontsize=9, y=1.01
    )
    plt.tight_layout()
    save(fig, "fig05_recovery_scatter.png")


# ── Figure 6: Profile likelihood 1D profiles ─────────────────────────────────

def fig06():
    params = ["c", "k1", "k2", "kappa"]
    true_vals = {"c": 0.5e6, "k1": 50e6, "k2": 20.0, "kappa": 0.1}
    xlabels   = {
        "c":     r"$c$ (Pa, log scale)",
        "k1":    r"$k_1$ (Pa, log scale)",
        "k2":    r"$k_2$ (log scale)",
        "kappa": r"$\kappa$",
    }

    fig, axes = plt.subplots(2, 4, figsize=(13, 5.5))

    for row_idx, cond in enumerate(["clean", "noisy"]):
        for ci, param in enumerate(params):
            ax    = axes[row_idx][ci]
            df_p  = load_profile_1d(param, cond)
            pval  = df_p["param_value"].values
            rss   = df_p["min_rss"].values
            drss  = rss - rss.min()

            log_x = param in ("c", "k1", "k2")
            if log_x:
                x = np.log10(pval)
            else:
                x = pval

            ax.plot(x, drss, color=PARAM_COLORS[param], lw=1.5)
            ax.axhline(CHI2, color="gray", lw=0.9, ls="--", label=r"$\chi^2_{95\%}$ = 3.84")
            ax.set_ylim(bottom=0)

            # Mark true value
            tv = true_vals[param]
            tx = np.log10(tv) if log_x else tv
            ax.axvline(tx, color="k", lw=0.8, ls=":", alpha=0.7)

            if log_x:
                locs = ax.get_xticks()
                ax.set_xticklabels([f"$10^{{{int(l)}}}$" for l in locs], fontsize=7)

            if ci == 0:
                label = "Clean data" if cond == "clean" else "2% noise"
                ax.set_ylabel(rf"$\Delta$RSS — {label}", fontsize=8)
            ax.set_xlabel(xlabels[param], fontsize=8)
            if row_idx == 0:
                ax.set_title(PARAM_LABELS[param], fontsize=9, fontweight="bold")
            if row_idx == 0 and ci == 0:
                ax.legend(fontsize=7)
            ax.grid(True, alpha=0.25)

    axes[0][0].set_title(r"(a)  $c$ — Clean", fontsize=8)
    axes[0][1].set_title(r"(b)  $k_1$ — Clean", fontsize=8)
    axes[0][2].set_title(r"(c)  $k_2$ — Clean", fontsize=8)
    axes[0][3].set_title(r"(d)  $\kappa$ — Clean", fontsize=8)
    axes[1][0].set_title(r"(e)  $c$ — 2% noise", fontsize=8)
    axes[1][1].set_title(r"(f)  $k_1$ — 2% noise", fontsize=8)
    axes[1][2].set_title(r"(g)  $k_2$ — 2% noise", fontsize=8)
    axes[1][3].set_title(r"(h)  $\kappa$ — 2% noise", fontsize=8)

    fig.suptitle("Profile likelihood — 1D profiles for all four HGO parameters", y=1.02, fontsize=10)
    plt.tight_layout()
    save(fig, "fig06_profile_1d.png")


# ── Figure 7: 2D c-k1 profile heatmaps ───────────────────────────────────────

def fig07():
    c_grid  = np.load(STAGE9 / "c_grid_2d.npy")    # Pa, shape (25,)
    k1_grid = np.load(STAGE9 / "k1_grid_2d.npy")   # Pa, shape (25,)
    rss_clean = np.load(STAGE9 / "synthetic_clean_profile_2d.npy")   # (25, 25): [c_idx, k1_idx]
    rss_noisy = np.load(STAGE9 / "synthetic_noisy_profile_2d.npy")

    # Log10 axes in MPa
    log_c  = np.log10(c_grid  / 1e6)
    log_k1 = np.log10(k1_grid / 1e6)

    # True values (canonical)
    true_log_c  = np.log10(0.5)
    true_log_k1 = np.log10(50)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))

    for ax_idx, (rss_mat, cond) in enumerate([(rss_clean, "Clean data"), (rss_noisy, "2% noise")]):
        ax  = axes[ax_idx]
        drss = rss_mat - rss_mat.min()
        drss_capped = np.clip(drss, 0, 200)

        # imshow with c on y-axis, k1 on x-axis
        extent = [log_k1[0], log_k1[-1], log_c[0], log_c[-1]]
        im = ax.imshow(drss_capped, origin="lower", aspect="auto", extent=extent,
                       cmap="viridis_r", vmin=0, vmax=50)
        cb = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        cb.set_label(r"$\Delta$RSS (capped at 200)", fontsize=8)

        # Contour at chi-sq threshold
        ax.contour(log_k1, log_c, drss, levels=[CHI2], colors="red", linewidths=1.5,
                   linestyles="-")
        ax.plot([], [], "r-", lw=1.5, label=r"$\chi^2_{95\%}$ contour")

        # True value marker
        ax.plot(true_log_k1, true_log_c, "w*", ms=10, zorder=5, label="True value")
        ax.legend(fontsize=8, loc="upper right")

        ax.set_xlabel(r"$\log_{10}(k_1)$ (MPa)", fontsize=9)
        ax.set_ylabel(r"$\log_{10}(c)$ (MPa)", fontsize=9)
        label = chr(97 + ax_idx)
        ax.set_title(rf"({label})  {cond}", fontsize=9)

    fig.suptitle(r"2D profile likelihood — joint $c$-$k_1$ residual landscape", y=1.02, fontsize=10)
    plt.tight_layout()
    save(fig, "fig07_profile_2d.png")


# ── Figure 8: CI widths across 16 specimens ──────────────────────────────────

def fig08():
    df = pd.read_csv(STAGE9 / "goh_2018_ci_all.csv")
    sub = df[df["threshold"] == "chisq"].copy()
    params = ["c", "k1", "k2", "kappa"]
    age_order = sorted(sub["age_months"].unique())

    fig, axes = plt.subplots(2, 2, figsize=(10, 7))
    axes_flat = axes.flatten()

    log_params = {"c", "k1", "k2"}
    ylabels = {
        "c":     r"$c$ CI width (×, log scale)",
        "k1":    r"$k_1$ CI width (×, log scale)",
        "k2":    r"$k_2$ CI width (×, log scale)",
        "kappa": r"$\kappa$ CI abs. width",
    }
    # Physical bounds for fully censored detection
    full_cens = {"c": 50.0, "k1": 2000.0, "k2": 20000.0, "kappa": 0.333}

    for pi, param in enumerate(params):
        ax   = axes_flat[pi]
        psub = sub[sub["param"] == param].copy()
        psub["censored"] = psub["ci_lo_cens"] | psub["ci_hi_cens"]

        # Plot by age group
        for age in age_order:
            pts = psub[psub["age_months"] == age]
            for _, row in pts.iterrows():
                cens = row["censored"]
                fc   = "white" if cens else PARAM_COLORS[param]
                ec   = PARAM_COLORS[param]
                w    = row["ci_width"]
                ax.scatter(row["age_months"], w, s=50, facecolors=fc,
                           edgecolors=ec, lw=1.2, zorder=4,
                           marker="v" if cens else "o")

        if param in log_params:
            ax.set_yscale("log")
            ax.axhline(full_cens[param], color="gray", lw=0.9, ls="--", alpha=0.7,
                       label="Full range (fully censored)")
        else:
            ax.axhline(full_cens[param], color="gray", lw=0.9, ls="--", alpha=0.7,
                       label="Full range")

        ax.set_xlabel("Specimen age (months)", fontsize=8)
        ax.set_ylabel(ylabels[param], fontsize=8)
        ax.set_title(f"({chr(97+pi)})  {PARAM_LABELS[param]}", fontsize=9)
        ax.grid(True, alpha=0.3)
        # Legend proxies
        p1 = plt.scatter([], [], s=50, facecolors=PARAM_COLORS[param],
                         edgecolors=PARAM_COLORS[param], label="Finite CI")
        p2 = plt.scatter([], [], s=50, facecolors="white",
                         edgecolors=PARAM_COLORS[param], marker="v", lw=1.2,
                         label="Censored CI")
        ax.legend(handles=[p1, p2], fontsize=7, loc="upper right")

    fig.suptitle("Profile likelihood CI widths — 16 Goh 2018 specimens (95% chi-squared threshold)",
                 y=1.02, fontsize=10)
    plt.tight_layout()
    save(fig, "fig08_ci_widths.png")


# ── Figure 9: FE vs analytical ────────────────────────────────────────────────

def fig09():
    eps_grid = np.linspace(0.0, 0.045, 400)
    COLORS9  = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b"]

    fig, axes = plt.subplots(1, 3, figsize=(13, 4.5))
    ax_labels = ["(a)  Varying c (k₁=50 MPa, k₂=20)",
                 "(b)  Varying k₁ (c=0.5 MPa, k₂=20)",
                 "(c)  Varying k₂ (c=0.5 MPa, k₁=50 MPa)"]
    run_groups = [[0, 1, 2], [0, 3, 4], [0, 5]]  # indices into RUN_PARAMS

    for ax_idx, (ax, group, lab) in enumerate(zip(axes, run_groups, ax_labels)):
        for gi, ri in enumerate(group):
            rp    = RUN_PARAMS[ri]
            col   = COLORS9[ri]
            # FE curve
            try:
                eps_fe, sigma_fe = extract_fe_curve(rp["run"])
                mask = eps_fe <= 0.047
                ax.plot(eps_fe[mask] * 100, sigma_fe[mask] / 1e3,
                        color=col, lw=2.0, ls="-",
                        label=f"{rp['label']} FE")
            except Exception as e:
                print(f"  [warn] could not load FE for {rp['run']}: {e}")

            # Analytical first-PK
            sigma_an = hgo_first_pk(eps_grid, rp["c"], rp["k1"], rp["k2"])
            ax.plot(eps_grid * 100, sigma_an / 1e3,
                    color=col, lw=1.2, ls="--",
                    label=f"{rp['label']} An.")

        for e_t in [1, 2, 3, 4]:
            ax.axvline(e_t, color="gray", lw=0.4, ls=":", alpha=0.5)
        ax.set_xlabel("Engineering strain (%)", fontsize=9)
        ax.set_ylabel("First PK stress (kPa)", fontsize=9)
        ax.set_title(lab, fontsize=8)
        ax.set_xlim(0, 4.6)
        ax.set_ylim(bottom=0)
        ax.legend(fontsize=6.5, ncol=1)
        ax.grid(True, alpha=0.2)

    fig.suptitle("FE (solid) vs. analytical (dashed) HGO stress — κ = 0, agreement < 0.63%",
                 y=1.02, fontsize=10)
    plt.tight_layout()
    save(fig, "fig09_fe_vs_analytical.png")


# ── main ──────────────────────────────────────────────────────────────────────

if __name__ == "__main__":
    print("Generating figures …")
    fig01()
    fig02()
    fig03()
    fig04()
    fig05()
    fig06()
    fig07()
    fig08()
    fig09()
    print(f"\nAll figures saved to {OUT}")
