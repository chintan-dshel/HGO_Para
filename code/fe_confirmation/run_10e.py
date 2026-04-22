"""
run_10e.py — Stage 10E: run OpenRadioss FE confirmation + postprocess.

Pipeline per run:
  1. Generate Starter + Engine deck (via generate_10e_decks)
  2. Run Starter  (starter_win64.exe -i _0000.rad -nt 4)
  3. Run Engine   (engine_win64.exe  -i _0001.rad)
  4. Convert TH   (th_to_csv_win64.exe <prefix>T01)
  5. Load CSV, extract FE first-PK stress from energy derivative
  6. Compare against analytical first-PK (hgo_analytical.py)
  7. Aggregate → CSV summary + 2 figures

Outputs:
  05_results/stage10e/stage10e_fe_summary.csv
  05_results/stage10e/stage10e_fe_vs_analytical_all_runs.png
  05_results/stage10e/stage10e_fe_vs_analytical_small_multiples.png
"""

import os
import sys
import time
import subprocess
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

# ── paths ──────────────────────────────────────────────────────────────────────
OR_ROOT    = r"D:\AI_Projects\research\02_openradioss\OpenRadioss"
STARTER    = os.path.join(OR_ROOT, "exec", "starter_win64.exe")
ENGINE     = os.path.join(OR_ROOT, "exec", "engine_win64.exe")
TH_TO_CSV  = os.path.join(OR_ROOT, "exec", "th_to_csv_win64.exe")
RESULTS    = r"D:\AI_Projects\research\05_results\stage10e"

sys.path.insert(0, str(Path(__file__).parent.parent))
from stage10e.generate_10e_decks import generate_all_decks, RUNS, LZ, A0
from stage7.hgo_analytical import hgo_uniaxial_stress

os.makedirs(RESULTS, exist_ok=True)

TARGET_STRAINS = [0.01, 0.02, 0.03, 0.04]
COLORS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b"]


# ── OpenRadioss environment ────────────────────────────────────────────────────
def make_or_env():
    env = os.environ.copy()
    env["OPENRADIOSS_PATH"] = OR_ROOT
    env["RAD_CFG_PATH"]     = os.path.join(OR_ROOT, "hm_cfg_files")
    env["RAD_H3D_PATH"]     = os.path.join(OR_ROOT, "extlib", "h3d", "lib", "win64")
    env["KMP_STACKSIZE"]    = "400m"
    env["OMP_NUM_THREADS"]  = "4"
    env["KMP_AFFINITY"]     = "disabled"
    env["I_MPI_PIN_DOMAIN"] = "auto"
    prepend = os.pathsep.join([
        os.path.join(OR_ROOT, "exec"),
        os.path.join(OR_ROOT, "extlib", "hm_reader", "win64"),
        os.path.join(OR_ROOT, "extlib", "intelOneAPI_runtime", "win64"),
    ])
    env["PATH"] = prepend + os.pathsep + env["PATH"]
    return env


# ── run one simulation ─────────────────────────────────────────────────────────
def run_simulation(run_id, prefix, run_dir, env, timeout=300):
    """Starter → Engine → th_to_csv. Returns (normal_term, elapsed_s, logs)."""
    t0 = time.time()
    logs = {}

    starter_log = subprocess.run(
        [STARTER, "-i", f"{prefix}_0000.rad", "-nt", "4"],
        cwd=run_dir, env=env, capture_output=True, text=True, timeout=timeout,
    )
    logs["starter_stdout"] = starter_log.stdout
    logs["starter_stderr"] = starter_log.stderr
    starter_ok = starter_log.returncode == 0 or "NORMAL TERMINATION" in (
        starter_log.stdout + starter_log.stderr)

    if not starter_ok:
        print(f"    [!] Starter non-zero exit ({starter_log.returncode})")

    engine_log = subprocess.run(
        [ENGINE, "-i", f"{prefix}_0001.rad"],
        cwd=run_dir, env=env, capture_output=True, text=True, timeout=timeout,
    )
    logs["engine_stdout"] = engine_log.stdout
    logs["engine_stderr"] = engine_log.stderr
    combined = engine_log.stdout + engine_log.stderr
    normal_term = "NORMAL TERMINATION" in combined

    th_log = subprocess.run(
        [TH_TO_CSV, f"{prefix}T01"],
        cwd=run_dir, env=env, capture_output=True, text=True, timeout=60,
    )
    logs["th_stdout"] = th_log.stdout
    elapsed = time.time() - t0
    return normal_term, elapsed, logs


# ── extract stress-strain from TH CSV ─────────────────────────────────────────
def extract_fe_curve(csv_path):
    """
    Load TH CSV and return (eps_array, sigma_fe_pk_array, ke_ie_max).

    sigma_fe_pk = d(IE)/d(DZ) / A0  [first Piola-Kirchhoff, Pa]
    """
    df = pd.read_csv(csv_path)
    df.columns = [c.strip().strip('"') for c in df.columns]

    _ = df["time"].values
    IE  = df["INTERNAL ENERGY"].values
    KE  = df["KINETIC ENERGY"].values
    HGE = df["HOURGLASS ENERGY"].values

    dz_cols = [c for c in df.columns if "var 25" in c]
    if not dz_cols:
        raise ValueError(f"var 25 (Dz) column not found in {csv_path}\nColumns: {list(df.columns)}")
    DZ = df[dz_cols[0]].values

    mask = np.diff(DZ, prepend=-1.0) > 1e-12
    IE, KE, HGE, DZ = IE[mask], KE[mask], HGE[mask], DZ[mask]

    eps        = DZ / LZ
    sigma_fe   = np.gradient(IE, DZ) / A0         # first PK (Pa)
    ke_ie      = np.where(IE > 1e-20, KE / IE, 0.0)
    ke_ie_max  = float(np.max(ke_ie[1:])) if len(ke_ie) > 1 else 0.0
    return eps, sigma_fe, ke_ie_max, float(HGE[-1] / IE[-1]) if IE[-1] > 1e-20 else 0.0


# ── sample stress at target strains ───────────────────────────────────────────
def sample_at_strains(eps, sigma, targets=TARGET_STRAINS):
    out = {}
    for e_t in targets:
        idx = int(np.argmin(np.abs(eps - e_t)))
        key = f"{int(e_t*100)}pct"
        out[key] = float(sigma[idx]) if 0 <= idx < len(sigma) else np.nan
        out[f"{key}_eps_actual"] = float(eps[idx]) if 0 <= idx < len(eps) else np.nan
    return out


# ── analytical first-PK curve ─────────────────────────────────────────────────
def analytical_pk(eps_array, c, k1, k2, kappa=0.0):
    """First Piola-Kirchhoff stress = Cauchy / lambda."""
    lam    = 1.0 + eps_array
    cauchy = hgo_uniaxial_stress(eps_array, c, k1, k2, kappa)
    return cauchy / lam


# ── full pipeline ─────────────────────────────────────────────────────────────
def run_all(n_threads=4):
    print("Generating decks ...", flush=True)
    manifest = generate_all_decks()
    env      = make_or_env()
    rows     = []

    # Shared fine strain grid for analytical curves
    eps_grid = np.linspace(0.0, 0.045, 500)

    fe_data  = {}   # run_id → (eps, sigma_fe_pk)
    an_data  = {}   # run_id → sigma_an_pk on eps_grid

    for run_def, mdef in zip(RUNS, manifest):
        run_id = run_def["run_id"]
        prefix = mdef["prefix"]
        run_dir = mdef["out_dir"]
        c, k1, k2 = run_def["c"], run_def["k1"], run_def["k2"]

        print(f"\n[{run_id}] c={c/1e6:.3g} MPa  k1={k1/1e6:.3g} MPa  k2={k2:.3g}  —  {run_def['notes']}", flush=True)
        print("  Running Starter + Engine ...", flush=True)

        normal_term, elapsed, logs = run_simulation(run_id, prefix, run_dir, env)
        print(f"  NORMAL TERMINATION: {normal_term}  |  wall time: {elapsed:.1f}s", flush=True)

        if not normal_term:
            print("  [!] Engine stdout (last 20 lines):")
            for line in logs["engine_stdout"].splitlines()[-20:]:
                print(f"      {line}")

        csv_path = os.path.join(run_dir, f"{prefix}T01.csv")
        if not os.path.exists(csv_path):
            print(f"  [!] TH CSV not found: {csv_path}")
            rows.append({"run_id": run_id, "c_MPa": c/1e6, "k1_MPa": k1/1e6,
                          "k2": k2, "kappa": 0.0, "normal_termination": False,
                          "runtime_s": elapsed})
            continue

        eps, sigma_fe, ke_ie_max, hge_frac = extract_fe_curve(csv_path)
        fe_data[run_id] = (eps, sigma_fe)

        sigma_an = analytical_pk(eps, c, k1, k2, kappa=0.0)
        an_data[run_id]  = (eps, sigma_an)

        fe_pts = sample_at_strains(eps, sigma_fe)
        an_pts = sample_at_strains(eps, sigma_an)

        print(f"  KE/IE max = {ke_ie_max*100:.3f}%  (pass < 5%: {ke_ie_max < 0.05})", flush=True)
        print(f"  HGE/IE at end = {hge_frac*100:.3f}%", flush=True)
        print(f"  {'eps':>5}  {'FE (kPa)':>10}  {'Analytical (kPa)':>17}  {'err %':>7}")
        row = {"run_id": run_id, "c_MPa": c/1e6, "k1_MPa": k1/1e6, "k2": k2,
               "kappa": 0.0, "normal_termination": normal_term,
               "runtime_s": elapsed, "ke_ie_max": ke_ie_max}
        all_pass = True
        for e_t in TARGET_STRAINS:
            key = f"{int(e_t*100)}pct"
            sFE  = fe_pts[key]
            sAN  = an_pts[key]
            err  = (sFE - sAN) / sAN * 100.0 if sAN and abs(sAN) > 1e-6 else np.nan
            if abs(err) > 1.0:
                all_pass = False
            print(f"  {e_t*100:.0f}%   {sFE/1e3:10.2f}  {sAN/1e3:17.2f}  {err:+7.2f}%")
            row[f"stress_FE_{key}"]         = sFE
            row[f"stress_analytical_{key}"] = sAN
            row[f"pct_error_{key}"]         = err
        print(f"  All errors < 1%: {all_pass}", flush=True)
        rows.append(row)

    df_summary = pd.DataFrame(rows)
    csv_out = os.path.join(RESULTS, "stage10e_fe_summary.csv")
    df_summary.to_csv(csv_out, index=False)
    print(f"\nSaved summary: {csv_out}", flush=True)

    _plot_combined(fe_data, an_data, RUNS, eps_grid)
    _plot_small_multiples(fe_data, an_data, RUNS, eps_grid)

    return df_summary


# ── figures ───────────────────────────────────────────────────────────────────
def _curve_label(run_def):
    r = run_def
    return (f"Run {r['run_id'][-2:]} "
            f"c={r['c']/1e6:.3g} k1={r['k1']/1e6:.3g} k2={r['k2']:.4g}")


def _plot_combined(fe_data, an_data, run_defs, eps_grid):
    fig, ax = plt.subplots(figsize=(11, 6))
    ax.set_title("Stage 10E — FE (solid) vs Analytical (dashed), all 6 runs\n"
                 "First Piola-Kirchhoff stress, κ=0", fontsize=11)
    for i, run_def in enumerate(run_defs):
        rid  = run_def["run_id"]
        col  = COLORS[i]
        lbl  = _curve_label(run_def)
        if rid in fe_data:
            eps, sigma_fe = fe_data[rid]
            _, sigma_an   = an_data[rid]
            mask = eps <= 0.046
            ax.plot(eps[mask]*100, sigma_fe[mask]/1e3,  color=col, lw=1.8, ls="-",
                    label=f"{lbl} FE")
            ax.plot(eps[mask]*100, sigma_an[mask]/1e3,  color=col, lw=1.2, ls="--",
                    label=f"{lbl} An.")
    ax.set_xlabel("Engineering strain (%)", fontsize=10)
    ax.set_ylabel("First PK stress (kPa)", fontsize=10)
    for e_t in TARGET_STRAINS:
        ax.axvline(e_t*100, color="gray", lw=0.5, ls=":", alpha=0.5)
    ax.legend(fontsize=7, ncol=2, loc="upper left")
    ax.grid(True, alpha=0.2)
    ax.set_xlim(0, 4.6)
    ax.set_ylim(bottom=0)
    plt.tight_layout()
    path = os.path.join(RESULTS, "stage10e_fe_vs_analytical_all_runs.png")
    plt.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path}", flush=True)


def _plot_small_multiples(fe_data, an_data, run_defs, eps_grid):
    fig, axes = plt.subplots(2, 3, figsize=(13, 8), sharex=True)
    fig.suptitle("Stage 10E — FE vs Analytical (small multiples, κ=0)", fontsize=12)
    axes_flat = axes.flatten()

    for i, run_def in enumerate(run_defs):
        ax  = axes_flat[i]
        rid = run_def["run_id"]
        col = COLORS[i]
        ax.set_title(f"{rid}: {run_def['notes']}\n"
                     f"c={run_def['c']/1e6:.3g} MPa  k1={run_def['k1']/1e6:.3g} MPa  "
                     f"k2={run_def['k2']:.4g}", fontsize=8)
        if rid in fe_data:
            eps, sigma_fe = fe_data[rid]
            _, sigma_an   = an_data[rid]
            mask = eps <= 0.046
            ax.plot(eps[mask]*100, sigma_fe[mask]/1e3, color=col, lw=1.8, ls="-",  label="FE")
            ax.plot(eps[mask]*100, sigma_an[mask]/1e3, color=col, lw=1.2, ls="--", label="Analytical")
            ax.legend(fontsize=7)
        else:
            ax.text(0.5, 0.5, "Run failed", ha="center", va="center",
                    transform=ax.transAxes, color="red", fontsize=9)
        for e_t in TARGET_STRAINS:
            ax.axvline(e_t*100, color="gray", lw=0.4, ls=":", alpha=0.4)
        ax.set_xlim(0, 4.6)
        ax.set_ylim(bottom=0)
        ax.grid(True, alpha=0.2)
        if i >= 3:
            ax.set_xlabel("Strain (%)", fontsize=8)
        if i % 3 == 0:
            ax.set_ylabel("First PK stress (kPa)", fontsize=8)

    plt.tight_layout()
    path = os.path.join(RESULTS, "stage10e_fe_vs_analytical_small_multiples.png")
    plt.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path}", flush=True)


if __name__ == "__main__":
    t_global = time.time()
    df = run_all()
    print(f"\nTotal wall time: {time.time()-t_global:.1f}s")
    print("\n=== SUMMARY TABLE ===")
    cols = (["run_id", "c_MPa", "k1_MPa", "k2", "kappa", "normal_termination", "ke_ie_max"] +
            [f"pct_error_{int(e*100)}pct" for e in TARGET_STRAINS] + ["runtime_s"])
    cols_present = [c for c in cols if c in df.columns]
    print(df[cols_present].to_string(index=False))
