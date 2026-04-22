"""Master reproduction script for the HGO identifiability study.

Runs all computational stages in order and generates all 9 publication figures.
OpenRadioss FE runs (Stage 10E) are excluded — pre-computed results are in
results/stage10e_fe_summary.csv. See code/fe_confirmation/run_fe_runs.sh.

Usage
-----
    python code/reproduce_all.py [--skip-sobol] [--skip-recovery] [--skip-profile]

Estimated runtime: ~30 minutes on a modern 4-core machine.
"""

from __future__ import annotations

import argparse
import importlib
import subprocess
import sys
import time
from pathlib import Path

REPO_ROOT = Path(__file__).parent.parent
RESULTS   = REPO_ROOT / "results"
FIGURES   = REPO_ROOT / "figures"

REQUIRED_PACKAGES = {
    "numpy":      "1.26.4",
    "scipy":      "1.17.1",
    "pandas":     "3.0.2",
    "matplotlib": "3.10.8",
    "SALib":      "1.5.1",
    "xlrd":       "2.0.1",
}


def check_environment() -> None:
    """Verify Python version and required packages are installed."""
    print("Checking environment ...", flush=True)
    major, minor = sys.version_info[:2]
    if (major, minor) < (3, 11):
        print(f"  WARNING: Python {major}.{minor} detected; 3.11+ recommended.")
    else:
        print(f"  Python {major}.{minor} -- OK")

    missing = []
    for pkg, required_version in REQUIRED_PACKAGES.items():
        try:
            mod = importlib.import_module(pkg)
            installed = getattr(mod, "__version__", "unknown")
            print(f"  {pkg} {installed} (required {required_version}) -- OK")
        except ImportError:
            missing.append(pkg)
            print(f"  {pkg} -- MISSING")

    if missing:
        print(f"\nInstall missing packages: pip install {' '.join(missing)}")
        sys.exit(1)
    print("  Environment OK\n", flush=True)


def _run_stage(label: str, script: Path, extra_args: list | None = None) -> float:
    """Run a stage script as a subprocess; return elapsed seconds."""
    print(f"\n{'='*60}", flush=True)
    print(f"  {label}", flush=True)
    print(f"{'='*60}", flush=True)
    cmd = [sys.executable, str(script)] + (extra_args or [])
    t0 = time.time()
    result = subprocess.run(cmd, cwd=str(REPO_ROOT))
    elapsed = time.time() - t0
    if result.returncode != 0:
        print(f"\n  [FAILED] {label} -- exit code {result.returncode}", flush=True)
        sys.exit(1)
    return elapsed


def _print_summary(timings: dict) -> None:
    """Print generated files and timing summary."""
    print(f"\n{'='*60}", flush=True)
    print("  REPRODUCTION COMPLETE", flush=True)
    print(f"{'='*60}", flush=True)
    print("\nTimings:")
    total = 0.0
    for label, elapsed in timings.items():
        print(f"  {label:<45} {elapsed/60:5.1f} min")
        total += elapsed
    print(f"  {'TOTAL':<45} {total/60:5.1f} min")

    print("\nKey result files:")
    for path in [
        RESULTS / "stage7_recovery_results.csv",
        RESULTS / "stage8_sobol_indices.csv",
        RESULTS / "stage8_sobol_s2_indices.csv",
    ]:
        status = "OK" if path.exists() else "MISSING"
        print(f"  [{status}] {path.relative_to(REPO_ROOT)}")

    print("\nFigures generated:")
    for fig in sorted(FIGURES.glob("*.png")):
        print(f"  {fig.name}  ({fig.stat().st_size // 1024} KB)")
    print()


def main() -> None:
    """Run the full reproduction pipeline."""
    parser = argparse.ArgumentParser(
        description="Reproduce all HGO identifiability study results."
    )
    parser.add_argument("--skip-sobol",    action="store_true")
    parser.add_argument("--skip-recovery", action="store_true")
    parser.add_argument("--skip-profile",  action="store_true")
    args = parser.parse_args()

    check_environment()
    sys.path.insert(0, str(REPO_ROOT / "code"))
    RESULTS.mkdir(exist_ok=True)

    timings: dict = {}
    code = REPO_ROOT / "code"

    if not args.skip_sobol:
        timings["Stage 8 (Sobol)"] = _run_stage(
            "Stage 8: Sobol global sensitivity analysis",
            code / "sobol" / "run_sobol.py",
        )

    if not args.skip_recovery:
        timings["Stage 7 (Recovery)"] = _run_stage(
            "Stage 7: Parameter recovery experiments (1500 runs)",
            code / "recovery" / "run_recovery.py",
        )

    if not args.skip_profile:
        timings["Stage 9a (Profile, synthetic)"] = _run_stage(
            "Stage 9a: Profile likelihood -- synthetic data",
            code / "profile_likelihood" / "run_profiles.py",
            ["--mode", "synthetic"],
        )
        timings["Stage 9b (Profile, Goh 2018)"] = _run_stage(
            "Stage 9b: Profile likelihood -- 16 Goh 2018 specimens",
            code / "profile_likelihood" / "run_profiles.py",
            ["--mode", "goh2018"],
        )

    timings["Figures"] = _run_stage(
        "Figures: generate all 9 publication figures",
        code / "figures" / "generate_figures.py",
    )

    _print_summary(timings)


if __name__ == "__main__":
    main()
