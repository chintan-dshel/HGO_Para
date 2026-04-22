"""
run_recovery.py — Stage 7: HGO parameter recovery experiments.

Runs 1500 optimisations (5 n_points x 3 noise x 20 truth sets x 5 starts).

Output (relative to deposit root):
  results/stage7_recovery_results.csv  — full results table

Runtime: ~20 minutes on a 4-core machine (no parallelism within script;
outer loops are sequential).
"""

import sys
import time
from pathlib import Path

ROOT    = Path(__file__).parent.parent.parent
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

sys.path.insert(0, str(ROOT / "code"))

from recovery.recovery_experiment import run_all_experiments


def main():
    print("Stage 7: Parameter recovery experiments", flush=True)
    t0 = time.time()
    df = run_all_experiments()
    out = RESULTS / "stage7_recovery_results.csv"
    df.to_csv(out, index=False)
    print(f"  Saved: {out}", flush=True)
    print(f"  Total runs: {len(df)}", flush=True)
    print(f"  Done in {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
