"""
run_sobol.py — Stage 8: Sobol global sensitivity analysis for HGO parameters.

Outputs (relative to deposit root):
  results/stage8_sobol_indices.csv    — S1 and ST indices for all params x metrics
  results/stage8_sobol_s2_indices.csv — S2 second-order interaction indices

Runtime: ~2 minutes on a 4-core machine.
"""

import sys
import time
from pathlib import Path

ROOT    = Path(__file__).parent.parent.parent
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

sys.path.insert(0, str(ROOT / "code"))

from sobol.sobol_sampling import generate_samples
from sobol.output_metrics  import compute_all_metrics
from sobol.sobol_analysis  import run_sobol_analysis


def main(N: int = 1024):
    print(f"Stage 8: Sobol sensitivity analysis (N={N})", flush=True)

    t0 = time.time()
    print("  Generating Saltelli samples ...", flush=True)
    X = generate_samples(N)
    print(f"  Sample shape: {X.shape}", flush=True)

    print("  Evaluating HGO stress model ...", flush=True)
    metric_arrays = compute_all_metrics(X)

    print("  Computing Sobol indices ...", flush=True)
    df_st, df_s2 = run_sobol_analysis(X, metric_arrays)

    out_st  = RESULTS / "stage8_sobol_indices.csv"
    out_s2  = RESULTS / "stage8_sobol_s2_indices.csv"
    df_st.to_csv(out_st)
    df_s2.to_csv(out_s2)

    print(f"  Saved: {out_st}", flush=True)
    print(f"  Saved: {out_s2}", flush=True)
    print(f"  Done in {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
