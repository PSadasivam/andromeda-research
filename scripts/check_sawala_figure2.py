"""Stage 5 review: check the Sawala et al. (2025) Figure 2 merger percentages at their own sample size.

The upstream notebook (cell 55) draws Figure 2 from the N_stats = 2,500 summaries; 50,000 samples
are used only for Figure 3. This script reruns all four Figure 2 systems with the first 2,500
upstream-seed draws and summarizes 20 disjoint 2,500-draw blocks of the committed 50,000-draw run.
"""

import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from andromeda.ensemble import run_ensemble, wilson_interval

ROOT = Path(__file__).resolve().parents[1]
PUBLISHED = (  # arXiv:2408.00064v1, Figure 2 and Extended Data text ("44% ... 63% ... 37% ... 54%")
    (("MW", "M31"), 0.44), (("MW", "M31", "M33"), 0.63),
    (("MW", "M31", "LMC"), 0.37), (("MW", "M31", "LMC", "M33"), 0.54),
)
N = 2500


def main():
    commit = subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], check=True,
                            capture_output=True, text=True).stdout.strip()
    out = ROOT / "runs" / "stage5_sawala_figure2"
    out.mkdir(exist_ok=False)
    rows = []
    for galaxies, published in PUBLISHED:
        result = run_ensemble("sawala2025", galaxies, N, workers=12)
        k = int(np.isfinite(result["merge_time_MW-M31"]).sum())
        lo, hi = wilson_interval(k, N)
        se = np.sqrt(published * (1 - published) / N + (k / N) * (1 - k / N) / N)
        rows.append({"galaxies": list(galaxies), "merged": k, "n": N, "fraction": k / N,
                     "wilson_95ci": [lo, hi], "published": published,
                     "difference_pp": 100 * (k / N - published),
                     "within_two_combined_se": bool(abs(k / N - published) <= 2 * se)})
    big = np.load(ROOT / "runs" / "stage3c_factorial" / "sawala2025_n50000" / "ensemble.npz")
    flags = np.isfinite(big["merge_time_MW-M31"])
    blocks = flags.reshape(-1, N).mean(axis=1)
    report = {
        "purpose": "Retraction check for the December 30 reproduction-log addendum (see docs/stage5-review.md)",
        "research_commit": commit, "computed_utc": datetime.now(timezone.utc).isoformat(),
        "source_of_published_values": "arXiv:2408.00064v1 Figure 2; upstream notebook cell 55 reads N_stats = 2500",
        "figure2_systems": rows,
        "n50000_run": {"fraction": float(flags.mean()), "first_2500": float(flags[:N].mean()),
                       "disjoint_2500_blocks": {"n_blocks": int(blocks.size), "min": float(blocks.min()),
                                                "max": float(blocks.max()), "sd": float(blocks.std(ddof=1))}},
    }
    (out / "report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
