"""Run preregistered Stage 3 screening or interaction scenarios (research issue #1)."""

import argparse
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from andromeda.configs import GALAXY_ORDER
from andromeda.ensemble import run_ensemble, save, summarize
from andromeda.integrator import TIME_UNIT_GYR
from andromeda.robustness import (
    INTERACTION_SCENARIOS, SCENARIOS, compare, finite_summary, interaction_analysis, numerical_gate,
)

ROOT = Path(__file__).resolve().parents[1]


def git(*args):
    return subprocess.run(["git", "-C", str(ROOT), *args], check=True,
                          capture_output=True, text=True).stdout.strip()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smoke", action="store_true", help="16 draws, 0.02 code units; not scientific results")
    parser.add_argument("--workers", type=int, choices=(1, 2), default=2)
    parser.add_argument("--study", choices=("screen", "interaction"), default="screen")
    args = parser.parse_args()
    if git("status", "--porcelain", "--untracked-files=no"):
        parser.error("commit tracked changes before running: results must identify reproducible code")
    n, horizon = (16, 0.02) if args.smoke else (1000, 10.0)
    name = "smoke_stage3" if args.smoke else "stage3_screen_n1000"
    scenarios = SCENARIOS
    if args.study == "interaction":
        name = "smoke_stage3_interaction" if args.smoke else "stage3_interaction_n1000"
        scenarios = INTERACTION_SCENARIOS
    baseline_name = next(iter(scenarios))
    out = ROOT / "runs" / name
    out.mkdir(exist_ok=False)
    report = {
        "protocol": "https://github.com/PSadasivam/andromeda-research/issues/1",
        "research_commit": git("rev-parse", "HEAD"),
        "frozen_forecast_commit": git("rev-parse", "pre-dr4-forecast-v1^{commit}"),
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "smoke_only": args.smoke, "study": args.study, "scenarios": {},
        "limitations": [
            "Sampling intervals do not include observational or model uncertainty.",
            "First pericentres without rebound before merger use the merger threshold as an upper bound.",  # us-english: ignore (text recorded in run reports)
            "Minimum separations include all samples but exclude the merger-detection step.",
            "Common-finite paired summaries condition on outcomes in both runs; denominators are reported.",
            "The nonnegative logarithm is an unvalidated diagnostic, not a physical replacement.",
            "This is not the frozen DR4 update and cannot complete Stage 3 validation.",
        ],
    }
    results = {}
    for scenario, changes in scenarios.items():
        settings = dict(t_end=horizon, dt=0.001, softening=20.0, merger_threshold=20.0,
                        friction="proportional", coulomb_log="signed")
        settings.update(changes)
        print(f"Starting {scenario}: n={n}, settings={settings}", flush=True)
        result = run_ensemble("wu2026", GALAXY_ORDER, n, workers=args.workers, **settings)
        for key, values in result.items():
            if isinstance(values, np.ndarray) and np.isinf(values).any():
                raise ValueError(f"infinite result in {scenario}: {key}")
        if not np.isfinite(result["min_separation_MW-M31"]).all():
            raise ValueError(f"non-finite minimum separation in {scenario}")
        result["metadata"].update(research_commit=report["research_commit"], settings=settings)
        summary = summarize(result)
        summary["minimum_separation_all_samples_kpc"] = finite_summary(result["min_separation_MW-M31"])
        summary["first_pericentre_time_gyr"] = finite_summary(result["first_pericentre_time"] * TIME_UNIT_GYR)
        summary["first_pericentre_distance_with_denominator_kpc"] = finite_summary(
            result["first_pericentre_distance"])
        save(result, summary, out / scenario)
        results[scenario] = result
        entry = {"metadata": result["metadata"], "summary": summary}
        if scenario != baseline_name:
            entry["paired_vs_baseline"] = compare(results[baseline_name], result)
        report["scenarios"][scenario] = entry
        (out / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
        print(f"Finished {scenario}: {summary['pairs']['MW-M31']['fraction']:.3%}, "
              f"{result['metadata']['runtime_seconds']} s", flush=True)
    if args.study == "interaction":
        report["interaction_analysis"] = interaction_analysis(results, smoke=args.smoke)
        report["numerical_screen"] = {"all_cells_pass": report["interaction_analysis"]["all_cells_pass"]}
    else:
        convergence = compare(results["half_step"], results["quarter_step"])
        report["half_vs_quarter_step"] = convergence
        report["numerical_screen"] = numerical_gate(convergence) if not args.smoke else {"not_evaluated": "smoke"}
    report["completed_utc"] = datetime.now(timezone.utc).isoformat()
    (out / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    print(json.dumps(report["numerical_screen"]), flush=True)


if __name__ == "__main__":
    main()
