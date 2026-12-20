"""Run the authorized retrospective M31-only update using an exact frozen checkout."""

import argparse
from copy import deepcopy
from datetime import datetime, timezone
from hashlib import sha256
from importlib.metadata import version
import json
from math import hypot, sqrt
from pathlib import Path
import subprocess
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
FROZEN_COMMIT = "b39e80f8eef0fb52e6f4c1bd91ed970045fb9ecb"
PROTOCOL = "https://github.com/PSadasivam/andromeda-research/issues/1#issuecomment-7883270239"
SOURCE = "https://arxiv.org/abs/2612.04025v1"
SOURCE_ERRORS = {
    "pmra": (19.0, 7.0, 2.0, 2.0, 1.0),
    "pmdec": (-68.0, 17.0, 2.0, 4.0, 5.0),
}


def uncertainty_conventions():
    conventions = {name: {} for name in (
        "primary", "sensitivity_sidewise_average", "sensitivity_larger_side")}
    for key, (centre, stat_lo, stat_hi, sys_lo, sys_hi) in SOURCE_ERRORS.items():
        lower, upper = hypot(stat_lo, sys_lo), hypot(stat_hi, sys_hi)
        conventions["primary"][key] = (centre, hypot((stat_lo + stat_hi) / 2, (sys_lo + sys_hi) / 2))
        conventions["sensitivity_sidewise_average"][key] = (centre, (lower + upper) / 2)
        conventions["sensitivity_larger_side"][key] = (centre, max(lower, upper))
    return conventions


def decision_summary(merged, n):
    from andromeda import forecast

    if n < 1 or not 0 <= merged <= n:
        raise ValueError("merger count must lie between zero and the positive sample count")
    p, reference = merged / n, forecast.REFERENCE_FRACTION
    combined_se = hypot(sqrt(p * (1 - p) / n), sqrt(reference * (1 - reference) / 10000))
    boundaries = [reference - forecast.MATERIAL_CHANGE, reference + forecast.MATERIAL_CHANGE]
    return {
        "category": forecast.classify(p),
        "delta_percentage_points": 100 * (p - reference),
        "coin_flip_or_worse": p < forecast.COIN_FLIP,
        "combined_sampling_se": combined_se,
        "borderline": any(abs(p - boundary) <= 2 * combined_se for boundary in boundaries),
        "borderline_boundaries": [
            boundary for boundary in boundaries if abs(p - boundary) <= 2 * combined_se],
        "map_prediction": None,
        "map_prediction_reason": "New M31 declination/prior outside frozen scan support; no extrapolation.",
    }


def validate_observables(result, reference, original_params):
    n = result["metadata"]["n_samples"]
    params = result["metadata"]["parameters"]
    changed = {"M31_pmra", "M31_pmdec"}
    expected = {key[4:] for key in reference.files if key.startswith("obs_")}
    if set(result["observables"]) != expected:
        raise ValueError("observable keys differ from frozen reference")
    for key, values in result["observables"].items():
        before = reference["obs_" + key][:n]
        if key in changed:
            component = key.removeprefix("M31_")
            mean, sigma = params["M31"][component]
            old_mean, old_sigma = original_params["M31"][component]
            np.testing.assert_allclose(
                (values - mean) / sigma, (before - old_mean) / old_sigma, rtol=0, atol=1e-14)
        else:
            np.testing.assert_array_equal(values, before)


def git(root, *args):
    return subprocess.run(["git", "-C", str(root), *args], check=True,
                          capture_output=True, text=True).stdout.strip()


def write_report(path, report):
    path.write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen-root", type=Path, required=True)
    parser.add_argument("--smoke", action="store_true")
    parser.add_argument("--workers", type=int, choices=(1, 2), default=2)
    args = parser.parse_args()
    frozen = args.frozen_root.resolve()
    if git(frozen, "rev-parse", "HEAD") != FROZEN_COMMIT:
        parser.error("frozen checkout does not match the authorized commit")
    if git(frozen, "status", "--porcelain") or git(ROOT, "status", "--porcelain", "--untracked-files=no"):
        parser.error("commit tracked research changes and keep the frozen checkout clean")
    if git(ROOT, "rev-parse", "pre-dr4-forecast-v1^{commit}") != FROZEN_COMMIT:
        parser.error("frozen forecast tag has moved")
    packages = {}
    for requirement in (frozen / "requirements.txt").read_text().splitlines():
        package, pinned = requirement.split("==")
        packages[package] = version(package)
        if packages[package] != pinned:
            parser.error(f"{package}: expected {pinned}, found {packages[package]}")

    sys.path.insert(0, str(frozen))
    from andromeda import configs, ensemble, forecast, initial_conditions, integrator

    module_hashes = {}
    for module in (configs, ensemble, forecast, initial_conditions, integrator):
        path = Path(module.__file__).resolve()
        if path.parent != frozen / "andromeda":
            raise RuntimeError(f"non-frozen module imported: {path}")
        module_hashes[path.name] = sha256(path.read_bytes()).hexdigest()

    reference_dir = ROOT / "runs" / forecast.REFERENCE_RUN
    reference_summary = json.loads((reference_dir / "summary.json").read_text())
    upstream = git(frozen / "upstream" / "MW-M31", "rev-parse", "HEAD")
    if upstream != reference_summary["metadata"]["upstream_commit"]:
        raise RuntimeError("upstream submodule does not match frozen reference")
    original = deepcopy(configs.CONFIGS["wu2026"])
    if json.loads(json.dumps(original)) != reference_summary["metadata"]["parameters"]:
        raise RuntimeError("frozen parameters differ from reference metadata")
    name = "smoke_dr4_m31_only" if args.smoke else "dr4_m31_only_n10000"
    out = ROOT / "runs" / name
    out.mkdir(exist_ok=False)
    n, horizon = (16, 0.02) if args.smoke else (10000, 10.0)
    settings = dict(t_end=horizon, dt=0.001, softening=20.0,
                    merger_threshold=20.0, friction="proportional")
    report = {
        "protocol": PROTOCOL, "approval_utc": "2026-12-20T08:19:15.212+00:00",
        "retrospective_clarification": True, "source": SOURCE,
        "source_errors_uas_per_year": SOURCE_ERRORS,
        "frozen_model_commit": FROZEN_COMMIT, "runner_commit": git(ROOT, "rev-parse", "HEAD"),
        "model_module_sha256": module_hashes, "packages": packages,
        "reference_fraction": forecast.REFERENCE_FRACTION, "reference_n": 10000,
        "settings": settings, "clip_sigma": 2.0, "workers": args.workers,
        "smoke_only": args.smoke, "started_utc": datetime.now(timezone.utc).isoformat(),
        "scenarios": {},
    }
    with np.load(reference_dir / "ensemble.npz") as reference:
        reference_flags = np.isfinite(reference["merge_time_MW-M31"])
        if reference_flags.size != 10000 or reference_flags.sum() != 9010:
            raise RuntimeError("saved frozen reference is not 9010 of 10000")
        if not args.smoke:
            print("Checking frozen baseline parity on first 1,000 realizations", flush=True)
            baseline = ensemble.run_ensemble(
                "wu2026", configs.GALAXY_ORDER, 1000, workers=args.workers, clip_sigma=2.0, **settings)
            for key, values in baseline["observables"].items():
                np.testing.assert_array_equal(values, reference["obs_" + key][:1000])
            np.testing.assert_array_equal(
                baseline["merge_time_MW-M31"], reference["merge_time_MW-M31"][:1000])
            report["baseline_parity"] = {
                "n": 1000, "exact_observables_and_merger_times": True,
                "runtime_seconds": baseline["metadata"]["runtime_seconds"],
            }
        for label, inputs in uncertainty_conventions().items():
            params = deepcopy(original)
            params["M31"].update(inputs)
            configs.CONFIGS["wu2026"] = params
            print(f"Starting {label}: n={n}, M31 PM={inputs}", flush=True)
            result = ensemble.run_ensemble(
                "wu2026", configs.GALAXY_ORDER, n, workers=args.workers, clip_sigma=2.0, **settings)
            validate_observables(result, reference, original)
            for key, values in result.items():
                if isinstance(values, np.ndarray) and np.isinf(values).any():
                    raise ValueError(f"infinite output in {label}: {key}")
            if not np.isfinite(result["min_separation_MW-M31"]).all():
                raise ValueError(f"nonfinite minimum separation in {label}")
            result["metadata"].update(
                convention=label, source=SOURCE, protocol=PROTOCOL,
                config_source="Frozen Wu-2026 configuration with only M31 PM replaced by Gaia DR4 v1",
                frozen_model_commit=FROZEN_COMMIT, runner_commit=report["runner_commit"],
                settings=settings, retrospective_clarification=True,
            )
            summary = ensemble.summarize(result)
            ensemble.save(result, summary, out / label)
            entry = {"metadata": result["metadata"], "summary": summary}
            if not args.smoke:
                flags = np.isfinite(result["merge_time_MW-M31"])
                entry["decision"] = decision_summary(int(flags.sum()), n)
                gains, losses = ~reference_flags & flags, reference_flags & ~flags
                entry["paired_vs_reference"] = {
                    "n_pairs": n, "gains": int(gains.sum()), "losses": int(losses.sum()),
                    "both_merged": int((reference_flags & flags).sum()),
                    "neither_merged": int((~reference_flags & ~flags).sum()),
                }
            report["scenarios"][label] = entry
            write_report(out / "report.json", report)
            print(f"Finished {label}: {summary['pairs']['MW-M31']['fraction']:.4%}, "
                  f"{result['metadata']['runtime_seconds']} s", flush=True)
        configs.CONFIGS["wu2026"] = original
    report["completed_utc"] = datetime.now(timezone.utc).isoformat()
    write_report(out / "report.json", report)
    print(f"Completed all three conventions: {out}", flush=True)


if __name__ == "__main__":
    main()
