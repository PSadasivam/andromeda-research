"""Separately labeled later-measurement M31-only updates on the exact frozen checkout (Stage 5).

Protocol: docs/stage5-later-measurement-protocol.md. Two steps, each refusing to overwrite:
  --predict-only  records the preregistered November 1 map's predictions (no simulation)
  (default)       runs the frozen model with each later measurement
The first DR4 update (runs/dr4_m31_only_n10000) is never modified or replaced.
"""

import argparse
from copy import deepcopy
from datetime import datetime, timezone
from hashlib import sha256
from importlib.metadata import version
import json
from pathlib import Path
import sys

import numpy as np

from scripts.run_dr4_update import FROZEN_COMMIT, decision_summary, git, validate_observables, write_report

ROOT = Path(__file__).resolve().parents[1]
PROTOCOL = "docs/stage5-later-measurement-protocol.md"
MEASUREMENTS = {
    "primary_wempe_laporte": {
        "source": "https://arxiv.org/abs/2612.35499v1", "locator": "Appendix B.5 (result); Table 2 row 5",
        "pmra": (32.5, 2.6), "pmdec": (-28.0, 2.7),
    },
    "sensitivity_wu_dr4": {
        "source": "https://arxiv.org/abs/2612.10982v2", "locator": "Abstract; as quoted in arXiv:2612.35499v1 B.6",
        "pmra": (36.6, 2.2), "pmdec": (-24.9, 2.3),
    },
}
SCAN_RUN = "wu2026_m31pm_scan_n100000"


def frozen_modules(frozen):
    sys.path.insert(0, str(frozen))
    from andromeda import configs, ensemble, forecast, initial_conditions, integrator

    hashes = {}
    for module in (configs, ensemble, forecast, initial_conditions, integrator):
        path = Path(module.__file__).resolve()
        if path.parent != frozen / "andromeda":
            raise RuntimeError(f"non-frozen module imported: {path}")
        hashes[path.name] = sha256(path.read_bytes()).hexdigest()
    return configs, ensemble, forecast, hashes


def map_predictions(configs, forecast):
    """Importance-reweight the preregistered scan exactly as Stage 2 did; no extrapolation."""
    spec = configs.CONFIGS["wu2026_m31pm_scan"]["M31"]
    box = (tuple(spec["pmra"][1:]), tuple(spec["pmdec"][1:]))
    with np.load(ROOT / "runs" / SCAN_RUN / "ensemble.npz") as scan:
        pmra, pmdec = scan["obs_M31_pmra"], scan["obs_M31_pmdec"]
        merged = np.isfinite(scan["merge_time_MW-M31"])
    out = {}
    for label, m in MEASUREMENTS.items():
        centre = (m["pmra"][0], m["pmdec"][0])
        sigma = (m["pmra"][1], m["pmdec"][1])
        inside = all(lo <= c - forecast.CLIP_SIGMA * s and c + forecast.CLIP_SIGMA * s <= hi
                     for c, s, (lo, hi) in zip(centre, sigma, box))
        p = forecast.predict_point(pmra, pmdec, merged, centre, sigma, box)
        out[label] = {"inside_scan_support": inside, "scan_box": box, **p,
                      "category": forecast.classify(p["fraction"]) if inside else None}
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--frozen-root", type=Path, required=True)
    parser.add_argument("--predict-only", action="store_true")
    parser.add_argument("--smoke", action="store_true")
    parser.add_argument("--workers", type=int, default=12, choices=range(1, 13))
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
    configs, ensemble, forecast, hashes = frozen_modules(frozen)
    base = {"protocol": PROTOCOL, "measurements": MEASUREMENTS, "frozen_model_commit": FROZEN_COMMIT,
            "runner_commit": git(ROOT, "rev-parse", "HEAD"), "model_module_sha256": hashes,
            "packages": packages, "reference_fraction": forecast.REFERENCE_FRACTION}

    if args.predict_only:
        out = ROOT / "runs" / "later_measurement_map_predictions"
        out.mkdir(exist_ok=False)
        report = dict(base, computed_utc=datetime.now(timezone.utc).isoformat(), scan_run=SCAN_RUN,
                      predictions=map_predictions(configs, forecast))
        write_report(out / "predictions.json", report)
        print(json.dumps(report["predictions"], indent=2))
        return

    if not (ROOT / "runs" / "later_measurement_map_predictions" / "predictions.json").exists():
        parser.error("record and commit the map predictions before running")
    reference_dir = ROOT / "runs" / forecast.REFERENCE_RUN
    reference_summary = json.loads((reference_dir / "summary.json").read_text())
    original = deepcopy(configs.CONFIGS["wu2026"])
    if json.loads(json.dumps(original)) != reference_summary["metadata"]["parameters"]:
        raise RuntimeError("frozen parameters differ from reference metadata")
    name = "smoke_later_measurement" if args.smoke else "later_measurement_m31_only_n10000"
    out = ROOT / "runs" / name
    out.mkdir(exist_ok=False)
    n, horizon = (16, 0.02) if args.smoke else (10000, 10.0)
    settings = dict(t_end=horizon, dt=0.001, softening=20.0, merger_threshold=20.0, friction="proportional")
    report = dict(base, settings=settings, clip_sigma=2.0, workers=args.workers, smoke_only=args.smoke,
                  started_utc=datetime.now(timezone.utc).isoformat(), scenarios={})
    with np.load(reference_dir / "ensemble.npz") as reference:
        reference_flags = np.isfinite(reference["merge_time_MW-M31"])
        if reference_flags.size != 10000 or reference_flags.sum() != 9010:
            raise RuntimeError("saved frozen reference is not 9010 of 10000")
        for label, m in MEASUREMENTS.items():
            params = deepcopy(original)
            params["M31"].update(pmra=m["pmra"], pmdec=m["pmdec"])
            configs.CONFIGS["wu2026"] = params
            print(f"Starting {label}: n={n}, M31 PM=({m['pmra']}, {m['pmdec']})", flush=True)
            result = ensemble.run_ensemble("wu2026", configs.GALAXY_ORDER, n, workers=args.workers,
                                           clip_sigma=2.0, **settings)
            validate_observables(result, reference, original)
            if not np.isfinite(result["min_separation_MW-M31"]).all():
                raise ValueError(f"nonfinite minimum separation in {label}")
            result["metadata"].update(measurement=label, source=m["source"], protocol=PROTOCOL,
                                      frozen_model_commit=FROZEN_COMMIT, runner_commit=report["runner_commit"],
                                      settings=settings, config_source="Frozen Wu-2026 configuration with only "
                                      "M31 PM replaced by a later DR4 reanalysis")
            summary = ensemble.summarize(result)
            ensemble.save(result, summary, out / label)
            entry = {"metadata": result["metadata"], "summary": summary}
            if not args.smoke:
                flags = np.isfinite(result["merge_time_MW-M31"])
                decision = decision_summary(int(flags.sum()), n)
                decision.pop("map_prediction"), decision.pop("map_prediction_reason")
                entry["decision"] = decision
                entry["paired_vs_reference"] = {
                    "gains": int((~reference_flags & flags).sum()), "losses": int((reference_flags & ~flags).sum()),
                    "both_merged": int((reference_flags & flags).sum()),
                    "neither_merged": int((~reference_flags & ~flags).sum())}
            report["scenarios"][label] = entry
            write_report(out / "report.json", report)
            print(f"Finished {label}: {summary['pairs']['MW-M31']['fraction']:.4%}", flush=True)
        configs.CONFIGS["wu2026"] = original
    report["completed_utc"] = datetime.now(timezone.utc).isoformat()
    write_report(out / "report.json", report)


if __name__ == "__main__":
    main()
