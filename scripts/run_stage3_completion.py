"""Run Stage 3 batch 3 studies (docs/stage3-4-protocol.md). Diagnostics only; never a forecast update."""

import argparse
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from andromeda.configs import CONFIGS, GALAXY_ORDER, SOLAR_V40_PRIORS
from andromeda.ensemble import run_ensemble, save, summarize
from andromeda.initial_conditions import build_initial_conditions
from andromeda.integrator import TIME_UNIT_GYR, integrate
from andromeda.robustness import compare, finite_summary, numerical_gate, paired_continuous, paired_fraction
from andromeda.stage3 import (
    EVENT_RADII, LEVELS, cell_summary, conservation_summary, definition_analysis, factorial_effects,
    floor_analysis, kepler_initial_conditions, kepler_separation, primary_orbital_energy, scan_box,
    wilson_interval_pp,
)

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / "runs"
FROZEN = dict(t_end=10.0, dt=0.001, softening=20.0, merger_threshold=20.0, friction="proportional",
              coulomb_log="signed")
STUDIES = ("validation", "factorial", "solar", "definition", "floor")


def git(*args):
    return subprocess.run(["git", "-C", str(ROOT), *args], check=True, capture_output=True, text=True).stdout.strip()


class Study:
    def __init__(self, name, smoke, workers):
        self.smoke, self.workers = smoke, workers
        self.out = RUNS / (f"smoke_stage3c_{name}" if smoke else f"stage3c_{name}")
        self.out.mkdir(parents=True, exist_ok=False)
        self.report = {
            "protocol": "docs/stage3-4-protocol.md",
            "research_commit": git("rev-parse", "HEAD"),
            "frozen_forecast_commit": git("rev-parse", "pre-dr4-forecast-v1^{commit}"),
            "started_utc": datetime.now(timezone.utc).isoformat(), "smoke_only": smoke, "study": name,
            "time_unit_gyr": TIME_UNIT_GYR, "scenarios": {},
            "limitations": [
                "Diagnostics of the frozen semi-analytic model; not a replacement forecast.",
                "Sampling intervals exclude observational and model uncertainty.",
            ],
        }

    def n(self, full):
        return min(full, 24) if self.smoke else full

    def horizon(self, full=10.0):
        return 0.05 if self.smoke else full

    def run(self, label, config, n, galaxies=GALAXY_ORDER, save_arrays=True, **settings):
        merged = dict(FROZEN, t_end=self.horizon(settings.pop("t_end", 10.0)))
        merged.update(settings)
        print(f"Starting {label}: n={n}, config={config}", flush=True)
        result = run_ensemble(config, galaxies, n, workers=self.workers, **merged)
        for key, values in result.items():
            if isinstance(values, np.ndarray) and values.dtype.kind == "f" and np.isinf(values).any():
                raise ValueError(f"infinite result in {label}: {key}")
        result["metadata"].update(research_commit=self.report["research_commit"],
                                  settings={k: v for k, v in merged.items() if k != "solar_priors"})
        summary = summarize(result)
        summary["minimum_separation_all_samples_kpc"] = finite_summary(result["min_separation_MW-M31"])
        if save_arrays:
            save(result, summary, self.out / label)
        self.report["scenarios"][label] = {"metadata": result["metadata"], "summary": summary}
        self.write()
        print(f"Finished {label}: {summary['pairs']['MW-M31']['fraction']:.3%} in "
              f"{result['metadata']['runtime_seconds']} s", flush=True)
        return result

    def write(self):
        (self.out / "report.json").write_text(json.dumps(self.report, indent=2, allow_nan=False, default=float),
                                              encoding="utf-8")

    def finish(self):
        self.report["completed_utc"] = datetime.now(timezone.utc).isoformat()
        self.write()


def _stored(run, scenario=None):
    path = RUNS / run / (scenario or "") / "ensemble.npz"
    return np.load(path)


def _exact(stored, result, keys, n):
    return {key: bool(np.array_equal(stored[key][:n], result[key], equal_nan=True)) for key in keys}


# ---------- E1 ----------

def study_validation(s):
    rep = s.report
    # E1.1 Kepler
    kepler = {}
    ics, period = kepler_initial_conditions()
    for label, dt in (("full", 0.001), ("half", 0.0005)):
        r = integrate(ics, t_end=period, dt=dt, softening=1e-3, merger_threshold=0.0, friction="none",
                      track_every=1, diagnostics=True)
        track = r["mw_m31_separation_track"][0].astype(float)
        times = np.arange(track.size) * dt
        l0, l1 = r["diag_angular_momentum_initial"][0], r["diag_angular_momentum_final"][0]
        kepler[label] = {
            "dt": dt, "period_code_units": period,
            "max_separation_error_kpc": float(np.max(np.abs(track - kepler_separation(times, 300.0, 0.5, period)))),
            "max_relative_energy_error": float(r["diag_max_relative_energy_error"][0]),
            "relative_angular_momentum_error": float(np.linalg.norm(l1 - l0) / np.linalg.norm(l0)),
        }
    ratio = kepler["full"]["max_relative_energy_error"] / kepler["half"]["max_relative_energy_error"]
    kepler["energy_error_ratio_full_over_half"] = ratio
    kepler["passed"] = bool(kepler["full"]["max_separation_error_kpc"] <= 0.1
                            and kepler["full"]["max_relative_energy_error"] <= 1e-5
                            and kepler["full"]["relative_angular_momentum_error"] <= 1e-10
                            and 3.0 <= ratio <= 5.0)
    rep["E1_1_kepler"] = kepler
    s.write()

    n = s.n(200)
    horizon = s.horizon()
    common = dict(n=n, save_arrays=False, diagnostics=True, t_end=horizon)
    # E1.2 gravity-only conservation
    grav = {}
    max_err = {}
    for label, dt in (("full", 0.001), ("half", 0.0005)):
        r = s.run(f"gravity_only_{label}", "wu2026", friction="none", merger_threshold=0.0, dt=dt, **common)
        grav[label], _ = conservation_summary(r)
        max_err[label] = r["diag_max_relative_energy_error"]
    ratios = max_err["full"] / max_err["half"]
    p99 = grav["full"]["max_relative_energy_balance"]["p99"]
    grav_out = dict(grav)
    grav_out["median_energy_error_ratio"] = float(np.median(ratios))
    grav_out["passed"] = bool(p99 <= 1e-3 and 3.0 <= grav_out["median_energy_error_ratio"] <= 5.0
                              and grav["full"]["max_momentum_error"]["max"] <= 1e-9
                              and grav["full"]["final_angular_momentum_error"]["max"] <= 1e-9)
    rep["E1_2_gravity_only"] = grav_out
    s.write()

    # E1.3 friction accounting (mergers off)
    friction = {}
    for policy in ("signed", "nonnegative"):
        r = s.run(f"friction_accounting_{policy}", "wu2026", merger_threshold=0.0, coulomb_log=policy, **common)
        summary, balance = conservation_summary(r)
        allowed = 2 * p99 + 1e-6
        summary["allowed_relative_balance"] = allowed
        summary["fraction_within_allowed"] = float(np.mean(balance <= allowed))
        summary["passed"] = bool(summary["fraction_within_allowed"] >= 0.99
                                 and summary["max_momentum_error"]["max"] <= 1e-9)
        friction[policy] = summary
    rep["E1_3_friction_accounting"] = friction
    s.write()

    # E1.4 merger bookkeeping: absorption operation, stale-force half-kick, and its outcome effect
    book = {}
    for label, refresh in (("upstream_stale_forces", False), ("refreshed_forces", True)):
        r = s.run(f"bookkeeping_{label}", "wu2026", refresh_after_merger=refresh, **common)
        summary, _ = conservation_summary(r)
        summary["max_absorption_momentum_error"] = float(np.max(r["diag_max_absorption_momentum_error"]))
        jumps = r["diag_merger_energy_jump"] / np.abs(r["diag_energy_initial"])
        summary["merger_energy_jump_relative"] = finite_summary(jumps)
        book[label] = summary
    book["absorption_passed"] = bool(book["upstream_stale_forces"]["max_mass_error"]["max"] <= 1e-9
                                     and book["upstream_stale_forces"]["max_absorption_momentum_error"] <= 1e-9)
    n_out = s.n(1000)
    frozen = s.run("outcome_frozen", "wu2026", n=n_out, t_end=horizon)
    refreshed = s.run("outcome_refreshed_forces", "wu2026", n=n_out, refresh_after_merger=True, t_end=horizon)
    book["outcome_effect_of_refresh"] = compare(frozen, refreshed, include_sample_ids=True)
    if not s.smoke:
        book["frozen_reproduces_stage1"] = _exact(_stored("wu2026_fiducial_n10000"), frozen,
                                                  ["merge_time_MW-M31", "first_pericentre_distance"], n_out)
    rep["E1_4_merger_bookkeeping"] = book
    s.write()

    # E1.5 signed-log injection before the MW-M31 flag
    r = s.run("injection_frozen", "wu2026", n=n_out, save_arrays=False, diagnostics=True, t_end=horizon)
    ics = build_initial_conditions(CONFIGS["wu2026"], GALAXY_ORDER, n_out)
    orbital = np.abs(primary_orbital_energy(ics, FROZEN["softening"]))
    injected = r["diag_injected_work_before_flag"] / orbital
    dissipated = -r["diag_dissipated_work_before_flag"] / orbital
    merged = np.isfinite(r["merge_time_MW-M31"])
    rep["E1_5_signed_log_injection"] = {
        "units": "fraction of |initial MW-M31 orbital energy|",
        "injected": finite_summary(injected), "dissipated": finite_summary(dissipated),
        "injected_p95": float(np.percentile(injected, 95)), "injected_max": float(injected.max()),
        "fraction_draws_injected_over_1pct": float(np.mean(injected > 0.01)),
        "fraction_draws_injected_over_10pct": float(np.mean(injected > 0.10)),
        "median_injected_over_dissipated": float(np.median(injected[dissipated > 0] / dissipated[dissipated > 0])),
        "median_injected_merged": float(np.median(injected[merged])) if merged.any() else None,
        "median_injected_not_merged": float(np.median(injected[~merged])) if (~merged).any() else None,
    }


# ---------- E2 (+ E6 Sawala 50,000 reproduction) ----------

def study_factorial(s):
    n = s.n(10000)
    flags, cells = {}, {}
    for levels in LEVELS:
        label = "factorial_A{}B{}C{}".format(*levels)
        r = s.run(label, label, n=n)
        flags[levels] = np.isfinite(r["merge_time_MW-M31"])
        cells[label] = cell_summary(r)
        if not s.smoke and levels in ((0, 0, 0), (1, 1, 1)):
            stored = "sawala2025_fiducial_n10000" if levels == (0, 0, 0) else "wu2026_fiducial_n10000"
            cells[label]["reproduces_stage1_exactly"] = _exact(
                _stored(stored), r, ["merge_time_MW-M31", "first_pericentre_time", "absorbed_time_M33"], n)
        if levels == (1, 1, 1):
            wu_full = r
    s.report["E2_cells"] = cells
    s.report["E2_effects"] = factorial_effects(flags)
    s.write()

    satellites = {}
    for label, galaxies in (("MW_M31", ("MW", "M31")), ("MW_M31_M33", ("MW", "M31", "M33")),
                            ("MW_M31_LMC", ("MW", "M31", "LMC"))):
        r = s.run(f"satellites_{label}", "wu2026", n=n, galaxies=galaxies)
        a, b = np.isfinite(wu_full["merge_time_MW-M31"]), np.isfinite(r["merge_time_MW-M31"])
        satellites[label] = {"fraction": float(b.mean()), "paired_vs_four_body": paired_fraction(a, b),
                             "merge_time_gyr": paired_continuous(wu_full["merge_time_MW-M31"] * TIME_UNIT_GYR,
                                                                 r["merge_time_MW-M31"] * TIME_UNIT_GYR),
                             "cell": cell_summary(r)}
    s.report["E2_satellite_inclusion"] = satellites
    s.write()

    n_gate = s.n(1000)
    half = s.run("sawala_gate_half", "sawala2025", n=n_gate, dt=0.0005)
    quarter = s.run("sawala_gate_quarter", "sawala2025", n=n_gate, dt=0.00025)
    gate = compare(half, quarter)
    s.report["E2_sawala_numerical_gate"] = {"comparison": gate,
                                            "gate": {"not_evaluated": "smoke"} if s.smoke else numerical_gate(gate)}
    s.write()

    n_big = s.n(50000)
    big = s.run("sawala2025_n50000", "sawala2025", n=n_big)
    k = int(np.isfinite(big["merge_time_MW-M31"]).sum())
    p = k / n_big
    published, n_pub = 0.54, 50000
    diff = p - published
    combined_se = np.sqrt(p * (1 - p) / n_big + published * (1 - published) / n_pub)
    s.report["E6_sawala_final_paper_reproduction"] = {
        "published_fraction": published, "published_samples": n_pub,
        "published_source": "Sawala et al. (2025), Nature Astronomy 9, 1206: 54% of 50,000 fiducial samples",
        "fraction": p, "merged": k, "n": n_big, "wilson_95ci_pp": wilson_interval_pp(k, n_big),
        "difference_pp": 100 * diff, "combined_standard_errors": float(abs(diff) / combined_se),
        "within_two_combined_se": bool(abs(diff) <= 2 * combined_se),
        "note": "Published value is rounded to a whole percent; rounding adds up to +/-0.5 pp.",
        "median_merge_time_gyr": cell_summary(big)["merge_time_gyr"],
        "median_merge_time_code_units": (float(np.median(big["merge_time_MW-M31"][np.isfinite(big["merge_time_MW-M31"])]))
                                         if k else None),
    }


# ---------- E3 ----------

def study_solar(s):
    n = s.n(10000)
    frozen = s.run("frozen_fixed_sun", "wu2026", n=n)
    sampled = s.run("sampled_sun", "wu2026", n=n, solar_priors=SOLAR_V40_PRIORS)
    a, b = np.isfinite(frozen["merge_time_MW-M31"]), np.isfinite(sampled["merge_time_MW-M31"])
    galaxy_keys = [k for k in frozen["observables"]]
    matched = all(np.array_equal(frozen["observables"][k], sampled["observables"][k]) for k in galaxy_keys)
    s.report["E3_solar_parameters"] = {
        "priors": SOLAR_V40_PRIORS, "galaxy_draws_matched": bool(matched),
        "paired_merger_fraction": paired_fraction(a, b),
        "merge_time_gyr": paired_continuous(frozen["merge_time_MW-M31"] * TIME_UNIT_GYR,
                                            sampled["merge_time_MW-M31"] * TIME_UNIT_GYR),
        "first_pericentre_distance_kpc": paired_continuous(frozen["first_pericentre_distance"],
                                                           sampled["first_pericentre_distance"]),
        "first_pericentre_time_gyr": paired_continuous(frozen["first_pericentre_time"] * TIME_UNIT_GYR,
                                                       sampled["first_pericentre_time"] * TIME_UNIT_GYR),
        "frozen_reproduces_stage1": None if s.smoke else _exact(
            _stored("wu2026_fiducial_n10000"), frozen, ["merge_time_MW-M31"], n),
    }


# ---------- E4 ----------

def study_definition(s):
    n = s.n(1000)
    runs, gates, diagonal = {}, {}, {}
    for radius in (10.0, 20.0, 30.0):
        for policy in ("signed", "nonnegative"):
            pair = {}
            for step, dt in (("half", 0.0005), ("quarter", 0.00025)):
                label = f"s{radius:g}_{policy}_{step}"
                r = s.run(label, "wu2026", n=n, dt=dt, coulomb_log=policy, merger_threshold=radius,
                          satellite_threshold=radius, absorb_primary=False, event_radii=EVENT_RADII)
                pair[step] = r
                if not s.smoke:
                    stored = _stored("stage3_interaction_n1000", f"r{radius:g}_{policy}_{step}")
                    diagonal[label] = bool(np.array_equal(stored["merge_time_MW-M31"][:n],
                                                          r[f"event_time_r{radius:g}"], equal_nan=True))
            runs[radius, policy] = pair["quarter"]
            cell = f"s{radius:g}_{policy}"
            per_e = {}
            for e in EVENT_RADII:
                key = f"event_time_r{e:g}"
                h, q = pair["half"], pair["quarter"]
                proxy_h = dict(h, **{"merge_time_MW-M31": h[key]})
                proxy_q = dict(q, **{"merge_time_MW-M31": q[key]})
                comparison = compare(proxy_h, proxy_q)
                per_e[f"e{e:g}"] = {"gate": {"not_evaluated": "smoke"} if s.smoke else numerical_gate(comparison),
                                    "fraction_interval_pp": comparison["merger_fraction"]["delta_95ci_percentage_points"]}
            gates[cell] = per_e
    s.report["E4_diagonal_reproduces_batch2"] = diagonal
    s.report["E4_numerical_gates"] = gates
    s.report["E4_analysis"] = definition_analysis(runs)


# ---------- E5 ----------

def study_floor(s):
    n = s.n(100000)
    scan = s.run("wu2026_c10_m31pm_scan", "wu2026_c10_m31pm_scan", n=n)
    reference = _stored("wu2026_m31pm_scan_n100000")
    pick = lambda arrays, prefix="obs_": (arrays[f"{prefix}M31_pmra"][:n], arrays[f"{prefix}M31_pmdec"][:n],
                                          np.isfinite(arrays["merge_time_MW-M31"][:n]))
    c15 = pick(reference)
    c10 = (scan["observables"]["M31_pmra"], scan["observables"]["M31_pmdec"], np.isfinite(scan["merge_time_MW-M31"]))
    matched = bool(np.array_equal(c15[0], c10[0]) and np.array_equal(c15[1], c10[1]))
    box = scan_box()
    if s.smoke:
        s.report["E5_systematic_floor"] = {"not_evaluated": "smoke", "pm_draws_matched": matched}
        return
    result = floor_analysis({"c15_wu": c15, "c10_sawala": c10}, box)
    result["pm_draws_matched"] = matched
    result["scan_fractions"] = {"c15_wu": float(c15[2].mean()), "c10_sawala": float(c10[2].mean())}
    s.report["E5_systematic_floor"] = result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", choices=STUDIES, required=True)
    parser.add_argument("--smoke", action="store_true", help="small n, 0.05 code units; not scientific results")
    parser.add_argument("--workers", type=int, default=12, choices=range(1, 13))
    args = parser.parse_args()
    if git("status", "--porcelain", "--untracked-files=no"):
        parser.error("commit tracked changes before running: results must identify reproducible code")
    s = Study(args.study, args.smoke, args.workers)
    globals()[f"study_{args.study}"](s)
    s.finish()
    print(f"Wrote {s.out / 'report.json'}", flush=True)


if __name__ == "__main__":
    main()
