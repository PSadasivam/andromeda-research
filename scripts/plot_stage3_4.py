"""Generate public Stage 3/4 figures and Stage 3-5 data snapshots from committed batch-3 results.

Reads only committed report.json files at RESULTS_COMMIT; it neither reruns nor changes the science.
Usage: python scripts/plot_stage3_4.py --out-dir ..\\deep_space_portal\\Images
"""

import argparse
import json
import subprocess
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
RESULTS_COMMIT = None  # set by --commit; defaults to HEAD
TEAL, GOLD, AMBER, INK, MUTED, RULE = "#087f73", "#b8860b", "#b45309", "#152238", "#5b6575", "#d5dbe5"


def committed_json(commit, path):
    text = subprocess.run(["git", "-C", str(ROOT), "show", f"{commit}:{path}"], check=True,
                          capture_output=True, text=True, encoding="utf-8").stdout
    return json.loads(text)


def stage3_data(commit):
    val = committed_json(commit, "runs/stage3c_validation/report.json")
    fac = committed_json(commit, "runs/stage3c_factorial/report.json")
    sol = committed_json(commit, "runs/stage3c_solar/report.json")
    dfn = committed_json(commit, "runs/stage3c_definition/report.json")
    flo = committed_json(commit, "runs/stage3c_floor/report.json")
    for report in (val, fac, sol, dfn, flo):
        if report["smoke_only"] or not report.get("completed_utc"):
            raise ValueError("publication requires completed scientific reports")
    eff = fac["E2_effects"]
    pick = lambda e: {"pp": e["percentage_points"], "ci": e["bootstrap_95ci_percentage_points"]}
    cells = {k: {"fraction": v["fraction"], "merged": v["merged"]} for k, v in fac["E2_cells"].items()}
    sat = {k: {"fraction": v["fraction"], "delta_pp": v["paired_vs_four_body"]["delta_percentage_points"],
               "ci": v["paired_vs_four_body"]["delta_95ci_percentage_points"]}
           for k, v in fac["E2_satellite_inclusion"].items()}
    book = val["E1_4_merger_bookkeeping"]
    analysis = dfn["E4_analysis"]
    floor = flo["E5_systematic_floor"]
    return {
        "results_commit": commit,
        "validation": {
            "kepler": val["E1_1_kepler"],
            "gravity_only": {k: val["E1_2_gravity_only"][k] for k in ("passed", "median_energy_error_ratio")}
            | {"energy_p99": val["E1_2_gravity_only"]["full"]["max_relative_energy_balance"]["p99"],
               "final_energy_p99": val["E1_2_gravity_only"]["full"]["final_relative_energy_balance"]["p99"],
               "momentum_max": val["E1_2_gravity_only"]["full"]["max_momentum_error"]["max"]},
            "friction_passed": {k: v["passed"] for k, v in val["E1_3_friction_accounting"].items()},
            "absorption_passed": book["absorption_passed"],
            "stale_momentum_median": book["upstream_stale_forces"]["max_momentum_error"]["median"],
            "stale_momentum_max": book["upstream_stale_forces"]["max_momentum_error"]["max"],
            "refresh_effect": {k: book["outcome_effect_of_refresh"]["merger_fraction"][k]
                               for k in ("gains", "losses", "delta_percentage_points", "delta_95ci_percentage_points")},
            "refresh_time_p95_gyr": book["outcome_effect_of_refresh"]["common_merger_time_gyr"]["p95_absolute_delta"],
            "injection": val["E1_5_signed_log_injection"],
        },
        "factorial": {"cells": cells, "total": pick(eff["total_sawala_to_wu"]),
                      "shapley": {f: pick(eff[f"shapley_{f}"]) for f in "ABC"},
                      "effects": {k: pick(eff[k]) for k in ("A", "B", "C", "AB", "AC", "BC", "ABC")},
                      "corners_exact": {k: v.get("reproduces_stage1_exactly") for k, v in fac["E2_cells"].items()
                                        if "reproduces_stage1_exactly" in v},
                      "satellites": sat, "sawala_gate": fac["E2_sawala_numerical_gate"]["gate"]},
        "sawala_50000": fac["E6_sawala_final_paper_reproduction"],
        "sawala_figure2": committed_json(commit, "runs/stage5_sawala_figure2/report.json"),
        "solar_parameters": {k: sol["E3_solar_parameters"][k] for k in ("priors", "galaxy_draws_matched")}
        | {"fraction": {k: sol["E3_solar_parameters"]["paired_merger_fraction"][k]
                        for k in ("gains", "losses", "delta_percentage_points", "delta_95ci_percentage_points")}},
        "definition": {"event_fractions": analysis["event_fractions"],
                       "decomposition": analysis["friction_interaction_decomposition"],
                       "closest_approach": analysis["untruncated_closest_approach_kpc"],
                       "diagonal_exact": all(dfn["E4_diagonal_reproduces_batch2"].values()),
                       "gates_passed": all(g["gate"].get("passed") for cell in dfn["E4_numerical_gates"].values()
                                           for g in cell.values())},
        "floor": {label: {"limitation": v["limitation"], "min_n_eff": v["min_n_eff"],
                          "metrics": v["metrics"], "n_grid_centers": v["n_grid_centers"]}
                  for label, v in floor["scans"].items()} | {"halo_dependence": floor["halo_dependence"]},
    }


def stage4_data(commit):
    r = committed_json(commit, "runs/stage4_consequences/report.json")
    solar = r["solar_clock"]
    primary = solar["tracks"]["primary_interpolated_Z0.0185"]
    grids = {k: {"present_sun": v["present_sun_at_meteoritic_anchor"],
                 "rgb_tip_gyr": v["epochs"]["meteoritic"]["rgb_tip"]["gyr_from_present"],
                 "tams_gyr": v["epochs"]["meteoritic"]["terminal_main_sequence"]["gyr_from_present"]}
             for k, v in solar["tracks"].items() if k.startswith("grid")}
    return {
        "results_commit": commit, "primary_anchor": solar["primary_anchor"],
        "solar": {"anchors_yr": primary["anchors_yr"], "present_sun": primary["present_sun_at_meteoritic_anchor"],
                  "epochs": primary["epochs"], "planets": primary["planets_adiabatic"]["meteoritic"],
                  "grids": grids, "citation": solar["citation"], "license_note": solar["license_note"]},
        "galactic": r["galactic_clock"], "overlap": r["encounter_phase_fractions"],
        "climate": r["climate_clock_literature"], "tides": r["reader_question_tides"],
        "encounters": r["stellar_encounters"]["summary_by_impact_parameter"],
        "encounter_inputs": r["stellar_encounters"]["inputs"], "angular": r["angular_size"],
    }


def stage5_data(commit):
    report = committed_json(commit, "runs/later_measurement_m31_only_n10000/report.json")
    predictions = committed_json(commit, "runs/later_measurement_map_predictions/predictions.json")
    if report["smoke_only"] or not report.get("completed_utc"):
        raise ValueError("publication requires the completed later-measurement report")
    rows = []
    for key, entry in report["scenarios"].items():
        pair = entry["summary"]["pairs"]["MW-M31"]
        pred = predictions["predictions"][key]
        m = report["measurements"][key]
        rows.append({
            "key": key, "source": m["source"], "pmra": m["pmra"], "pmdec": m["pmdec"],
            "merged": pair["merged"], "n": entry["summary"]["n_samples"], "percent": 100 * pair["fraction"],
            "interval_percent": [100 * v for v in pair["fraction_95ci"]],
            "merge_time_gyr": pair["merge_time_gyr"],
            "pericentre_distance_kpc": entry["summary"]["first_pericentre_distance_kpc"],  # us-english: ignore
            "category": entry["decision"]["category"], "borderline": entry["decision"]["borderline"],
            "delta_percentage_points": entry["decision"]["delta_percentage_points"],
            "map_prediction_percent": 100 * pred["fraction"], "map_prediction_se_percent": 100 * pred["se"],
        })
    return {"results_commit": commit, "protocol_issue": "https://github.com/PSadasivam/andromeda-research/issues/13",
            "predictions_computed_utc": predictions["computed_utc"], "completed_utc": report["completed_utc"],
            "reference_percent": 100 * report["reference_fraction"], "rows": rows}


def _style(ax):
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.spines["left"].set_color(RULE)
    ax.spines["bottom"].set_color(RULE)
    ax.tick_params(colors=MUTED)


def clocks_figure(d4):
    ep = d4["solar"]["epochs"]["meteoritic"]
    gal = d4["galactic"]["frozen_pre_dr4_wu2026"]
    fig, ax = plt.subplots(figsize=(11, 5.6))
    rows = ["Climate\n(literature)", "Sun\n(calculated)", "Galaxies, pre-DR4\nforecast (model)",
            "Galaxies, DR4\nM31-only (model)"]
    y = {name: len(rows) - 1 - k for k, name in enumerate(rows)}
    ax.set_yticks(list(y.values()), rows, color=INK, fontsize=10)
    ax.set_xlim(-0.2, 10.2)
    ax.set_ylim(-0.7, len(rows) - 0.3)
    ax.axvline(0, color=GOLD, lw=2)
    ax.text(0.08, len(rows) - 0.42, "Today", color=GOLD, fontsize=10, fontweight="bold")
    yc = y[rows[0]]
    for t, label in ((1.3, "1.3"), (1.8, "1.8")):
        ax.plot([0, t], [yc, yc], color=MUTED, lw=6, alpha=0.35, solid_capstyle="butt")
        ax.plot(t, yc, "|", color=INK, ms=16, mew=2)
        ax.text(t, yc - 0.3, label, ha="center", va="center", color=INK, fontsize=8.5)
    ax.text(1.95, yc, "land-plant scenarios end (Graham et al. 2024)", va="center", color=INK, fontsize=9)
    ys = y[rows[1]]
    tams, tip, wd = (ep[k]["gyr_from_present"] for k in ("terminal_main_sequence", "rgb_tip", "white_dwarf_cooling_start"))
    ax.plot([0, tams], [ys, ys], color=TEAL, lw=8, alpha=0.35, solid_capstyle="butt")
    ax.plot([tams, wd], [ys, ys], color=TEAL, lw=8, solid_capstyle="butt")
    for t, label, dy in ((ep["luminosity_plus_10pct"]["gyr_from_present"], "10% brighter", 0.3),
                         (tams, "main sequence ends", 0.3), (tip, "red-giant tip", -0.36),
                         (wd, "white dwarf", 0.3)):
        ax.plot(t, ys, "o", color=TEAL, ms=6)
        ax.text(t, ys + dy, f"{label}\n{t:.2f} Gyr", ha="center", va="center", color=INK, fontsize=8.5)
    yg = y[rows[2]]
    for key, label, color in (("lmc_mw_merge_time_gyr", "LMC merges", MUTED),
                              ("first_pericentre_time_gyr", "first pericenter", TEAL),
                              ("merge_time_gyr_conditional", "merger flag (90.1% of draws)", INK)):
        q = gal[key]
        offset = {"LMC merges": 0.22, "first pericenter": 0.0, "merger flag (90.1% of draws)": -0.22}[label]
        ax.plot([q["q16"], q["q84"]], [yg + offset] * 2, color=color, lw=5, alpha=0.6, solid_capstyle="butt")
        ax.plot(q["q50"], yg + offset, "D", color=color, ms=6)
        ax.text(q["q84"] + 0.12, yg + offset, f"{label}: {q['q50']:.2f} Gyr", va="center", color=INK, fontsize=8.5)
    yd = y[rows[3]]
    dr4 = d4["galactic"]["dr4_m31_only_primary"]
    ax.plot([0, d4["galactic"]["horizon_gyr"]], [yd, yd], color=AMBER, lw=2, ls="--")
    ax.text(0.2, yd + 0.22, f"No merger flag in {dr4['n']:,} draws within {d4['galactic']['horizon_gyr']:.2f} Gyr; "
            f"median closest approach {dr4['minimum_separation_kpc']['q50']:.0f} kpc (measurement under review)",
            color=INK, fontsize=8.5)
    ax.set_xlabel("Billions of years from today (galactic times converted from model units)", color=INK)
    ax.set_title("Three clocks on one axis: independent approximations, not a coupled simulation",
                 loc="left", color=INK, fontsize=12)
    _style(ax)
    ax.grid(axis="x", color=RULE, lw=0.6)
    ax.set_axisbelow(True)
    fig.text(0.01, 0.01, "Bars: 16th-84th percentiles; markers: medians. Solar epochs: native MIST v2.5 track "
             "interpolated to the MIST2 solar calibration;\nmeteoritic present-Sun anchor. "
             "Prabhu's Deep Space Labs, our computation.", color=MUTED, fontsize=7.5)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    return fig


def attribution_figure(d3):
    fac = d3["factorial"]
    labels = ["M31 proper motion", "M33 proper motion", "M31 concentration"]
    values = [fac["shapley"][f]["pp"] for f in "ABC"]
    cis = [fac["shapley"][f]["ci"] for f in "ABC"]
    total = fac["total"]
    fig, ax = plt.subplots(figsize=(10, 4.2))
    ypos = [3, 2, 1]
    for yv, v, ci in zip(ypos, values, cis):
        ax.barh(yv, v, color=TEAL, height=0.5)
        ax.plot(ci, [yv, yv], color=INK, lw=1.4)
        ax.text(max(v, ci[1]) + 0.8, yv, f"{v:+.1f} pp", va="center", color=INK, fontsize=10)
    ax.barh(0, total["pp"], color=GOLD, height=0.5)
    ax.plot(total["ci"], [0, 0], color=INK, lw=1.4)
    ax.text(max(total["pp"], total["ci"][1]) + 0.8, 0, f"{total['pp']:+.1f} pp total", va="center",
            color=INK, fontsize=10)
    ax.set_xlim(right=max(total["ci"][1], max(ci[1] for ci in cis)) + 9)
    ax.set_yticks(ypos + [0], labels + ["Total, Sawala to Wu"], color=INK)
    ax.axvline(0, color=MUTED, lw=0.8)
    ax.set_xlabel("Change in merger-flag fraction, percentage points (model, 10,000 matched draws)", color=INK)
    ax.set_title("What separates the 52% and 90% forecasts: order-averaged attribution", loc="left", color=INK)
    _style(ax)
    fig.text(0.01, 0.01, "Shapley values sum exactly to the total; lines are 95% paired-bootstrap intervals "
             "(sampling only). Prabhu's Deep Space Labs, our computation.", color=MUTED, fontsize=7.5)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", required=True)
    parser.add_argument("--commit", default=None, help="results commit (default: HEAD)")
    args = parser.parse_args()
    commit = args.commit or subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], check=True,
                                           capture_output=True, text=True).stdout.strip()
    out = Path(args.out_dir)
    d3, d4 = stage3_data(commit), stage4_data(commit)
    (out / "andromeda_stage3_results.json").write_text(json.dumps(d3, indent=2), encoding="utf-8")
    (out / "andromeda_stage4_results.json").write_text(json.dumps(d4, indent=2), encoding="utf-8")
    (out / "andromeda_stage5_results.json").write_text(json.dumps(stage5_data(commit), indent=2), encoding="utf-8")
    for name, figure in (("andromeda_three_clocks", clocks_figure(d4)),
                         ("andromeda_stage3_attribution", attribution_figure(d3))):
        for suffix, dpi in (("", 150), ("_large", 240)):
            figure.savefig(out / f"{name}{suffix}.png", dpi=dpi, facecolor="white")
        plt.close(figure)
    print(f"Wrote Stage 3/4 figures and snapshots for {commit[:7]} to {out}")


if __name__ == "__main__":
    main()
