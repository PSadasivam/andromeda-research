"""Generate public DR4 figures and their shared data snapshot from committed results."""

import argparse
import json
from pathlib import Path
import subprocess

import matplotlib
import numpy as np
import astropy.units as u

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Rectangle

ROOT = Path(__file__).resolve().parents[1]
RESULTS_COMMIT = "7c45b1d958f73c6dc42ebfae39825a6fe1a9a354"
LABELS = {
    "primary": "Primary update",
    "sensitivity_sidewise_average": "Sensitivity A",
    "sensitivity_larger_side": "Sensitivity B",
}
COLOURS = ("#2563eb", "#9d174d", "#b45309", "#087f73")


def committed_json(path):
    text = subprocess.run(
        ["git", "-C", str(ROOT), "show", f"{RESULTS_COMMIT}:{path}"],
        check=True, capture_output=True, text=True, encoding="utf-8").stdout
    return json.loads(text)


def pericentre_summary(entry):
    summary = entry["summary"]
    distance = summary["first_pericentre_distance_kpc"]
    time = summary["first_pericentre_time_code_units"]
    if (distance is None or time is None or not 0 < distance["n"] <= summary["n_samples"]
            or distance["n"] != time["n"]):
        raise ValueError("pericenter comparison requires nonempty, consistent finite-outcome summaries")
    return {
        "n_finite": distance["n"],
        "n_undefined_or_censored": summary["n_samples"] - distance["n"],
        "median_distance_kpc": distance["median"],
        "median_distance_ly": (distance["median"] * u.kpc).to_value(u.lyr),
        "median_time_gyr": time["median"] * entry["metadata"]["time_unit_gyr"],
    }


def publication_data():
    report = committed_json("runs/dr4_m31_only_n10000/report.json")
    reference = committed_json("runs/wu2026_fiducial_n10000/summary.json")
    if report["smoke_only"] or not report.get("completed_utc") or set(report["scenarios"]) != set(LABELS):
        raise ValueError("publication requires the complete three-convention scientific report")
    rows = []
    for key, label, entry in [
        ("reference", "Original reference", reference),
        *[(key, label, report["scenarios"][key]) for key, label in LABELS.items()],
    ]:
        summary = entry["summary"]
        pair = summary["pairs"]["MW-M31"]
        n, merged = summary["n_samples"], pair["merged"]
        if n != 10000 or pair["fraction"] != merged / n:
            raise ValueError(f"inconsistent publication count for {key}")
        rows.append({
            "key": key, "label": label, "n": n, "merged": merged,
            "percent": 100 * pair["fraction"],
            "interval_percent": [100 * v for v in pair["fraction_95ci"]],
            "m31_pm": {k: entry["metadata"]["parameters"]["M31"][k] for k in ("pmra", "pmdec")},
            "decision": entry.get("decision"),
            "pericentre": pericentre_summary(entry),  # us-english: ignore (data key read by the portal)
        })
    return {
        "results_commit": RESULTS_COMMIT, "model_commit": report["frozen_model_commit"],
        "runner_commit": report["runner_commit"], "source": report["source"],
        "protocol": report["protocol"], "approval_utc": report["approval_utc"],
        "completed_utc": report["completed_utc"], "horizon_gyr": reference["summary"]["horizon_gyr"],
        "interval_method": "Wilson 95% Monte Carlo sampling interval; not systematic or model uncertainty",
        "pericentre_distance_ratio": (
            rows[1]["pericentre"]["median_distance_kpc"] / rows[0]["pericentre"]["median_distance_kpc"]),  # us-english: ignore (data key)
        "rows": rows,
    }


def outcome_figure(data):
    fig, axes = plt.subplots(2, 1, figsize=(10, 7.6))
    for ax, rows, colours, limit, title in (
        (axes[0], data["rows"], COLOURS, 100, "Full comparison: 0-100%"),
        (axes[1], data["rows"][1:], COLOURS[1:], 2, "Update detail: 0-2% (reference omitted)"),
    ):
        for y, row, colour in zip(range(len(rows) - 1, -1, -1), rows, colours):
            p = row["percent"]
            lo, hi = row["interval_percent"]
            ax.errorbar(p, y, xerr=[[p - lo], [hi - p]], fmt="o", color=colour,
                        capsize=5, markersize=7, clip_on=False)
            ax.text(1.04, y, f"{p:.2f}%  ({row['merged']:,}/{row['n']:,})",
                    transform=ax.get_yaxis_transform(), va="center", fontsize=10, color=colour)
        ax.set_yticks(range(len(rows) - 1, -1, -1), [r["label"] for r in rows])
        ax.set_xlim(0, limit)
        ax.set_ylim(-0.65, len(rows) - 0.35)
        ax.set_xlabel("MW-M31 merger-flag fraction (%)")
        ax.set_title(title, loc="left", fontsize=12, pad=15)
        ax.grid(axis="x", alpha=0.2)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    fig.suptitle("One frozen model. Three M31-only DR4 experiments.", fontsize=15, y=0.98)
    fig.subplots_adjust(left=0.21, right=0.73, top=0.88, bottom=0.18, hspace=0.75)
    fig.text(0.05, 0.05,
             "10,000 matched draws per experiment; horizon 9.77792221 Gyr.\n"
             "Whiskers: Wilson 95% sampling intervals only. Zero events is not proof of zero probability.\n"
             "Our calculations, Dec 20, 2026; results 7c45b1d; frozen model pre-dr4-forecast-v1.",
             fontsize=9, color="#444", linespacing=1.6)
    return fig


def input_figure(data):
    fig, ax = plt.subplots(figsize=(9, 8))
    reference = data["rows"][0]["m31_pm"]
    ra, dec = reference["pmra"], reference["pmdec"]
    ax.add_patch(Rectangle((ra[0] - 5 * ra[1], dec[0] - 5 * dec[1]),
                           10 * ra[1], 10 * dec[1], facecolor="#eef2f6",
                           edgecolor="#64748b", linestyle=":", label="Original scan support (not a probability surface)"))
    for row, colour, style in zip(data["rows"], COLOURS, ("-", "-", "--", "-.")):
        (x, sx), (y, sy) = row["m31_pm"]["pmra"], row["m31_pm"]["pmdec"]
        ax.add_patch(Rectangle((x - 2 * sx, y - 2 * sy), 4 * sx, 4 * sy,
                               fill=False, edgecolor=colour, linewidth=2, linestyle=style,
                               label=f"{row['label']}: +/-2 sigma bounds", zorder=3))
    updated = data["rows"][1]["m31_pm"]
    new_ra, new_dec = updated["pmra"][0], updated["pmdec"][0]
    ax.scatter([ra[0], new_ra], [dec[0], new_dec], marker="x", color="#111", zorder=4)
    ax.annotate(f"Original center\n({ra[0]:g}, {dec[0]:g})", (ra[0], dec[0]), xytext=(12, 12),
                textcoords="offset points", fontsize=10)
    ax.annotate(f"All three updates\n({new_ra:g}, {new_dec:g})", (new_ra, new_dec), xytext=(42, -72),
                fontsize=10, arrowprops={"arrowstyle": "-", "color": "#555"})
    ax.set(xlim=(0, 90), ylim=(-110, 20),
           xlabel="M31 RA cosine-declination proper motion (microarcseconds/year)",
           ylabel="M31 declination proper motion (microarcseconds/year)")
    ax.grid(alpha=0.2)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), fontsize=9, frameon=False)
    ax.set_title("Changed inputs, not an extrapolated forecast", fontsize=14, pad=15)
    fig.subplots_adjust(left=0.13, right=0.97, top=0.91, bottom=0.34)
    fig.text(0.08, 0.025,
             "Rectangles are coordinatewise sampling bounds, not 2D confidence regions.\n"
             "The new center and parts of each prior lie outside the original scan support.\n"
             "No map extrapolation: all three outcomes come from direct frozen-model runs.\n"
             "Our visualization of committed inputs (7c45b1d), Dec 20, 2026.",
             fontsize=9, color="#444", linespacing=1.6)
    return fig


def pericentre_figure(data):
    fig, ax = plt.subplots(figsize=(10, 8), facecolor="#081522")
    fig.subplots_adjust(left=0.055, right=0.945, top=0.86, bottom=0.24)
    ax.set(xlim=(0, 820), ylim=(0, 500), facecolor="#081522")
    ax.axis("off")
    stars = np.random.default_rng(31)
    ax.scatter(stars.uniform(0, 820, 90), stars.uniform(0, 500, 90),
               s=stars.uniform(0.5, 4, 90), color="#ccd8e4", alpha=0.3, linewidths=0)
    ax.plot([0, 820], [250, 250], color="#334155", linewidth=1)
    reference, primary = (data["rows"][i]["pericentre"] for i in (0, 1))  # us-english: ignore (data key)
    for summary, y, label, precision in (
        (reference, 390, "Original frozen reference", 1),
        (primary, 145, "DR4 primary convention", 2),
    ):
        left, right = 60, 60 + summary["median_distance_kpc"]
        ax.text(0, y + 80, label, color="#d5e3f3", fontsize=17, weight="bold")
        for x, angle in ((left, 28), (right, -28)):
            for width in np.linspace(100, 12, 30):
                ax.add_patch(Ellipse((x, y), width, width * 0.42, angle=angle,
                                     facecolor="#9cc8e5", alpha=0.04, edgecolor="none"))
            ax.add_patch(Ellipse((x, y), 8, 5, angle=angle, facecolor="#fff4c9", edgecolor="none"))
        bar_y = y - 62
        bar, = ax.plot([left, right], [bar_y, bar_y], color="#c4d4e7", linewidth=1.8)
        bar.set_gid(f"distance-{precision}")
        ax.vlines([left, right], bar_y - 10, bar_y + 10, color="#c4d4e7", linewidth=1.8)
        if precision == 1:
            ax.text(right + 42, bar_y, f"{summary['median_distance_kpc']:.1f} kpc",
                    color="#f1f5f9", fontsize=18, va="center")
        else:
            ax.text((left + right) / 2, bar_y - 30, f"{summary['median_distance_kpc']:.2f} kpc",
                    color="#f1f5f9", fontsize=20, weight="bold", ha="center", va="top")
    fig.suptitle("Median first-pericenter distance", x=0.055, y=0.96, ha="left",
                 color="#f1f5f9", fontsize=20, weight="bold")
    fig.text(0.055, 0.905, "Original model inputs versus DR4 primary inputs",
             color="#aebfd0", fontsize=12)
    for x, label, value in (
        (0.055, "Original median", f"{round(reference['median_distance_ly'], -2):,.0f} light-years"),
        (0.53, "DR4 primary median", f"{primary['median_distance_ly'] / 1e6:.2f} million light-years"),
    ):
        fig.text(x, 0.17, label, color="#aebfd0", fontsize=12)
        fig.text(x, 0.125, value, color="#f1f5f9", fontsize=16, weight="bold")
    fig.text(0.055, 0.035,
             "Center-to-center separations use one common scale. Galaxy sizes and orientations are schematic,\n"
             "not to scale or simulated trajectories. Separate finite-subset medians, not a matched orbit pair.",
             color="#bac9d8", fontsize=10, linespacing=1.6)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out-dir", type=Path, required=True)
    args = parser.parse_args()
    data = publication_data()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for name, figure in (("andromeda_dr4_results", outcome_figure(data)),
                         ("andromeda_dr4_inputs", input_figure(data)),
                         ("andromeda_dr4_pericentre", pericentre_figure(data))):
        for suffix, dpi in (("", 150), ("_large", 240)):
            path = args.out_dir / f"{name}{suffix}.png"
            figure.savefig(path, dpi=dpi, facecolor=figure.get_facecolor())
            print(f"Wrote {path}")
        plt.close(figure)
    (args.out_dir / "andromeda_dr4_results.json").write_text(
        json.dumps(data, indent=2, allow_nan=False), encoding="utf-8")
    (args.out_dir / "andromeda_dr4_plot.py").write_bytes(Path(__file__).read_bytes())


if __name__ == "__main__":
    main()
