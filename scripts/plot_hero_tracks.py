"""Render an axis-free, dark homepage hero from Milky Way-Andromeda separation tracks.

Uses a committed fiducial ensemble (default: 2026 inputs, the same run as
andromeda_futures.png); each line is one simulated future. Decorative rendering of
real simulation output: no axes or labels, so the homepage caption carries the explanation.

Examples:
    python scripts/plot_hero_tracks.py --out ../deep_space_portal/Images/hero_andromeda_tracks.jpg
    python scripts/plot_hero_tracks.py --run sawala2025_fiducial_n10000 --color "#e0794f" \
        --highlight "#ffc9a8" --out ../deep_space_portal/Images/hero_andromeda_tracks_2025.jpg
"""

import argparse
import json
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--run", default="wu2026_fiducial_n10000", help="ensemble run directory under runs/")
    parser.add_argument("--color", default="#4ecdc4", help="main track colour")
    parser.add_argument("--highlight", default="#9fd8ff", help="highlight track colour")
    parser.add_argument("--n", type=int, default=600, help="tracks to draw")
    parser.add_argument("--width", type=float, default=24.0, help="figure width in inches")
    parser.add_argument("--height", type=float, default=9.0)
    parser.add_argument("--dpi", type=int, default=100)
    args = parser.parse_args()

    data = np.load(ROOT / "runs" / args.run / "ensemble.npz")
    summary = json.loads((ROOT / "runs" / args.run / "summary.json").read_text(encoding="utf-8"))["summary"]
    tracks = data["mw_m31_separation_track"][: args.n]
    t = np.linspace(0.0, float(summary["horizon_gyr"]), tracks.shape[1])

    fig = plt.figure(figsize=(args.width, args.height), dpi=args.dpi, facecolor="#060b18")
    ax = fig.add_axes([0, 0, 1, 1], facecolor="#060b18")
    for track in tracks:
        ax.plot(t, track, color=args.color, alpha=0.09, lw=0.9)
    for track in tracks[:60]:
        ax.plot(t, track, color=args.highlight, alpha=0.16, lw=0.6)
    # Leave the left of the frame empty so homepage text can sit over plain background.
    ax.set_xlim(-0.75 * t[-1], t[-1])
    ax.set_ylim(-40, 820)
    ax.axis("off")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out, facecolor=fig.get_facecolor(), dpi=args.dpi,
                pil_kwargs={"quality": 82, "optimize": True, "progressive": True})
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
