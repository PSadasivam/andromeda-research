# Stage 5: later-measurement M31-only update (results)

**Run date:** December 30, 2026. **Protocol:** [stage5-later-measurement-protocol.md](stage5-later-measurement-protocol.md),
[issue #13](https://github.com/PSadasivam/andromeda-research/issues/13), registered before any
prediction or run. Independent research, not specialist-reviewed. Neither input is yet peer
reviewed.

This is a **separately labeled later-measurement update**. The first DR4 update (December 20;
GC26 input; 0 of 10,000) remains the first update under the frozen rule and is unchanged.
These inputs were chosen after the [Stage 5 review](stage5-review.md) judged the GC26 M31 value
likely biased by foreground stars, a judgment made after seeing the first update's result.

## Step 1: the November 1 map's predictions (recorded before any run)

Both inputs' 2-sigma priors lie inside the preregistered scan support, so the frozen
importance-reweighting applies without extrapolation. Recorded in commit `962e957` before the runs; see
[predictions.json](../runs/later_measurement_map_predictions/predictions.json) and the
[issue #13 comment](https://github.com/PSadasivam/andromeda-research/issues/13#issuecomment-8215006103).

## Step 2: frozen-model results

Exact `pre-dr4-forecast-v1` checkout (`b39e80f`), pinned packages, 10,000 matched draws,
original dynamics and horizon (9.77792221 Gyr). Only the two M31 proper-motion priors change.
Every unchanged observable matches the frozen reference exactly; M31 draws match after
standardization. A smoke run preceded the full run; RuntimeWarnings were errors.

| | Reference (Nov 1) | First DR4 update (Dec 20, GC26) | **Primary: Wempe & Laporte** | Sensitivity: Wu et al. |
|---|---:|---:|---:|---:|
| M31 proper motion (microarcseconds/year) | (45.9 +/- 8.1, -20.5 +/- 6.6) | (19 +/- 4.7, -68 +/- 10.5) | **(32.5 +/- 2.6, -28.0 +/- 2.7)** | (36.6 +/- 2.2, -24.9 +/- 2.3) |
| Merger flags / 10,000 | 9,010 | 0 | **8,759** | 9,063 |
| Fraction (Wilson 95%) | 90.10% | 0.00% (0-0.04%) | **87.59% (86.93-88.22%)** | 90.63% (90.04-91.19%) |
| November 1 map prediction | (reference) | none: outside scan support | **88.01% +/- 0.88** | 92.07% +/- 0.87 |
| Run minus prediction | | | **-0.42 pp (within 2 combined SE)** | -1.44 pp (within 2 combined SE) |
| Change vs 90.1% | | -90.10 pp | **-2.51 pp** | +0.53 pp |
| Category under the frozen rule | | lower | **unchanged, not borderline** | unchanged, not borderline |
| Median merger time among mergers | 6.38 Gyr | none | 6.68 Gyr (5.56-7.82) | 5.82 Gyr (4.65-7.33) |
| Median first-pericenter distance | 26.2 kpc | 697 kpc (closest approach) | 36.0 kpc | 21.1 kpc |
| Paired with reference: gains / losses | | 0 / 9,010 | 542 / 793 | 652 / 599 |

Merger times are converted from code units (x 0.977792221). LMC-Milky Way median merger
time is 1.25 Gyr in both runs.

## What this means

1. **With the foreground-corrected DR4 measurements, the frozen model returns to about 90%.**
   Both later-measurement results fall in the frozen rule's "unchanged" band around 90.1%,
   and neither is borderline.
2. **The preregistered map worked.** The November 1 map predicted both results before they
   were run, within sampling error. For GC26 it could make no prediction, because that value
   lay outside everything the map had considered plausible.
3. **The December 20 result stands as the record of the first update,** now best read as a
   demonstration of how strongly the forecast depends on one input, and of what a biased input
   does to it, rather than as the current best estimate.
4. **Limits are unchanged.** Same model, same priors elsewhere, same limitations (Stage 3).
   Both inputs are unreviewed preprints. M33-only and joint updates are not included.
