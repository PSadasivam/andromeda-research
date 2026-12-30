# Stage 5: later-measurement M31-only update (protocol)

**Registered:** December 30, 2026, before any prediction or simulation for these inputs.
**Authorized by:** the project owner, December 30, 2026 (Wempe & Laporte primary, Wu et al.
as a sensitivity, M31-only). Background: [stage5-review.md](stage5-review.md).

## What this is, and is not

The frozen rule (pre-DR4 forecast note) makes the **first** qualifying DR4 measurement the
first update, and requires later measurements to be **separately labeled** updates. The
December 20 result (GC26 input, 0 of 10,000) remains the first update and is not modified,
replaced, or averaged with anything here. This is a later-measurement update chosen after
the Stage 5 review judged the GC26 M31 value likely biased by foreground stars; that
judgment was made after seeing GC26's result, and this protocol says so.

## Inputs (microarcseconds/year, symmetric Gaussian, 2-sigma truncation)

| Label | M31 RA cos(dec) | M31 Dec | Source |
|---|---:|---:|---|
| Primary: Wempe & Laporte | 32.5 +/- 2.6 | -28.0 +/- 2.7 | arXiv:2612.35499v1, Appendix B.5, Table 2 row 5; errors include statistical, zero-point and color terms |
| Sensitivity: Wu et al. (DR4 supergiants) | 36.6 +/- 2.2 | -24.9 +/- 2.3 | arXiv:2612.10982v2, abstract |

The errors are already symmetric, so no conversion convention is needed. Everything else
is the frozen Wu (2026) configuration: M33 and all other priors unchanged, independent
components, 2-sigma truncation, the same seed order. M33-only and joint updates are not
part of this protocol.

## Step 1: the preregistered map's prediction (no simulation)

Before any run, apply the frozen `forecast.predict_point` to the preregistered November 1
scan (`runs/wu2026_m31pm_scan_n100000`, 100,000 draws), exactly as in Stage 2, for each
input's center and sigma. A prediction counts only if the 2-sigma prior lies inside the
scan box (RA 5.4 to 86.4, Dec -53.5 to 12.5); no extrapolation. Commit the predictions and
post them on the protocol issue **before** step 2.

## Step 2: frozen-model runs

Exact `pre-dr4-forecast-v1` checkout (`b39e80f`), pinned packages verified, model module
hashes recorded, 10,000 draws, step 0.001, softening 20 kpc, merger threshold 20 kpc,
proportional signed friction, horizon 10 code units (9.77792221 Gyr). Observable draws are
checked against the frozen reference (unchanged components identical; M31 components
identical after standardization). Smoke test first. Output: new directory
`runs/later_measurement_m31_only_n10000`; the runner refuses to overwrite.

## Reporting

- Each run's merger fraction, Wilson interval, merger-time and pericenter summaries, the
  original rule's category against the unchanged 90.1% reference (+/-5 pp, borderline at
  two combined standard errors), and paired gains/losses against the reference.
- Each run beside its map prediction, stating whether the prediction fell within two
  combined standard errors of the run (map effective sample size and run sampling error).
- Both later measurements beside the December 20 first update. No averaging, no weighting,
  no selection of a "preferred" headline by its result. Primary is Wempe & Laporte because
  it was designated primary here, before any number was computed.
- Neither reanalysis is peer reviewed; every public statement says so.
