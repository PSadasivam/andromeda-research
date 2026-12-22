# Stage 3: threshold-friction interaction study

**Research date:** December 20, 2026. **Status:** second bounded batch complete;
Stage 3 physical validation and Stage 4 synthesis remain open.

## Main finding

**The merger threshold and friction diagnostic interact strongly at 10 kpc.**
At the preregistered quarter step, replacing the signed Coulomb logarithm by
the nonnegative diagnostic changes the merger-flag fraction by **+16.9 percentage
points at 10 kpc**, versus **+3.7 pp at 20 kpc**. Their matched difference is
**+13.2 pp**, with a conservative per-contrast 95% sampling interval of
**+8.37 to +17.89 pp**. All six cells pass their own numerical screen.

This establishes non-additivity in this diagnostic experiment, not a new
astrophysical merger probability. The threshold changes both the event
definition and absorption dynamics. The nonnegative logarithm remains an
unvalidated diagnostic, not a preferred replacement.

The frozen **90.1%** forecast, its tag, and the live portal are unchanged.

## Protocol, execution, and validation

The [batch-2 protocol](https://github.com/PSadasivam/andromeda-research/issues/1#issuecomment-7882902978)
was recorded at **07:51:41 UTC**, before the new runs. Code was committed as
`6949e8193951722e6220a30d7bdf9f1807762cb1`. The full batch ran from
**07:53:41 to 08:07:30 UTC**; summed scenario runtime was **826.8 seconds**.

- Radii 10, 20, and 30 kpc crossed with signed and nonnegative Coulomb logs.
- All six cells at steps 0.001, 0.0005, and 0.00025: **18 runs of 1,000 draws**.
- Quarter-step results are primary, as specified before outcomes were inspected.
- Same Wu-2026 priors, first 1,000 upstream-seed draws, all four galaxies,
  independent components, two-sigma truncation, softening 20 kpc, proportional
  friction sharing, and horizon 10 code units = **9.77792221 Gyr**.
- Two local CPU workers; no cloud/GPU compute or dependency changes.
  An 18-cell smoke test preceded the full run; RuntimeWarnings were errors.
- **28 tests pass**, including unchanged upstream parity and paired-statistic tests.

Post-run verification checked all 18 saved summaries against their arrays and
metadata, every pair's merger count, the expected settings/sample counts, and
finite minimum separations. Every observable draw matches the frozen
10,000-draw ensemble's first 1,000 entries. The full-step 20-kpc signed baseline
also matches its merger times. Reconstructing the interaction analysis from
the saved arrays reproduces the entire stored analysis; separate checks confirm
gain/loss IDs, interaction categories, and nonzero-contrast IDs. Every numerical
gate has nonempty common-merger and common-pericenter sets.

The frozen tag still resolves to `b39e80f8eef0fb52e6f4c1bd91ed970045fb9ecb`;
the frozen configuration, sampling, forecast code, and original note have no changes.

## Event fractions

These are conditional screening fractions, not replacements for the 10,000-draw
reference. Wilson intervals below concern Monte Carlo sampling only.

| Radius | Log policy | Full step | Half step | Quarter step | Quarter-step Wilson 95% interval |
|---|---|---:|---:|---:|---:|
| 10 kpc | Signed | 74.5% | 74.1% | 74.1% | 71.30-76.72% |
| 10 kpc | Nonnegative diagnostic | 90.8% | 90.9% | 91.0% | 89.07-92.62% |
| 20 kpc | Signed | 91.5% | 91.5% | 91.5% | 89.61-93.07% |
| 20 kpc | Nonnegative diagnostic | 95.1% | 95.1% | 95.2% | 93.69-96.36% |
| 30 kpc | Signed | 96.6% | 96.6% | 96.5% | 95.17-97.47% |
| 30 kpc | Nonnegative diagnostic | 97.4% | 97.4% | 97.3% | 96.10-98.14% |

The small changes from the first screen reflect the registered use of the
quarter step for this batch, not selective replacement of earlier results.

## Paired numerical gates

Each row compares half step with quarter step. Required: fraction interval
wholly inside +/-1 pp; common-merger median/p95 absolute time difference at
most 0.05/0.2 Gyr; common-pericenter median/p95 absolute distance difference
at most 1/5 kpc. Empty common sets cannot pass.

| Cell | Fraction interval (pp) | Common mergers | Time median / p95 (Gyr) | Common pericenters | Distance median / p95 (kpc) | Gate |
|---|---:|---:|---:|---:|---:|---|
| 10 signed | -0.437 to +0.437 | 741 | 0.000978 / 0.010511 | 998 | 0.02826 / 0.14279 | Pass |
| 10 nonnegative | -0.436 to +0.636 | 909 | 0.000733 / 0.005867 | 998 | 0.02899 / 0.14354 | Pass |
| 20 signed | -0.437 to +0.437 | 915 | 0.000978 / 0.007089 | 998 | 0.01781 / 0.16377 | Pass |
| 20 nonnegative | -0.436 to +0.636 | 951 | 0.000733 / 0.004156 | 998 | 0.01777 / 0.16404 | Pass |
| 30 signed | -0.636 to +0.436 | 965 | 0.000733 / 0.003862 | 998 | 0.00000 / 0.15818 | Pass |
| 30 nonnegative | -0.636 to +0.436 | 973 | 0.000489 / 0.003178 | 998 | 0.00000 / 0.15818 | Pass |

No gate was loosened, no empty set passed, and no extra refinement run was
launched. No contrast is provisional because of a failed numerical gate;
all remain limited scientific diagnostics rather than physical validation.

## Paired effects and interactions

Changes are variant minus reference, using the same realizations.
Gain/loss intervals use two 97.5% exact Clopper-Pearson intervals with Bonferroni
coverage of at least 95% per difference. They are not simultaneous across
the full family of comparisons.

| Comparison at quarter step | Gains / losses | Change (pp) | Conservative 95% interval (pp) |
|---|---:|---:|---:|
| Nonnegative vs signed, 10 kpc | 169 / 0 | +16.9 | +13.88 to +19.73 |
| Nonnegative vs signed, 20 kpc | 37 / 0 | +3.7 | +2.05 to +5.27 |
| Nonnegative vs signed, 30 kpc | 8 / 0 | +0.8 | -0.13 to +1.69 |
| 10 vs 20 kpc, signed | 2 / 176 | -17.4 | -20.45 to -14.17 |
| 10 vs 20 kpc, nonnegative | 5 / 47 | -4.2 | -6.29 to -2.05 |
| 30 vs 20 kpc, signed | 50 / 0 | +5.0 | +3.14 to +6.77 |
| 30 vs 20 kpc, nonnegative | 21 / 0 | +2.1 | +0.78 to +3.36 |

For each outer radius r, the interaction is
`[p(nonnegative,r)-p(signed,r)] - [p(nonnegative,20)-p(signed,20)]`.
Its interval uses four 98.75% exact binomial intervals for the nonzero
per-realization contrast categories, not an independence assumption between cells.

| Outer radius vs 20 kpc | Counts for contrasts (-2, -1, 0, +1, +2) | Interaction (pp) | Conservative 95% interval (pp) |
|---|---|---:|---:|
| 10 kpc | (0, 12, 844, 144, 0) | +13.2 | +8.37 to +17.89 |
| 30 kpc | (0, 35, 959, 6, 0) | -2.9 | -6.08 to +0.33 |

The 10-kpc interaction interval lies above both zero and +5 pp. The 30-kpc
interval includes zero and changes beyond -5 pp: neither absence of interaction
nor a material negative interaction is established by that contrast.
Likewise, the +3.7, -4.2, and +5.0 pp individual effects have intervals crossing
their corresponding 5-pp magnitude boundary. A screening flag on a point
estimate is not proof that the underlying effect exceeds that threshold.

All changed realization IDs are zero-based and recorded in the
[machine-readable report](../runs/stage3_interaction_n1000/report.json).

### Continuous outcomes and denominators

For the friction comparisons at 10/20/30 kpc, common-merger counts are
741/915/965, with respectively 169/37/8 additional mergers in the diagnostic
and no losses. Median time shifts within the common-merger subsets are zero;
this does not mean the additional mergers have zero time shifts.

For radius changes, quarter-step signed median differences are:

| Radius comparison | Common mergers (reference-only / variant-only) | Merger time (Gyr) | First-pericenter time (Gyr) | First-pericenter distance (kpc) | All-sample minimum separation (kpc) |
|---|---|---:|---:|---:|---:|
| 10 vs 20, signed | 739 (176 / 2) | +0.018089 | +0.001467 | -0.10008 | -9.95442 |
| 10 vs 20, nonnegative | 905 (47 / 5) | +0.020778 | +0.001467 | -0.09717 | -9.98156 |
| 30 vs 20, signed | 915 (0 / 50) | -0.019556 | -0.013689 | +5.15132 | +9.98792 |
| 30 vs 20, nonnegative | 952 (0 / 21) | -0.020045 | -0.013689 | +5.16483 | +9.99070 |

All these pericenter comparisons have 998 common finite values, zero values
finite in only one run, and two undefined/censored in both. Minimum-separation
comparisons include all 1,000. The complete report also records absolute median
and p95 changes and every scenario's finite/censored marginal summaries.

**Measurement caveats:** when absorption occurs before a rebound, the first
pericenter uses the merger radius as an upper bound. Minimum separation excludes
the merger-detection step. Its roughly +/-10-kpc shift under a +/-10-kpc threshold
change is therefore not a direct physical closest-approach prediction.
Common-merger summaries condition on outcomes in both runs; non-mergers within
the horizon are censored, not infinite-time mergers.

## What this resolves, and what it does not

The first screen's 10-kpc sensitivity cannot be treated as an independent
additive correction to its friction sensitivity. The interaction survives
the registered timestep checks in these draws.

This experiment still cannot uniquely separate the operational merger
definition from satellite absorption and subsequent trajectories. That requires
a separately specified event/absorption or trajectory-level study. We have not
changed the model in response to the result, combined the diagnostic percentages
into a forecast, or assigned probability weights to the six settings.

Conservation tests, broader merger-bookkeeping validation, matched
M31-PM/M33-PM/concentration attribution, and final-paper reconciliation remain
open. Passing these six numerical screens does not finish Stage 3.

## DR4 audit and pending decision

The earliest located DR4 measurement's typeset PDF now agrees with the HTML
values and bootstrap-percentile error convention. The source/version, checksum,
proposed componentwise half-width-then-quadrature conversion, and two separately
labeled alternatives are in the
[dated uncertainty proposal](dr4-uncertainty-proposal.md).

**That proposal awaits approval and is explicitly retrospective.** No official
DR4 forecast or alternative-convention forecast was computed. The new M31
declination lies outside the existing forecast map's support; it must not be
extrapolated to supply a pre-stated numerical prediction.

## Stage 4 source audit

The [evidence ledger](evidence-ledger.csv) now has **14 records**.

### Solar-track candidate: useful progress, not accepted data

The [MIST2 paper](https://arxiv.org/html/2602.22012v1), section II.6 and Table 1,
reports a revised solar calibration with initial X/Y/Z =
0.7080/0.2735/0.0185, mixing length 2.03, log(L/Lsun) = 0.00000372, and
log(R/Rsun) = -0.0000533. These are **published model calibration results**,
not values measured from a locally validated grid file.

The [column documentation](https://mist.science/README_tables.pdf) defines
`star_age` in years and luminosity/radius logarithms in solar units; tracks
include pre-main-sequence evolution. A future clock needs a verified present-Sun
age anchor and the transformation `time_from_present = star_age - solar_age`.
Do not use raw stellar age as years from today or silently equate initial
metallicity with the present solar surface abundance.

Native-grid reuse terms remain unresolved. A concrete licensed alternative was
located: [MIST v2.5 tables for SEVN, Zenodo 20706522](https://doi.org/10.5281/zenodo.20706522),
published June 15, 2026, declaring **CC-BY-4.0**. Its nonrotating, alpha=0 archive
is 44,733,435 bytes, MD5 `aa238dc5b1e2dbf656ecc1b0612a9917`.
However, these are Trackcruncher-converted tables, not native EEP tracks.
The record explicitly says incomplete AGB envelopes were manually removed in
the `AGBnotpedantic` tables, and uses Zsun=0.016 rather than the calibrated
initial Z=0.0185. It is therefore not a drop-in solar-fate track.

No track archive was downloaded or redistributed. Native permission/file
metadata, exact solar age anchor, local current-Sun residuals, and any derivative
conversion effects still need resolution. MIST2 low/intermediate-mass tracks
stop post-AGB (section II.7); do not assume the legacy white-dwarf coverage.
The three-clock figure remains blocked on actual track acceptance, not on
the existence of a public download link.

### Climate-method audit

[Graham et al. (2024)](https://arxiv.org/html/2409.10714v1), sections II.4-II.5
and III, uses simplified C3/C4 productivity, a fixed Bond albedo of 0.29,
and luminosity interpolated from a Bahcall stellar-evolution calculation.
Representative CK92 and KT17 weathering parameterizations produce about
1.3 and 1.8 Gyr of remaining land-plant lifespan, respectively, with CO2
starvation versus overheating as different limiting mechanisms.

This supports named climate scenarios, not an Earth-survival deadline,
an all-life extinction date, or a consequence of the Andromeda encounter.
It is a methods audit, not an independent reproduction of that climate model.
The dedicated LMC clock and other solar/tidal/black-hole sources remain
separate literature lanes; their previous limitations still apply.

## Reproduction and next decision

From a clean checkout of the recorded code commit, with the pinned dependencies:

```powershell
python -W error::RuntimeWarning scripts\run_robustness.py --study interaction --smoke --workers 2
python -W error::RuntimeWarning scripts\run_robustness.py --study interaction --workers 2
python -m pytest -q
```

The runner refuses existing output directories; use a fresh checkout rather
than overwrite published results. Per-cell summaries and the report are
versioned under `runs/stage3_interaction_n1000`. Per-sample arrays are retained
locally and regenerated from the recorded commit, following repository policy.

Next: obtain a decision on the dated DR4 convention before any official update;
separately preregister the outstanding input-attribution experiment and any
event/absorption follow-up. Continue solar-track acceptance before building
the three-clock figure. **No PR, merge, portal edit, or deployment is included
in this research batch.**
