# Stage 3: first paired robustness screen

**Research date:** December 20, 2026. **Status:** bounded screening complete, not Stage 3 certification.

Protocol: [andromeda-research issue #1](https://github.com/PSadasivam/andromeda-research/issues/1),
created at 07:21:31 UTC before simulation results. Code was committed as
`d5ad824aebf9a2eb9912ded382565aa129484c18` before the smoke test and full screen.
The full screen ran from 07:25:10 to 07:28:57 UTC.

The original `pre-dr4-forecast-v1` tag still resolves to
`b39e80f8eef0fb52e6f4c1bd91ed970045fb9ecb`. Neither that forecast nor the live portal has changed.

## What was run

Eight scenarios, each using the same first 1,000 Wu-2026 fiducial draws, all four galaxies,
the original per-observable seed order, independent component sampling, and two-sigma
truncation. Every paired comparison asserts identical observable arrays. The horizon is
10 code units = **9.77792221 Gyr**, not exactly 10 Gyr.

Only one setting changes in each scenario. The default retains the upstream signed
`ln(r/epsilon)` Coulomb logarithm. The nonnegative variant uses `max(0, ln(r/epsilon))`
as a diagnostic, **not as a validated physical correction**.

Two local CPU workers were used; the sum of scenario wall times was 226.3 seconds.
No GPU, cloud compute, or dependency changes were used. RuntimeWarnings were promoted
to errors. All 24 research tests passed, including the original upstream-parity tests.
Post-run checks verified every saved scenario's sample count and merger count against
its arrays. The screening baseline's observable draws and merger times also match the
first 1,000 entries of the original frozen 10,000-sample ensemble.

## Results

These are **screening-sample event fractions**, not replacement forecasts. The
1,000-draw reference is 91.5%; the frozen 10,000-draw reference remains 90.1%.
The larger reference lies inside the screening baseline's Wilson interval.

| Scenario | MW-M31 merger flag fraction | Wilson 95% sampling interval | Paired change vs baseline (pp) | Conservative 95% paired interval (pp) |
|---|---:|---:|---:|---:|
| Baseline: step 0.001, softening 20 kpc, threshold 20 kpc | 91.5% | 89.61-93.07% | -- | -- |
| Half step: 0.0005 | 91.5% | 89.61-93.07% | 0.0 | -0.44 to +0.44 |
| Quarter step: 0.00025 | 91.5% | 89.61-93.07% | 0.0 | -0.44 to +0.44 |
| Merger threshold 10 kpc | 74.5% | 71.71-77.10% | -17.0 | -20.10 to -13.72 |
| Merger threshold 30 kpc | 96.6% | 95.29-97.56% | +5.1 | +3.22 to +6.88 |
| Softening 10 kpc | 93.3% | 91.58-94.69% | +1.8 | -0.31 to +3.88 |
| Softening 30 kpc | 90.8% | 88.85-92.44% | -0.7 | -2.86 to +1.47 |
| Nonnegative Coulomb logarithm | 95.1% | 93.58-96.27% | +3.6 | +1.97 to +5.15 |

The paired intervals use 97.5% exact Clopper-Pearson intervals for each of the gain
and loss probabilities, then subtract their opposite endpoints. Bonferroni gives at
least 95% coverage for each paired difference under the sampling assumptions.
These are conservative **per-comparison**, not simultaneous eight-scenario intervals.
Zero observed discordance does not imply zero uncertainty.

Gain/loss counts versus baseline are respectively 3/173 (threshold 10), 51/0
(threshold 30), 30/12 (softening 10), 18/25 (softening 30), and 36/0 (nonnegative log).
Both refined timesteps have zero gains or losses.

### Numerical gate

The preregistered **half-step versus quarter-step** screen passed:

| Check | Observed | Required |
|---|---:|---:|
| Paired fraction interval | -0.437 to +0.437 pp | wholly inside +/-1 pp |
| Common-merger median absolute time difference, n=915 | 0.000978 Gyr | <=0.05 Gyr |
| Common-merger 95th-percentile absolute time difference | 0.007089 Gyr | <=0.2 Gyr |
| Common-finite pericenter median absolute distance difference, n=998 | 0.01781 kpc | <=1 kpc |
| Common-finite pericenter 95th-percentile absolute distance difference | 0.16377 kpc | <=5 kpc |

This is a convergence screen for the baseline configuration and these draws.
It does **not** establish convergence of every model variant, conservation in the
gravity-only limit, or astrophysical validity of the friction approximation.

### Interpretation

1. **The numerical event definition matters strongly.** Reducing the merger radius
   to 10 kpc lowers the fraction by 17 percentage points. Changing the radius changes
   what counts as a merger and also when all galaxy pairs are absorbed and their
   masses/centres are reassigned. It is not a controlled measurement of physical
   coalescence probability with an otherwise identical outcome definition.
2. **The signed-log behavior has a measurable effect in this screen.** Removing
   its negative branch produces 36 additional merger flags. The +3.6 pp point change
   is below the 5 pp screening flag, but its interval extends beyond +5 pp; do not
   describe the effect as negligible or ruled out as material.
3. **The threshold-30 point change crosses the 5 pp screening flag, but its interval
   straddles that boundary.** This distinction must survive any public summary.
4. **Softening results are not proof of insensitivity.** Their paired intervals
   include zero; more precise or interaction experiments may change the interpretation.
5. **Do not combine these settings into an averaged forecast.** They are diagnostic
   choices without defensible probability weights.

The next informative experiment is a separately preregistered threshold-by-friction
comparison, with timestep checks for those variants, followed by the planned
M31-motion/M33-motion/concentration factorial attribution. Neither was included in
this eight-scenario batch.

## DR4 literature audit: an actual trigger candidate, and a protocol gap

The targeted arXiv search for `"Gaia DR4" AND (M31 OR Andromeda OR M33)` and the
[ESA DR4 papers list](https://www.cosmos.esa.int/web/gaia/dr4-papers) located:

1. **December 2:** [Gaia Collaboration / Jimenez-Arranz et al., arXiv:2612.04025v1](https://arxiv.org/html/2612.04025v1).
   Table 4 and section 4.3 report the adopted full-sample systemic motions with
   statistical and systematic uncertainties. The earliest qualifying paper located
   is therefore earlier than the Wu paper below; this is a targeted audit, not a
   claim of exhaustive publication coverage.
2. **December 7:** [Wu et al., arXiv:2612.10982v1](https://arxiv.org/abs/2612.10982v1),
   revised on December 8. It reports sharper supergiant-based motions and a 94.3%
   merger result with its updated inputs. That published percentage is not our
   frozen M31-only experiment and must not be substituted for it.

In microarcseconds/year, the earlier paper's full-sample M31 values are:

| Component | Central value | Statistical lower/upper error | Systematic lower/upper error |
|---|---:|---:|---:|
| RA cosine-declination | 19 | 7 / 2 | 2 / 1 |
| Declination | -68 | 17 / 2 | 4 / 5 |

The table uses mas/year; conversion by 1,000 agrees with the values in section 4.3.
M33 is also measured: (67, 9), with statistical lower/upper errors (4/4, 6/3)
and systematic lower/upper errors (0/1, 1/1). The paper adopts the full stellar
sample while documenting blue/red-selection differences and cautioning against
interpreting the formal precision without those systematics.

**Official forecast update remains pending.** The frozen rule accepts one Gaussian
mean/sigma per component and combines statistical/systematic errors in quadrature.
It does not specify how asymmetric bootstrap percentile intervals become that sigma.
Taking the larger side, averaging the sides, or changing to a split distribution
are different choices. None is silently authorized by the frozen rule.

Before running the first update: verify the typeset source and chronology, record
an explicit dated clarification of the asymmetric-error convention without editing
the original note, and disclose that this clarification was made after the
measurements became available. Report alternative supported conversions separately.
Keep M31-only, M33-only, joint, later-measurement, and model-variant runs distinct.
No covariance has been invented and no DR4-driven forecast has been computed here.

## Stage 4 evidence preparation

The [evidence ledger](evidence-ledger.csv) contains 12 source/claim records with
versions, source locations, evidence class, limitations, and intended use.
This is a beginning, not the complete roadmap ledger.

- **Galactic clock:** Cautun et al. (2019), abstract, reports a dedicated LMC-MW
  merger calculation of 2.4 (+1.2/-0.8) Gyr. Keep it separate from this four-body
  model's absorption-time statistic.
- **Solar clock:** Schroder and Smith (2008), abstract, gives a model-specific
  RGB-tip epoch 7.59 Gyr from its present and includes tides/drag in predicting
  Earth engulfment. That is neither a habitability deadline nor a galactic effect.
- **Climate clock:** Graham et al. (2024), abstract, describes weathering-dependent
  land-plant survival extending to about 1.6-1.86 Gyr in some scenarios. It does
  not justify a single end date for all life, human habitability, or Earth survival.
- **Planetary dynamics:** Veras (2016) is a candidate review for the bounded
  mass-loss calculation; extract its assumptions before applying it.
- **Black holes:** Schiavi et al. (2021) provides a conditional model example;
  Krause et al. (2025) supplies a more recent review candidate on environment-dependent
  hardening. Abstract-level checks are not a completed quantitative review.
- **Stellar tracks:** MIST provides machine-readable grids and citation guidance.
  A solar-calibrated track, its physics/version, and data redistribution terms
  still need selection and verification. No track or third-party figure was copied.

The three-clock figure, modern gas/star-formation synthesis, stellar-collision
calculation, full documentary-claim review, final-paper reconciliation, and specialist
review remain outstanding. **M3, M4, and M5 are not complete.**

## Reproduction and saved evidence

See [README](../README.md) for the smoke/full commands. Run from the recorded code
commit using its research environment; do not modify the frozen tag.

- [Full report](../runs/stage3_screen_n1000/report.json): settings, environment,
  code identity, all-sample minimum separations, finite-pericenter denominators,
  merger-conditional times, paired summaries, and the numerical gate.
- Each scenario directory contains its summary and locally regenerated
  `ensemble.npz`. Arrays are ignored by git, as for the earlier ensembles.
- Failed or absent encounters are not assigned infinite merger times. First
  pericenters without a rebound before merger use the threshold as an upper bound;
  minimum separations exclude the actual absorption step. These definitions limit
  physical interpretation even when the numerical screen passes.
