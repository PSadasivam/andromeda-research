# Stage 3 completion: validation, attribution, definitions, and the systematic floor

**Research date:** December 29-30, 2026. **Status:** Stage 3 complete as independent
research, not specialist-reviewed. Protocol registered before any batch-3 run:
[stage3-4-protocol.md](stage3-4-protocol.md),
[issue #7](https://github.com/PSadasivam/andromeda-research/issues/7) (code
`cf09f1e`; a smoke-only guard fix `4eaa63b` preceded every full run). Machine-readable
reports: `runs/stage3c_{validation,factorial,solar,definition,floor}/report.json`.

> **Correction, December 30, 2026 (Stage 5 review).** The version of this report archived
> in release v1.1.0 said our port does **not** reproduce Sawala et al. (2025), based on a
> misreading that their 54% came from 50,000 samples. It comes from 2,500-sample runs, and
> all four of their Figure 2 percentages reproduce at that size. The E6 entry and summary
> row below are corrected; the registered E6 run and its report are unchanged. See
> [stage5-review.md](stage5-review.md) and reproduction-log addendum 2.

The frozen `pre-dr4-forecast-v1` tag, its 90.1% reference, and the published DR4
experiment are unchanged. All new integrator options default to frozen behavior; a
200-draw default run is bit-identical to the frozen ensemble, and the upstream parity tests pass (42 tests in total). Every result below is a diagnostic of the frozen
semi-analytic model, not a replacement forecast.

## Summary

| Question | Answer | Status |
|---|---|---|
| Does the integrator do what it should? | Kepler orbit, second-order convergence, momentum and angular momentum, friction energy accounting: yes. Four-body gravity-only peak energy error exceeds the registered 1e-3 (p99 4.6e-3) | One registered tolerance **failed**; reported unchanged |
| Is merger bookkeeping sound? | The absorption step conserves mass and momentum; the inherited stale-force half-kick does not (median 2.0% momentum error) but changes no merger flag in 1,000 draws | Defect documented; immaterial to outcomes |
| What separates the 52% and 90% forecasts? | M31's proper motion: **+37.1 of +37.8 pp** | Answered |
| Does the LMC matter? | In the Wu configuration it raises the merger fraction by **9.5 pp**; M33 has no net effect | Answered |
| Does sampling the Sun's frame matter? | No: +0.01 pp (-0.47 to +0.49) | Null |
| Is the threshold sensitivity physics or definition? | **Definition.** Absorption radius changes outcomes by at most 0.3 pp | Answered |
| Does a systematic floor cap the gain from better astrometry? | Registered metric: **no** (saturates; null). Secondary metric: a DR4-sized floor leaves about 10 pp more outcomes unsettled, equally for both halos | Null on primary |
| Does our port reproduce Sawala (2025)? | **Yes.** All four Figure 2 percentages reproduce at their 2,500-draw size (four-body: 53.48% vs 54%); 50,000 draws give 52.40% ("just over 50%") | Corrected in the Stage 5 review (an earlier version of this row said "No") |

## E1. Physical validation

| Check (registered tolerance) | Result | Verdict |
|---|---|---|
| Kepler separation error (<= 0.1 kpc) | 0.0017 kpc | Pass |
| Kepler energy error (<= 1e-5) | 1.0e-6 | Pass |
| Kepler angular momentum (<= 1e-10) | 3.1e-15 | Pass |
| Energy-error ratio, step / half step (3-5) | 4.000 | Pass (second order) |
| Four-body gravity-only p99 peak energy error (<= 1e-3) | **4.6e-3** | **Fail** |
| Four-body error ratio (3-5); momentum and angular momentum (<= 1e-9) | 4.0; 1.5e-14; 2.8e-14 | Pass |
| Friction energy balance within 2 x gravity p99 + 1e-6 for >= 99% of draws | 100% (signed and nonnegative) | Pass |
| Absorption step: mass and momentum (<= 1e-9) | 0; 2.0e-16 | Pass |

**The failed tolerance.** With friction and mergers off, softened point masses pass
through one another; peak energy errors occur during those close passages, while the
end-of-run error is far smaller (p99 1.4e-4) and the error scales as the square of
the step. The frozen model absorbs galaxies at 20 kpc, so this configuration is
harsher than the forecast's own dynamics, but the registered tolerance was not met
and we do not reinterpret it.

**Stale forces after absorption (inherited from upstream).** After an absorption,
the next half-kick reuses forces computed with the pre-absorption masses, and the
absorbed galaxy's friction share is dropped. Over 200 draws the resulting momentum
error has median 2.0% and maximum 3.6% of the summed momentum magnitudes; refreshing
the forces restores conservation to 1e-14. On the first 1,000 Wu draws, refreshing
changes **no merger flag** (0 gains, 0 losses; interval -0.44 to +0.44 pp); merger
times move by a median 0.004 Gyr (p95 0.027 Gyr) and first-pericenter distances by
p95 0.67 kpc. A real bookkeeping defect, immaterial to these outcomes.

**Signed-logarithm energy injection** (descriptive; first 1,000 Wu draws). Friction
with a negative Coulomb logarithm *adds* energy. Before the MW-M31 flag it injects a
median 23% of the initial MW-M31 orbital energy (60% of draws exceed 10%), against
roughly 60 times more dissipation, summed over all galaxy pairs. Draws that do not
merge received about ten times more injection (median 1.98 versus 0.19 orbital
energies), consistent with the anti-friction branch helping some pairs avoid capture.

## E2. What separates the 2025 and 2026 forecasts

The Sawala (2025) and Wu (2026) priors differ in exactly three factors. All eight
combinations used the same 10,000 matched draws; both corners reproduce Stage 1
arrays exactly, and the Sawala corner passes the batch-1 timestep gate.

| M31 proper motion | M33 proper motion | M31 concentration | Merger fraction |
|---|---|---|---:|
| Sawala | Sawala | Sawala | 52.34% |
| Sawala | Sawala | Wu | 50.17% |
| Sawala | Wu | Sawala | 50.37% |
| Sawala | Wu | Wu | 51.14% |
| Wu | Sawala | Sawala | 87.74% |
| Wu | Sawala | Wu | 87.30% |
| Wu | Wu | Sawala | 86.90% |
| Wu | Wu | Wu | 90.10% |

**Order-averaged (Shapley) attribution of the +37.76 pp change** (95% paired-bootstrap
intervals, 2,000 resamples): M31 proper motion **+37.06** (36.19 to 37.90); M33 proper
motion +0.30 (-0.27 to +0.85); M31 concentration +0.40 (+0.09 to +0.72). They sum
exactly to the total. Factorial interactions are all below 2 pp (largest: M33 motion x
concentration, +1.65). **Andromeda's measured sideways motion is effectively the
whole story**, a quantitative confirmation of the sensitivity Wu et al. emphasize.
Hakkinen et al. (2026, abstract) find orbital models highly sensitive to halo
concentration in a broader cosmological comparison; within these two priors, the
concentration change contributes little.

**Satellites (Topic 2; Wu configuration, paired with the four-body run).**

| Galaxies | Merger fraction | Change (pp) | 95% paired interval | Gains / losses |
|---|---:|---:|---:|---:|
| MW + M31 | 80.61% | -9.49 | -10.68 to -8.30 | 368 / 1,317 |
| MW + M31 + M33 | 80.33% | -9.77 | -10.96 to -8.58 | 359 / 1,336 |
| MW + M31 + LMC | 90.08% | -0.02 | -1.02 to +0.98 | 514 / 516 |

The LMC raises the merger fraction by about 9.5 pp in this configuration; M33's net
effect is indistinguishable from zero. Hundreds of futures change in each direction,
so the LMC does not universally promote merging (as Sawala et al. and Wu et al. note).

## E3. The Sun's Galactocentric frame

Sampling R0, the solar velocity, and the solar height within their published
uncertainties (Drimmel & Poggio 2018; Bennett & Bovy 2019) changes the merger fraction
by **+0.01 pp** (111 gains, 110 losses; -0.47 to +0.49). Individual futures shift
(merger-time p95 0.41 Gyr; pericenter-distance p95 6.3 kpc) but the ensemble does not.
The R0-V_phi correlation is not modeled. **A null result.**

## E4. Event definition versus satellite absorption

All 12 diagonal runs (satellite absorption radius = event radius) reproduce the
batch-2 merger flags and times exactly, and all 18 event-radius numerical gates pass.

Event fractions at the quarter step (rows: satellite absorption radius; columns:
MW-M31 event radius):

| Absorption radius, log | 10 kpc | 20 kpc | 30 kpc |
|---|---:|---:|---:|
| 10 kpc, signed | 74.1% | 91.6% | 96.7% |
| 20 kpc, signed | 74.4% | 91.5% | 96.5% |
| 30 kpc, signed | 74.6% | 91.7% | 96.5% |
| 10 kpc, nonnegative | 91.0% | 95.4% | 97.7% |
| 20 kpc, nonnegative | 90.8% | 95.2% | 97.4% |
| 30 kpc, nonnegative | 90.8% | 95.0% | 97.3% |

- **Changing the absorption radius at a fixed event radius** moves outcomes by at most
  0.3 pp; every interval lies within -2.1 to +1.5 pp.
- **Changing the event radius on identical trajectories** moves them by -17.1 to
  -17.5 pp (10 versus 20 kpc, signed) and +4.8 to +5.1 pp (30 versus 20 kpc).
- **The batch-2 friction-threshold interaction (+13.2 pp)** decomposes into
  +12.7 to +13.1 pp from the event definition and +0.1 to +0.5 pp from absorption
  dynamics, depending on the path order.

**Interpretation.** The merger-threshold sensitivity found in batches 1 and 2 is
almost entirely about *what counts as a merger on the same trajectories*, not about
how satellite absorption changes those trajectories. With the signed logarithm, a
sizeable set of futures settle between 10 and 20 kpc rather than closer, where the
anti-friction branch operates; the nonnegative diagnostic lets them sink. A
"merger fraction" from this model is therefore a statement about crossing a chosen
radius, and should always be quoted with it.

Without MW-M31 absorption, softened centers can pass through each other, so the
untruncated "closest approach" (median 3.0 kpc signed, 0.05 kpc nonnegative) is a
numerical property of point masses, not a physical prediction.

## E5. Does a systematic floor cap the gain from better astrometry?

A new 100,000-draw scan with Sawala's M31 concentration used the same seeds as the
existing Wu scan (proper-motion draws verified identical). Forecasts were
importance-reweighted at 674 hypothetical central values inside the Wu 2-sigma
ellipse (minimum effective sample size 580). Random errors were scaled to 1, 0.5,
and 0.25 times Wu's; the floor adds the DR4 paper's systematic half-widths (1.5, 4.5)
microarcseconds/year in quadrature.

| Halo (M31 c) | Random scale | Unsettled 5-95%, no floor / floor | Unsettled 10-90%, no floor / floor |
|---|---:|---:|---:|
| 15 (Wu) | 1 | 1.000 / 1.000 | 0.987 / 1.000 |
| 15 (Wu) | 0.5 | 1.000 / 1.000 | 0.671 / 0.772 |
| 15 (Wu) | 0.25 | 0.967 / 1.000 | 0.579 / 0.682 |
| 10 (Sawala) | 1 | 1.000 / 1.000 | 1.000 / 1.000 |
| 10 (Sawala) | 0.5 | 1.000 / 1.000 | 0.991 / 1.000 |
| 10 (Sawala) | 0.25 | 1.000 / 1.000 | 0.904 / 1.000 |

**Registered primary metric (5-95% band): null.** The floor limitation is +3.3 pp
(Wu halo; 95% interval +0.4 to +6.4) and 0.0 pp (Sawala halo; 0.0 to +0.1); neither
reaches the registered 5 pp materiality with an interval excluding zero. The halo
dependence (-3.3 pp; -6.4 to -0.4) is below 5 pp: **not material**. The hypothesis is
**not supported** on the registered metric.

**Why: the primary metric saturates.** Within the plausible region, the model's
forecast almost never leaves the 5-95% band, even with four-fold better random
precision and no floor. Once M31's motion is known, the other sampled inputs
(masses, concentrations, M33, the LMC) still leave the outcome uncertain. That
saturation is itself informative: within this model, better M31 astrometry alone
cannot make the forecast near-certain in this region. We did not foresee it when
choosing the band, and we do not replace the registered metric after seeing it.

**Registered secondary metric (10-90% band).** At 0.25 times the random error, the
floor leaves **+10.4 pp** (Wu halo; +7.4 to +15.3) and **+9.6 pp** (Sawala halo;
+5.5 to +12.8) more of the plausible outcomes unsettled. The halo dependence
(-0.7 pp; -8.0 to +2.8) is not material. On this secondary measure, a DR4-sized
systematic floor does limit the gain from better random precision, about equally for
both halos. It is reported as a secondary result, not a confirmed hypothesis.

**Limitations.** M31-only; no shared M31-M33 or between-component systematic
covariance is modeled; the floor is the DR4 paper's quoted systematic, treated as
Gaussian; hypothetical central values are uniform over the Wu ellipse, not a
prediction of future measurements; the DR4 central value itself lies outside the scan
support and is not used.

## E6. Literature reconciliation

- **Sawala (2025) final paper (corrected):** the registered E6 check compared our 50,000-draw
  rerun (**52.40%**, 51.97-52.84%) with the published 54% on the premise that 54% was a
  50,000-sample value; that premise was wrong. The 54% is the Figure 2 percentage, computed
  from 2,500-sample runs (upstream notebook cell 55), and our 2,500-draw reruns of all four
  Figure 2 systems agree within two combined standard errors (53.48%, 43.68%, 63.36%,
  37.16% vs 54%, 44%, 63%, 37%). The 52.40% from 50,000 draws matches the text's "just over
  50%". The median merger time (7.55 code units) agrees with the published 7.6. See
  reproduction-log addenda 1 (retracted) and 2.
- **Wu (2026)** is published (ApJL 1001 L19) with unchanged values.
- **History (Topic 9):** the timing argument tracks the mass within the MW-M31
  separation (Sawala et al. 2023); constrained simulations give MW and M31 halo masses
  of 10^12.07 and 10^12.33 Msun and a nearly radial orbit (Wempe et al. 2024). Wempe &
  Laporte (arXiv:2612.35499v1) infer |v_tan| < 51 km/s (68%) from constrained
  reconstructions and a merger about 6-7 Gyr from now, and report foreground
  contamination of the DR4 M31 proper motion. These are abstract-level reviews; they
  are recorded for Stage 5, not used to reweight our ensembles.
- **Documentary claims:** verdicts in [stage4-consequences.md](stage4-consequences.md).
- **Novelty (targeted, not exhaustive):** no prior work was located on the
  signed-Coulomb-logarithm energy injection or on an exact three-factor decomposition
  of the Sawala-Wu difference; proper-motion sensitivity itself is established (Wu et
  al. 2026), and concentration sensitivity is reported by Hakkinen et al. (2026).
  "Not located" is not proof of novelty. No novel astrophysical claim is made.

## Why we could be wrong (Topic 9 ranking)

| Limitation | Tested effect on the merger fraction |
|---|---|
| Andromeda's proper motion | Dominant: +37 pp between published priors; DR4 input drives it to 0% |
| Merger event radius | -17 to +5 pp (definition, not dynamics) |
| Negative Coulomb logarithm | +3.7 pp at 20 kpc; +16.9 pp at 10 kpc |
| LMC inclusion | +9.5 pp |
| Softening | -0.7 to +1.8 pp (batch 1) |
| M31 concentration, M33 proper motion | +0.4 and +0.3 pp |
| Stale forces after absorption | 0 pp in 1,000 draws |
| Solar frame | +0.01 pp |
| Timestep | 0 pp (gates pass) |
| Rigid NFW halos, no tidal stripping, Chandrasekhar friction for near-equal masses, cosmological environment | **Untested here**; Hakkinen et al. (2026) report cosmological runs predict more mergers than orbital models |

Untested limitations are open, not assumed negligible.
