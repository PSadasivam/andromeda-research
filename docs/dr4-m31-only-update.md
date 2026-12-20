# First DR4 M31-only frozen-model update

**Research date:** 20 December 2026. **Status:** all three authorized experiments
completed and validated; no portal deployment.

**The primary experiment produced 0 merger flags in 10,000 realizations within
9.77792221 Gyr**, versus the original **9,010/10,000 (90.1%)** reference.
The approved larger-side uncertainty sensitivity produced **122/10,000 (1.22%)**;
the sidewise-average sensitivity also produced **0/10,000**.
All three are **lower**, **not borderline**, under the original decision rule.

**Zero sampled events does not establish zero astrophysical probability.**
These outcomes are conditional on the frozen model, the selected measurement,
the explicitly retrospective symmetric-error convention, independent component
sampling, and two-sigma truncation. They do not establish that the galaxies
will never merge, validate the measurement's systematic-error budget, or resolve
the physical-model limitations found in Stage 3.

## Authorization and unchanged reference

The user explicitly approved the
[dated retrospective convention](dr4-uncertainty-proposal.md) at
**08:19:15 UTC on 20 December 2026**, authorizing the primary M31-only experiment
and both documented uncertainty sensitivities. The
[execution protocol](https://github.com/PSadasivam/andromeda-research/issues/1#issuecomment-7883270239)
was recorded before the new runs. All three outcomes are reported; no convention
was selected after seeing its result.

This is **not** a claim that the asymmetric-error mapping was preregistered
before Gaia DR4. The original
[pre-DR4 note](pre-dr4-forecast.md), 90.1% reference, materiality thresholds,
borderline rule, and tag `pre-dr4-forecast-v1` remain unchanged.

The primary row below is the authorized first measurement update. The other
two rows are separately labelled sensitivity experiments, not competing
replacement headlines or a probability-weighted ensemble.

## Source and inputs

Source: the earliest qualifying paper located in the chronology audit,
[Gaia Collaboration / Jimenez-Arranz et al., arXiv:2612.04025v1](https://arxiv.org/abs/2612.04025v1),
dated 2 December 2026. Its adopted full-sample M31 means are
**(19, -68) microarcseconds/year**, in RA cosine-declination and declination.
The typeset Table 4 and section 4.3 were verified against the HTML; the
[convention document](dr4-uncertainty-proposal.md) records the PDF checksum.

Quoted statistical lower/upper errors are **7/2** and **17/2**;
systematic lower/upper errors are **2/1** and **4/5**.
They are asymmetric bootstrap-percentile uncertainties, not a supplied
Gaussian likelihood. The full-sample selection and systematic caveats remain.

| Experiment | Conversion to symmetric sigma | M31 RA sigma | M31 Dec sigma |
|---|---|---:|---:|
| **Primary** | Average each statistical/systematic pair, then quadrature | 4.74341649 | 10.51189802 |
| Sensitivity A: sidewise average | Quadrature each side, then average | 4.75808893 | 11.42470700 |
| Sensitivity B: larger side | Larger of the two quadrature sides | 7.28010989 | 17.46424920 |

Units are microarcseconds/year. Means remain (19, -68) in every run.
The runner calculates sigmas directly from the quoted errors, without rounding
to the displayed values. No recentering, covariance, split-normal distribution,
alternate stellar sample, or later measurement was substituted.

## Exact frozen-model execution

The model was imported from an isolated, clean, detached checkout of
**`b39e80f8eef0fb52e6f4c1bd91ed970045fb9ecb`** (`pre-dr4-forecast-v1`),
not the research branch's Stage 3 integrator.
The execution wrapper and its tests were committed before the scientific runs
as **`5acf77a`**.

Each experiment preserves:

- 10,000 original seed-matched realizations, with MW, M31, LMC, and M33.
- All input priors except the two M31 proper-motion means and sigmas.
- Independent component draws and +/-2 sigma truncation.
- The original Astropy v4.0 Galactocentric frame.
- Horizon 10 code units = **9.77792221 Gyr**, step 0.001 code units.
- Softening 20 kpc, merger radius 20 kpc, proportional friction sharing,
  and the original signed Coulomb logarithm.
- The pinned numerical dependencies and Python version used by the reference.

Two local CPU workers were used rather than the original run's 14; this is an
execution-resource change, not a model or sampling change. No cloud/GPU compute
or dependency installation was used. All RuntimeWarnings were promoted to errors.

Full execution, including the baseline check, ran from **08:22:00 to 08:28:15 UTC**.
The primary and sensitivity runs took **108.3, 117.2, and 129.0 seconds**,
respectively; the 1,000-realization baseline check took 19.0 seconds.

### Validation

- **16 focused forecast tests passed**, covering convention arithmetic, frozen
  categories and borderline calculation, and rejection of an unintended M33 change.
- All three 16-realization, short-horizon smoke runs completed before full execution.
- Runtime checks verified frozen module paths, module SHA-256 hashes, tag/commit,
  clean checkout, pinned packages, and upstream submodule identity.
- The first 1,000 original baseline realizations reproduced **exact observable
  draws and MW-M31 merger times** using the frozen model and two workers.
- In each full update, all 18 unchanged observable arrays exactly match the original
  10,000-draw reference. Standardized M31 proper-motion draws match to absolute
  tolerance 1e-14; all remain within two sigma.
- Post-run checks verified every saved scenario's parameters, settings, sample
  counts, pairwise merger counts, metadata, classification, borderline status,
  and matched gains/losses against its arrays. No infinite outputs were found.
- The zero-event results were cross-checked against recorded separations:
  the minimum over all realizations was 223.10 kpc in the primary and 23.67 kpc
  in sensitivity A. Neither recorded an MW-M31 merger event.

The [machine-readable report](../runs/dr4_m31_only_n10000/report.json) stores
settings, source, retrospective approval, code identities, model hashes,
dependency versions, summaries, decisions, and paired counts.
Per-sample arrays remain saved locally and are regenerable from the recorded
code, in accordance with repository policy.

## Results under the original decision rule

All intervals below are **Wilson 95% Monte Carlo sampling intervals**, conditional
on the stated priors and model. They are not observational/systematic uncertainty
intervals or physical-model uncertainty bounds.

| Experiment | Merger flags / realizations | Fraction | Wilson 95% interval | Change from 90.1% | Category | Borderline |
|---|---:|---:|---:|---:|---|---|
| Original frozen reference | 9,010 / 10,000 | 90.10% | 89.499-90.670% | -- | Reference | -- |
| **Primary M31-only update** | **0 / 10,000** | **0.00%** | **0-0.0384%** | **-90.10 pp** | **Lower** | **No** |
| Sensitivity A: sidewise average | 0 / 10,000 | 0.00% | 0-0.0384% | -90.10 pp | Lower | No |
| Sensitivity B: larger side | 122 / 10,000 | 1.22% | 1.023-1.455% | -88.88 pp | Lower | No |

The original categories are unchanged: lower at or below 85.1%, raise at or
above 95.1%, unchanged between those boundaries. All three also trigger the
original below-50% flag.

For the original borderline rule, use
`SE_combined = sqrt(p*(1-p)/10000 + 0.901*0.099/10000)`,
and compare distance to either materiality boundary with `2*SE_combined`.
The corresponding two-SE widths are approximately **0.5973 pp** for the first
two updates and **0.6364 pp** for sensitivity B, far from either boundary.
This preserves the quadrature-combined sampling-SE convention; it does not
silently replace the rule with a matched-pair SE.
At zero events, the plug-in SE of that run is zero, but its Wilson upper bound
is not zero; the observed fraction must not be presented as certainty.

### Matched outcomes against the reference

| Experiment | Newly flagged mergers | Lost merger flags | Merger in both | Merger in neither |
|---|---:|---:|---:|---:|
| Primary | 0 | 9,010 | 0 | 990 |
| Sensitivity A | 0 | 9,010 | 0 | 990 |
| Sensitivity B | 9 | 8,897 | 113 | 981 |

Relative to the primary, sensitivity B has 122 gains and no losses, a
**+1.22 pp** change. Thus the convention changes the low-probability tail even
though it does not change the materiality category. A larger sigma is not a
universally conservative choice for this nonlinear outcome.

### Encounter and merger times

The primary and sensitivity A have **no merger-conditional time estimate**:
their merger sets are empty, not zero-time or infinite-time mergers.
Sensitivity B's 122 mergers have median time **8.291 Gyr** and 16th/84th-percentile
range **7.114-9.448 Gyr**, conditional on merger within the horizon.

| Experiment | Finite first pericentres / 10,000 | First-pericentre time median (16th-84th), Gyr | First-pericentre distance median (16th-84th), kpc |
|---|---:|---:|---:|
| Primary | 9,996 | 1.624 (1.006-2.939) | 696.76 (642.69-723.66) |
| Sensitivity A | 9,994 | 1.620 (0.987-3.079) | 696.90 (637.55-724.28) |
| Sensitivity B | 9,977 | 1.591 (0.812-4.280) | 697.86 (586.22-728.40) |

The remaining 4/6/23 pericentre entries are undefined/censored. Finite first
pericentre does not mean a close galactic encounter or merger. As in the frozen
model, absorption before rebound uses the merger radius as a pericentre upper
bound, and recorded minimum separations exclude the merger-detection step.
No merger within the finite horizon is not a claim about all future time.

## Comparison with the pre-stated forecast

**There is no valid numerical importance-map prediction for these inputs.**
The frozen scan covers M31 declination -53.5 to +12.5 microarcseconds/year;
the new centre is -68, and the truncated priors extend beyond the scan support.
No extrapolation, partial-support reweighting, or new scan was performed.

This is a direct rerun of the frozen dynamical model, not confirmation of a
quantitative prediction outside the pre-stated map. The original note's
support limitation is explicitly carried forward rather than filled with a
post-measurement prediction.

## Interpretation and next steps

Within this frozen experiment, changing **M31 motion alone** strongly lowers
the merger-flag fraction. It does not establish which published measurement
or physical model best represents the actual Local Group. In particular:

- The paper's full-sample/systematic cautions survive our conversion to Gaussian
  sigmas. Symmetrization is an approximation to asymmetric percentile errors.
- Two-sigma truncation, independent components, unchanged M33 inputs, and fixed
  solar/frame parameters are deliberate frozen choices, not new endorsements.
- The nonnegative-friction and threshold experiments are not folded into these
  rows. Their physical-model caveats cannot be removed by a small sampling interval.
- The later Wu DR4 measurement and its published merger fraction are not this
  first M31-only experiment; no later-paper result has replaced it.

The appropriate next step is scientific review of this source-to-input-to-output
record before deciding on a portal presentation. Any later measurement,
M33-only/joint input, covariance, or physical-model investigation stays separately
labelled and requires its own scope. Solar-track acceptance and the three-clock
figure remain on their separate research track.

## Reproduction

Use a clean research checkout containing the runner, a detached frozen checkout
at `pre-dr4-forecast-v1` with its upstream submodule initialized, and the pinned
dependencies. The commands in the [README](../README.md) run smoke and full
experiments with `--frozen-root`. The full output directory must not already exist;
the runner refuses to overwrite it. No original run needs to be deleted.

**No original forecast file, portal page, PR, merge, or deployment was changed
as part of this execution.**
