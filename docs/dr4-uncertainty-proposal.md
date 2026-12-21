# Proposed DR4 asymmetric-error clarification

**Dated:** 20 December 2026. **Status: approved retrospectively at 08:19:15 UTC.**
This is a retrospective clarification, written after the measurements were public.
It is not part of the original preregistration and does not change the
[frozen forecast note](pre-dr4-forecast.md).

The user approved the primary convention and both documented sensitivity
conventions for three separately labelled frozen-model M31-only experiments.
The [execution record](https://github.com/PSadasivam/andromeda-research/issues/1#issuecomment-7883270239)
was posted before execution. Solar-track validation and the three-clock figure
remain a separate research track. The proposal below is retained to document
what was approved; its conditional wording describes the pre-approval boundary.
The [execution report](dr4-m31-only-update.md) records all three completed
experiments without changing the original forecast note.

## Source and chronology

The earliest qualifying measurement located remains the Gaia Collaboration /
Jimenez-Arranz et al. paper, [arXiv:2612.04025v1](https://arxiv.org/abs/2612.04025v1),
dated 2 December 2026. The later Wu paper, arXiv:2612.10982v1, is dated 7 December.
This is a targeted chronology audit, not a claim of exhaustive coverage.

The 33-page typeset v1 PDF was checked against the HTML: Table 4 on PDF page 8
and section 4.3 on PDF page 12 agree. PDF SHA-256:
`326cdf96b303bc60d15fd86e3e1106d712676b379c03df78c3fb420e1b081839`.
Errors are bootstrap 15.9/84.1-percentile errors, not a supplied Gaussian likelihood.
The adopted full stellar sample has the following component values after converting
mas/year to microarcseconds/year by multiplying by 1,000:

| Galaxy/component | Centre | Statistical lower / upper | Systematic lower / upper |
|---|---:|---:|---:|
| M31 RA cosine-declination | 19 | 7 / 2 | 2 / 1 |
| M31 declination | -68 | 17 / 2 | 4 / 5 |
| M33 RA cosine-declination | 67 | 4 / 4 | 0 / 1 |
| M33 declination | 9 | 6 / 3 | 1 / 1 |

The paper discusses differences among the blue, red, and full samples and
selection/systematic sensitivity. Do not average those estimates, infer an
unreported covariance, or silently replace the adopted full sample with a
later, more precise result.

## Recommended convention for approval

Keep each reported central value, without moving it to the interval midpoint.
For each component, first turn each separately reported uncertainty into its
half-width, then apply the frozen quadrature instruction:

```text
sigma_stat = (stat_lower + stat_upper) / 2
sigma_sys  = (sys_lower + sys_upper) / 2
sigma      = sqrt(sigma_stat**2 + sigma_sys**2)
```

This is a transparent symmetric-width approximation, not a reconstruction of
the bootstrap posterior, proof of Gaussianity, or a uniquely mandated choice.
It preserves the width of each separate quoted interval before quadrature;
it does not preserve either asymmetric endpoint about the retained centre.

| Component | Proposed mean | Proposed sigma |
|---|---:|---:|
| M31 RA cosine-declination | 19 | 4.74341649 |
| M31 declination | -68 | 10.51189802 |
| M33 RA cosine-declination | 67 | 4.03112887 |
| M33 declination | 9 | 4.60977223 |

All values above are in microarcseconds/year. Values shown are rounded for
display; calculate from the quoted component errors rather than rounded sigmas.
M33 values are preparation for separately labelled experiments, not permission
to substitute M33 in the first M31-only update.

### Prespecified alternatives, not outcome-based choices

If approved for sensitivity comparisons, keep these separate from the main
clarification and report all of them rather than selecting a preferred merger result:

1. **Quadrature each side, then average:** calculate
   `q_lower = hypot(stat_lower, sys_lower)` and
   `q_upper = hypot(stat_upper, sys_upper)`, then use
   `(q_lower + q_upper) / 2`.
2. **Larger quadrature side:** use `max(q_lower, q_upper)` with the same centre.
   This is wider, but is not necessarily conservative for merger probability:
   the relationship between proper motion, uncertainty, and merger outcome is nonlinear.

| Component | Sidewise quadrature, then average | Larger quadrature side |
|---|---:|---:|
| M31 RA cosine-declination | 4.75808893 | 7.28010989 |
| M31 declination | 11.42470700 | 17.46424920 |
| M33 RA cosine-declination | 4.06155281 | 4.12310563 |
| M33 declination | 4.62252010 | 6.08276253 |

A split-normal distribution, recentered interval, empirical bootstrap sampler,
or covariance-aware sampler changes the frozen sampling model and belongs in
another explicitly labelled experiment, not this clarification.

## Execution boundary

Only after explicit approval and a recorded decision:

- Use the frozen tag `pre-dr4-forecast-v1`, 10,000 matched-seed draws, independent
  components, two-sigma truncation, original horizon, and original dynamics.
  Substitute M31 mean/sigma only for the first update.
- Keep M33-only, joint, alternate-convention, later-paper, and model-variant
  runs separate. Record the convention and full source version in every output.
- Apply the original 90.1% reference, +/-5 pp categories, and borderline rule;
  do not redefine them in response to the DR4 result.
- Do not extrapolate the existing importance-weighted map. Its declination
  support is -53.5 to +12.5 microarcseconds/year, whereas the new central value
  is -68 and the proposed truncated prior extends outside that support.
  The preregistered map therefore supplies no valid quantitative prediction
  for this input. Report that limitation alongside a fresh frozen-model run.

The approval must identify the chosen convention and acknowledge its
after-measurement status. Until then, the public 90.1% reference remains unchanged.
