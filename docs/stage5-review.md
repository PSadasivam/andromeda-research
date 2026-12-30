# Stage 5 review: the DR4 input and the Sawala reproduction

**Review date:** December 30, 2026. **Status:** review complete; one follow-up experiment
proposed and **not run** (it needs an approved protocol first). Independent research, not
specialist-reviewed. Nothing here changes the frozen `pre-dr4-forecast-v1` forecast, its
90.1% reference, or the published December 20 DR4 M31-only results.

## A. The Sawala reproduction: no gap (a correction of our own correction)

On December 30 we appended an addendum saying our port does not reproduce Sawala et al.
(2025): 52.40% from 50,000 draws against a published 54% "from 50,000 samples". **That
addendum was wrong.** The Methods text does say the fiducial model used 50,000 samples, but
the 54% is the **Figure 2** percentage, and the public notebook (cell 55) computes Figure 2
from the 2,500-sample summaries (`N_stats = 2500`); the 50,000-sample run serves Figure 3.
Our Stage 1 comparison against the first 2,500 draws was correct all along.

A committed check ([script](../scripts/check_sawala_figure2.py),
[report](../runs/stage5_sawala_figure2/report.json)) reran all four Figure 2 systems at
2,500 draws:

| System | Ours (2,500 draws) | Wilson 95% | Published | Within 2 combined SE |
|---|---:|---:|---:|---|
| MW-M31 | 43.68% | 41.75-45.63% | 44% | Yes |
| MW-M31-M33 | 63.36% | 61.45-65.23% | 63% | Yes |
| MW-M31-LMC | 37.16% | 35.29-39.07% | 37% | Yes |
| MW-M31-M33-LMC | 53.48% | 51.52-55.43% | 54% | Yes |

Twenty disjoint 2,500-draw blocks of our 50,000-draw run range from 50.44% to 53.76%
(standard deviation 1.02 pp); the full 52.40% matches the text's "just over 50%".

**How the error happened.** The literature audit read "50,000 fiducial samples" in the
Methods and attached it to the 54% figure; we did not check the figure's provenance in the
code before publishing the addendum. The fix to the process is the one this review used:
trace a published number to the code that produced it before calling a reproduction a miss.
The retraction is recorded as reproduction-log addendum 2, ledger record
`SAWALA-FINAL-CORRECTION`, and a correction notice in [stage3-completion.md](stage3-completion.md);
the v1.1.0 archive keeps the original wording.

## B. The DR4 M31 proper motion

Our December 20 update used the earliest qualifying DR4 measurement, Gaia Collaboration /
Jimenez-Arranz et al. (arXiv:2612.04025v1, "GC26"): full sample (19, -68) microarcseconds/year.
The paper is now published in A&A; arXiv still shows v1.

### What Wempe & Laporte report (arXiv:2612.35499v1, Appendix B)

- **GC26 does not reproduce from public data as quoted.** Rerunning the GC26 recipe, they
  recover the published sample and the M33 and blue-box values, but the full M31 sample
  gives mu_dec = **-89 +/- 5**, not -68 (and the GC26 Fig. 2 caption says -80). The binned
  disc fit is unstable: changing only the bin size moves mu_dec from -105 to -43.
- **Cause: Milky Way foreground.** The membership classifier uses proper motions as input,
  so faint foreground stars whose noisy motions resemble M31's pass the S > 0.01 cut. They
  estimate 7% foreground in the blue box, 35% in the red box, and 50% between the boxes at
  G < 20.5, biased toward negative mu_dec, worst in the outer disc. Stricter S cuts do not
  converge.
- **Zero point.** The GC26 local quasar mean within 2.5 degrees is noisy (cross-validated
  error 9.3 microarcseconds/year versus 1.3 for a whole-sky harmonic fit); this mainly
  affects M33.
- **Their analysis.** A joint mixture of members and an empirical foreground template, no
  S cut, harmonic quasar zero point, and only colors calibrated by quasars. Result:
  **M31 (32.5 +/- 2.6, -28.0 +/- 2.7)**, **M33 (55.1 +/- 3.8, 14.1 +/- 5.4)**, with
  statistical, zero-point and color terms in quadrature. Splits by color, magnitude,
  radius, density and orientation agree for M31 (p >= 0.14); mocks and four empty control
  fields behave as expected. One M33 test fails (intermediate colors, p = 0.02), handled by
  an added 4 microarcseconds/year.

### Independent agreement

Wu et al. (arXiv:2612.10982v2), using cataloged supergiants, report M31
(36.6 +/- 2.2, -24.9 +/- 2.3) and also find the GC26 red-box offset disappears once foreground
is removed. The two reanalyses differ by (4.1, 3.1) with partly shared errors; Wempe &
Laporte trace most of the RA difference to red stars outside the quasar-calibrated colors.

| M31 proper motion (microarcseconds/year) | RA cos(dec) | Dec | Status |
|---|---:|---:|---|
| Wu et al. 2025 (frozen forecast input) | 45.9 +/- 8.1 | -20.5 +/- 6.6 | pre-DR4 |
| GC26, our approved primary convention | 19 +/- 4.74 | -68 +/- 10.51 | DR4, first qualifying; contested |
| Wu et al. (DR4 supergiants) | 36.6 +/- 2.2 | -24.9 +/- 2.3 | DR4 reanalysis, submitted |
| Wempe & Laporte (DR4 mixture fit) | 32.5 +/- 2.6 | -28.0 +/- 2.7 | DR4 reanalysis, submitted |

GC26's declination differs from Wempe & Laporte's by 40 microarcseconds/year, about 3.7
combined standard errors under our convention.

### Assessment

1. **The reanalyses are specific and checkable**, they agree with each other, and Wempe &
   Laporte show the mechanism (classifier selection on noisy proper motions) and the
   instability of the GC26 fit. We judge GC26's full-sample M31 value **likely biased**.
   We have not rerun either analysis on Gaia data; neither reanalysis is yet peer reviewed.
2. **Our December 20 result stands as what it was:** the frozen model given the earliest
   qualifying measurement, under the frozen rule. It is now a result conditional on a
   contested input, and the portal should say so plainly beside it, not replace it.
3. **The frozen rule already covers this.** Later measurements are separately labeled
   updates, never silent substitutions. Both reanalysis centers, with their 2-sigma
   truncated priors, lie **inside** the support of the preregistered November 1 M31
   proper-motion scan (RA 5.4 to 86.4, Dec -53.5 to 12.5), unlike GC26. So the pre-DR4
   importance map makes a valid, pre-stated prediction for them, which a fresh run can test.
4. **Context, not input:** Wempe & Laporte's constrained cosmological reconstructions
   independently favor a nearly radial orbit (|v_tan| < 51 km/s, 68%). That is a different
   method and is not used to set our inputs.

## C. Proposed experiment

**Update, December 30, 2026:** approved, registered as
[issue #13](https://github.com/PSadasivam/andromeda-research/issues/13), and run. Results:
[stage5-later-measurement-update.md](stage5-later-measurement-update.md). The proposal below
is kept as written.

A separately labeled **later-measurement update** under the frozen rule, registered in a new
issue before any number is computed:

- **Inputs:** Wempe & Laporte M31 (32.5 +/- 2.6, -28.0 +/- 2.7) as primary, as the most
  complete published error budget; Wu et al. M31 (36.6 +/- 2.2, -24.9 +/- 2.3) as a
  separately reported sensitivity. Symmetric errors: no conversion convention is needed.
  M31-only, as in the first update; M33 and joint updates kept separate.
- **Pre-stated prediction first:** read both from the preregistered November 1 map
  (`forecast.predict_point`, 2-sigma truncation, original scan) and record them before running.
- **Then run:** frozen tag `pre-dr4-forecast-v1`, 10,000 matched draws, unchanged dynamics,
  via the existing `run_dr4_update.py` path with a new output directory.
- **Report:** both predictions, both results, the original rule's category against 90.1%,
  and the GC26-based result beside them; no averaging or selection among measurements.
