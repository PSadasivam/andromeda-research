# Stages 3 and 4: completion protocol (batch 3)

**Registered:** December 29, 2026, before any batch-3 simulation, track epoch, or
bounded consequence number was computed. **Authorized by:** the project owner,
December 29, 2026 (scope: all five Stage 3 experiments; native MIST2 solar tracks
kept local with derived numbers only; close with an independent-research label).

The frozen `pre-dr4-forecast-v1` tag, its 90.1% reference, the published DR4
M31-only update, and all earlier run directories stay unchanged. Every experiment
below is a labeled model diagnostic or bounded calculation, not a replacement
forecast. Outputs go to new `runs/` directories; runners refuse to overwrite.
Code is committed before smoke tests; RuntimeWarnings are errors; arrays are
regenerated rather than committed. Two to twelve local CPU workers; no cloud, GPU,
or dependency changes.

## Stage 3

### E1. Physical validation of the integrator

Unit tests (pytest) and a validation report, `runs/stage3_validation/report.json`.

1. **Kepler orbit.** Two point masses (130 and 100 x 1e10 Msun), softening 1e-3 kpc,
   no friction, no mergers, semi-major axis 300 kpc, eccentricity 0.5, one full
   analytic period. Pass: maximum separation error versus the analytic Kepler
   solution <= 0.1 kpc; maximum relative energy error <= 1e-5; relative angular-momentum
   error <= 1e-10; halving the step reduces the energy error by a factor 3 to 5
   (second order).
2. **Four-body gravity-only conservation.** First 200 Wu-2026 draws, softening 20 kpc,
   friction off, mergers off, full 10-unit horizon, steps 0.001 and 0.0005. Pass:
   99th-percentile maximum relative energy error <= 1e-3 at step 0.001; median
   error ratio (full/half step) between 3 and 5; total momentum and angular momentum
   conserved to <= 1e-9 relative to the sum of magnitudes.
3. **Friction accounting** (proportional sharing, signed and nonnegative logs,
   mergers off, same 200 draws). Pass: total momentum conserved as in E1.2;
   energy balance `|E_final - E_initial - W_friction|` no larger than 2x the
   gravity-only 99th-percentile error at the same step plus 1e-6 of the initial
   |E|, for >= 99% of draws. Friction work uses the exact kick midpoint velocity.
4. **Merger bookkeeping** (frozen settings, same 200 draws). Pass: total mass and
   total momentum unchanged across every absorption operation to <= 1e-9 relative.
   The energy jump at absorption is reported, not required to vanish (inelastic by construction).

   **Disclosed before registration:** while writing the unit tests (before any batch-3
   ensemble), we found that upstream, and therefore this port, reuses the gravity and
   friction forces computed *before* an absorption for the next half-kick. The absorbed
   body's friction share is lost and the survivor is kicked with pre-merger forces, so
   total momentum is not conserved after an absorption (about 0.2-0.4% of sum m|v| in four
   test draws). A new option, `refresh_after_merger` (default off, so frozen results are
   unchanged), recomputes forces after any absorption. Registered checks: the stale-force
   momentum error over the 200 draws, and the paired effect of refreshing on the first
   1,000 Wu draws' merger flags, times, and pericenters (5 pp screening flag, batch-1 intervals).
5. **Signed-log energy injection** (descriptive, first 1,000 Wu draws, frozen
   settings): per draw, energy injected by negative-logarithm friction and dissipated
   by positive-logarithm friction before the MW-M31 merger flag, as fractions of
   the initial MW-M31 orbital energy. No pass/fail.

A failed check is reported unchanged and limits interpretation; no tolerance is
loosened after inspection.

### E2. Factorial attribution of Sawala (2025) versus Wu (2026)

The two configurations differ in exactly three factors: **A** M31 proper motion
(both components), **B** M33 proper motion (both components), **C** M31 concentration.
Run all eight combinations with the first 10,000 upstream-seed draws, all four
galaxies, frozen numerical settings (step 0.001, softening 20, threshold 20, signed
log). Matched quantile draws are inherent to the seed order.

- Validation: the A0B0C0 and A1B1C1 corners must reproduce the Stage 1 Sawala and
  Wu ensembles' MW-M31 merger times exactly.
- Report each cell's merger fraction (Wilson), median merger, first-pericenter time
  and distance with denominators, LMC and M33 outcomes.
- Effects: main effects (average of four matched contrasts), two- and three-factor
  interactions, and order-averaged (Shapley) attributions of the total Sawala-to-Wu
  change, which sum exactly to it. 95% intervals: paired bootstrap over draws,
  2,000 resamples, seed 20261229. A 5 pp effect is a screening flag, judged against
  its interval as in batches 1-2.
- Satellite inclusion (Topic 2): Wu configuration with MW+M31, +M33, +LMC, and all
  four, same 10,000 draws; paired changes versus the four-body run.
- Numerical gate for the Sawala corner: half versus quarter step on its first 1,000
  draws, using the batch-1 gate unchanged.

### E3. Solar-parameter sampling (Topic 9 cheap check)

Wu configuration, first 10,000 draws, frozen dynamics. Replace the fixed Astropy
v4.0 Galactocentric solar parameters with independent two-sigma-truncated Gaussians
centered on the same defaults, using the uncertainties published in the sources
Astropy cites for those defaults: R0 = 8.122 +/- 0.033 kpc and v_sun = (12.9 +/- 3.0,
245.6 +/- 1.4, 7.78 +/- 0.09) km/s (Drimmel & Poggio 2018, RNAAS 2, 210, eq. 2 and text),
z_sun = 20.8 +/- 0.3 pc (Bennett & Bovy 2019, abstract). Drimmel & Poggio derive V_phi
from R0, so independent sampling ignores a real correlation (stated limitation).
Seeds 100-104, after the existing 20. Astropy frame attributes cannot vary per sample,
so its affine transform is repeated in NumPy and unit-tested against Astropy per sample.
Paired comparison with the frozen run; material if the point change is >= 5 pp, judged
against its interval.

### E4. Event definition versus satellite absorption

New integrator options, defaulting to unchanged behavior: a satellite absorption
radius `s` separate from the MW-M31 event radius, MW-M31 never absorbed, and the
first crossing of each event radius `e` in {10, 20, 30} kpc recorded in the same
trajectory. Run `s` in {10, 20, 30} x signed/nonnegative logs x half/quarter step,
first 1,000 Wu draws (12 runs); quarter step primary.

- Validation: for `s = e`, event flags and times must equal the batch-2 merger flags
  and times for the same cell and step exactly.
- Event-definition effect: vary `e` at fixed `s`. Absorption-dynamics effect: vary
  `s` at fixed `e`. Both use the batch-1 paired intervals. Also decompose the batch-2
  10-kpc friction interaction into these two parts.
- Report the untruncated MW-M31 closest approach within the horizon.
- Each (`s`, policy) pair receives the existing half/quarter numerical gate.

### E5. Systematic-floor hypothesis (Topic 8)

**Hypothesis:** a plausible astrometric systematic floor limits the gain from
reducing random M31 proper-motion errors, and the limit depends on the halo configuration.

- Scans: the existing 100,000-draw Wu M31-proper-motion scan (M31 c = 15 +/- 2.5), and
  a new scan identical except M31 c = 10 +/- 2 (Sawala). Same seeds and box.
- Random errors: `k` x the Wu (2025) sigma (8.1, 6.6) for k in {1, 0.5, 0.25}.
  Floor: the systematic half-widths of arXiv:2612.04025v1 Table 4, (1.5, 4.5)
  microarcseconds/year, added in quadrature (the frozen rule's own combination).
  No covariance is assumed; this is a stress test, not an inferred posterior.
- Hypothetical central values: 1-microarcsecond/year grid inside the Wu 2-sigma
  ellipse; each centered on an importance-reweighted forecast, as in Stage 2.
- **Primary metric:** unsettled fraction U, the share of grid centers whose forecast
  lies strictly between 5% and 95%. Secondary: U for 10%-90%, and the grid-median
  absolute change from the 90.1% reference.
- Floor limitation L = U(floor, k = 0.25) - U(no floor, k = 0.25). Halo dependence
  = L(c = 10) - L(c = 15). Material if the point value is >= 0.05 and its 95% scan
  bootstrap interval (200 resamples, seed 20261229) excludes zero. Report the minimum
  effective sample size. A null result is acceptable and will be reported as such.

### E6. Literature reconciliation

Final Nature Astronomy text versus the Sawala preprint values used in Stage 1; the
documentary claims in the research plan; the Topic 9 history comparison (timing
argument and constrained simulations); and a targeted novelty review of E2, E4, and
E5. Every extract goes into the ledger with version and locator.

**Disclosed before registration:** the final paper (and preprint text) report 54% from
**50,000** fiducial samples; the reproduction log's comparison treated 54% as a
2,500-sample figure. Against 50,000 samples, the Stage 1 10,000-sample value (52.3%)
is about three combined standard errors away, so the Stage 1 "passed" verdict for
Sawala relied on a misread sample size. Registered check: rerun the Sawala fiducial
with the first 50,000 upstream-seed draws and apply the original Stage 1 tolerance
(two combined sampling standard errors), noting that the published value is rounded
to a whole percent. The result is reported whichever way it falls; the reproduction
log is corrected by an addendum, not an edit.

Two December 2026 preprints located during the audit are recorded but not acted on:
Hakkinen et al. (arXiv:2612.24092v1; concentration sensitivity of orbital models) and
Wempe & Laporte (arXiv:2612.35499v1; reported Milky Way foreground contamination of
the DR4 M31 proper motion). Neither changes the frozen forecast or the published DR4
experiment; both are flagged for Stage 5 review.

## Stage 4

Calculated values are labeled **calculated**, sources **literature-derived**, and
pictures **illustrative**.

1. **Solar track.** Native MIST v2.5 nonrotating 1.00 Msun EEP tracks at [Fe/H] =
   0.00 and +0.25 (SHA-256 of both archives in the report), stored outside the
   repository and never redistributed. **Primary track:** same-EEP linear
   interpolation in log Z to the MIST2 calibrated Z_initial = 0.0185 (weight 0.229).
   Both grid tracks are reported separately.
2. **Present-Sun anchors.** (a) meteoritic: star_age = 4.5673 Gyr, the CAI age of
   Connelly et al. (2012, Science 338, 651), treating track age zero as solar formation
   (an approximation of order Myr); (b) luminosity-matched: the main-sequence age at
   which log L = 0. Validation of the primary track at (a): |log L| <= 0.02 dex,
   |log R| <= 0.01 dex, |Teff - 5772 K| <= 50 K. If it fails, (b) becomes primary and
   the failure is reported.
3. **Solar epochs** (time from present, under both anchors): L = 1.1 L_now; terminal
   main sequence (EEP 454); RGB tip (EEP 605) with radius and mass; maximum radius on
   the whole track; start of white-dwarf cooling and final mass.
4. **Three-clock timeline.** Galactic: frozen Wu first-pericenter and merger
   quantiles, plus the DR4 M31-only result shown separately (never averaged);
   LMC from the model and Cautun et al. (2019). Climate: named Graham et al. (2024)
   scenarios. Solar: item 3. Conditional fractions of frozen-ensemble first
   pericenters and mergers falling before the terminal main sequence and before
   the RGB tip.
5. **Reader question (Topic 5).** Tidal acceleration from M31 on the Sun relative to
   the Milky Way and on the Earth-Sun pair, now and at the frozen first-pericenter
   separation quantiles (point-mass bound, labeled).
6. **Bounded calculations.** Stellar-collision and close-flyby probabilities for one
   face-on crossing of M31's exponential disk: stellar mass (10-15) x 1e10 Msun with a
   56% disk share (Tamm et al. 2012), scale length 5.3 kpc (Courteau et al. 2011),
   crossing at 0, 1, and 2 scale lengths, mean stellar mass 0.3-0.6 Msun and speeds
   200-900 km/s (stated assumptions), impact parameters from contact to 1,000 AU, with
   gravitational focusing; report the full grid and its range. Slow mass-loss orbit
   expansion for Mercury, Venus, Earth, and Mars against the track's radius (adiabatic,
   tides ignored, survival not claimed). M31 angular diameter along the 200 saved
   trajectories of the frozen and DR4 ensembles at 0-5 Gyr from now, using an
   illustrative 22 kpc radius (the extent to which Courteau et al. 2011 map M31).
7. **Literature-only explainers.** Black-hole hardening sequence and gas/star-formation
   response, with no guaranteed starburst or coalescence date.

## Close-out

M3 and M4 close when every item above is reported, including failures and nulls.
The work carries an **"independent research, not specialist-reviewed"** label;
no novel astrophysical claim is made without that label.
