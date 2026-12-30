# Andromeda Research

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25578706.svg)](https://doi.org/10.5281/zenodo.25578706)

Reproducible forecasts of the Milky Way-Andromeda encounter, built to publish a dated forecast before Gaia Data Release 4 and update it openly afterwards.

**ORCID**: [https://orcid.org/0009-0008-0069-693X](https://orcid.org/0009-0008-0069-693X)

## Overview

Published forecasts disagree: Sawala et al. (2025) found roughly even odds of a merger within 10 Gyr, while Wu et al. (2026), using largely the same model with updated proper motions, found about 90%. This repository reproduces both from the public model and makes every input, seed, and version explicit.

The research plan, story, and milestones live in the portal repository: `deep_space_portal/docs/andromeda-research-plan.md`. This repository holds the numerical work; the portal shows precomputed, versioned results.

## Model

A port of the public Sawala et al. (2025) semi-analytic model ([TillSawala/MW-M31](https://github.com/TillSawala/MW-M31), pinned at commit `e04820e` as a submodule):

- Four galaxies (Milky Way, Andromeda, LMC, M33) as softened point masses with NFW halo properties.
- Chandrasekhar-type dynamical friction, shared between host and satellite in proportion to mass.
- Leapfrog integration, step 0.001 code units, horizon 10 code units; merger flag at 20 kpc separation.
- Monte Carlo sampling of 20 observables from Gaussians truncated at plus or minus 2 sigma.

The port integrates all samples at once (vectorized) and is tested against the upstream notebook's own functions. See [docs/reproduction-log.md](docs/reproduction-log.md) for differences, findings, and validation.

**Pre-DR4 forecast:** [docs/pre-dr4-forecast.md](docs/pre-dr4-forecast.md) states, before Gaia DR4, what the frozen model expects and which new Andromeda proper motions would raise, lower, or leave it unchanged. The frozen code is git tag `pre-dr4-forecast-v1`.

**Stage 3 screening:** [research issue #1](https://github.com/PSadasivam/andromeda-research/issues/1)
records the numerical-sensitivity protocol before results. From a clean, committed checkout, run
`python -W error::RuntimeWarning scripts/run_robustness.py --smoke --workers 2` first, then
`python -W error::RuntimeWarning scripts/run_robustness.py --workers 2`.
The eight scenarios use 1,000 matched draws and test timestep, merger threshold, softening,
and a separately labeled nonnegative Coulomb-log diagnostic. Existing signed-log behavior
remains the default. These experiments do not modify the frozen forecast or constitute a DR4 update.
Outputs go to new `runs/smoke_stage3/` and `runs/stage3_screen_n1000/` directories; the runner refuses
to overwrite them. Summaries include scenario settings, code identity, paired uncertainty, and
conditional-outcome denominators. Ensemble arrays are regenerated rather than committed.
The [screening report](docs/stage3-screening.md) records the results and DR4 protocol gap;
the [evidence ledger](docs/evidence-ledger.csv) starts the Stage 4 source audit.

**Threshold-friction interactions:** add `--study interaction` to the smoke/full
commands above. This runs radii 10/20/30 kpc under both logarithm policies at three
timesteps (18 scenarios, 1,000 matched draws each). Each cell has its own numerical
gate; quarter-step comparisons report paired effects, interaction contrasts, and
changed realization IDs. Outputs use separate `smoke_stage3_interaction` and
`stage3_interaction_n1000` directories. A failed gate remains a failed gate:
the runner does not adapt tolerances or choose a more favorable timestep.
The [interaction report](docs/stage3-interactions.md) records the completed
18-run study, per-cell convergence checks, and follow-up source audit.
The [DR4 uncertainty convention](docs/dr4-uncertainty-proposal.md) was explicitly
approved retrospectively on December 20, 2026, for the M31-only update and two
separately labeled sensitivity experiments. The runner uses an isolated
checkout of `pre-dr4-forecast-v1`, validates its identity and pinned dependencies,
and changes only the two M31 proper-motion priors:

```powershell
python -W error::RuntimeWarning scripts\run_dr4_update.py --frozen-root C:\path\to\frozen-checkout --smoke --workers 2
python -W error::RuntimeWarning scripts\run_dr4_update.py --frozen-root C:\path\to\frozen-checkout --workers 2
```

Initialize the frozen checkout's upstream submodule first. The runner refuses
existing output directories. Full results use `runs/dr4_m31_only_n10000`;
the original forecast note, 90.1% reference, and importance-map support stay fixed.
The [first DR4 M31-only update report](docs/dr4-m31-only-update.md) presents all
three completed experiments alongside the original reference, with explicit
sampling and retrospective-convention limitations.
To regenerate the public results/uncertainty figures and their shared JSON
snapshot from the immutable results commit, run
`python scripts\plot_dr4_update.py --out-dir ..\deep_space_portal\Images`.
This reads committed summaries only; it neither reruns nor changes the science.
The first-pericenter comparison converts code time to physical Gyr, reports
finite-subset denominators, and draws center separations on one common scale.
Its galaxy shapes are schematic, not trajectory samples or to-scale galaxy sizes.

**Stage 3 completion and Stage 4 (batch 3):** the [registered protocol](docs/stage3-4-protocol.md)
([issue #7](https://github.com/PSadasivam/andromeda-research/issues/7)) covers integrator validation,
the Sawala-versus-Wu factorial attribution, solar-frame sampling, event definition versus satellite
absorption, a systematic-floor test, and literature reconciliation. Each study smoke-tests first and
refuses existing output directories:

```powershell
python -W error::RuntimeWarning scripts\run_stage3_completion.py --study validation --smoke --workers 4
python -W error::RuntimeWarning scripts\run_stage3_completion.py --study validation --workers 12
# repeat for --study factorial, solar, definition, floor
python scripts\run_stage4.py
python scripts\plot_stage3_4.py --out-dir ..\deep_space_portal\Images
```

`run_stage4.py` needs the native MIST v2.5 nonrotating EEP archives for [Fe/H] = 0.00 and +0.25 from
[mist.science](https://mist.science/model_grids.html), extracted under `MIST_HOME` (default
`..\_external\mist`). They are "all rights reserved" and are never committed; only derived epochs are
published. Results: [Stage 3 completion report](docs/stage3-completion.md) and
[Stage 4 consequences report](docs/stage4-consequences.md). Both are independent research, not
specialist-reviewed. All new integrator options default to frozen behavior.

**Stage 5 review and later-measurement update:** the [Stage 5 review](docs/stage5-review.md) retracts
a mistaken Sawala reproduction claim and reviews two DR4 reanalyses reporting foreground bias in the
first M31 measurement. A separately labeled later-measurement update
([protocol](docs/stage5-later-measurement-protocol.md), [results](docs/stage5-later-measurement-update.md))
records the preregistered map's predictions before running the frozen model:

```powershell
python -W error::RuntimeWarning -m scripts.run_later_measurement_update --frozen-root ..\andromeda-frozen --predict-only
python -W error::RuntimeWarning -m scripts.run_later_measurement_update --frozen-root ..\andromeda-frozen --workers 12
```

**Time units:** upstream uses G = 43007 (kpc, km/s, 1e10 Msun), so one code time unit is 0.978 Gyr, although it is labeled "Gyr" upstream. Results are reported in both code units (for comparison with the papers) and physical Gyr.

## Repository Structure

```
andromeda-research/
├── README.md
├── LICENSE                     # GPL-3.0 (inherited from the upstream model)
├── pyproject.toml
├── requirements.txt            # Pinned versions used for published runs
├── andromeda/
│   ├── configs.py              # Sawala (2025) and Wu (2026) fiducial priors; M31 proper-motion scan; pinned sky coordinates
│   ├── initial_conditions.py   # Matched-seed Monte Carlo sampling and Galactocentric transform
│   ├── integrator.py           # Vectorized orbit integrator, dynamical friction, merger logic
│   ├── ensemble.py             # Parallel runs, summaries, Wilson intervals, metadata
│   └── forecast.py             # Pre-DR4 threshold, update predictions by reweighting
├── scripts/
│   ├── run_ensemble.py         # Command-line entry point
│   ├── plot_tracks.py          # Separation-track figure
│   └── forecast_map.py         # Pre-DR4 proper-motion map and forecast.json
├── tests/
│   ├── test_upstream_parity.py # Executes upstream notebook cells and compares results
│   └── test_forecast.py        # Scan sampling, reweighting, threshold
├── runs/                       # summary.json and logs per run (arrays are regenerated, not committed)
├── docs/
│   ├── getting-started.md
│   ├── reproduction-log.md
│   └── pre-dr4-forecast.md     # Stage 2: dated forecast, threshold, decision rule
└── upstream/MW-M31/            # Submodule: Sawala et al. public notebook
```

## Sources

- Sawala et al. (2025), *No certainty of a Milky Way-Andromeda collision*, Nature Astronomy 9, 1206. [doi:10.1038/s41550-025-02563-1](https://doi.org/10.1038/s41550-025-02563-1)
- Wu et al. (2026), *The Fate of the Milky Way-Andromeda System: To Merge or Not?*, [arXiv:2603.22863](https://arxiv.org/abs/2603.22863)
- Wu et al. (2025), *Revisiting the proper motions of M31 and M33 using massive supergiant stars with Gaia DR3*, A&A 701, A265. [doi:10.1051/0004-6361/202555477](https://doi.org/10.1051/0004-6361/202555477)

## Writing standard

Text in this repository follows US English and month-first dates
([ADR-007](https://github.com/PSadasivam/deep-space-portal/blob/main/docs/us-english-adr.md)). Dated research
records keep their original wording: `docs/pre-dr4-forecast.md`, `docs/dr4-m31-only-update.md`,
`docs/reproduction-log.md`, `docs/evidence-ledger.csv` and everything under `runs/`. Result-file keys such as
`pericentre` are identifiers and stay unchanged. Check new text with: <!-- us-english: ignore -->

```powershell
python scripts\check_us_english.py
```

## How to cite

Use GitHub's "Cite this repository" button ([CITATION.cff](CITATION.cff)), and also cite Sawala et al. (2025),
whose model this ports. Each GitHub release is archived permanently at Zenodo with its own DOI
([ADR-010](https://github.com/PSadasivam/deep-space-portal/blob/main/docs/zenodo-adr.md)). The pre-DR4
forecast was frozen as git tag `pre-dr4-forecast-v1` on November 1, 2026, before Zenodo archiving began;
release v1.0.0 contains that tag's history unchanged.

Sadasivam, P. (2026). *Andromeda Research: reproducible Milky Way–Andromeda merger forecasts before and after
Gaia DR4* (v1.2.0). Zenodo. https://doi.org/10.5281/zenodo.25797026. All versions:
https://doi.org/10.5281/zenodo.25578706. Earlier releases: v1.1.1, https://doi.org/10.5281/zenodo.25784579;
v1.1.0, https://doi.org/10.5281/zenodo.25783859; v1.0.0, https://doi.org/10.5281/zenodo.25578707.

## License

GPL-3.0, because the model is derived from the GPL-3.0 upstream code. See [LICENSE](LICENSE).
