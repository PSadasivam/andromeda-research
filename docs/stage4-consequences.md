# Stage 4: three clocks and bounded consequences

**Research date:** December 29, 2026. **Status:** complete as independent research,
not specialist-reviewed. Protocol: [stage3-4-protocol.md](stage3-4-protocol.md),
registered in [issue #7](https://github.com/PSadasivam/andromeda-research/issues/7)
before these numbers were computed. Machine-readable results:
[runs/stage4_consequences/report.json](../runs/stage4_consequences/report.json).

Every value carries one of three labels: **calculated** (computed here),
**literature-derived** (quoted with locator in the [evidence ledger](evidence-ledger.csv)),
or **illustrative**. Nothing here is a habitability deadline, an Earth-survival
probability, a guaranteed starburst, or a guaranteed black-hole coalescence time.

## 1. The solar clock (calculated, from native MIST v2.5 tracks)

**Data and reuse.** We downloaded the native MIST v2.5 nonrotating EEP grids at
[Fe/H] = 0.00 and +0.25 (alpha/Fe = 0). The MIST website states "(c) MIST. All rights
reserved" and asks users to cite Dotter (2016), Choi et al. (2016), Dotter et al.
(2026), and Bauer et al. (2025). The archives therefore stay outside this repository;
only derived epochs and values are published. SHA-256 hashes are in the report.

**Primary track.** The two 1.00 Msun tracks share an identical EEP layout (11 primary
EEPs, 1,721 points). Same-EEP linear interpolation in log Z to the MIST2 solar
calibration's Z_initial = 0.0185 (paper Table 1) uses weight 0.229 toward +0.25 and
gives Y_initial = 0.2738 (calibration: 0.2735).

**Validation at the meteoritic anchor (4.5673 Gyr, Connelly et al. 2012): passed.**

| Check at present Sun | Model | Tolerance | Result |
|---|---:|---:|---|
| log L/Lsun | -0.0015 | +/-0.02 | Pass |
| log R/Rsun | 0.0000 | +/-0.01 | Pass |
| Teff | 5,770.6 K | 5,772 +/- 50 K | Pass |

The luminosity-matched anchor (log L = 0) falls at 4.609 Gyr, 42 Myr later; results
under it are shown in parentheses. Both grid tracks fail the same validation
([Fe/H] = 0.00 is 0.028 dex too bright; +0.25 is 0.097 dex too faint), confirming the
need for the calibrated interpolation. Their epochs remain in the report as alternatives.

| Solar epoch, time from today | Primary track | Grid [Fe/H]=0.00 / +0.25 (meteoritic anchor) |
|---|---:|---:|
| Luminosity 10% above today | **1.08** (1.08) Gyr | 1.01 / 1.29 Gyr |
| End of the main sequence (EEP 454) | **6.24** (6.19) Gyr | 5.78 / 7.78 Gyr |
| Red-giant-branch tip (EEP 605) | **7.46** (7.41) Gyr | 6.98 / 9.07 Gyr |
| Radius at the RGB tip | 158 Rsun = 0.73 AU | 154 / 172 Rsun |
| Largest radius (thermally pulsing AGB) | **1.08 AU** at 7.58 Gyr | 1.25 / 1.26 AU |
| White-dwarf cooling begins | 7.58 Gyr, 0.543 Msun | 0.544 / 0.541 Msun |

The metallicity bracket shows why the calibrated track matters: unvalidated grid
tracks move the RGB tip by more than 2 Gyr.

**Cross-check (literature-derived).** Schroder & Smith (2008) place the RGB tip
7.59 +/- 0.05 Gyr from their present with 256 Rsun and a final white dwarf of
0.5405 Msun. Timing and final mass agree with our track to within 0.13 Gyr and
0.003 Msun; the RGB-tip radius differs substantially (158 versus 256 Rsun), reflecting
different stellar codes and mass-loss laws. We do not choose between them.

### Planets under slow mass loss (calculated; tides ignored)

`a(t) = a0 M_now / M(t)` is valid only for slow, isotropic mass loss (Veras 2016,
eq. 19 discussion). It omits tides, which Schroder & Smith find drive Earth's engulfment.

| Planet | Final adiabatic orbit | Largest (solar radius / orbit) | Read as |
|---|---:|---:|---|
| Mercury | 0.71 AU | 2.18 | Radius exceeds the orbit even without tides |
| Venus | 1.33 AU | 1.16 | Radius exceeds the orbit even without tides |
| Earth | 1.84 AU | 0.84 | Not reached in the adiabatic limit; tidal decay unmodeled |
| Mars | 2.80 AU | 0.55 | Not reached in the adiabatic limit |

**Earth's fate is not decided here.** The adiabatic margin is 16%, and the literature
model with tides predicts engulfment. Physical survival, habitability, and gravitational
binding remain different outcomes.

## 2. The galactic clock

**Frozen pre-DR4 forecast (calculated; Wu 2026 configuration, 10,000 draws).**
First MW-M31 pericenter: median **5.22 Gyr** (16th-84th: 4.63-6.20; 9,952 finite).
Merger flag within 9.78 Gyr in 90.1% of draws; among those, median **6.38 Gyr**
(4.89-7.63). LMC-Milky Way merger flag: median **1.25 Gyr** (0.89-1.84).
Cautun et al. (2019) give 2.4 (+1.2/-0.8) Gyr with a different model and definition
(literature-derived); the two clocks are shown separately, not averaged.

**DR4 M31-only primary (calculated, published December 20).** No merger flag in
10,000 draws; MW-M31 closest approach within the horizon has median **697 kpc**
(16th-84th: 643-724). Wempe & Laporte (arXiv:2612.35499v1, December 21; abstract-level,
not peer reviewed) report Milky Way foreground contamination of that DR4 measurement
and a corrected fit implying a nearly radial orbit. The galactic clock is therefore
shown in two forms and neither is replaced: this is a Stage 5 review item.

## 3. The climate clock (literature-derived)

Graham et al. (2024) give land-plant survival of about 1.3 and 1.8 Gyr under two
named weathering parameterizations. These are scenario results for land plants,
not an all-life or human-habitability deadline.

## 4. Where the clocks overlap (calculated)

Fractions of all 10,000 frozen-forecast draws; censored draws count as "not before."
Meteoritic anchor (luminosity-matched in parentheses):

| Galactic event | Before L +10% | Before end of main sequence | Before RGB tip |
|---|---:|---:|---:|
| First pericenter | 0.03% (0.03%) | **84.3%** (83.4%) | 95.0% (94.9%) |
| Merger flag | 0% (0%) | **41.1%** (39.9%) | 72.6% (71.8%) |

In the frozen forecast, the Sun is usually still on the main sequence at the first
close passage, but both named land-plant scenarios end before the earliest first
pericenter in the ensemble (2.5th percentile: 4.23 Gyr). Under the DR4 M31-only
experiment no encounter occurs within the horizon. **The clocks are independent
approximations overlaid on one time axis, not a coupled simulation.**

## 5. The reader's question: does Andromeda act on us before the collision?

*Reader question received November 1, 2026.* **Calculated**, treating M31 as a point
mass of 1.3e12 Msun with maximal tidal geometry (an upper bound inside overlapping halos):

| M31 at | Tide on the Sun / Milky Way's pull on the Sun | Tide on the Earth-Sun pair / Sun's gravity |
|---|---:|---:|
| Today (761 kpc) | 3.1e-5 | 6.7e-22 |
| First pericenter, median (26.2 kpc) | 0.75 | 1.7e-17 |
| First pericenter, 84th percentile (53.0 kpc) | 0.091 | 2.0e-18 |

(a) **Gravity acts now:** mutual attraction is why the galaxies approach. (b) **Locally
it is negligible today:** M31 perturbs the Sun's galactic orbit at about three parts
in 100,000. (c) **Near first pericenter, the Sun's galactic orbit can be rearranged:**
M31's tide becomes comparable to the Milky Way's own pull (Cox & Loeb 2008 find a 12%
chance that solar analogues enter tidal material after first passage; van der Marel
et al. 2012 an 85% chance of a larger final galactocentric radius). (d) **Earth's orbit
around the Sun is not:** even then, M31's tide on the Earth-Sun pair is about 1e-17 of
the Sun's gravity, comparable to the Milky Way's present tide (2.2e-17). The solar clock,
not the galactic one, decides Earth's fate.

## 6. Bounded encounter and sky calculations

**Stellar collisions (calculated).** For one face-on crossing of M31's exponential
disk, `P = 1 - exp(-N pi b^2 [1 + 2G(M_sun + m)/(b v^2)])`, across the full input grid
(stellar mass, crossing radius 0-2 scale lengths, mean stellar mass 0.3-0.6 Msun,
speed 200-900 km/s):

| Closest approach to another star | Probability per crossing |
|---|---:|
| Physical contact (2 Rsun) | 6e-13 to 7e-11 |
| Within 1 AU | 5e-9 to 1.2e-7 |
| Within 100 AU | 5e-5 to 1.2e-3 |
| Within 1,000 AU | 0.5% to 11% |

Direct stellar impacts are vanishingly unlikely for the Sun. A distant flyby that could
disturb the outer Solar System is not negligible in the densest crossings. An inclined
crossing multiplies the column by 1/cos(i). This is per-star; galaxy-wide, some
collisions among hundreds of billions of stars remain plausible.

**Angular size (illustrative geometry along calculated trajectories).** Using a 22 kpc
radius (the extent to which Courteau et al. 2011 map M31; not a disk edge) and the 200
saved trajectories, with MW-M31 center separation as distance:

| Time from today | Frozen forecast, median (16th-84th) | DR4 M31-only primary, median |
|---|---:|---:|
| Today | 3.3 deg (about 6 full Moons) | 3.3 deg |
| 1 Gyr | 3.7 deg | 3.6 deg |
| 2 Gyr | 4.1 deg | 3.6 deg |
| 3 Gyr | 4.9 deg (4.4-5.7) | 3.4 deg |
| 4 Gyr | 6.9 deg (5.5-10.6) | 3.2 deg |
| 5 Gyr | 12.2 deg (7.7-26.3; 166 of 200 unmerged) | 2.8 deg |

Only 75 of 200 frozen trajectories reach 90 degrees before their merger flag (median
6.8 Gyr). Greater angular size does not imply greater surface brightness.

## 7. Black holes and gas (literature-derived explainers)

**Black holes.** If the galaxies merge, their central black holes must sink by dynamical
friction, form a bound binary, harden by stellar (and possibly gaseous) interactions,
and only then inspiral by gravitational waves. Krause et al. (2025, section 3.1) report
stellar-driven hardening of 1e8-1e9 years in low-density present-day spiral cores,
depending strongly on the merger orbit; one N-body study (Schiavi et al. 2021) finds
coalescence within 16.6 Myr of its galaxy merger. These are conditional model results;
there is no fixed black-hole merger date, and gravitational waves alone cannot bring
kiloparsec-separated black holes together.

**Gas and star formation.** Cox & Loeb (2008) find star formation "barely enhanced" at
coalescence because the disks are gas-poor; Cox et al. (2008) find the strongest bursts
for direct coplanar orbits and lower burst efficiency at higher gas fraction. A
spectacular starburst is therefore not guaranteed. A modern quantitative
star-formation-rate multiplier was not verified and is not quoted.

## 8. Documentary claims

| Claim | Verdict |
|---|---|
| Andromeda spans about six full Moons | **Consistent** for the 22 kpc illustrative extent (3.3 deg) |
| First close passage in 4-5 Gyr, inevitable | **Not supported as inevitable.** Frozen median 5.2 Gyr; 90.1% merge; DR4 M31-only: no encounter within the horizon |
| About 2 Gyr from first contact to merger | **Model-dependent.** NASA (2012) says about 2 Gyr; frozen forecast median 0.80 Gyr from first pericenter to merger flag (1.41 Gyr when a rebound occurs; 3,654 draws merge on first approach) |
| Andromeda fills half the sky in 3 Gyr, individual stars visible | **Not supported.** NASA's caption shows it filling the field of view at 3.75 Gyr; our trajectories give about 5 deg at 3 Gyr |
| Sun "will probably survive", Earth "would likely survive" | **Separate the clocks.** Stellar impact is improbable; Earth's fate is set by solar evolution, where tides favor engulfment |
| About a trillion stars; 200-400 billion in the Milky Way; 200,000 light-year disk; black-hole GW power exceeds all starlight | **Unverified** in this audit; do not reuse until sourced |

## Limitations

The clocks are overlaid, not coupled. The galactic clock inherits every frozen-model
limitation documented in Stage 3. Tidal and angular-size values use point masses and
center separations. Encounter probabilities use idealized, smooth disks. MIST files
are kept local; readers must download them from the MIST site to reproduce the solar
epochs, using `MIST_HOME` and `python scripts/run_stage4.py`.
