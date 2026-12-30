"""Observational priors as (mean, sigma) pairs, or ("uniform", low, high) for scans.

Units: M200 in 1e10 Msun, distance modulus in mag, proper motions in uas/yr,
heliocentric line-of-sight velocity in km/s.
"""

from copy import deepcopy

# ICRS centers from the CDS Sesame resolver (as queried upstream), resolved 2026-10-28 and pinned.
SKY_COORDS_DEG = {
    "M31": (10.68470833, 41.26875),
    "M33": (23.46206906, 30.66017511),
    "LMC": (80.89416667, -69.75611111),
}

# Upstream array order; the forecast always needs MW and M31 at indices 0 and 1.
GALAXY_ORDER = ("MW", "M31", "LMC", "M33")

SAWALA2025 = {
    "MW": {"m": (100.0, 20.0), "c": (10.0, 2.0)},
    "M31": {
        "m": (130.0, 40.0), "c": (10.0, 2.0), "dmod": (24.407, 0.032),
        "pmra": (48.9, 10.5), "pmdec": (-36.9, 8.1), "vr": (-301.0, 1.0),
    },
    "M33": {
        "m": (30.0, 10.0), "c": (10.0, 2.0), "dmod": (24.67, 0.07),
        "pmra": (31.0, 19.0), "pmdec": (-29.0, 16.0), "vr": (-179.2, 1.8),
    },
    "LMC": {
        "m": (15.0, 5.0), "c": (10.0, 2.0), "dmod": (18.477, 0.026),
        "pmra": (1910.0, 20.0), "pmdec": (229.0, 47.0), "vr": (262.2, 3.4),
    },
}

WU2026 = deepcopy(SAWALA2025)
WU2026["M31"].update(c=(15.0, 2.5), pmra=(45.9, 8.1), pmdec=(-20.5, 6.6))
WU2026["M33"].update(pmra=(30.6, 5.7), pmdec=(19.0, 5.7))

# Wu et al. (2026) Sec. III.2: M31 proper-motion prior replaced by a uniform box of +/-5 sigma.
SCAN_HALF_WIDTH_SIGMA = 5.0
WU2026_M31PM_SCAN = deepcopy(WU2026)
for _key in ("pmra", "pmdec"):
    _mean, _sigma = WU2026["M31"][_key]
    WU2026_M31PM_SCAN["M31"][_key] = ("uniform", _mean - SCAN_HALF_WIDTH_SIGMA * _sigma,
                                     _mean + SCAN_HALF_WIDTH_SIGMA * _sigma)

CONFIGS = {"sawala2025": SAWALA2025, "wu2026": WU2026, "wu2026_m31pm_scan": WU2026_M31PM_SCAN}

SOURCES = {
    "sawala2025": "Sawala et al. (2025), Nature Astronomy 9, 1206; upstream notebook "
                  "commit e04820e, DefineParameters('fiducial')",
    "wu2026": "Wu et al. (2026), arXiv:2603.22863v1, Table 1",
    "wu2026_m31pm_scan": "Wu et al. (2026), arXiv:2603.22863v1, Table 1 with the M31 proper-motion "
                         "prior replaced by a uniform +/-5 sigma box (their Sec. III.2)",
}

# Stage 3 batch 3 (docs/stage3-4-protocol.md, E2): the Sawala and Wu priors differ in exactly these
# three factors. Level 0 takes the Sawala value, level 1 the Wu value.
FACTORS = {"A": (("M31", "pmra"), ("M31", "pmdec")), "B": (("M33", "pmra"), ("M33", "pmdec")),
           "C": (("M31", "c"),)}
FACTOR_LABELS = {"A": "M31 proper motion", "B": "M33 proper motion", "C": "M31 concentration"}


def factorial_config(a, b, c):
    params = deepcopy(SAWALA2025)
    for factor, level in zip("ABC", (a, b, c)):
        if level:
            for galaxy, key in FACTORS[factor]:
                params[galaxy][key] = WU2026[galaxy][key]
    return params


for _levels in ((a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)):
    _name = "factorial_A{}B{}C{}".format(*_levels)
    CONFIGS[_name] = factorial_config(*_levels)
    SOURCES[_name] = ("Sawala (2025) fiducial priors with Wu (2026) values for factors "
                      + (", ".join(FACTOR_LABELS[f] for f, l in zip("ABC", _levels) if l) or "none"))

# E5: the Wu scan with Sawala's M31 concentration prior; same seeds and box.
WU2026_C10_M31PM_SCAN = deepcopy(WU2026_M31PM_SCAN)
WU2026_C10_M31PM_SCAN["M31"]["c"] = SAWALA2025["M31"]["c"]
CONFIGS["wu2026_c10_m31pm_scan"] = WU2026_C10_M31PM_SCAN
SOURCES["wu2026_c10_m31pm_scan"] = (SOURCES["wu2026_m31pm_scan"]
                                    + ", with the M31 concentration prior of Sawala et al. (2025)")

# E3 solar-parameter stress test: Astropy "v4.0" Galactocentric defaults (means) with the
# uncertainties published by the sources Astropy cites for them; see docs/evidence-ledger.csv.
# R0 and v_sun: Drimmel & Poggio (2018), RNAAS 2, 210, text and eq. 2 (R0 quoted from GRAVITY 2018).
# z_sun: Bennett & Bovy (2019), MNRAS 482, 1417, abstract. Sampled independently, although
# Drimmel & Poggio derive V_phi from R0; the correlation is not modeled (documented limitation).
SOLAR_V40_PRIORS = {
    "galcen_distance": (8.122, 0.033), "v_sun_x": (12.9, 3.0), "v_sun_y": (245.6, 1.4),
    "v_sun_z": (7.78, 0.09), "z_sun": (20.8, 0.3),
}
