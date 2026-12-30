"""Stage 4 solar clock from native MIST v2.5 EEP tracks (docs/stage3-4-protocol.md, Stage 4 items 1-3).

MIST grids are "All rights reserved"; they stay outside this repository (MIST_HOME) and only
derived epochs and values are published, with the citations requested by the MIST project.
"""

import hashlib
import os
from pathlib import Path

import numpy as np

MIST_HOME = Path(os.environ.get("MIST_HOME", Path(__file__).resolve().parents[2] / "_external" / "mist"))
GRIDS = {"feh_p000": "feh_p000_afe_p0_vvcrit0.0", "feh_p025": "feh_p025_afe_p0_vvcrit0.0"}
ARCHIVES = {"feh_p000": "MIST_v2.5_feh_p000_afe_p0_vvcrit0.0_EEPS.txz",
            "feh_p025": "MIST_v2.5_feh_p025_afe_p0_vvcrit0.0_EEPS.txz"}
TRACK = "eeps/00100M.track.eep"
COLUMNS = ("star_age", "star_mass", "log_L", "log_R", "log_Teff", "phase")

Z_CALIBRATED = 0.0185  # MIST2 paper (arXiv:2602.22012v1) Table 1, Z_initial of the solar calibration
SOLAR_AGE_METEORITIC_YR = 4.5673e9  # Connelly et al. (2012), Science 338, 651: CAI age 4567.30 +/- 0.16 Myr
TEFF_SUN = 5772.0  # IAU 2015 Resolution B3 nominal effective temperature
RSUN_AU = 695700.0 / 1.495978707e8
# Primary EEP numbers (1-based) of MIST low-mass tracks; see the track header.
EEP = {"ZAMS": 202, "IAMS": 353, "TAMS": 454, "RGB_tip": 605, "ZACHeB": 631, "TACHeB": 707,
       "TP_AGB": 808, "post_AGB": 1409, "WD_cooling": 1420}
PLANETS_AU = {"Mercury": 0.387098, "Venus": 0.723332, "Earth": 1.000001, "Mars": 1.523679}

VALIDATION = {"log_L": 0.02, "log_R": 0.01, "Teff_K": 50.0}


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def read_track(grid, home=MIST_HOME):
    path = Path(home) / GRIDS[grid] / TRACK
    lines = path.read_text().splitlines()
    header = [l for l in lines if l.startswith("#")]
    y_init, z_init = (float(x) for x in header[4].lstrip("#").split()[:2])
    eeps = [int(x) for x in header[8].split(":")[1].split()]
    names = header[-1].lstrip("#").split()
    data = np.loadtxt(path, comments="#")
    track = {c: data[:, names.index(c)] for c in COLUMNS}
    track.update(Y_init=y_init, Z_init=z_init, primary_eeps=eeps, n_points=data.shape[0])
    return track


def interpolate(track0, track1, z_target=Z_CALIBRATED):
    """Same-EEP linear interpolation in log Z between two tracks with identical EEP layouts."""
    if track0["primary_eeps"] != track1["primary_eeps"] or track0["n_points"] != track1["n_points"]:
        raise ValueError("tracks must share EEP layout")
    w = np.log(z_target / track0["Z_init"]) / np.log(track1["Z_init"] / track0["Z_init"])
    out = {c: (1 - w) * track0[c] + w * track1[c] for c in COLUMNS if c != "phase"}
    out.update(phase=track0["phase"], primary_eeps=track0["primary_eeps"], n_points=track0["n_points"],
               Z_init=z_target, Y_init=(1 - w) * track0["Y_init"] + w * track1["Y_init"], weight=float(w))
    return out


def _at_age(track, age, column):
    return float(np.interp(age, track["star_age"], track[column]))


def anchors(track):
    """Present-Sun ages: meteoritic, and the main-sequence age where log L first reaches 0."""
    ms = slice(EEP["ZAMS"] - 1, EEP["TAMS"])
    age, log_l = track["star_age"][ms], track["log_L"][ms]
    k = int(np.argmax(log_l >= 0.0))
    if log_l[k] < 0 or k == 0:
        raise ValueError("track does not cross log L = 0 on the main sequence")
    lum_age = float(np.interp(0.0, log_l[k - 1:k + 1], age[k - 1:k + 1]))
    return {"meteoritic": SOLAR_AGE_METEORITIC_YR, "luminosity_matched": lum_age}


def present_sun(track, age):
    log_l, log_r = _at_age(track, age, "log_L"), _at_age(track, age, "log_R")
    teff = 10 ** _at_age(track, age, "log_Teff")
    checks = {"log_L": abs(log_l) <= VALIDATION["log_L"], "log_R": abs(log_r) <= VALIDATION["log_R"],
              "Teff_K": abs(teff - TEFF_SUN) <= VALIDATION["Teff_K"]}
    return {"log_L": log_l, "log_R": log_r, "Teff_K": teff, "mass_msun": _at_age(track, age, "star_mass"),
            "tolerances": VALIDATION, "checks": checks, "passed": all(checks.values())}


def epochs(track, anchor_age):
    """Derived epochs in Gyr from the present (time_from_present = star_age - anchor_age)."""
    age = track["star_age"]
    gyr = lambda a: float((a - anchor_age) / 1e9)
    l_now = 10 ** _at_age(track, anchor_age, "log_L")
    after = age > anchor_age
    lum = 10 ** track["log_L"]
    k10 = int(np.flatnonzero(after & (lum >= 1.1 * l_now))[0])
    t10 = np.interp(1.1 * l_now, lum[k10 - 1:k10 + 1], age[k10 - 1:k10 + 1])
    row = lambda name: EEP[name] - 1
    radius_au = 10 ** track["log_R"] * RSUN_AU
    k_max = int(np.argmax(radius_au))
    out = {
        "luminosity_plus_10pct": {"gyr_from_present": gyr(t10), "L_now_lsun": l_now},
        "terminal_main_sequence": {"gyr_from_present": gyr(age[row("TAMS")])},
        "rgb_tip": {"gyr_from_present": gyr(age[row("RGB_tip")]), "radius_au": float(radius_au[row("RGB_tip")]),
                    "radius_rsun": float(10 ** track["log_R"][row("RGB_tip")]),
                    "luminosity_lsun": float(10 ** track["log_L"][row("RGB_tip")]),
                    "mass_msun": float(track["star_mass"][row("RGB_tip")])},
        "maximum_radius": {"gyr_from_present": gyr(age[k_max]), "radius_au": float(radius_au[k_max]),
                           "phase_code": float(track["phase"][k_max])},
        "post_agb": {"gyr_from_present": gyr(age[row("post_AGB")]), "mass_msun": float(track["star_mass"][row("post_AGB")])},
        "white_dwarf_cooling_start": {"gyr_from_present": gyr(age[row("WD_cooling")]),
                                      "mass_msun": float(track["star_mass"][row("WD_cooling")])},
        "track_end": {"gyr_from_present": gyr(age[-1]), "mass_msun": float(track["star_mass"][-1])},
    }
    return out


def planet_margins(track, anchor_age):
    """Adiabatic orbit a(t) = a0 M(anchor)/M(t) against stellar radius; tides ignored, survival not claimed."""
    after = track["star_age"] >= anchor_age
    m0 = _at_age(track, anchor_age, "star_mass")
    radius = 10 ** track["log_R"][after] * RSUN_AU
    mass = track["star_mass"][after]
    age = track["star_age"][after]
    out = {}
    for planet, a0 in PLANETS_AU.items():
        a = a0 * m0 / mass
        ratio = radius / a
        k = int(np.argmax(ratio))
        out[planet] = {
            "a_initial_au": a0, "a_final_adiabatic_au": float(a[-1]),
            "max_radius_over_orbit": float(ratio[k]), "at_gyr_from_present": float((age[k] - anchor_age) / 1e9),
            "orbit_au_at_that_time": float(a[k]), "stellar_radius_au_at_that_time": float(radius[k]),
            "radius_exceeds_adiabatic_orbit": bool(ratio[k] >= 1.0),
        }
    return out
