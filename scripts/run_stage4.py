"""Stage 4 consequences (docs/stage3-4-protocol.md). Writes derived values only; no MIST data is copied.

Requires the native MIST v2.5 archives under MIST_HOME (see andromeda/solar.py) and the committed
Stage 1 and DR4 run directories with their regenerated ensemble arrays.
"""

import argparse
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from andromeda import solar
from andromeda.configs import WU2026
from andromeda.integrator import TIME_UNIT_GYR

ROOT = Path(__file__).resolve().parents[1]
RUNS = ROOT / "runs"

G_SI = 6.67430e-11
MSUN_KG = 1.98847e30
KPC_M = 3.0856775814913673e19
AU_M = 1.495978707e11
PC_M = KPC_M / 1e3
RSUN_PC = 695700e3 / PC_M
G_PC = 4.30091e-3  # pc Msun^-1 (km/s)^2

# Bounded-calculation inputs (each listed in the report with its source or "assumption").
M31_STELLAR_MASS_MSUN = (10e10, 15e10)  # Tamm et al. (2012), arXiv:1208.5712v1 abstract
M31_DISK_FRACTION = 0.56  # same source
M31_SCALE_LENGTH_KPC = 5.3  # Courteau et al. (2011), arXiv:1106.3564v1 abstract
M31_MAPPED_EXTENT_KPC = 22.0  # Courteau et al. (2011): structure mapped to 22 kpc along the major axis
MEAN_STELLAR_MASS_MSUN = (0.3, 0.6)  # assumption bracketing a present-day mass function
RELATIVE_SPEED_KMS = (200.0, 500.0, 900.0)  # assumption bracketing encounter speeds
CROSSING_RADII_SCALE_LENGTHS = (0.0, 1.0, 2.0)
IMPACT_PARAMETERS = {"physical_contact_2Rsun": 2 * RSUN_PC, "1_AU": AU_M / PC_M,
                     "100_AU": 100 * AU_M / PC_M, "1000_AU": 1000 * AU_M / PC_M}
V_CIRC_SUN_KMS = 233.4  # Drimmel & Poggio (2018) eq. 3, LSR circular velocity
R0_KPC = 8.122


def quantiles(values, qs=(2.5, 16, 50, 84, 97.5)):
    finite = np.asarray(values)[np.isfinite(values)]
    out = {"n_total": int(np.size(values)), "n_finite": int(finite.size)}
    if finite.size:
        out.update({f"q{q:g}": float(v) for q, v in zip(qs, np.percentile(finite, qs))})
    return out


def solar_clock():
    report = {"archives_sha256": {}, "tracks": {},
              "citation": "Dotter (2016) ApJS 222 8; Choi et al. (2016) ApJ 823 102; Dotter et al. (2026) "
                          "ApJS (arXiv:2602.22012); Bauer et al. (2025) ApJS",
              "license_note": "MIST website: (c) MIST, all rights reserved. Files kept local; derived values only."}
    for grid, archive in solar.ARCHIVES.items():
        report["archives_sha256"][archive] = solar.sha256(solar.MIST_HOME / archive)
    t0, t1 = solar.read_track("feh_p000"), solar.read_track("feh_p025")
    tracks = {"primary_interpolated_Z0.0185": solar.interpolate(t0, t1), "grid_feh_p000": t0, "grid_feh_p025": t1}
    for label, track in tracks.items():
        anchors = solar.anchors(track)
        entry = {"Z_init": track["Z_init"], "Y_init": track["Y_init"], "anchors_yr": anchors,
                 "present_sun_at_meteoritic_anchor": solar.present_sun(track, anchors["meteoritic"]),
                 "epochs": {}, "planets_adiabatic": {}}
        if "weight" in track:
            entry["interpolation_weight_toward_p025"] = track["weight"]
        for name, age in anchors.items():
            entry["epochs"][name] = solar.epochs(track, age)
            entry["planets_adiabatic"][name] = solar.planet_margins(track, age)
        report["tracks"][label] = entry
    primary = report["tracks"]["primary_interpolated_Z0.0185"]
    report["primary_anchor"] = ("meteoritic" if primary["present_sun_at_meteoritic_anchor"]["passed"]
                                else "luminosity_matched")
    return report


def galactic_clock():
    wu = np.load(RUNS / "wu2026_fiducial_n10000" / "ensemble.npz")
    dr4 = np.load(RUNS / "dr4_m31_only_n10000" / "primary" / "ensemble.npz")
    gyr = lambda key, d=wu: d[key] * TIME_UNIT_GYR
    return {
        "frozen_pre_dr4_wu2026": {
            "source": "runs/wu2026_fiducial_n10000 (tag pre-dr4-forecast-v1 configuration)",
            "first_pericentre_time_gyr": quantiles(gyr("first_pericentre_time")),
            "first_pericentre_distance_kpc": quantiles(wu["first_pericentre_distance"]),
            "merger_fraction": float(np.isfinite(wu["merge_time_MW-M31"]).mean()),
            "merge_time_gyr_conditional": quantiles(gyr("merge_time_MW-M31")),
            "lmc_mw_merge_time_gyr": quantiles(gyr("merge_time_LMC-MW")),
        },
        "dr4_m31_only_primary": {
            "source": "runs/dr4_m31_only_n10000/primary (approved retrospective convention)",
            "merger_flags": int(np.isfinite(dr4["merge_time_MW-M31"]).sum()), "n": int(dr4["merge_time_MW-M31"].size),
            "minimum_separation_kpc": quantiles(dr4["min_separation_MW-M31"]),
            "caveat": "Wempe & Laporte (arXiv:2612.35499v1) report MW foreground contamination of the DR4 M31 "
                      "proper motion; their foreground-corrected fit implies a nearly radial orbit. Not yet reviewed.",
        },
        "lmc_literature": {"source": "Cautun et al. (2019), arXiv:1809.09116v3 abstract",
                           "merge_time_gyr": "2.4 (+1.2/-0.8), 68% confidence; different model and definition"},
        "horizon_gyr": 10 * TIME_UNIT_GYR,
    }


def encounter_phase_fractions(galactic_arrays, epochs):
    peri, merge = galactic_arrays
    out = {}
    for anchor, ep in epochs.items():
        marks = {"luminosity_plus_10pct": ep["luminosity_plus_10pct"]["gyr_from_present"],
                 "terminal_main_sequence": ep["terminal_main_sequence"]["gyr_from_present"],
                 "rgb_tip": ep["rgb_tip"]["gyr_from_present"]}
        out[anchor] = {f"first_pericentre_before_{k}": float(np.mean(np.nan_to_num(peri, nan=np.inf) < t))
                       for k, t in marks.items()}
        out[anchor].update({f"merger_before_{k}": float(np.mean(np.nan_to_num(merge, nan=np.inf) < t))
                            for k, t in marks.items()})
        out[anchor]["denominator"] = "all 10,000 frozen-ensemble draws; censored draws count as not before"
    return out


def reader_question(peri_distance_kpc):
    m31 = WU2026["M31"]["m"][0] * 1e10 * MSUN_KG
    a_mw = (V_CIRC_SUN_KMS * 1e3) ** 2 / (R0_KPC * KPC_M)
    sun_gravity_1au = G_SI * MSUN_KG / AU_M**2
    galactic_tide_1au = (V_CIRC_SUN_KMS * 1e3) ** 2 / (R0_KPC * KPC_M) ** 2 * AU_M
    distance_now_kpc = 10 ** (WU2026["M31"]["dmod"][0] / 5 + 1) / 1e3
    rows = {}
    for label, d_kpc in [("now_heliocentric", distance_now_kpc)] + [
            (f"first_pericentre_{k}", peri_distance_kpc[k]) for k in ("q16", "q50", "q84")]:
        d = d_kpc * KPC_M
        tide_sun = 2 * G_SI * m31 * R0_KPC * KPC_M / d**3
        tide_earth = 2 * G_SI * m31 * AU_M / d**3
        rows[label] = {"distance_kpc": float(d_kpc),
                       "m31_tide_on_sun_over_mw_centripetal": float(tide_sun / a_mw),
                       "m31_tide_on_earth_sun_over_sun_gravity": float(tide_earth / sun_gravity_1au),
                       "m31_tide_on_earth_sun_over_mw_tide": float(tide_earth / galactic_tide_1au)}
    return {"assumptions": "M31 as a point mass of 1.3e12 Msun (Wu prior mean); maximal tidal geometry; "
                           "inside overlapping halos this overstates the tide (upper bound).",
            "mw_tide_on_earth_sun_over_sun_gravity": float(galactic_tide_1au / sun_gravity_1au),
            "rows": rows}


def stellar_encounters():
    rows = []
    for m_star in M31_STELLAR_MASS_MSUN:
        sigma0 = M31_DISK_FRACTION * m_star / (2 * np.pi * (M31_SCALE_LENGTH_KPC * 1e3) ** 2)  # Msun/pc^2
        for x in CROSSING_RADII_SCALE_LENGTHS:
            surface = sigma0 * np.exp(-x)
            for m_bar in MEAN_STELLAR_MASS_MSUN:
                column = surface / m_bar
                for v in RELATIVE_SPEED_KMS:
                    for label, b in IMPACT_PARAMETERS.items():
                        focus = 1 + 2 * G_PC * (1.0 + m_bar) / (b * v**2)
                        tau = column * np.pi * b**2 * focus
                        rows.append({"stellar_mass_msun": m_star, "radius_scale_lengths": x, "mean_star_msun": m_bar,
                                     "v_kms": v, "impact": label, "column_stars_per_pc2": column,
                                     "focusing": focus, "probability": float(-np.expm1(-tau))})
    summary = {}
    for label in IMPACT_PARAMETERS:
        probs = [r["probability"] for r in rows if r["impact"] == label]
        summary[label] = {"min": float(min(probs)), "max": float(max(probs))}
    return {"formula": "P = 1 - exp(-N pi b^2 [1 + 2G(M_sun + m)/(b v^2)]), one face-on crossing of the M31 disk",
            "inputs": {"stellar_mass": "Tamm et al. (2012) abstract", "disk_fraction": M31_DISK_FRACTION,
                       "scale_length_kpc": "Courteau et al. (2011) abstract, 5.3 +/- 0.5",
                       "mean_stellar_mass": "assumption 0.3-0.6 Msun", "speed": "assumption 200-900 km/s",
                       "inclination": "face-on; an inclined crossing multiplies N by 1/cos(i)"},
            "summary_by_impact_parameter": summary, "grid": rows}


def angular_size(radius_kpc=M31_MAPPED_EXTENT_KPC):
    out = {"radius_kpc": radius_kpc,
           "radius_source": "illustrative: Courteau et al. (2011) mapped M31 to 22 kpc along the major axis",
           "geometry": "2 arctan(R/D), face-on disk, D = MW-M31 center separation (Sun offset ignored)"}
    for label, path in (("frozen_pre_dr4_wu2026", RUNS / "wu2026_fiducial_n10000" / "ensemble.npz"),
                        ("dr4_m31_only_primary", RUNS / "dr4_m31_only_n10000" / "primary" / "ensemble.npz")):
        track = np.load(path)["mw_m31_separation_track"].astype(float)
        dt_gyr = 0.01 * TIME_UNIT_GYR
        rows = {}
        for t in (0, 1, 2, 3, 4, 5):
            k = int(round(t / dt_gyr))
            theta = np.degrees(2 * np.arctan(radius_kpc / track[:, k]))
            rows[f"{t}_gyr"] = quantiles(theta, (16, 50, 84))
        first_90 = []
        for row in track:
            hit = np.flatnonzero(np.degrees(2 * np.arctan(radius_kpc / row)) >= 90.0)
            first_90.append(hit[0] * dt_gyr if hit.size else np.nan)
        out[label] = {"n_tracks": int(track.shape[0]), "angular_diameter_deg": rows,
                      "first_time_reaching_90deg_gyr": quantiles(np.array(first_90), (16, 50, 84))}
    return out


def git(*args):
    return subprocess.run(["git", "-C", str(ROOT), *args], check=True, capture_output=True, text=True).stdout.strip()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    if git("status", "--porcelain", "--untracked-files=no"):
        parser.error("commit tracked changes before running")
    out = RUNS / "stage4_consequences"
    out.mkdir(exist_ok=False)
    report = {"protocol": "docs/stage3-4-protocol.md", "research_commit": git("rev-parse", "HEAD"),
              "started_utc": datetime.now(timezone.utc).isoformat(),
              "labels": "calculated unless marked literature-derived or illustrative"}
    report["solar_clock"] = solar_clock()
    primary = report["solar_clock"]["tracks"]["primary_interpolated_Z0.0185"]
    report["galactic_clock"] = galactic_clock()
    wu = np.load(RUNS / "wu2026_fiducial_n10000" / "ensemble.npz")
    report["encounter_phase_fractions"] = encounter_phase_fractions(
        (wu["first_pericentre_time"] * TIME_UNIT_GYR, wu["merge_time_MW-M31"] * TIME_UNIT_GYR), primary["epochs"])
    report["climate_clock_literature"] = {
        "source": "Graham et al. (2024), arXiv:2409.10714v1, sections II.4-II.5 and III",
        "scenarios_gyr": {"CK92_weathering_land_plants": 1.3, "KT17_weathering_land_plants": 1.8},
        "boundary": "Land-plant survival scenarios; not an all-life or human-habitability deadline."}
    peri = report["galactic_clock"]["frozen_pre_dr4_wu2026"]["first_pericentre_distance_kpc"]
    report["reader_question_tides"] = reader_question({"q16": peri["q16"], "q50": peri["q50"], "q84": peri["q84"]})
    report["stellar_encounters"] = stellar_encounters()
    report["angular_size"] = angular_size()
    report["completed_utc"] = datetime.now(timezone.utc).isoformat()
    (out / "report.json").write_text(json.dumps(report, indent=2, allow_nan=False), encoding="utf-8")
    print(f"Wrote {out / 'report.json'}")


if __name__ == "__main__":
    main()
