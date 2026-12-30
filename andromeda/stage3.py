"""Stage 3 batch 3 analyses (docs/stage3-4-protocol.md). Diagnostics only; never a forecast update."""

from itertools import product
from math import factorial

import numpy as np

from .configs import CONFIGS, WU2026
from .ensemble import wilson_interval
from .forecast import predict_grid
from .integrator import G, TIME_UNIT_GYR
from .robustness import paired_fraction

BOOTSTRAP_SEED = 20261229
LEVELS = tuple(product((0, 1), repeat=3))


# ---------- E1: validation ----------

def kepler_initial_conditions(m1=130.0, m2=100.0, a=300.0, e=0.5):
    """Two point masses at pericenter in their center-of-mass frame (kpc, km/s, 1e10 Msun)."""
    gm = G * (m1 + m2)
    r_p = a * (1 - e)
    v_p = np.sqrt(gm * (1 + e) / r_p)
    rel_pos, rel_vel = np.array([r_p, 0., 0.]), np.array([0., v_p, 0.])
    f1, f2 = m2 / (m1 + m2), m1 / (m1 + m2)
    ics = {
        "names": ["MW", "M31"],
        "positions": np.array([[-f1 * rel_pos, f2 * rel_pos]]),
        "velocities": np.array([[-f1 * rel_vel, f2 * rel_vel]]),
        "masses": np.array([[m1, m2]]), "concentrations": np.array([[10., 10.]]),
    }
    period = 2 * np.pi * np.sqrt(a**3 / gm)
    return ics, period


def kepler_separation(t, a, e, period):
    mean_anomaly = 2 * np.pi * np.asarray(t) / period
    ecc = mean_anomaly.copy()
    for _ in range(50):
        ecc -= (ecc - e * np.sin(ecc) - mean_anomaly) / (1 - e * np.cos(ecc))
    return a * (1 - e * np.cos(ecc))


def conservation_summary(result):
    """Final-time energy balance and maximum bookkeeping errors from `diagnostics=True` runs."""
    e0 = result["diag_energy_initial"]
    balance = (result["diag_energy_final"] - e0 - result["diag_friction_work"]
               - result["diag_merger_energy_jump"])
    rel_balance = np.abs(balance / e0)
    l_err = (np.linalg.norm(result["diag_angular_momentum_final"] - result["diag_angular_momentum_initial"], axis=-1)
             / result["diag_angular_momentum_scale"])
    out = {"n": int(e0.size)}
    for label, values in (("final_relative_energy_balance", rel_balance),
                          ("max_relative_energy_balance", result["diag_max_relative_energy_error"]),
                          ("max_momentum_error", result["diag_max_momentum_error"]),
                          ("max_mass_error", result["diag_max_mass_error"]),
                          ("final_angular_momentum_error", l_err)):
        out[label] = {"median": float(np.median(values)), "p99": float(np.percentile(values, 99)),
                      "max": float(np.max(values))}
    return out, rel_balance


def primary_orbital_energy(ics, softening):
    m1, m2 = ics["masses"][:, 0], ics["masses"][:, 1]
    dv = ics["velocities"][:, 1] - ics["velocities"][:, 0]
    dr = ics["positions"][:, 1] - ics["positions"][:, 0]
    mu = m1 * m2 / (m1 + m2)
    return 0.5 * mu * np.sum(dv**2, axis=-1) - G * m1 * m2 / np.sqrt(np.sum(dr**2, axis=-1) + softening**2)


# ---------- E2: factorial attribution ----------

def _signs(levels):
    return np.array([[2 * x - 1 for x in lv] for lv in levels], dtype=float)


EFFECTS = {"A": (0,), "B": (1,), "C": (2,), "AB": (0, 1), "AC": (0, 2), "BC": (1, 2), "ABC": (0, 1, 2)}


def _shapley_weights():
    """Per-cell weights so that Shapley value = weights @ cell means, for each factor."""
    weights = {}
    for k, factor in enumerate("ABC"):
        w = np.zeros(len(LEVELS))
        others = [j for j in range(3) if j != k]
        for subset in product((0, 1), repeat=2):
            size = sum(subset)
            coeff = factorial(size) * factorial(3 - size - 1) / factorial(3)
            with_k, without_k = [0, 0, 0], [0, 0, 0]
            for j, s in zip(others, subset):
                with_k[j] = without_k[j] = s
            with_k[k] = 1
            w[LEVELS.index(tuple(with_k))] += coeff
            w[LEVELS.index(tuple(without_k))] -= coeff
        weights[factor] = w
    return weights


def effect_weights():
    signs = _signs(LEVELS)
    weights = {}
    for name, idx in EFFECTS.items():
        contrast = np.prod(signs[:, idx], axis=1)
        weights[name] = contrast / 4.0  # mean(+) - mean(-), four cells on each side
    weights.update({f"shapley_{k}": v for k, v in _shapley_weights().items()})
    total = np.zeros(len(LEVELS))
    total[LEVELS.index((1, 1, 1))], total[LEVELS.index((0, 0, 0))] = 1, -1
    weights["total_sawala_to_wu"] = total
    return weights


def factorial_effects(flags, n_boot=2000, seed=BOOTSTRAP_SEED, chunk=100):
    """flags: dict level-tuple -> boolean merger flags on matched draws. Returns effects in pp."""
    y = np.stack([np.asarray(flags[lv], dtype=float) for lv in LEVELS])  # (8, n)
    n = y.shape[1]
    weights = effect_weights()
    names = list(weights)
    w = np.stack([weights[k] for k in names])  # (effects, 8)
    per_draw = w @ y  # (effects, n): each effect is linear in the per-draw outcomes
    point = per_draw.mean(axis=1)
    rng = np.random.default_rng(seed)
    boots = []
    for start in range(0, n_boot, chunk):
        idx = rng.integers(0, n, size=(min(chunk, n_boot - start), n))
        boots.append(per_draw[:, idx].mean(axis=2))
    boots = np.concatenate(boots, axis=1)
    lo, hi = np.percentile(boots, [2.5, 97.5], axis=1)
    out = {}
    for k, name in enumerate(names):
        out[name] = {
            "percentage_points": float(100 * point[k]),
            "bootstrap_95ci_percentage_points": [float(100 * lo[k]), float(100 * hi[k])],
            "material_screening_change": bool(abs(100 * point[k]) >= 5.0),
        }
    shapley_sum = sum(out[f"shapley_{f}"]["percentage_points"] for f in "ABC")
    out["shapley_sum_check_pp"] = shapley_sum
    out["method"] = (f"Paired bootstrap over draws, {n_boot} resamples, seed {seed}; "
                     "factorial effects are mean(+1) minus mean(-1) on +/-1 coding; "
                     "Shapley values average each factor's marginal change over all orders.")
    return out


def wilson_interval_pp(k, n):
    lo, hi = wilson_interval(k, n)
    return [100 * float(lo), 100 * float(hi)]


def cell_summary(result):
    key = "merge_time_MW-M31"
    flags = np.isfinite(result[key])
    n = flags.size
    out = {"merged": int(flags.sum()), "fraction": float(flags.mean())}
    for label, values in (("merge_time_gyr", result[key] * TIME_UNIT_GYR),
                          ("first_pericentre_time_gyr", result["first_pericentre_time"] * TIME_UNIT_GYR),
                          ("first_pericentre_distance_kpc", result["first_pericentre_distance"]),
                          ("lmc_mw_merge_time_gyr", result.get("merge_time_LMC-MW", np.full(n, np.nan)) * TIME_UNIT_GYR)):
        finite = values[np.isfinite(values)]
        out[label] = ({"n_finite": int(finite.size), **dict(zip(("q16", "median", "q84"),
                       map(float, np.percentile(finite, [16, 50, 84]))))} if finite.size else {"n_finite": 0})
    return out


# ---------- E4: event definition versus absorption ----------

EVENT_RADII = (10.0, 20.0, 30.0)


def definition_analysis(runs):
    """runs: dict (s, policy) -> result with event_time_r{e}; matched draws at the primary step."""
    table, definition, absorption, closest = {}, {}, {}, {}
    flag = lambda s, p, e: np.isfinite(runs[s, p][f"event_time_r{e:g}"])
    for (s, policy), result in runs.items():
        table[f"s{s:g}_{policy}"] = {f"e{e:g}": float(flag(s, policy, e).mean()) for e in EVENT_RADII}
        sep = result["min_separation_MW-M31"]
        closest[f"s{s:g}_{policy}"] = dict(zip(("q16", "median", "q84"), map(float, np.percentile(sep, [16, 50, 84]))))
        for e in (10.0, 30.0):
            definition[f"s{s:g}_{policy}_e{e:g}_vs_e20"] = paired_fraction(flag(s, policy, 20.0), flag(s, policy, e))
    policies = sorted({p for _, p in runs})
    for policy in policies:
        for e in EVENT_RADII:
            for s in (10.0, 30.0):
                absorption[f"e{e:g}_{policy}_s{s:g}_vs_s20"] = paired_fraction(flag(20.0, policy, e), flag(s, policy, e))
    decomposition = {}
    if {"signed", "nonnegative"} <= set(policies):
        # Batch-2 10-kpc friction interaction = friction effect at (s=10,e=10) minus at (s=20,e=20).
        fr = lambda s, e: 100 * (flag(s, "nonnegative", e).mean() - flag(s, "signed", e).mean())
        decomposition = {
            "friction_effect_pp": {f"s{s:g}_e{e:g}": float(fr(s, e)) for s in (10.0, 20.0, 30.0) for e in EVENT_RADII},
            "batch2_interaction_pp": float(fr(10.0, 10.0) - fr(20.0, 20.0)),
            "event_definition_part_pp": float(fr(20.0, 10.0) - fr(20.0, 20.0)),
            "absorption_part_pp": float(fr(10.0, 10.0) - fr(20.0, 10.0)),
            "note": "Path decomposition: change e at s=20 first, then s at e=10; the other order is also reported.",
            "alternative_order": {
                "absorption_part_pp": float(fr(10.0, 20.0) - fr(20.0, 20.0)),
                "event_definition_part_pp": float(fr(10.0, 10.0) - fr(10.0, 20.0)),
            },
        }
    return {"event_fractions": table, "event_definition_effects": definition,
            "absorption_effects": absorption, "friction_interaction_decomposition": decomposition,
            "untruncated_closest_approach_kpc": closest}


# ---------- E5: systematic floor ----------

WU_SIGMA = tuple(WU2026["M31"][k][1] for k in ("pmra", "pmdec"))
WU_MEAN = tuple(WU2026["M31"][k][0] for k in ("pmra", "pmdec"))
DR4_SYSTEMATIC_HALF_WIDTH = ((2.0 + 1.0) / 2, (4.0 + 5.0) / 2)  # arXiv:2612.04025v1 Table 4, uas/yr
RANDOM_SCALES = (1.0, 0.5, 0.25)
BANDS = {"primary_5_95": (0.05, 0.95), "secondary_10_90": (0.10, 0.90)}


def ellipse_grid(mean=WU_MEAN, sigma=WU_SIGMA, n_sigma=2.0, spacing=1.0):
    ra = np.arange(np.ceil(mean[0] - n_sigma * sigma[0]), mean[0] + n_sigma * sigma[0] + 1e-9, spacing)
    dec = np.arange(np.ceil(mean[1] - n_sigma * sigma[1]), mean[1] + n_sigma * sigma[1] + 1e-9, spacing)
    inside = (((ra[None, :] - mean[0]) / sigma[0]) ** 2 + ((dec[:, None] - mean[1]) / sigma[1]) ** 2) <= n_sigma**2
    return ra, dec, inside


def floor_metrics(pmra, pmdec, merged, box, reference=0.901):
    ra, dec, inside = ellipse_grid()
    out, min_neff = {}, np.inf
    for floor in (False, True):
        for k in RANDOM_SCALES:
            sigma = tuple(np.hypot(k * s, f if floor else 0.0) for s, f in zip(WU_SIGMA, DR4_SYSTEMATIC_HALF_WIDTH))
            frac, n_eff = predict_grid(pmra, pmdec, merged, ra, dec, sigma, box)
            p = frac[inside]
            if np.isnan(p).any():
                raise ValueError("hypothetical centers left the scan support")
            min_neff = min(min_neff, float(np.nanmin(n_eff[inside])))
            label = f"{'floor' if floor else 'no_floor'}_k{k:g}"
            out[label] = {"sigma_uas_per_yr": [float(s) for s in sigma]}
            for band, (lo, hi) in BANDS.items():
                out[label][f"unsettled_{band}"] = float(np.mean((p > lo) & (p < hi)))
            out[label]["median_abs_change_from_reference_pp"] = float(100 * np.median(np.abs(p - reference)))
    return out, min_neff, int(inside.sum())


def floor_limitation(metrics, band="primary_5_95"):
    key = f"unsettled_{band}"
    return metrics["floor_k0.25"][key] - metrics["no_floor_k0.25"][key]


def floor_analysis(scans, box, n_boot=200, seed=BOOTSTRAP_SEED):
    """scans: dict label -> (pmra, pmdec, merged) on matched draws. Bootstraps draws jointly."""
    labels = list(scans)
    point = {}
    for label in labels:
        metrics, min_neff, n_grid = floor_metrics(*scans[label], box)
        point[label] = {"metrics": metrics, "min_n_eff": min_neff, "n_grid_centers": n_grid,
                        "limitation": {b: floor_limitation(metrics, b) for b in BANDS}}
    rng = np.random.default_rng(seed)
    n = len(scans[labels[0]][0])
    boot = {label: {b: [] for b in BANDS} for label in labels}
    diff = {b: [] for b in BANDS}
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        lim = {}
        for label in labels:
            ra, dec, merged = (np.asarray(a)[idx] for a in scans[label])
            metrics, _, _ = floor_metrics(ra, dec, merged, box)
            lim[label] = {b: floor_limitation(metrics, b) for b in BANDS}
            for b in BANDS:
                boot[label][b].append(lim[label][b])
        if len(labels) == 2:
            for b in BANDS:
                diff[b].append(lim[labels[1]][b] - lim[labels[0]][b])
    result = {"scans": point, "bootstrap": {"n": n_boot, "seed": seed}}
    for label in labels:
        for b in BANDS:
            lo, hi = np.percentile(boot[label][b], [2.5, 97.5])
            value = point[label]["limitation"][b]
            point[label]["limitation"][f"{b}_95ci"] = [float(lo), float(hi)]
            point[label]["limitation"][f"{b}_material"] = bool(value >= 0.05 and (lo > 0 or hi < 0))
    if len(labels) == 2:
        result["halo_dependence"] = {}
        for b in BANDS:
            value = point[labels[1]]["limitation"][b] - point[labels[0]]["limitation"][b]
            lo, hi = np.percentile(diff[b], [2.5, 97.5])
            result["halo_dependence"][b] = {
                "difference": float(value), "95ci": [float(lo), float(hi)],
                "material": bool(abs(value) >= 0.05 and (lo > 0 or hi < 0)),
                "definition": f"L({labels[1]}) - L({labels[0]})",
            }
    return result


def scan_box(config="wu2026_m31pm_scan"):
    spec = CONFIGS[config]["M31"]
    return (tuple(spec["pmra"][1:]), tuple(spec["pmdec"][1:]))
