"""Paired Stage 3 diagnostics; never an update to the frozen observational forecast."""

import numpy as np
from scipy.stats import beta

from .integrator import TIME_UNIT_GYR

SCENARIOS = {
    "baseline": {},
    "half_step": {"dt": 0.0005},
    "quarter_step": {"dt": 0.00025},
    "threshold_10": {"merger_threshold": 10.0},
    "threshold_30": {"merger_threshold": 30.0},
    "softening_10": {"softening": 10.0},
    "softening_30": {"softening": 30.0},
    "nonnegative_log": {"coulomb_log": "nonnegative"},
}


def finite_summary(values):
    values = np.asarray(values)
    finite = values[np.isfinite(values)]
    summary = {"n_total": int(values.size), "n_finite": int(finite.size),
               "n_censored_or_undefined": int(values.size - finite.size)}
    if finite.size:
        q16, median, q84 = np.percentile(finite, [16, 50, 84])
        summary.update(q16=float(q16), median=float(median), q84=float(q84))
    return summary


def paired_fraction(reference, variant):
    """Conservative 95% difference interval: two 97.5% exact marginal intervals."""
    reference, variant = np.asarray(reference), np.asarray(variant)
    if (reference.ndim != 1 or variant.shape != reference.shape or reference.size < 2
            or reference.dtype != bool or variant.dtype != bool):
        raise ValueError("paired merger flags must be same-length boolean vectors with n >= 2")
    n = reference.size
    gains = int((~reference & variant).sum())
    losses = int((reference & ~variant).sum())

    def interval(k):
        lo = 0.0 if k == 0 else float(beta.ppf(0.0125, k, n - k + 1))
        hi = 1.0 if k == n else float(beta.ppf(0.9875, k + 1, n - k))
        return lo, hi

    gain_lo, gain_hi = interval(gains)
    loss_lo, loss_hi = interval(losses)
    delta_pp = 100.0 * (gains - losses) / n
    return {
        "n_pairs": int(n), "gains": gains, "losses": losses,
        "discordant": gains + losses, "delta_percentage_points": delta_pp,
        "delta_95ci_percentage_points": [100 * (gain_lo - loss_hi), 100 * (gain_hi - loss_lo)],
        "interval_method": "Bonferroni: 97.5% Clopper-Pearson intervals for paired gain/loss events",
        "material_screening_change": abs(delta_pp) >= 5.0,
    }


def paired_continuous(reference, variant):
    reference, variant = np.asarray(reference), np.asarray(variant)
    if reference.ndim != 1 or variant.shape != reference.shape:
        raise ValueError("paired continuous outcomes must be same-length vectors")
    common = np.isfinite(reference) & np.isfinite(variant)
    delta = variant[common] - reference[common]
    summary = {"n_pairs": int(reference.size), "n_common_finite": int(common.sum()),
               "n_reference_only_finite": int((np.isfinite(reference) & ~np.isfinite(variant)).sum()),
               "n_variant_only_finite": int((~np.isfinite(reference) & np.isfinite(variant)).sum())}
    if delta.size:
        summary.update(
            median_delta=float(np.median(delta)),
            median_absolute_delta=float(np.median(np.abs(delta))),
            p95_absolute_delta=float(np.percentile(np.abs(delta), 95)),
        )
    return summary


def compare(reference, variant):
    if reference["names"] != variant["names"] or reference["t_end"] != variant["t_end"]:
        raise ValueError("paired runs must use the same galaxies and horizon")
    left, right = reference["observables"], variant["observables"]
    if left.keys() != right.keys() or any(not np.array_equal(left[k], right[k]) for k in left):
        raise ValueError("paired numerical experiments require identical observable draws")
    key = "merge_time_MW-M31"
    return {
        "merger_fraction": paired_fraction(np.isfinite(reference[key]), np.isfinite(variant[key])),
        "common_merger_time_gyr": paired_continuous(
            reference[key] * TIME_UNIT_GYR, variant[key] * TIME_UNIT_GYR),
        "first_pericentre_time_gyr": paired_continuous(
            reference["first_pericentre_time"] * TIME_UNIT_GYR,
            variant["first_pericentre_time"] * TIME_UNIT_GYR),
        "first_pericentre_distance_kpc": paired_continuous(
            reference["first_pericentre_distance"], variant["first_pericentre_distance"]),
        "minimum_separation_kpc": paired_continuous(
            reference["min_separation_MW-M31"], variant["min_separation_MW-M31"]),
    }


def numerical_gate(comparison):
    """The preregistered half-step versus quarter-step screen, not physical validation."""
    lo, hi = comparison["merger_fraction"]["delta_95ci_percentage_points"]
    time = comparison["common_merger_time_gyr"]
    distance = comparison["first_pericentre_distance_kpc"]
    checks = {"fraction_interval_within_1pp": lo > -1.0 and hi < 1.0}
    for label, summary, median_limit, p95_limit in (
        ("common_merger_time", time, 0.05, 0.2),
        ("common_pericentre_distance", distance, 1.0, 5.0),
    ):
        checks[label] = (
            summary["median_absolute_delta"] <= median_limit
            and summary["p95_absolute_delta"] <= p95_limit
        ) if summary["n_common_finite"] else None
    return {"passed": all(value is True for value in checks.values()), "checks": checks}
