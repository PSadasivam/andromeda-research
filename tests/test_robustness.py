"""Regression tests for isolated Stage 3 experiments and paired inference."""

from copy import deepcopy

import numpy as np
import pytest

from andromeda.configs import CONFIGS
from andromeda.initial_conditions import build_initial_conditions
from andromeda.integrator import dynamical_friction, integrate, nfw_halo_properties
from andromeda.robustness import compare, numerical_gate, paired_continuous, paired_fraction, paired_interaction


@pytest.mark.parametrize("separation", [25.0, 100.0])
def test_nonnegative_log_removes_injection_and_preserves_pair_momentum(separation):
    pos = np.array([[[0., 0., 0.], [separation, 0., 0.]]])
    vel = np.array([[[0., 0., 0.], [0., 100., 0.]]])
    mass = np.array([[130., 100.]])
    conc = np.array([[10., 10.]])
    halo = nfw_halo_properties(mass, conc)
    args = (pos, vel, mass, conc, *halo, "proportional")
    signed = dynamical_friction(*args)
    clipped = dynamical_friction(*args, coulomb_log="nonnegative")
    power = lambda acceleration: np.sum(mass[:, :, None] * vel * acceleration)
    np.testing.assert_allclose(np.sum(mass[:, :, None] * clipped, axis=1), 0, atol=1e-10)
    if separation == 25:
        assert power(signed) > 0
        np.testing.assert_array_equal(clipped, 0)
    else:
        assert power(clipped) < 0
        np.testing.assert_array_equal(signed, clipped)


def test_integrator_policy_is_explicit_and_default_is_unchanged():
    ics = build_initial_conditions(CONFIGS["wu2026"], ["MW", "M31"], 2)
    default = integrate(ics, t_end=0.01)
    explicit = integrate(ics, t_end=0.01, coulomb_log="signed")
    for key in default:
        if isinstance(default[key], np.ndarray):
            np.testing.assert_array_equal(default[key], explicit[key])
    with pytest.raises(ValueError, match="Coulomb"):
        integrate(ics, t_end=0.01, coulomb_log="typo")


def test_paired_fraction_uses_discordant_pairs_and_direction():
    reference = np.array([True, False, False, True])
    variant = np.array([True, True, True, False])
    result = paired_fraction(reference, variant)
    assert result["gains"] == 2 and result["losses"] == 1
    assert result["delta_percentage_points"] == 25
    reversed_result = paired_fraction(variant, reference)
    np.testing.assert_allclose(reversed_result["delta_95ci_percentage_points"],
                               -np.array(result["delta_95ci_percentage_points"])[::-1])


def test_no_discordant_pairs_does_not_imply_zero_uncertainty():
    flags = np.ones(1000, dtype=bool)
    lo, hi = paired_fraction(flags, flags)["delta_95ci_percentage_points"]
    expected = 100 * (1 - 0.0125 ** (1 / 1000))
    assert hi == pytest.approx(expected)
    assert lo == pytest.approx(-expected)


def test_paired_continuous_reports_common_and_censored_denominators():
    result = paired_continuous(np.array([1., 2., np.nan, np.nan]),
                               np.array([1.5, np.nan, 3., np.nan]))
    assert result["n_common_finite"] == 1
    assert result["n_reference_only_finite"] == result["n_variant_only_finite"] == 1
    assert result["median_delta"] == result["p95_absolute_delta"] == 0.5


def test_unmatched_draws_are_rejected():
    run = {"names": ["MW", "M31"], "t_end": 10., "observables": {"MW_m": np.array([1., 2.])}}
    variant = deepcopy(run)
    variant["observables"]["MW_m"][0] += 1
    with pytest.raises(ValueError, match="identical observable"):
        compare(run, variant)


def test_numerical_screen_cannot_pass_without_common_outcomes():
    comparison = {
        "merger_fraction": {"delta_95ci_percentage_points": [-0.5, 0.5]},
        "common_merger_time_gyr": {"n_common_finite": 0},
        "first_pericentre_distance_kpc": {"n_common_finite": 0},
    }
    assert not numerical_gate(comparison)["passed"]


@pytest.mark.parametrize("time_p95,expected", [(0.2, True), (0.2001, False)])
def test_numerical_screen_enforces_time_tail_tolerance(time_p95, expected):
    comparison = {
        "merger_fraction": {"delta_95ci_percentage_points": [-0.5, 0.5]},
        "common_merger_time_gyr": {
            "n_common_finite": 10, "median_absolute_delta": 0.05, "p95_absolute_delta": time_p95,
        },
        "first_pericentre_distance_kpc": {
            "n_common_finite": 10, "median_absolute_delta": 1., "p95_absolute_delta": 5.,
        },
    }
    assert numerical_gate(comparison)["passed"] is expected


def test_interaction_retains_pairing_and_contrast_direction():
    rs = np.array([True, False, True, False])
    rn = np.array([False, True, True, False])
    vs = np.array([False, True, False, False])
    vn = np.array([True, False, True, False])
    result = paired_interaction(rs, rn, vs, vn)
    assert result["contrast_counts"] == {"-2": 1, "-1": 0, "0": 1, "1": 1, "2": 1}
    assert result["interaction_percentage_points"] == 25
    assert result["nonzero_sample_indices"] == [0, 1, 2]
    assert result["nonzero_sample_contrasts"] == [2, -2, 1]
    reversed_result = paired_interaction(vs, vn, rs, rn)
    np.testing.assert_allclose(reversed_result["interaction_95ci_percentage_points"],
                               -np.array(result["interaction_95ci_percentage_points"])[::-1])


def test_no_observed_interaction_retains_sampling_uncertainty():
    flags = np.ones(1000, dtype=bool)
    result = paired_interaction(flags, flags, flags, flags)
    lo, hi = result["interaction_95ci_percentage_points"]
    expected = 300 * (1 - 0.00625 ** (1 / 1000))
    assert lo == pytest.approx(-expected)
    assert hi == pytest.approx(expected)


def test_interaction_rejects_unpaired_shapes():
    with pytest.raises(ValueError, match="same-length"):
        paired_interaction(np.ones(2, dtype=bool), np.ones(3, dtype=bool),
                           np.ones(2, dtype=bool), np.ones(2, dtype=bool))


def test_comparison_records_changed_realization_ids():
    reference = {
        "names": ["MW", "M31"], "t_end": 10., "observables": {"MW_m": np.array([1., 2., 3.])},
        "merge_time_MW-M31": np.array([np.nan, 2., 3.]),
        "first_pericentre_time": np.ones(3), "first_pericentre_distance": np.ones(3),
        "min_separation_MW-M31": np.ones(3),
    }
    variant = deepcopy(reference)
    variant["merge_time_MW-M31"] = np.array([1., 2., np.nan])
    fraction = compare(reference, variant, include_sample_ids=True)["merger_fraction"]
    assert fraction["gained_sample_indices"] == [0]
    assert fraction["lost_sample_indices"] == [2]
