"""Tests for the pre-DR4 forecast tools."""

import numpy as np
import pytest

from andromeda import forecast as fc
from andromeda.configs import CONFIGS
from andromeda.initial_conditions import sample_observables

BOX = ((0.0, 80.0), (-50.0, 10.0))


def test_scan_changes_only_m31_proper_motion():
    fiducial = sample_observables(CONFIGS["wu2026"], 200)
    scan = sample_observables(CONFIGS["wu2026_m31pm_scan"], 200)
    for key, values in fiducial.items():
        if key in (("M31", "pmra"), ("M31", "pmdec")):
            mean, sigma = CONFIGS["wu2026"]["M31"][key[1]]
            assert scan[key].min() >= mean - 5 * sigma and scan[key].max() <= mean + 5 * sigma
            assert scan[key].std() > 2 * sigma
        else:
            np.testing.assert_array_equal(scan[key], values)


def test_reweighting_recovers_known_fraction():
    rng = np.random.default_rng(1)
    n = 200_000
    pmra, pmdec = rng.uniform(*BOX[0], n), rng.uniform(*BOX[1], n)
    merged = pmra < 40.0
    centre_on_edge = fc.predict_point(pmra, pmdec, merged, (40.0, -20.0), (8.0, 6.0), BOX)
    assert abs(centre_on_edge["fraction"] - 0.5) < 3 * centre_on_edge["se"]
    far_side = fc.predict_point(pmra, pmdec, merged, (60.0, -20.0), (8.0, 6.0), BOX)
    assert far_side["fraction"] == 0.0


def test_centres_whose_prior_leaves_the_box_are_undefined():
    rng = np.random.default_rng(2)
    pmra, pmdec = rng.uniform(*BOX[0], 1000), rng.uniform(*BOX[1], 1000)
    frac, _ = fc.predict_grid(pmra, pmdec, np.ones(1000, bool), [5.0, 40.0], [-20.0], (8.0, 6.0), BOX)
    assert np.isnan(frac[0, 0]) and frac[0, 1] == 1.0


@pytest.mark.parametrize("p, expected", [(0.951, "raise"), (0.95, "unchanged"), (0.852, "unchanged"),
                                         (0.851, "lower"), (0.30, "lower"), (1.0, "raise")])
def test_classify_uses_five_point_threshold(p, expected):
    assert fc.classify(p) == expected


def test_zero_transverse_velocity_point():
    speed, zero = fc.transverse_speed_model()
    assert speed(*zero) < 1e-6
    assert speed(*fc.MEASUREMENTS["Wu et al. 2025 (2026 forecast input)"]) > speed(*zero)


def test_retrospective_conventions_preserve_centres_and_distinct_error_ordering():
    from scripts.run_dr4_update import uncertainty_conventions

    conventions = uncertainty_conventions()
    expected = {
        "primary": (np.sqrt(22.5), np.sqrt(110.5)),
        "sensitivity_sidewise_average": (
            (np.sqrt(53) + np.sqrt(5)) / 2, (np.sqrt(305) + np.sqrt(29)) / 2),
        "sensitivity_larger_side": (np.sqrt(53), np.sqrt(305)),
    }
    for name, sigmas in expected.items():
        assert conventions[name]["pmra"] == pytest.approx((19, sigmas[0]))
        assert conventions[name]["pmdec"] == pytest.approx((-68, sigmas[1]))


@pytest.mark.parametrize("count,category,borderline,coin_flip", [
    (9510, "raise", True, False), (8510, "lower", True, False),
    (9010, "unchanged", False, False), (4999, "lower", False, True),
])
def test_retrospective_update_keeps_frozen_decision_rule(count, category, borderline, coin_flip):
    from scripts.run_dr4_update import decision_summary

    decision = decision_summary(count, 10000)
    assert decision["category"] == category
    assert decision["borderline"] is borderline
    assert decision["coin_flip_or_worse"] is coin_flip
    p = count / 10000
    assert decision["combined_sampling_se"] == pytest.approx(
        np.sqrt((p * (1 - p) + 0.901 * 0.099) / 10000))
    assert decision["map_prediction"] is None


def test_dr4_pairing_rejects_an_unintended_m33_change():
    from copy import deepcopy
    from scripts.run_dr4_update import uncertainty_conventions, validate_observables

    original = CONFIGS["wu2026"]
    params = deepcopy(original)
    params["M31"].update(uncertainty_conventions()["primary"])
    before = sample_observables(original, 100)
    after = sample_observables(params, 100)
    reference = {f"obs_{g}_{k}": v for (g, k), v in before.items()}

    class Archive(dict):
        @property
        def files(self):
            return list(self)

    result = {"metadata": {"n_samples": 100, "parameters": params},
              "observables": {f"{g}_{k}": v for (g, k), v in after.items()}}
    validate_observables(result, Archive(reference), original)
    result["observables"]["M33_pmra"][0] += 1
    with pytest.raises(AssertionError):
        validate_observables(result, Archive(reference), original)


def test_public_pericentre_summary_converts_code_time_and_preserves_censoring():
    from scripts.plot_dr4_update import pericentre_summary

    entry = {"metadata": {"time_unit_gyr": 0.5}, "summary": {
        "n_samples": 10, "first_pericentre_distance_kpc": {"median": 2, "n": 8},
        "first_pericentre_time_code_units": {"median": 4, "n": 8},
    }}
    result = pericentre_summary(entry)
    assert result["median_time_gyr"] == 2
    assert result["median_distance_ly"] == pytest.approx(6523.127554, rel=1e-8)
    assert result["n_finite"] == 8 and result["n_undefined_or_censored"] == 2
    entry["summary"]["first_pericentre_time_code_units"] = None
    with pytest.raises(ValueError, match="nonempty"):
        pericentre_summary(entry)


def test_pericentre_schematic_uses_common_scale_for_galaxy_centres_and_brackets():
    import matplotlib.pyplot as plt
    from scripts.plot_dr4_update import pericentre_figure

    data = {"rows": [
        {"pericentre": {"median_distance_kpc": 25, "median_distance_ly": 81539}},  # us-english: ignore (data key)
        {"pericentre": {"median_distance_kpc": 700, "median_distance_ly": 2283094}},  # us-english: ignore (data key)
    ]}
    fig = pericentre_figure(data)
    try:
        ax = fig.axes[0]
        bars = [line for line in ax.lines if line.get_gid()]
        lengths = [np.diff(line.get_xdata())[0] for line in bars]
        assert lengths == [25, 700]
        centres = [patch.center for patch in ax.patches if patch.width == 8]
        assert [centres[1][0] - centres[0][0], centres[3][0] - centres[2][0]] == lengths
        pixels = [np.diff(ax.transData.transform([[0, 0], [length, 0]])[:, 0])[0]
                  for length in lengths]
        assert pixels[1] / pixels[0] == pytest.approx(28)
    finally:
        plt.close(fig)
