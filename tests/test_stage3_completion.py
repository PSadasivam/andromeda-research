"""Tests for Stage 3 batch 3 integrator options and analyses (docs/stage3-4-protocol.md)."""

import numpy as np
import pytest

from andromeda.configs import CONFIGS, factorial_config, SAWALA2025, WU2026
from andromeda.initial_conditions import build_initial_conditions, to_galactocentric
from andromeda.integrator import integrate
from andromeda.stage3 import (
    LEVELS, factorial_effects, kepler_initial_conditions, kepler_separation,
)


def _kepler_errors(dt):
    ics, period = kepler_initial_conditions()
    result = integrate(ics, t_end=period, dt=dt, softening=1e-3, merger_threshold=0.0, friction="none",
                       track_every=1, diagnostics=True)
    track = result["mw_m31_separation_track"][0].astype(float)
    times = np.arange(track.size) * dt
    sep_err = np.max(np.abs(track - kepler_separation(times, 300.0, 0.5, period)))
    energy_err = result["diag_max_relative_energy_error"][0]
    l0, l1 = result["diag_angular_momentum_initial"][0], result["diag_angular_momentum_final"][0]
    return sep_err, energy_err, np.linalg.norm(l1 - l0) / np.linalg.norm(l0)


def test_kepler_orbit_meets_preregistered_tolerances():
    sep_err, energy_err, l_err = _kepler_errors(0.001)
    assert sep_err <= 0.1
    assert energy_err <= 1e-5
    assert l_err <= 1e-10
    _, energy_err_half, _ = _kepler_errors(0.0005)
    assert 3.0 <= energy_err / energy_err_half <= 5.0


def test_event_radius_on_diagonal_reproduces_threshold_merger():
    ics = build_initial_conditions(CONFIGS["wu2026"], ["MW", "M31", "LMC", "M33"], 6)
    for radius in (10.0, 20.0):
        frozen = integrate(ics, merger_threshold=radius, dt=0.002)
        split = integrate(ics, merger_threshold=radius, satellite_threshold=radius, absorb_primary=False,
                          event_radii=(10.0, 20.0, 30.0), dt=0.002)
        np.testing.assert_array_equal(split[f"event_time_r{radius:g}"], frozen["merge_time_MW-M31"])
        assert np.all(np.isnan(split["absorbed_time_MW"]) & np.isnan(split["absorbed_time_M31"]))


def test_absorption_conserves_mass_and_momentum_but_stale_forces_do_not():
    ics = build_initial_conditions(CONFIGS["wu2026"], ["MW", "M31", "LMC", "M33"], 4)
    stale = integrate(ics, t_end=3.0, dt=0.002, diagnostics=True)
    assert np.isfinite(stale["absorbed_time_LMC"]).any()
    assert np.max(stale["diag_max_mass_error"]) <= 1e-12
    assert np.max(stale["diag_max_absorption_momentum_error"]) <= 1e-9
    assert np.any(stale["diag_merger_energy_jump"] != 0)
    # Upstream reuses pre-absorption forces for one half-kick; refreshing them restores conservation.
    assert np.max(stale["diag_max_momentum_error"]) > 1e-6
    fresh = integrate(ics, t_end=3.0, dt=0.002, diagnostics=True, refresh_after_merger=True)
    assert np.max(fresh["diag_max_momentum_error"]) <= 1e-9


def test_sampled_solar_transform_matches_astropy_per_sample():
    import astropy.units as u
    from astropy.coordinates import CartesianDifferential, Galactocentric, galactocentric_frame_defaults

    n = 4
    args = ("M31", np.full(n, 24.407), np.full(n, 45.9), np.full(n, -20.5), np.full(n, -301.0))
    solar = {"galcen_distance": np.array([8.122, 8.05, 8.19, 8.122]),
             "v_sun_x": np.array([12.9, 9.0, 16.0, 12.9]), "v_sun_y": np.array([245.6, 243.0, 248.0, 245.6]),
             "v_sun_z": np.array([7.78, 7.7, 7.9, 7.78]), "z_sun": np.array([20.8, 20.2, 21.4, 20.8])}
    pos, vel = to_galactocentric(*args, solar)
    fixed_pos, fixed_vel = to_galactocentric(*args)
    np.testing.assert_allclose(pos[0], fixed_pos[0], rtol=0, atol=1e-9)
    np.testing.assert_allclose(vel[0], fixed_vel[0], rtol=0, atol=1e-9)
    from andromeda.configs import SKY_COORDS_DEG
    from astropy.coordinates import Distance, SkyCoord
    ra, dec = SKY_COORDS_DEG["M31"]
    for k in range(n):
        sky = SkyCoord(ra=ra * u.deg, dec=dec * u.deg, distance=Distance(distmod=24.407 * u.mag),
                       pm_ra_cosdec=45.9 * u.uas / u.yr, pm_dec=-20.5 * u.uas / u.yr,
                       radial_velocity=-301.0 * u.km / u.s)
        with galactocentric_frame_defaults.set("v4.0"):
            frame = Galactocentric(
                galcen_distance=solar["galcen_distance"][k] * u.kpc, z_sun=solar["z_sun"][k] * u.pc,
                galcen_v_sun=CartesianDifferential([solar[f"v_sun_{c}"][k] for c in "xyz"] * u.km / u.s))
            gal = sky.transform_to(frame)
        np.testing.assert_allclose(pos[k], gal.cartesian.xyz.to_value(u.kpc), rtol=0, atol=1e-9)
        np.testing.assert_allclose(vel[k], gal.velocity.d_xyz.to_value(u.km / u.s), rtol=0, atol=1e-9)


def test_factorial_corners_are_the_published_configurations():
    assert factorial_config(0, 0, 0) == SAWALA2025
    assert factorial_config(1, 1, 1) == WU2026


def test_factorial_effects_and_shapley_sum_to_total_change():
    u = np.random.default_rng(1).random(400)
    a, b = u < 0.3, u > 0.7  # disjoint, so outcomes add: y = A*a + B*C*b
    flags = {lv: (bool(lv[0]) & a) | (bool(lv[1] and lv[2]) & b) for lv in LEVELS}
    effects = factorial_effects(flags, n_boot=50)
    total = 100 * (flags[1, 1, 1].mean() - flags[0, 0, 0].mean())
    assert effects["total_sawala_to_wu"]["percentage_points"] == pytest.approx(total)
    assert effects["shapley_sum_check_pp"] == pytest.approx(total)
    assert effects["shapley_A"]["percentage_points"] == pytest.approx(100 * a.mean())
    assert effects["shapley_B"]["percentage_points"] == pytest.approx(50 * b.mean())
    assert effects["shapley_C"]["percentage_points"] == pytest.approx(50 * b.mean())
    assert effects["AB"]["percentage_points"] == pytest.approx(0)
    assert effects["BC"]["percentage_points"] == pytest.approx(50 * b.mean())
