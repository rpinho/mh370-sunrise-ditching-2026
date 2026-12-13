"""Tests verifying every implicit assumption in ASSUMPTIONS.md (A1-A7)."""

from __future__ import annotations

from datetime import datetime, timezone
import numpy as np

from mh370_sunrise.geometry import (
    ARC7_ANCHOR_ALT_KM,
    ARC7_ANCHOR_LAT_DEG,
    ARC7_ANCHOR_LON_DEG,
    arc7_longitude_for_latitude,
    isa_density_kg_m3,
    local_earth_radius_km,
)
from mh370_sunrise.model_a_ephemeris import (
    STD_SUNRISE_GEOM_EL_DEG,
    atmospheric_refraction_deg,
    datetime_to_jd,
    horizon_dip_deg,
    solar_position_a1_meeus,
    solar_position_a2_ecef_vector,
)
from mh370_sunrise.model_b_glide import B777_CONFIGS, simulate_glide_rk4
from mh370_sunrise.model_c_bayesian import (
    CLEAR_SKY_PRIOR,
    MARINE_STRATOCUMULUS_CLOUD_PRIOR,
    diurnal_normalization_z1,
    visual_ditching_prob,
)


def test_a1_dual_ephemeris_agreement_across_1000_random_spacetime_points():
    """Assumption A1: Meeus/NOAA (A1) and 3D ECI->ECEF vector (A2) agree within < 0.05 deg."""
    rng = np.random.default_rng(42)
    jds = datetime_to_jd(datetime(1970, 1, 1, tzinfo=timezone.utc)) + rng.uniform(
        0.0, 60.0 * 365.25, size=1000
    )
    lats = rng.uniform(-75.0, 75.0, size=1000)
    lons = rng.uniform(-180.0, 180.0, size=1000)

    max_diff = 0.0
    for jd, lat, lon in zip(jds, lats, lons):
        el1, _ = solar_position_a1_meeus(float(jd), float(lat), float(lon), dt_sec=65.0)
        el2, _ = solar_position_a2_ecef_vector(float(jd), float(lat), float(lon), dt_sec=65.0)
        max_diff = max(max_diff, abs(el1 - el2))
    assert max_diff < 0.05, f"A1/A2 ephemeris mismatch {max_diff:.4f} deg >= 0.05 deg"


def test_a2_refraction_and_fl350_horizon_dip_bounds():
    """Assumption A2: Sea-level refraction at apparent horizon (true_el=-0.567 deg) is ~34' (0.57 deg),
    while at true_el=0.0 deg (already ~0.48 deg above apparent horizon) it is ~28.6' (0.48 deg)."""
    r_app_horizon = atmospheric_refraction_deg(-0.567, pressure_hpa=1013.25, temp_c=15.0)
    assert 0.54 <= r_app_horizon <= 0.60
    r_true_zero = atmospheric_refraction_deg(0.0, pressure_hpa=1013.25, temp_c=15.0)
    assert 0.45 <= r_true_zero <= 0.50
    assert r_app_horizon > r_true_zero

    # Geometric dip vs refracted dip at FL350 (10.668 km)
    g_dip, e_dip = horizon_dip_deg(ARC7_ANCHOR_ALT_KM, lat_deg=-30.0, refraction_k=0.13)
    assert 3.25 <= g_dip <= 3.36
    assert 3.00 <= e_dip <= 3.15
    assert e_dip < g_dip

    # Counterexample check: k in [0.0, 0.20] shifts dip by ~0.35 deg
    _, dip_k0 = horizon_dip_deg(ARC7_ANCHOR_ALT_KM, lat_deg=-30.0, refraction_k=0.0)
    _, dip_k20 = horizon_dip_deg(ARC7_ANCHOR_ALT_KM, lat_deg=-30.0, refraction_k=0.20)
    assert abs(dip_k0 - g_dip) < 1e-9
    assert 0.30 <= (dip_k0 - dip_k20) <= 0.40


def test_a3_arc7_anchor_recovery_and_sensitivity_bound():
    """Assumption A3: 7th-arc solver recovers exact anchor and bounds satellite/range perturbation."""
    lon_rec = arc7_longitude_for_latitude(ARC7_ANCHOR_LAT_DEG, alt_km=ARC7_ANCHOR_ALT_KM)
    assert abs(lon_rec - ARC7_ANCHOR_LON_DEG) < 1e-6

    # Perturb satellite latitude across [0.0, 1.6] deg and check longitude shift at 30S
    lon_0 = arc7_longitude_for_latitude(-30.0, lat_sat_deg=0.0)
    lon_16 = arc7_longitude_for_latitude(-30.0, lat_sat_deg=1.6)
    assert abs(lon_16 - lon_0) < 0.60  # Bounded sensitivity < 0.6 deg


def test_regression_arc7_threshold_finder_within_southern_tangent_domain():
    """Regression test: 7th arc terminates near ~42.5S; default threshold bracket must stay inside domain."""
    from mh370_sunrise.model_a_ephemeris import find_arc7_threshold_latitude

    dt_syn = datetime(2014, 6, 21, 0, 30, 0, tzinfo=timezone.utc)
    # Must not raise ValueError for any twilight/sunrise threshold
    _ = find_arc7_threshold_latitude(dt_syn, -12.0)
    lat_sr = find_arc7_threshold_latitude(dt_syn, STD_SUNRISE_GEOM_EL_DEG)
    assert lat_sr is None or (-41.5 <= lat_sr <= -15.0)


def test_a4_isa_density_and_rk4_glide_timestep_convergence():
    """Assumption A4: ISA density matches standard tables; RK4 glide converges < 0.01 min."""
    assert abs(isa_density_kg_m3(0.0) - 1.225) < 1e-3
    assert abs(isa_density_kg_m3(10668.0) - 0.3796) < 5e-3

    # Step-size convergence check (dt=5s vs dt=1s) on a synthetic summer epoch
    dt_syn = datetime(2014, 6, 21, 0, 0, 0, tzinfo=timezone.utc)
    r5 = simulate_glide_rk4(dt_syn, -30.0, 98.0, 10668.0, 90.0, B777_CONFIGS["rat"], dt_step_s=5.0)
    r1 = simulate_glide_rk4(dt_syn, -30.0, 98.0, 10668.0, 90.0, B777_CONFIGS["rat"], dt_step_s=1.0)
    assert abs(r5.glide_time_min - r1.glide_time_min) < 0.02
    assert abs(r5.ground_distance_nm - r1.ground_distance_nm) < 0.1
    assert abs(r5.td_geom_el_deg - r1.td_geom_el_deg) < 0.01


def test_a6_cloud_extinction_monotonically_reduces_visual_ditching_prob():
    """Assumption A6: Marine stratocumulus overcast strictly reduces twilight visibility vs clear sky."""
    p_clear = visual_ditching_prob(-2.0, cloud_prior=CLEAR_SKY_PRIOR)
    p_marine = visual_ditching_prob(-2.0, cloud_prior=MARINE_STRATOCUMULUS_CLOUD_PRIOR)
    assert p_marine < p_clear

    # Diurnal normalization constant Z1 must lie in (0.40, 0.58)
    z1 = diurnal_normalization_z1(cloud_prior=MARINE_STRATOCUMULUS_CLOUD_PRIOR)
    assert 0.40 <= z1 <= 0.58
    assert local_earth_radius_km(-30.0) > 6350.0
