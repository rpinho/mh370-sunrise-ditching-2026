"""Tests for pre-unblinding historical controls, >=4,000-trial swarm, and model invariants."""

from __future__ import annotations

from datetime import datetime, timezone

from mh370_sunrise.controls import run_historical_controls, run_synthetic_and_null_swarm
from mh370_sunrise.model_b_glide import B777_CONFIGS, simulate_glide_rk4
from mh370_sunrise.model_c_bayesian import score_bayesian_compatibility


def test_historical_controls_all_pass():
    """All 4 historical controls (US1549, ET961, ALM980, AF447) must pass pre-registered gates."""
    controls = run_historical_controls()
    assert len(controls) == 4
    by_name = {c.name: c for c in controls}
    for name, res in by_name.items():
        assert res.passed, f"Historical control {name} failed: {res}"
    # Verify expected physical solar elevations
    assert 11.0 <= by_name["US1549"].geom_el_a1_deg <= 15.0
    assert 35.0 <= by_name["ET961"].geom_el_a1_deg <= 48.0
    assert by_name["AF447"].geom_el_a1_deg < -40.0


def test_synthetic_and_null_swarm_4500_trials():
    """Pre-unblinding 4,500-trial swarm must recover injections and calibrate nulls."""
    swarm = run_synthetic_and_null_swarm(
        n_injections=1500, n_shuffled_epoch=1500, n_shifted_lon=1500, seed=20140308
    )
    assert swarm["total_trials"] == 4500
    assert swarm["gate_passed"] is True
    assert swarm["injection_tpr_h1"] >= 0.95
    assert swarm["injection_fpr_h0"] <= 0.05
    assert swarm["injection_lat_recovery_rms_deg"] < 0.15


def test_glide_drag_ordering_invariant():
    """Higher L/D configuration must produce strictly longer air glide distance from FL350."""
    dt_syn = datetime(2014, 6, 21, 0, 0, 0, tzinfo=timezone.utc)
    dists = []
    for name in ["high_drag", "flaps_ditching", "rat", "clean"]:
        r = simulate_glide_rk4(dt_syn, -34.0, 94.0, 10668.0, 90.0, B777_CONFIGS[name], wind_scale=0.0)
        dists.append(r.air_distance_nm)
    assert dists[0] < dists[1] < dists[2] < dists[3]


def test_bayesian_monotonicity_with_solar_elevation():
    """Log-Bayes factor for sunrise ditching must increase monotonically with solar elevation."""
    els = [-18.0, -12.0, -6.0, -2.0, 0.0, 4.0, 12.0]
    bfs = [score_bayesian_compatibility(el).ln_bf_light_only for el in els]
    for a, b in zip(bfs, bfs[1:]):
        assert b > a
