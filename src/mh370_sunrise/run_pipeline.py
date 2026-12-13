"""End-to-end deterministic runner for Lead #52: MH370 Sunrise Ditching Hypothesis."""

from __future__ import annotations

from dataclasses import asdict
from datetime import datetime, timezone
import json
from pathlib import Path
import numpy as np

from .controls import run_historical_controls, run_synthetic_and_null_swarm
from .geometry import ARC7_ANCHOR_ALT_KM, arc7_locus, arc7_longitude_for_latitude
from .model_a_ephemeris import (
    CIVIL_TWILIGHT_EL_DEG,
    NAUTICAL_TWILIGHT_EL_DEG,
    STD_SUNRISE_GEOM_EL_DEG,
    evaluate_solar_point,
    find_arc7_threshold_latitude,
    horizon_dip_deg,
)
from .model_b_glide import B777_CONFIGS, compute_reachability_envelope, optimize_sunrise_heading
from .model_c_bayesian import (
    CLEAR_SKY_PRIOR,
    MARINE_STRATOCUMULUS_CLOUD_PRIOR,
    score_bayesian_compatibility,
)


def run_unblinded_analysis(output_path: Path | None = None) -> dict[str, object]:
    """
    1. Run pre-unblinding historical controls + >= 4,000 synthetic/null trials.
    2. Abort immediately if any pre-unblinding gate fails.
    3. Unblind and compute Models A, B, and C along the 7th arc (20S to 40S)
       at 2014-03-08 00:19:29 UTC through 00:45:00 UTC.
    """
    hist_controls = run_historical_controls()
    if not all(c.passed for c in hist_controls):
        failed = [c.name for c in hist_controls if not c.passed]
        raise RuntimeError(f"Pre-unblinding historical control gate FAILED: {failed}")

    swarm = run_synthetic_and_null_swarm(
        n_injections=1500, n_shuffled_epoch=1500, n_shifted_lon=1500, seed=20140308
    )
    if not swarm["gate_passed"]:
        raise RuntimeError(f"Pre-unblinding synthetic/null swarm gate FAILED: {swarm}")

    # =========================================================================
    # UNBLINDED TARGET EVALUATION: 2014-03-08 00:19:29 UTC -> 00:45:00 UTC
    # =========================================================================
    epochs = {
        "00:19:29": datetime(2014, 3, 8, 0, 19, 29, tzinfo=timezone.utc),
        "00:30:00": datetime(2014, 3, 8, 0, 30, 0, tzinfo=timezone.utc),
        "00:37:00": datetime(2014, 3, 8, 0, 37, 0, tzinfo=timezone.utc),
        "00:40:00": datetime(2014, 3, 8, 0, 40, 0, tzinfo=timezone.utc),
        "00:45:00": datetime(2014, 3, 8, 0, 45, 0, tzinfo=timezone.utc),
    }

    # Model A: Exact threshold latitudes along 7th arc at each epoch
    _, fl350_eff_dip = horizon_dip_deg(ARC7_ANCHOR_ALT_KM, lat_deg=-30.0, refraction_k=0.13)
    fl350_sunrise_el = STD_SUNRISE_GEOM_EL_DEG - fl350_eff_dip

    model_a_thresholds: dict[str, dict[str, float | None]] = {}
    for label, dt_utc in epochs.items():
        model_a_thresholds[label] = {
            "nautical_twilight_lat_deg": find_arc7_threshold_latitude(
                dt_utc, NAUTICAL_TWILIGHT_EL_DEG
            ),
            "civil_twilight_lat_deg": find_arc7_threshold_latitude(
                dt_utc, CIVIL_TWILIGHT_EL_DEG
            ),
            "fl350_cockpit_sunrise_lat_deg": find_arc7_threshold_latitude(
                dt_utc, fl350_sunrise_el
            ),
            "sea_level_sunrise_lat_deg": find_arc7_threshold_latitude(
                dt_utc, STD_SUNRISE_GEOM_EL_DEG
            ),
            "visual_swell_plus2_lat_deg": find_arc7_threshold_latitude(dt_utc, 2.0),
            "visual_swell_plus6_lat_deg": find_arc7_threshold_latitude(dt_utc, 6.0),
        }

    # Model A profile along 7th arc at key reference latitudes at 00:19:29 UTC
    ref_lats = [-20.0, -25.0, -28.0, -30.0, -32.0, -34.234, -35.6, -38.0, -40.0]
    t0 = epochs["00:19:29"]
    arc_profile_t0 = []
    max_ephem_diff = 0.0
    for lat in ref_lats:
        lon = arc7_longitude_for_latitude(lat, alt_km=ARC7_ANCHOR_ALT_KM)
        sp = evaluate_solar_point(t0, lat, lon, alt_km=ARC7_ANCHOR_ALT_KM)
        max_ephem_diff = max(max_ephem_diff, sp.ephemeris_diff_deg)
        arc_profile_t0.append(asdict(sp))

    # Model B: Coupled B777-200ER unpowered glide reachability from 00:19:29 UTC FL350
    lats_grid = np.linspace(-40.0, -20.0, 41)  # 0.5 deg spacing
    model_b_configs: dict[str, dict[str, object]] = {}
    for cfg_name in ["clean", "rat", "flaps_ditching", "high_drag"]:
        env = compute_reachability_envelope(t0, lats_grid, config_name=cfg_name, wind_scale=1.0)
        # Find southernmost latitude reaching civil twilight (-6) and full sunrise (-0.833)
        # under optimal eastward sunrise-seeking heading vs southbound (185 deg)
        def interp_southern_limit(els: np.ndarray, thresh: float) -> float | None:
            if els[0] >= thresh:
                return float(lats_grid[0])
            if els[-1] < thresh:
                return None
            return float(np.interp(thresh, els, lats_grid))

        model_b_configs[cfg_name] = {
            "l_over_d": B777_CONFIGS[cfg_name].l_over_d,
            "ias_kt": B777_CONFIGS[cfg_name].ias_kt,
            "glide_time_min": float(np.mean(env["glide_time_min"])),
            "ground_dist_opt_nm_at_35S": float(np.interp(-35.0, lats_grid, env["ground_dist_opt_nm"])),
            "opt_hdg_civil_twilight_limit_lat_deg": interp_southern_limit(
                env["el_opt_deg"], CIVIL_TWILIGHT_EL_DEG
            ),
            "opt_hdg_full_sunrise_limit_lat_deg": interp_southern_limit(
                env["el_opt_deg"], STD_SUNRISE_GEOM_EL_DEG
            ),
            "opt_hdg_plus2_limit_lat_deg": interp_southern_limit(env["el_opt_deg"], 2.0),
            "south_hdg_civil_twilight_limit_lat_deg": interp_southern_limit(
                env["el_south_deg"], CIVIL_TWILIGHT_EL_DEG
            ),
            "south_hdg_full_sunrise_limit_lat_deg": interp_southern_limit(
                env["el_south_deg"], STD_SUNRISE_GEOM_EL_DEG
            ),
        }

    # Wind sensitivity bracket for nominal RAT config (wind_scale=0 still air, nominal, +30 kt, -30 kt)
    wind_sensitivity = {}
    for wlabel, wscale, woff in [
        ("still_air", 0.0, 0.0),
        ("nominal_20140308", 1.0, 0.0),
        ("minus_30kt", 1.0, -30.0),
        ("plus_30kt", 1.0, 30.0),
    ]:
        env_w = compute_reachability_envelope(
            t0, lats_grid, config_name="rat", wind_scale=wscale, zonal_offset_kt=woff
        )
        wind_sensitivity[wlabel] = {
            "opt_hdg_full_sunrise_limit_lat_deg": float(
                np.interp(STD_SUNRISE_GEOM_EL_DEG, env_w["el_opt_deg"], lats_grid)
            ),
            "opt_hdg_civil_twilight_limit_lat_deg": float(
                np.interp(CIVIL_TWILIGHT_EL_DEG, env_w["el_opt_deg"], lats_grid)
            ),
            "el_opt_at_34_23S_deg": float(np.interp(-34.234, lats_grid, env_w["el_opt_deg"])),
            "el_opt_at_35_60S_deg": float(np.interp(-35.6, lats_grid, env_w["el_opt_deg"])),
        }

    # Model C: Bayesian compatibility along 7th arc (using RAT optimal glide touchdown illumination)
    model_c_profile = []
    for lat in ref_lats:
        lon = arc7_longitude_for_latitude(lat, alt_km=ARC7_ANCHOR_ALT_KM)
        g_opt = optimize_sunrise_heading(t0, lat, lon, alt0_m=10668.0, config=B777_CONFIGS["rat"])
        sc_marine = score_bayesian_compatibility(
            g_opt.td_geom_el_deg,
            debris_mode="mh370_retracted_flap",
            cloud_prior=MARINE_STRATOCUMULUS_CLOUD_PRIOR,
            include_bfo_penalty=True,
        )
        sc_clear_neutral = score_bayesian_compatibility(
            g_opt.td_geom_el_deg,
            debris_mode="mh370_rat_no_flaps_neutral",
            cloud_prior=CLEAR_SKY_PRIOR,
            include_bfo_penalty=False,
        )
        model_c_profile.append(
            {
                "lat0_deg": lat,
                "lon0_deg": lon,
                "opt_heading_deg": g_opt.heading_deg,
                "glide_time_min": g_opt.glide_time_min,
                "td_lat_deg": g_opt.lat_td_deg,
                "td_lon_deg": g_opt.lon_td_deg,
                "td_geom_el_deg": g_opt.td_geom_el_deg,
                "marine_retracted_flap": asdict(sc_marine),
                "best_case_clear_rat_no_bfo": asdict(sc_clear_neutral),
            }
        )

    summary = {
        "historical_controls": [asdict(c) for c in hist_controls],
        "synthetic_and_null_swarm": swarm,
        "model_a": {
            "fl350_eff_dip_deg": fl350_eff_dip,
            "fl350_sunrise_geom_el_deg": fl350_sunrise_el,
            "max_a1_a2_ephemeris_diff_deg": max_ephem_diff,
            "thresholds_by_epoch": model_a_thresholds,
            "arc_profile_001929": arc_profile_t0,
        },
        "model_b": {
            "configs": model_b_configs,
            "wind_sensitivity_rat": wind_sensitivity,
        },
        "model_c": {
            "profile_rat_opt_glide": model_c_profile,
        },
    }

    if output_path is not None:
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(json.dumps(summary, indent=2, default=str) + "\n")

    return summary


if __name__ == "__main__":
    out = Path(__file__).resolve().parents[2] / "results" / "summary.json"
    res = run_unblinded_analysis(output_path=out)
    print(f"Wrote {out}")
    print(f"Pre-unblinding swarm trials: {res['synthetic_and_null_swarm']['total_trials']} (gate_passed={res['synthetic_and_null_swarm']['gate_passed']})")
    print("Model A thresholds at 00:19:29 UTC:", json.dumps(res["model_a"]["thresholds_by_epoch"]["00:19:29"], indent=2))
    print("Model A thresholds at 00:40:00 UTC:", json.dumps(res["model_a"]["thresholds_by_epoch"]["00:40:00"], indent=2))
    print("Model B RAT glide limits:", json.dumps(res["model_b"]["configs"]["rat"], indent=2))
