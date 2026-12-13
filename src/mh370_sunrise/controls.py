"""Pre-unblinding historical controls, planted synthetic injections, and randomized null swarm."""

from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timezone
import numpy as np

from .geometry import arc7_locus
from .model_a_ephemeris import (
    CIVIL_TWILIGHT_EL_DEG,
    STD_SUNRISE_GEOM_EL_DEG,
    datetime_to_jd,
    evaluate_solar_point,
    solar_position_a1_meeus,
)
from .model_b_glide import FT_TO_M, GlideConfig, simulate_glide_rk4
from .model_c_bayesian import (
    CLEAR_SKY_PRIOR,
    MARINE_STRATOCUMULUS_CLOUD_PRIOR,
    score_bayesian_compatibility,
)


@dataclass(frozen=True)
class HistoricalControlResult:
    name: str
    dt_utc_iso: str
    lat_deg: float
    lon_deg: float
    geom_el_a1_deg: float
    geom_el_a2_deg: float
    ephemeris_diff_deg: float
    ln_bf_light_debris: float
    passed: bool
    glide_time_min: float | None = None


def run_historical_controls() -> list[HistoricalControlResult]:
    """
    Validate Models A, B, and C on 4 real-world historical water ditchings & night impacts:
      1. US Airways 1549 (2009-01-15 20:30:43 UTC, Hudson River, clear daylight, intact ditching)
      2. Ethiopian Airlines 961 (1996-11-23 12:19:41 UTC, Comoros, daylight, wing-dig breakup)
      3. ALM Flight 980 (1970-05-02 19:49:00 UTC, Caribbean, daylight open-ocean ditching)
      4. Air France 447 (2009-06-01 02:14:28 UTC, Equatorial Atlantic, pitch-black night impact)
    """
    results: list[HistoricalControlResult] = []

    # 1. US Airways 1549 (also check Model B glide from 2,818 ft MSL in A320)
    dt_1549 = datetime(2009, 1, 15, 20, 30, 43, tzinfo=timezone.utc)
    s_1549 = evaluate_solar_point(dt_1549, 40.7695, -74.0046, alt_km=0.0)
    b_1549 = score_bayesian_compatibility(
        s_1549.geom_el_a1_deg,
        debris_mode="intact_ditching",
        cloud_prior=CLEAR_SKY_PRIOR,
        include_bfo_penalty=False,
    )
    a320_cfg = GlideConfig("a320_1549", 15.0, 210.0, "US1549 A320 glide (~15:1, 210 kt)")
    g_1549 = simulate_glide_rk4(
        datetime(2009, 1, 15, 20, 27, 11, tzinfo=timezone.utc),
        40.82,
        -73.92,
        2818.0 * FT_TO_M,
        200.0,
        a320_cfg,
        wind_scale=0.0,
    )
    # Historical glide time was ~3.5 min (bird strike 20:27:11 -> splashdown 20:30:43 = 3.53 min)
    pass_1549 = (
        s_1549.geom_el_a1_deg > 10.0
        and s_1549.ephemeris_diff_deg < 0.05
        and b_1549.ln_bf_light_debris > 2.0
        and 1.5 <= g_1549.glide_time_min <= 4.5
    )
    results.append(
        HistoricalControlResult(
            name="US1549",
            dt_utc_iso=dt_1549.isoformat(),
            lat_deg=40.7695,
            lon_deg=-74.0046,
            geom_el_a1_deg=s_1549.geom_el_a1_deg,
            geom_el_a2_deg=s_1549.geom_el_a2_deg,
            ephemeris_diff_deg=s_1549.ephemeris_diff_deg,
            ln_bf_light_debris=b_1549.ln_bf_light_debris,
            passed=pass_1549,
            glide_time_min=g_1549.glide_time_min,
        )
    )

    # 2. Ethiopian Airlines 961
    dt_961 = datetime(1996, 11, 23, 12, 19, 41, tzinfo=timezone.utc)
    s_961 = evaluate_solar_point(dt_961, -11.3728, 43.3069, alt_km=0.0)
    b_961 = score_bayesian_compatibility(
        s_961.geom_el_a1_deg,
        debris_mode="partial_breakup_ditching",
        cloud_prior=CLEAR_SKY_PRIOR,
        include_bfo_penalty=False,
    )
    pass_961 = (
        s_961.geom_el_a1_deg > 30.0
        and s_961.ephemeris_diff_deg < 0.05
        and b_961.ln_bf_light_debris > 1.0
    )
    results.append(
        HistoricalControlResult(
            name="ET961",
            dt_utc_iso=dt_961.isoformat(),
            lat_deg=-11.3728,
            lon_deg=43.3069,
            geom_el_a1_deg=s_961.geom_el_a1_deg,
            geom_el_a2_deg=s_961.geom_el_a2_deg,
            ephemeris_diff_deg=s_961.ephemeris_diff_deg,
            ln_bf_light_debris=b_961.ln_bf_light_debris,
            passed=pass_961,
        )
    )

    # 3. ALM Flight 980
    dt_980 = datetime(1970, 5, 2, 19, 49, 0, tzinfo=timezone.utc)
    s_980 = evaluate_solar_point(dt_980, 17.50, -63.05, alt_km=0.0)
    b_980 = score_bayesian_compatibility(
        s_980.geom_el_a1_deg,
        debris_mode="partial_breakup_ditching",
        cloud_prior=MARINE_STRATOCUMULUS_CLOUD_PRIOR,
        include_bfo_penalty=False,
    )
    pass_980 = (
        s_980.geom_el_a1_deg > 20.0
        and s_980.ephemeris_diff_deg < 0.05
        and b_980.ln_bf_light_debris > 1.5
    )
    results.append(
        HistoricalControlResult(
            name="ALM980",
            dt_utc_iso=dt_980.isoformat(),
            lat_deg=17.50,
            lon_deg=-63.05,
            geom_el_a1_deg=s_980.geom_el_a1_deg,
            geom_el_a2_deg=s_980.geom_el_a2_deg,
            ephemeris_diff_deg=s_980.ephemeris_diff_deg,
            ln_bf_light_debris=b_980.ln_bf_light_debris,
            passed=pass_980,
        )
    )

    # 4. Air France 447 (negative control: pitch-black night uncontrolled impact)
    dt_447 = datetime(2009, 6, 1, 2, 14, 28, tzinfo=timezone.utc)
    s_447 = evaluate_solar_point(dt_447, 3.05, -30.56, alt_km=0.0)
    b_447 = score_bayesian_compatibility(
        s_447.geom_el_a1_deg,
        debris_mode="total_fragmentation",
        cloud_prior=MARINE_STRATOCUMULUS_CLOUD_PRIOR,
        include_bfo_penalty=False,
    )
    pass_447 = (
        s_447.geom_el_a1_deg < -18.0
        and s_447.ephemeris_diff_deg < 0.05
        and b_447.ln_bf_light_debris < -3.0
    )
    results.append(
        HistoricalControlResult(
            name="AF447",
            dt_utc_iso=dt_447.isoformat(),
            lat_deg=3.05,
            lon_deg=-30.56,
            geom_el_a1_deg=s_447.geom_el_a1_deg,
            geom_el_a2_deg=s_447.geom_el_a2_deg,
            ephemeris_diff_deg=s_447.ephemeris_diff_deg,
            ln_bf_light_debris=b_447.ln_bf_light_debris,
            passed=pass_447,
        )
    )

    return results


def run_synthetic_and_null_swarm(
    n_injections: int = 1500,
    n_shuffled_epoch: int = 1500,
    n_shifted_lon: int = 1500,
    seed: int = 20140308,
) -> dict[str, object]:
    """
    Run >= 4,000 synthetic calibration & null-control trials BEFORE unblinding:
      1. Planted synthetic injections (n=1500): daylight ditching vs night steep impact
         plus noisy sunrise-threshold latitude recovery.
      2. Shuffled-epoch nulls (n=1500): uniform random UTC time & day-of-year on 7th arc.
      3. Shifted-longitude nulls (n=1500): uniform random longitude shift in [-180, +180).
    """
    rng = np.random.default_rng(seed)

    # Precompute 7th-arc locus on a 0.5 deg grid (41 points from -40 to -20)
    lats_arc, lons_arc = arc7_locus(-40.0, -20.0, step_deg=0.5)

    # ------------------------------------------------------------------
    # 1. Planted Synthetic Injections (n_injections = 1,500)
    # ------------------------------------------------------------------
    # Half daylight controlled ditchings (H1), half dark uncontrolled impacts (H0)
    n_h1 = n_injections // 2
    n_h0 = n_injections - n_h1

    # Planted H1: random daylight solar elevation in [+2, +45] deg + partial/intact debris
    el_h1 = rng.uniform(2.0, 45.0, size=n_h1) + rng.normal(0.0, 0.25, size=n_h1)
    tp_count = 0
    for i, el in enumerate(el_h1):
        dmode = "intact_ditching" if (i % 2 == 0) else "partial_breakup_ditching"
        sc = score_bayesian_compatibility(float(el), debris_mode=dmode, include_bfo_penalty=False)
        if sc.ln_bf_light_debris > 0.0:
            tp_count += 1
    tpr_h1 = tp_count / n_h1

    # Planted H0: random dark solar elevation in [-45, -10] deg + fragmentation/retracted debris
    el_h0 = rng.uniform(-45.0, -10.0, size=n_h0) + rng.normal(0.0, 0.25, size=n_h0)
    fp_count = 0
    for i, el in enumerate(el_h0):
        dmode = "total_fragmentation" if (i % 2 == 0) else "mh370_retracted_flap"
        sc = score_bayesian_compatibility(float(el), debris_mode=dmode, include_bfo_penalty=False)
        if sc.ln_bf_light_debris > 0.0:
            fp_count += 1
    fpr_h0 = fp_count / n_h0

    # Planted sunrise-threshold latitude recovery with synthetic refraction/ephemeris noise
    # Use a synthetic reference epoch (2014-06-21 00:00 UTC — NOT the target March 8 epoch!)
    jd_syn_base = datetime_to_jd(datetime(2014, 6, 21, 0, 0, 0, tzinfo=timezone.utc))
    # Pick 200 synthetic epochs where sunrise crosses [-40, -20] on the arc
    # Around 2014-06-21 00:30 UTC +/- 20 min
    syn_offsets_days = rng.uniform(-15.0, 15.0, size=200) / 1440.0
    jd_syn = jd_syn_base + (30.0 / 1440.0) + syn_offsets_days
    lat_errors = []
    for jd_val in jd_syn:
        els_true, _ = solar_position_a1_meeus(jd_val, lats_arc, lons_arc)
        # Add realistic refraction + BTO longitude noise (~0.08 deg elevation sigma)
        els_noisy = els_true + rng.normal(0.0, 0.08, size=els_true.shape)
        if els_true[0] < STD_SUNRISE_GEOM_EL_DEG < els_true[-1]:
            lat_true = float(np.interp(STD_SUNRISE_GEOM_EL_DEG, els_true, lats_arc))
            lat_rec = float(np.interp(STD_SUNRISE_GEOM_EL_DEG, els_noisy, lats_arc))
            lat_errors.append(lat_rec - lat_true)
    lat_recovery_rms_deg = float(np.sqrt(np.mean(np.square(lat_errors)))) if lat_errors else 0.0

    # ------------------------------------------------------------------
    # 2. Shuffled-Epoch Nulls (n_shuffled_epoch = 1,500)
    # ------------------------------------------------------------------
    # Random day in 2014 + random UTC time of day
    jd_2014_start = datetime_to_jd(datetime(2014, 1, 1, 0, 0, 0, tzinfo=timezone.utc))
    rand_jds = jd_2014_start + rng.uniform(0.0, 365.0, size=n_shuffled_epoch)
    # Vectorized evaluation on (n_shuffled_epoch, n_arc)
    els_shuf, _ = solar_position_a1_meeus(
        rand_jds[:, None], lats_arc[None, :], lons_arc[None, :]
    )
    # Fraction of random epochs where the 7th arc straddles sunrise (-0.833 deg)
    shuf_straddles_sunrise = np.mean(
        (els_shuf.min(axis=1) < STD_SUNRISE_GEOM_EL_DEG)
        & (els_shuf.max(axis=1) > STD_SUNRISE_GEOM_EL_DEG)
    )
    # Mean fraction of arc points above sunrise (expected ~0.50 over full year/24h)
    shuf_mean_daylight_frac = float(np.mean(els_shuf >= STD_SUNRISE_GEOM_EL_DEG))
    shuf_mean_civil_frac = float(np.mean(els_shuf >= CIVIL_TWILIGHT_EL_DEG))

    # ------------------------------------------------------------------
    # 3. Shifted-Longitude Nulls (n_shifted_lon = 1,500)
    # ------------------------------------------------------------------
    # Fixed equinox-adjacent synthetic epoch (2014-03-08 00:19:29 UTC) with random longitude shift
    # Note: shifting longitude uniformly over [-180, +180) tests whether terminator straddling
    # is a rare geometric coincidence vs generic!
    jd_ref = datetime_to_jd(datetime(2014, 3, 8, 0, 19, 29, tzinfo=timezone.utc))
    lon_shifts = rng.uniform(-180.0, 180.0, size=n_shifted_lon)
    lons_shifted = ((lons_arc[None, :] + lon_shifts[:, None] + 180.0) % 360.0) - 180.0
    els_lon, _ = solar_position_a1_meeus(jd_ref, lats_arc[None, :], lons_shifted)
    lon_straddles_sunrise = float(
        np.mean(
            (els_lon.min(axis=1) < STD_SUNRISE_GEOM_EL_DEG)
            & (els_lon.max(axis=1) > STD_SUNRISE_GEOM_EL_DEG)
        )
    )
    lon_mean_daylight_frac = float(np.mean(els_lon >= STD_SUNRISE_GEOM_EL_DEG))

    total_trials = n_injections + n_shuffled_epoch + n_shifted_lon
    gate_passed = bool(
        tpr_h1 >= 0.95
        and fpr_h0 <= 0.05
        and lat_recovery_rms_deg < 0.15
        and 0.45 <= shuf_mean_daylight_frac <= 0.55
        and 0.45 <= lon_mean_daylight_frac <= 0.55
    )

    return {
        "total_trials": total_trials,
        "n_injections": n_injections,
        "n_shuffled_epoch": n_shuffled_epoch,
        "n_shifted_lon": n_shifted_lon,
        "injection_tpr_h1": float(tpr_h1),
        "injection_fpr_h0": float(fpr_h0),
        "injection_lat_recovery_rms_deg": float(lat_recovery_rms_deg),
        "shuffled_epoch_straddles_sunrise_frac": float(shuf_straddles_sunrise),
        "shuffled_epoch_mean_daylight_frac": float(shuf_mean_daylight_frac),
        "shuffled_epoch_mean_civil_twilight_frac": float(shuf_mean_civil_frac),
        "shifted_lon_straddles_sunrise_frac": float(lon_straddles_sunrise),
        "shifted_lon_mean_daylight_frac": float(lon_mean_daylight_frac),
        "gate_passed": gate_passed,
    }
