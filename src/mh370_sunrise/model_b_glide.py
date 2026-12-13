"""Model B: Coupled B777-200ER Unpowered Glide Kinematics & Sunrise Reachability Envelope."""

from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timedelta
import numpy as np

from .geometry import advance_lat_lon, arc7_longitude_for_latitude, isa_density_kg_m3
from .model_a_ephemeris import (
    CIVIL_TWILIGHT_EL_DEG,
    STD_SUNRISE_GEOM_EL_DEG,
    datetime_to_jd,
    delta_t_seconds,
    solar_position_a1_meeus,
)

KT_TO_MPS = 0.5144444444444445
NM_TO_KM = 1.852
FT_TO_M = 0.3048
RHO0_ISA = 1.225  # kg/m^3


@dataclass(frozen=True)
class GlideConfig:
    name: str
    l_over_d: float
    ias_kt: float
    description: str


B777_CONFIGS: dict[str, GlideConfig] = {
    "clean": GlideConfig("clean", 19.0, 235.0, "Clean ideal max-L/D (upper bound)"),
    "rat": GlideConfig("rat", 16.5, 230.0, "Dual flameout + RAT deployed (nominal)"),
    "flaps_ditching": GlideConfig("flaps_ditching", 12.0, 185.0, "Flaps/flaperon ditching config"),
    "high_drag": GlideConfig("high_drag", 8.0, 170.0, "Gear + flaps / high-drag descent"),
}


def wind_profile_20140308_mps(
    lat_deg: float,
    alt_m: float,
    wind_scale: float = 1.0,
    zonal_offset_kt: float = 0.0,
) -> tuple[float, float]:
    """
    2014-03-08 Southern Indian Ocean zonal (eastward) & meridional (northward) wind (m/s).
    Climatological/reanalysis late-summer profile along 20S-40S, 84E-105E:
      - 20S: weak easterly/variable (-5 kt at FL350)
      - 25S: near zero (+8 kt at FL350)
      - 30S: moderate westerly (+25 kt at FL350)
      - 35S: strong westerly (+45 kt at FL350)
      - 40S: jet-margin westerly (+65 kt at FL350)
    Vertical shear decays linearly from 100% at FL350 (10,668 m) to 30% at sea level.
    """
    # Smooth piecewise-linear / quadratic zonal wind at FL350 (positive = eastward / westerly)
    lat_s = -lat_deg  # positive south latitude (20..40)
    u350_kt = np.interp(
        lat_s,
        [15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0],
        [-10.0, -5.0, 8.0, 25.0, 45.0, 65.0, 78.0],
    )
    alt_frac = 0.30 + 0.70 * np.clip(alt_m / 10668.0, 0.0, 1.0)
    u_east_kt = (u350_kt * wind_scale + zonal_offset_kt) * alt_frac
    # Small meridional component (~ -4 kt slight southerly/northerly flow)
    v_north_kt = 0.0
    return float(v_north_kt * KT_TO_MPS), float(u_east_kt * KT_TO_MPS)


@dataclass(frozen=True)
class GlideTrajectoryResult:
    config_name: str
    heading_deg: float
    lat0_deg: float
    lon0_deg: float
    alt0_m: float
    lat_td_deg: float
    lon_td_deg: float
    glide_time_min: float
    ground_distance_nm: float
    air_distance_nm: float
    t_td_utc: datetime
    td_geom_el_deg: float
    td_azimuth_deg: float
    reaches_civil_twilight: bool
    reaches_full_sunrise: bool


def simulate_glide_rk4(
    dt0_utc: datetime,
    lat0_deg: float,
    lon0_deg: float,
    alt0_m: float,
    heading_deg: float,
    config: GlideConfig,
    wind_scale: float = 1.0,
    zonal_offset_kt: float = 0.0,
    dt_step_s: float = 5.0,
) -> GlideTrajectoryResult:
    """Integrate unpowered glide from alt0_m to 0 m using 4th-order Runge-Kutta."""
    if alt0_m <= 0.0:
        jd = datetime_to_jd(dt0_utc)
        dt_s = delta_t_seconds(dt0_utc.year + dt0_utc.timetuple().tm_yday / 365.25)
        el, az = solar_position_a1_meeus(jd, lat0_deg, lon0_deg, dt_sec=dt_s)
        return GlideTrajectoryResult(
            config_name=config.name,
            heading_deg=heading_deg,
            lat0_deg=lat0_deg,
            lon0_deg=lon0_deg,
            alt0_m=alt0_m,
            lat_td_deg=lat0_deg,
            lon_td_deg=lon0_deg,
            glide_time_min=0.0,
            ground_distance_nm=0.0,
            air_distance_nm=0.0,
            t_td_utc=dt0_utc,
            td_geom_el_deg=float(el),
            td_azimuth_deg=float(az),
            reaches_civil_twilight=bool(el >= CIVIL_TWILIGHT_EL_DEG),
            reaches_full_sunrise=bool(el >= STD_SUNRISE_GEOM_EL_DEG),
        )

    hdg_rad = np.radians(heading_deg)
    cos_h = float(np.cos(hdg_rad))
    sin_h = float(np.sin(hdg_rad))
    v_ias_mps = config.ias_kt * KT_TO_MPS
    ld = config.l_over_d
    inv_norm = 1.0 / np.sqrt(1.0 + ld * ld)
    sin_gamma = inv_norm
    cos_gamma = ld * inv_norm

    def deriv(h_m: float, lat_d: float) -> tuple[float, float, float, float]:
        """Return (dh/dt [m/s], v_north [m/s], v_east [m/s], v_air_horiz [m/s])."""
        rho = float(isa_density_kg_m3(max(h_m, 0.0)))
        v_tas = v_ias_mps * np.sqrt(RHO0_ISA / rho)
        dh_dt = -v_tas * sin_gamma
        v_air_h = v_tas * cos_gamma
        wn, we = wind_profile_20140308_mps(
            lat_d, max(h_m, 0.0), wind_scale=wind_scale, zonal_offset_kt=zonal_offset_kt
        )
        return dh_dt, v_air_h * cos_h + wn, v_air_h * sin_h + we, v_air_h

    h = float(alt0_m)
    lat = float(lat0_deg)
    lon = float(lon0_deg)
    t_elapsed = 0.0
    ground_dist_m = 0.0
    air_dist_m = 0.0

    # RK4 integration until h <= 0
    for _ in range(10000):
        dh1, vn1, ve1, va1 = deriv(h, lat)
        # Check if we will cross h=0 within this step; if so, take exact step
        if h + dh1 * dt_step_s <= 0.0:
            step = -h / dh1
            dh_mid, vn_mid, ve_mid, va_mid = deriv(0.5 * h, lat)
            step = -h / dh_mid
            dn_km = (vn_mid * step) / 1000.0
            de_km = (ve_mid * step) / 1000.0
            lat, lon = advance_lat_lon(lat, lon, dn_km, de_km)
            ground_dist_m += np.hypot(vn_mid, ve_mid) * step
            air_dist_m += va_mid * step
            t_elapsed += step
            h = 0.0
            break

        h2 = h + 0.5 * dt_step_s * dh1
        lat2, _ = advance_lat_lon(lat, lon, 0.5 * dt_step_s * vn1 / 1000.0, 0.5 * dt_step_s * ve1 / 1000.0)
        dh2, vn2, ve2, va2 = deriv(h2, lat2)

        h3 = h + 0.5 * dt_step_s * dh2
        lat3, _ = advance_lat_lon(lat, lon, 0.5 * dt_step_s * vn2 / 1000.0, 0.5 * dt_step_s * ve2 / 1000.0)
        dh3, vn3, ve3, va3 = deriv(h3, lat3)

        h4 = h + dt_step_s * dh3
        lat4, _ = advance_lat_lon(lat, lon, dt_step_s * vn3 / 1000.0, dt_step_s * ve3 / 1000.0)
        dh4, vn4, ve4, va4 = deriv(h4, lat4)

        dh = (dh1 + 2.0 * dh2 + 2.0 * dh3 + dh4) / 6.0
        vn = (vn1 + 2.0 * vn2 + 2.0 * vn3 + vn4) / 6.0
        ve = (ve1 + 2.0 * ve2 + 2.0 * ve3 + ve4) / 6.0
        va = (va1 + 2.0 * va2 + 2.0 * va3 + va4) / 6.0

        if h + dh * dt_step_s <= 0.0:
            step = -h / dh
            lat, lon = advance_lat_lon(lat, lon, vn * step / 1000.0, ve * step / 1000.0)
            ground_dist_m += np.hypot(vn, ve) * step
            air_dist_m += va * step
            t_elapsed += step
            h = 0.0
            break

        h += dh * dt_step_s
        lat, lon = advance_lat_lon(lat, lon, vn * dt_step_s / 1000.0, ve * dt_step_s / 1000.0)
        ground_dist_m += np.hypot(vn, ve) * dt_step_s
        air_dist_m += va * dt_step_s
        t_elapsed += dt_step_s

    t_td = dt0_utc + timedelta(seconds=t_elapsed)
    jd_td = datetime_to_jd(t_td)
    dt_s = delta_t_seconds(t_td.year + t_td.timetuple().tm_yday / 365.25)
    el_td, az_td = solar_position_a1_meeus(jd_td, lat, lon, dt_sec=dt_s)

    return GlideTrajectoryResult(
        config_name=config.name,
        heading_deg=float(heading_deg),
        lat0_deg=float(lat0_deg),
        lon0_deg=float(lon0_deg),
        alt0_m=float(alt0_m),
        lat_td_deg=float(lat),
        lon_td_deg=float(lon),
        glide_time_min=float(t_elapsed / 60.0),
        ground_distance_nm=float(ground_dist_m / (1000.0 * NM_TO_KM)),
        air_distance_nm=float(air_dist_m / (1000.0 * NM_TO_KM)),
        t_td_utc=t_td,
        td_geom_el_deg=float(el_td),
        td_azimuth_deg=float(az_td),
        reaches_civil_twilight=bool(el_td >= CIVIL_TWILIGHT_EL_DEG),
        reaches_full_sunrise=bool(el_td >= STD_SUNRISE_GEOM_EL_DEG),
    )


def optimize_sunrise_heading(
    dt0_utc: datetime,
    lat0_deg: float,
    lon0_deg: float,
    alt0_m: float = 10668.0,
    config: GlideConfig = B777_CONFIGS["rat"],
    wind_scale: float = 1.0,
    zonal_offset_kt: float = 0.0,
) -> GlideTrajectoryResult:
    """Find the heading (0..360 deg) maximizing sea-level solar elevation at touchdown."""
    # Coarse search every 15 deg, then refine around best heading in 2 deg steps
    best = None
    for hdg in np.arange(0.0, 360.0, 15.0):
        res = simulate_glide_rk4(
            dt0_utc, lat0_deg, lon0_deg, alt0_m, float(hdg), config, wind_scale, zonal_offset_kt
        )
        if best is None or res.td_geom_el_deg > best.td_geom_el_deg:
            best = res
    assert best is not None
    center = best.heading_deg
    for delta in np.arange(-12.0, 14.0, 2.0):
        hdg = (center + delta) % 360.0
        res = simulate_glide_rk4(
            dt0_utc, lat0_deg, lon0_deg, alt0_m, float(hdg), config, wind_scale, zonal_offset_kt
        )
        if res.td_geom_el_deg > best.td_geom_el_deg:
            best = res
    return best


def compute_reachability_envelope(
    dt0_utc: datetime,
    lats_deg: np.ndarray,
    config_name: str = "rat",
    alt0_m: float = 10668.0,
    wind_scale: float = 1.0,
    zonal_offset_kt: float = 0.0,
) -> dict[str, np.ndarray]:
    """
    Along the 7th arc latitudes, compute touchdown solar elevation for:
      - Optimal sunrise-seeking heading (~east/ENE)
      - Southbound continuation heading (185 deg)
      - Westbound heading (270 deg)
    """
    cfg = B777_CONFIGS[config_name]
    n = len(lats_deg)
    el_opt = np.zeros(n)
    hdg_opt = np.zeros(n)
    el_south = np.zeros(n)
    el_west = np.zeros(n)
    t_glide = np.zeros(n)
    dist_opt = np.zeros(n)

    for i, lat in enumerate(lats_deg):
        lon = arc7_longitude_for_latitude(float(lat), alt_km=alt0_m / 1000.0)
        r_opt = optimize_sunrise_heading(
            dt0_utc, float(lat), lon, alt0_m, cfg, wind_scale, zonal_offset_kt
        )
        r_south = simulate_glide_rk4(
            dt0_utc, float(lat), lon, alt0_m, 185.0, cfg, wind_scale, zonal_offset_kt
        )
        r_west = simulate_glide_rk4(
            dt0_utc, float(lat), lon, alt0_m, 270.0, cfg, wind_scale, zonal_offset_kt
        )
        el_opt[i] = r_opt.td_geom_el_deg
        hdg_opt[i] = r_opt.heading_deg
        el_south[i] = r_south.td_geom_el_deg
        el_west[i] = r_west.td_geom_el_deg
        t_glide[i] = r_opt.glide_time_min
        dist_opt[i] = r_opt.ground_distance_nm

    return {
        "lats_deg": lats_deg,
        "el_opt_deg": el_opt,
        "hdg_opt_deg": hdg_opt,
        "el_south_deg": el_south,
        "el_west_deg": el_west,
        "glide_time_min": t_glide,
        "ground_dist_opt_nm": dist_opt,
    }
