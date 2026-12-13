"""Model A: Dual-Ephemeris Exact Solar Elevation, Refraction, and Altitude-Dip Horizon."""

from __future__ import annotations

from dataclasses import dataclass
from datetime import datetime, timezone
import numpy as np
from scipy.optimize import brentq

from .geometry import (
    ARC7_ANCHOR_ALT_KM,
    arc7_longitude_for_latitude,
    isa_pressure_hpa_temp_c,
    local_earth_radius_km,
)

# Solar angular semi-diameter on March 8 (Earth-Sun distance ~0.9927 AU): 0.2685 deg
SOLAR_SEMIDIAMETER_DEG = 0.2685
# Standard sea-level sunrise upper-limb criterion: -34' refraction - 16' semi-diameter
STD_SUNRISE_GEOM_EL_DEG = -0.8333333333333334
CIVIL_TWILIGHT_EL_DEG = -6.0
NAUTICAL_TWILIGHT_EL_DEG = -12.0


def datetime_to_jd(dt_utc: datetime) -> float:
    """Convert timezone-aware or naive UTC datetime to Julian Day (UT1/UTC)."""
    if dt_utc.tzinfo is not None:
        dt_utc = dt_utc.astimezone(timezone.utc)
    y = dt_utc.year
    m = dt_utc.month
    d = dt_utc.day + (
        dt_utc.hour + (dt_utc.minute + (dt_utc.second + dt_utc.microsecond * 1e-6) / 60.0) / 60.0
    ) / 24.0
    if m <= 2:
        y -= 1
        m += 12
    a = y // 100
    b = 2 - a + (a // 4)
    return float(int(365.25 * (y + 4716)) + int(30.6001 * (m + 1)) + d + b - 1524.5)


def delta_t_seconds(year: float) -> float:
    """Approximate Delta-T = TT - UT1 (seconds) for 1970-2030 (Espenak & Meeus)."""
    if year >= 2005.0:
        t = year - 2000.0
        return float(62.92 + 0.32217 * t + 0.005589 * t * t)
    t = year - 2000.0
    return float(63.86 + 0.3345 * t - 0.060374 * t * t + 0.0017275 * t**3)


def _solar_equatorial_meeus(jd_ut: float, dt_sec: float = 67.3) -> tuple[float, float, float, float]:
    """
    Meeus (Astronomical Algorithms, 2nd Ed., Ch. 25) apparent solar RA, Dec, GAST, R_au.
    Returns: (ra_deg, dec_deg, gast_deg, r_au).
    """
    jde = jd_ut + dt_sec / 86400.0
    t = (jde - 2451545.0) / 36525.0

    # Geometric mean longitude L0 and mean anomaly M (deg)
    l0 = (280.46646 + t * (36000.76983 + 0.0003032 * t)) % 360.0
    m = (357.52911 + t * (35999.05029 - 0.0001537 * t)) % 360.0
    m_rad = np.radians(m)

    # Equation of center C (deg)
    c = (
        (1.914602 - t * (0.004817 + 0.000014 * t)) * np.sin(m_rad)
        + (0.019993 - 0.000101 * t) * np.sin(2.0 * m_rad)
        + 0.000289 * np.sin(3.0 * m_rad)
    )
    true_lon = l0 + c
    true_anom = m + c
    ecc = 0.016708634 - t * (0.000042037 + 0.0000001267 * t)
    r_au = (1.000001018 * (1.0 - ecc * ecc)) / (1.0 + ecc * np.cos(np.radians(true_anom)))

    # Apparent longitude (nutation + aberration)
    omega = 125.04 - 1934.136 * t
    omega_rad = np.radians(omega)
    app_lon = true_lon - 0.00569 - 0.00478 * np.sin(omega_rad)

    # Mean & true obliquity of the ecliptic
    eps0 = 23.0 + (26.0 + (21.448 - t * (46.8150 + t * (0.00059 - 0.001813 * t))) / 60.0) / 60.0
    eps = eps0 + 0.00256 * np.cos(omega_rad)

    lam_rad = np.radians(app_lon)
    eps_rad = np.radians(eps)

    ra_rad = np.arctan2(np.cos(eps_rad) * np.sin(lam_rad), np.cos(lam_rad))
    dec_rad = np.arcsin(np.sin(eps_rad) * np.sin(lam_rad))
    ra_deg = float(np.degrees(ra_rad) % 360.0)
    dec_deg = float(np.degrees(dec_rad))

    # Greenwich Mean & Apparent Sidereal Time (Meeus Ch. 12, using UT1/UTC JD)
    t_ut = (jd_ut - 2451545.0) / 36525.0
    gmst = (
        280.46061837
        + 360.98564736629 * (jd_ut - 2451545.0)
        + 0.000387933 * t_ut * t_ut
        - (t_ut**3) / 38710000.0
    ) % 360.0
    # Nutation in longitude (deg)
    dpsi = -0.00478 * np.sin(omega_rad)
    gast_deg = float((gmst + dpsi * np.cos(eps_rad)) % 360.0)

    return ra_deg, dec_deg, gast_deg, float(r_au)


def solar_position_a1_meeus(
    jd_ut: float | np.ndarray,
    lat_deg: float | np.ndarray,
    lon_deg: float | np.ndarray,
    dt_sec: float = 67.3,
) -> tuple[float | np.ndarray, float | np.ndarray]:
    """
    Model A1 (Meeus/NOAA spherical astronomy):
    Compute true geometric topocentric solar (elevation_deg, azimuth_deg).
    Vectorized over arrays of jd_ut, lat_deg, lon_deg.
    """
    scalar = np.ndim(jd_ut) == 0 and np.ndim(lat_deg) == 0 and np.ndim(lon_deg) == 0
    jd_arr = np.asarray(jd_ut, dtype=float)
    lat_arr = np.asarray(lat_deg, dtype=float)
    lon_arr = np.asarray(lon_deg, dtype=float)

    jde = jd_arr + dt_sec / 86400.0
    t = (jde - 2451545.0) / 36525.0
    l0 = (280.46646 + t * (36000.76983 + 0.0003032 * t)) % 360.0
    m = (357.52911 + t * (35999.05029 - 0.0001537 * t)) % 360.0
    m_rad = np.radians(m)
    c = (
        (1.914602 - t * (0.004817 + 0.000014 * t)) * np.sin(m_rad)
        + (0.019993 - 0.000101 * t) * np.sin(2.0 * m_rad)
        + 0.000289 * np.sin(3.0 * m_rad)
    )
    omega = 125.04 - 1934.136 * t
    omega_rad = np.radians(omega)
    app_lon = (l0 + c) - 0.00569 - 0.00478 * np.sin(omega_rad)
    eps0 = 23.0 + (26.0 + (21.448 - t * (46.8150 + t * (0.00059 - 0.001813 * t))) / 60.0) / 60.0
    eps = eps0 + 0.00256 * np.cos(omega_rad)

    lam_rad = np.radians(app_lon)
    eps_rad = np.radians(eps)
    ra_rad = np.arctan2(np.cos(eps_rad) * np.sin(lam_rad), np.cos(lam_rad))
    dec_rad = np.arcsin(np.sin(eps_rad) * np.sin(lam_rad))

    t_ut = (jd_arr - 2451545.0) / 36525.0
    gmst = (
        280.46061837
        + 360.98564736629 * (jd_arr - 2451545.0)
        + 0.000387933 * t_ut * t_ut
        - (t_ut**3) / 38710000.0
    ) % 360.0
    gast = (gmst - 0.00478 * np.sin(omega_rad) * np.cos(eps_rad)) % 360.0

    # Local hour angle H = LST - RA
    lst_rad = np.radians((gast + lon_arr) % 360.0)
    ha_rad = lst_rad - ra_rad

    lat_rad = np.radians(lat_arr)
    sin_el = np.sin(lat_rad) * np.sin(dec_rad) + np.cos(lat_rad) * np.cos(dec_rad) * np.cos(ha_rad)
    el_deg = np.degrees(np.arcsin(np.clip(sin_el, -1.0, 1.0)))

    # Azimuth clockwise from North
    az_rad = np.arctan2(
        -np.sin(ha_rad) * np.cos(dec_rad),
        np.cos(lat_rad) * np.sin(dec_rad) - np.sin(lat_rad) * np.cos(dec_rad) * np.cos(ha_rad),
    )
    az_deg = np.degrees(az_rad) % 360.0

    if scalar:
        return float(el_deg), float(az_deg)
    return el_deg, az_deg


def solar_position_a2_ecef_vector(
    jd_ut: float,
    lat_deg: float,
    lon_deg: float,
    dt_sec: float = 67.3,
) -> tuple[float, float]:
    """
    Model A2 (Independent 3D ECI -> ECEF -> WGS-84 ENU vector transform):
    Uses USNO Almanac low-precision ecliptic coordinates (independent of Meeus Ch. 25),
    transforms Sun unit vector via 3D Earth rotation matrix Rz(GAST) into ECEF,
    and projects onto WGS-84 local East-North-Up (ENU) basis.
    """
    n_tt = (jd_ut + dt_sec / 86400.0) - 2451545.0
    # USNO Astronomical Almanac solar coordinates
    l_mean = (280.460 + 0.9856474 * n_tt) % 360.0
    g_rad = np.radians((357.528 + 0.9856003 * n_tt) % 360.0)
    lam_rad = np.radians(l_mean + 1.915 * np.sin(g_rad) + 0.020 * np.sin(2.0 * g_rad))
    eps_rad = np.radians(23.439 - 0.0000004 * n_tt)

    # Sun unit vector in ECI (equatorial J2000/of-date)
    u_eci = np.array(
        [
            np.cos(lam_rad),
            np.cos(eps_rad) * np.sin(lam_rad),
            np.sin(eps_rad) * np.sin(lam_rad),
        ],
        dtype=float,
    )

    # Earth rotation angle (GMST)
    n_ut = jd_ut - 2451545.0
    gmst_rad = np.radians((280.46061837 + 360.98564736629 * n_ut) % 360.0)
    cg, sg = np.cos(gmst_rad), np.sin(gmst_rad)
    # Rz(+GMST) maps ECI -> ECEF
    u_ecef = np.array(
        [
            cg * u_eci[0] + sg * u_eci[1],
            -sg * u_eci[0] + cg * u_eci[1],
            u_eci[2],
        ],
        dtype=float,
    )

    # Local ENU basis vectors at geodetic (lat_deg, lon_deg)
    lat = np.radians(lat_deg)
    lon = np.radians(lon_deg)
    e_hat = np.array([-np.sin(lon), np.cos(lon), 0.0])
    n_hat = np.array([-np.sin(lat) * np.cos(lon), -np.sin(lat) * np.sin(lon), np.cos(lat)])
    u_hat = np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])

    s_e = float(np.dot(u_ecef, e_hat))
    s_n = float(np.dot(u_ecef, n_hat))
    s_u = float(np.dot(u_ecef, u_hat))

    el_deg = float(np.degrees(np.arcsin(np.clip(s_u, -1.0, 1.0))))
    az_deg = float(np.degrees(np.arctan2(s_e, s_n)) % 360.0)
    return el_deg, az_deg


def atmospheric_refraction_deg(
    true_el_deg: float | np.ndarray,
    pressure_hpa: float = 1013.25,
    temp_c: float = 15.0,
) -> float | np.ndarray:
    """
    Sæmundsson (1986) / Bennett atmospheric refraction (degrees) for true elevation.
    Valid for true_el >= -2 deg; smoothly damped below -2 deg to avoid pole singularity.
    """
    el = np.asarray(true_el_deg, dtype=float)
    el_clamped = np.maximum(el, -1.5)
    # Sæmundsson formula gives R in arcminutes
    r_arcmin = 1.02 / np.tan(np.radians(el_clamped + 10.3 / (el_clamped + 5.11)))
    # Pressure/temperature scaling
    scale = (pressure_hpa / 1010.0) * (283.0 / (273.0 + temp_c))
    r_deg = np.maximum(0.0, (r_arcmin / 60.0) * scale)
    # Fade smoothly below -1.5 deg (astronomical twilight: no direct horizon ray)
    fade = np.where(el >= -1.5, 1.0, np.exp((el + 1.5) / 2.0))
    res = r_deg * fade
    return float(res) if np.ndim(true_el_deg) == 0 else res


def horizon_dip_deg(
    alt_km: float,
    lat_deg: float = -30.0,
    refraction_k: float = 0.13,
) -> tuple[float, float]:
    """
    Return (geometric_dip_deg, effective_refracted_dip_deg) for an observer at alt_km.
    """
    if alt_km <= 0.0:
        return 0.0, 0.0
    r_e = local_earth_radius_km(lat_deg)
    geom_dip = float(np.degrees(np.arccos(r_e / (r_e + alt_km))))
    r_eff = r_e / (1.0 - refraction_k)
    eff_dip = float(np.degrees(np.arccos(r_eff / (r_eff + alt_km))))
    return geom_dip, eff_dip


@dataclass(frozen=True)
class SolarPointResult:
    lat_deg: float
    lon_deg: float
    alt_km: float
    geom_el_a1_deg: float
    geom_el_a2_deg: float
    ephemeris_diff_deg: float
    azimuth_deg: float
    sea_refraction_deg: float
    apparent_sea_el_deg: float
    geom_dip_deg: float
    eff_dip_deg: float
    cockpit_upper_limb_margin_deg: float
    sea_upper_limb_margin_deg: float


def evaluate_solar_point(
    dt_utc: datetime,
    lat_deg: float,
    lon_deg: float,
    alt_km: float = ARC7_ANCHOR_ALT_KM,
    refraction_k: float = 0.13,
) -> SolarPointResult:
    """Evaluate exact solar illumination geometry at a single spacetime point."""
    jd = datetime_to_jd(dt_utc)
    dt_s = delta_t_seconds(dt_utc.year + (dt_utc.timetuple().tm_yday / 365.25))
    el1, az1 = solar_position_a1_meeus(jd, lat_deg, lon_deg, dt_sec=dt_s)
    el2, _ = solar_position_a2_ecef_vector(jd, lat_deg, lon_deg, dt_sec=dt_s)

    p_sea, t_sea = isa_pressure_hpa_temp_c(0.0)
    refr_sea = atmospheric_refraction_deg(el1, pressure_hpa=p_sea, temp_c=t_sea)
    app_sea = el1 + refr_sea
    g_dip, e_dip = horizon_dip_deg(alt_km, lat_deg=lat_deg, refraction_k=refraction_k)

    # Margin > 0 means upper solar limb has cleared the respective horizon
    sea_margin = el1 - STD_SUNRISE_GEOM_EL_DEG
    cockpit_margin = el1 - (STD_SUNRISE_GEOM_EL_DEG - e_dip)

    return SolarPointResult(
        lat_deg=float(lat_deg),
        lon_deg=float(lon_deg),
        alt_km=float(alt_km),
        geom_el_a1_deg=float(el1),
        geom_el_a2_deg=float(el2),
        ephemeris_diff_deg=float(abs(el1 - el2)),
        azimuth_deg=float(az1),
        sea_refraction_deg=float(refr_sea),
        apparent_sea_el_deg=float(app_sea),
        geom_dip_deg=float(g_dip),
        eff_dip_deg=float(e_dip),
        cockpit_upper_limb_margin_deg=float(cockpit_margin),
        sea_upper_limb_margin_deg=float(sea_margin),
    )


def find_arc7_threshold_latitude(
    dt_utc: datetime,
    target_geom_el_deg: float,
    lat_min_deg: float = -41.5,
    lat_max_deg: float = -15.0,
    alt_km: float = ARC7_ANCHOR_ALT_KM,
    slant_range_offset_km: float = 0.0,
    lat_sat_deg: float = 0.56,
    lon_shift_deg: float = 0.0,
) -> float | None:
    """
    Find the exact latitude on the 7th arc where geometric solar elevation equals
    target_geom_el_deg at dt_utc. Returns None if no crossing occurs in [lat_min, lat_max].
    """
    jd = datetime_to_jd(dt_utc)
    dt_s = delta_t_seconds(dt_utc.year + (dt_utc.timetuple().tm_yday / 365.25))
    from .geometry import arc7_reference_slant_range_km

    d_ref = arc7_reference_slant_range_km(lat_sat_deg=lat_sat_deg) + slant_range_offset_km

    def f(lat_d: float) -> float:
        lon_d = arc7_longitude_for_latitude(
            lat_d,
            alt_km=alt_km,
            slant_range_km=d_ref,
            lat_sat_deg=lat_sat_deg,
            lon_shift_deg=lon_shift_deg,
        )
        el, _ = solar_position_a1_meeus(jd, lat_d, lon_d, dt_sec=dt_s)
        return float(el - target_geom_el_deg)

    f_min = f(lat_min_deg)
    f_max = f(lat_max_deg)
    if f_min * f_max > 0.0:
        return None
    return float(brentq(f, lat_min_deg, lat_max_deg, xtol=1e-6))
