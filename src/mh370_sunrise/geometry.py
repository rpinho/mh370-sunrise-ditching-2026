"""WGS-84 ellipsoid geometry, 7th-arc slant-range locus, and ISA atmosphere."""

from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

# WGS-84 constants (km)
WGS84_A_KM = 6378.137
WGS84_F = 1.0 / 298.257223563
WGS84_E2 = 2.0 * WGS84_F - WGS84_F**2
WGS84_B_KM = WGS84_A_KM * (1.0 - WGS84_F)

# Frozen Inmarsat-3F1 (IOR) parameters at 2014-03-08 00:19:29 UTC
INMARSAT_3F1_LAT_DEG = 0.56
INMARSAT_3F1_LON_DEG = 64.51
INMARSAT_3F1_R_KM = 42165.0
ARC7_ANCHOR_LAT_DEG = -34.234
ARC7_ANCHOR_LON_DEG = 93.787
ARC7_ANCHOR_ALT_KM = 10.668  # FL350 = 35,000 ft


def lla_to_ecef(
    lat_deg: float | np.ndarray,
    lon_deg: float | np.ndarray,
    alt_km: float | np.ndarray = 0.0,
) -> np.ndarray:
    """Convert WGS-84 geodetic (lat_deg, lon_deg, alt_km) to ECEF (km)."""
    lat = np.radians(lat_deg)
    lon = np.radians(lon_deg)
    sin_lat = np.sin(lat)
    cos_lat = np.cos(lat)
    n_rad = WGS84_A_KM / np.sqrt(1.0 - WGS84_E2 * sin_lat**2)
    x = (n_rad + alt_km) * cos_lat * np.cos(lon)
    y = (n_rad + alt_km) * cos_lat * np.sin(lon)
    z = (n_rad * (1.0 - WGS84_E2) + alt_km) * sin_lat
    return np.stack([x, y, z], axis=-1)


def satellite_ecef(
    lat_sat_deg: float = INMARSAT_3F1_LAT_DEG,
    lon_sat_deg: float = INMARSAT_3F1_LON_DEG,
    r_sat_km: float = INMARSAT_3F1_R_KM,
) -> np.ndarray:
    """Geocentric ECEF position (km) of Inmarsat-3F1."""
    lat = np.radians(lat_sat_deg)
    lon = np.radians(lon_sat_deg)
    return np.array(
        [
            r_sat_km * np.cos(lat) * np.cos(lon),
            r_sat_km * np.cos(lat) * np.sin(lon),
            r_sat_km * np.sin(lat),
        ],
        dtype=float,
    )


def arc7_reference_slant_range_km(
    lat_sat_deg: float = INMARSAT_3F1_LAT_DEG,
    lon_sat_deg: float = INMARSAT_3F1_LON_DEG,
    r_sat_km: float = INMARSAT_3F1_R_KM,
    anchor_lat_deg: float = ARC7_ANCHOR_LAT_DEG,
    anchor_lon_deg: float = ARC7_ANCHOR_LON_DEG,
    anchor_alt_km: float = ARC7_ANCHOR_ALT_KM,
) -> float:
    """Exact WGS-84 slant range (km) from Inmarsat-3F1 to the 7th-arc anchor."""
    sat = satellite_ecef(lat_sat_deg, lon_sat_deg, r_sat_km)
    p0 = lla_to_ecef(anchor_lat_deg, anchor_lon_deg, anchor_alt_km)
    return float(np.linalg.norm(sat - p0))


def arc7_longitude_for_latitude(
    lat_deg: float,
    alt_km: float = ARC7_ANCHOR_ALT_KM,
    slant_range_km: float | None = None,
    lat_sat_deg: float = INMARSAT_3F1_LAT_DEG,
    lon_sat_deg: float = INMARSAT_3F1_LON_DEG,
    r_sat_km: float = INMARSAT_3F1_R_KM,
    lon_shift_deg: float = 0.0,
) -> float:
    """Solve for the eastern Indian Ocean 7th-arc longitude (deg E) at a given latitude."""
    sat = satellite_ecef(lat_sat_deg, lon_sat_deg, r_sat_km)
    d_target = (
        slant_range_km
        if slant_range_km is not None
        else arc7_reference_slant_range_km(lat_sat_deg, lon_sat_deg, r_sat_km)
    )

    def residual(lon_d: float) -> float:
        p = lla_to_ecef(lat_deg, lon_d, alt_km)
        return float(np.linalg.norm(sat - p) - d_target)

    # Search east of sub-satellite longitude (64.51 E to 125 E)
    lon_east = float(brentq(residual, lon_sat_deg + 0.1, lon_sat_deg + 60.0, xtol=1e-9))
    lon_shifted = lon_east + lon_shift_deg
    # Normalize to [-180, 180)
    return float(((lon_shifted + 180.0) % 360.0) - 180.0)


def arc7_locus(
    lat_min_deg: float = -40.0,
    lat_max_deg: float = -20.0,
    step_deg: float = 0.1,
    alt_km: float = ARC7_ANCHOR_ALT_KM,
    slant_range_offset_km: float = 0.0,
    lat_sat_deg: float = INMARSAT_3F1_LAT_DEG,
    lon_sat_deg: float = INMARSAT_3F1_LON_DEG,
    lon_shift_deg: float = 0.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Return (lats_deg, lons_deg) along the 7th arc from lat_min_deg to lat_max_deg."""
    n_pts = int(round((lat_max_deg - lat_min_deg) / step_deg)) + 1
    lats = np.linspace(lat_min_deg, lat_max_deg, n_pts)
    d_ref = arc7_reference_slant_range_km(lat_sat_deg, lon_sat_deg) + slant_range_offset_km
    lons = np.array(
        [
            arc7_longitude_for_latitude(
                float(lat),
                alt_km=alt_km,
                slant_range_km=d_ref,
                lat_sat_deg=lat_sat_deg,
                lon_sat_deg=lon_sat_deg,
                lon_shift_deg=lon_shift_deg,
            )
            for lat in lats
        ],
        dtype=float,
    )
    return lats, lons


def local_earth_radius_km(lat_deg: float) -> float:
    """Mean Gaussian radius of curvature sqrt(M * N) of WGS-84 ellipsoid at lat_deg."""
    lat = np.radians(lat_deg)
    sin2 = np.sin(lat) ** 2
    denom = 1.0 - WGS84_E2 * sin2
    n_rad = WGS84_A_KM / np.sqrt(denom)
    m_rad = WGS84_A_KM * (1.0 - WGS84_E2) / (denom**1.5)
    return float(np.sqrt(m_rad * n_rad))


def advance_lat_lon(
    lat_deg: float,
    lon_deg: float,
    north_km: float,
    east_km: float,
) -> tuple[float, float]:
    """Advance (lat, lon) by local tangent displacements (north_km, east_km) on WGS-84."""
    lat = np.radians(lat_deg)
    sin2 = np.sin(lat) ** 2
    denom = 1.0 - WGS84_E2 * sin2
    m_rad = WGS84_A_KM * (1.0 - WGS84_E2) / (denom**1.5)
    n_rad = WGS84_A_KM / np.sqrt(denom)
    dlat_deg = np.degrees(north_km / m_rad)
    dlon_deg = np.degrees(east_km / (n_rad * np.cos(lat)))
    new_lat = lat_deg + dlat_deg
    new_lon = ((lon_deg + dlon_deg + 180.0) % 360.0) - 180.0
    return float(new_lat), float(new_lon)


def isa_density_kg_m3(alt_m: float | np.ndarray) -> float | np.ndarray:
    """International Standard Atmosphere (ISA) air density (kg/m^3) for 0 <= h <= 20 km."""
    h = np.asarray(alt_m, dtype=float)
    t0 = 288.15  # K
    p0 = 101325.0  # Pa
    g0 = 9.80665  # m/s^2
    r_air = 287.05287  # J/(kg K)
    lapse = 0.0065  # K/m

    # Troposphere (<= 11,000 m) and lower stratosphere (> 11,000 m)
    h_trop = np.minimum(h, 11000.0)
    t_trop = t0 - lapse * h_trop
    p_trop = p0 * (t_trop / t0) ** (g0 / (r_air * lapse))
    rho_trop = p_trop / (r_air * t_trop)

    t11 = t0 - lapse * 11000.0
    p11 = p0 * (t11 / t0) ** (g0 / (r_air * lapse))
    rho11 = p11 / (r_air * t11)
    rho_strat = rho11 * np.exp(-g0 * np.maximum(h - 11000.0, 0.0) / (r_air * t11))

    rho = np.where(h <= 11000.0, rho_trop, rho_strat)
    return float(rho) if np.ndim(alt_m) == 0 else rho


def isa_pressure_hpa_temp_c(alt_m: float) -> tuple[float, float]:
    """Return ISA (pressure_hPa, temperature_C) at altitude alt_m (0..20 km)."""
    t0 = 288.15
    p0 = 1013.25
    g0 = 9.80665
    r_air = 287.05287
    lapse = 0.0065
    if alt_m <= 11000.0:
        t_k = t0 - lapse * alt_m
        p_hpa = p0 * (t_k / t0) ** (g0 / (r_air * lapse))
    else:
        t_k = t0 - lapse * 11000.0
        p11 = p0 * (t_k / t0) ** (g0 / (r_air * lapse))
        p_hpa = p11 * np.exp(-g0 * (alt_m - 11000.0) / (r_air * t_k))
    return float(p_hpa), float(t_k - 273.15)
