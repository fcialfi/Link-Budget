"""Constants and helper functions for the satellite link budget tool.

This module provides antenna pattern utilities, Doppler and atmospheric
attenuation calculations, and functions to compute detailed link budget
parameters.
"""
import math
import re
import numpy as np
import itur as itu
import sys
import astropy.units as u
import json
import os
from scipy.interpolate import interp1d
from dataclasses import dataclass
from datetime import timezone as _timezone
from typing import TYPE_CHECKING, Any, Dict, Optional

if TYPE_CHECKING:  # annotations only
    from skyfield.positionlib import ICRF as ToposAt
    from skyfield.sgp4lib import EarthSatellite as Satellite
    from skyfield.timelib import Time
    from skyfield.toposlib import GeographicPosition as GroundStation

# Minimum elevation angle (degrees) for visibility calculations
MIN_ELEVATION_DEG = 5.0

# Mean equatorial Earth radius (km, WGS84), used for the TLE-independent
# geometric slant range calculation.
EARTH_RADIUS_KM = 6378.137

# Define ground stations loaded from an external text file. The file is **not**
# packaged into the PyInstaller bundle so it can be edited or replaced after
# compilation. When running a frozen executable, the loader first looks for a
# `ground_stations.txt` next to the EXE (or in the current working directory)
# and only falls back to the repository copy when running from source.
def _resolve_ground_stations_file() -> str:
    """Pick the most appropriate ground stations file path."""

    candidates = []

    # Highest priority: an explicit environment override.
    env_path = os.environ.get("GROUND_STATIONS_FILE")
    if env_path:
        candidates.append(env_path)

    # If bundled, allow a file next to the executable to override packaged data.
    if getattr(sys, "frozen", False):
        exe_dir = os.path.dirname(sys.executable)
        candidates += [os.path.join(exe_dir, "ground_stations.csv"), os.path.join(exe_dir, "ground_stations.txt")]

    # Local working directory comes next so users can drop in a custom file while
    # running from source.
    candidates += [os.path.join(os.getcwd(), "ground_stations.csv"), os.path.join(os.getcwd(), "ground_stations.txt")]

    # Fallback to the repository/module path only when running from source.
    if not getattr(sys, "frozen", False):
        here = os.path.dirname(__file__)
        candidates += [os.path.join(here, "ground_stations.csv"), os.path.join(here, "ground_stations.txt")]

    for candidate in candidates:
        if candidate and os.path.isfile(candidate):
            return candidate

    # If none exist, still return the last candidate so the caller can emit a
    # meaningful error.
    return candidates[-1]


def resolve_optional_data_file(filename: str, env_var: str | None = None) -> str | None:
    """Find a companion data file, or return ``None`` if it isn't present.

    Looks in the same locations as the ground-station catalogue (an
    optional environment variable override, next to a frozen executable,
    the current working directory, and finally next to this module when
    running from source), but -- unlike the ground stations file -- there
    is no bundled fallback, so a missing file is a normal, silent case.
    """

    candidates = []
    if env_var:
        env_path = os.environ.get(env_var)
        if env_path:
            candidates.append(env_path)
    if getattr(sys, "frozen", False):
        exe_dir = os.path.dirname(sys.executable)
        candidates.append(os.path.join(exe_dir, filename))
    candidates.append(os.path.join(os.getcwd(), filename))
    if not getattr(sys, "frozen", False):
        candidates.append(os.path.join(os.path.dirname(__file__), filename))

    for candidate in candidates:
        if candidate and os.path.isfile(candidate):
            return candidate
    return None


# Define ground stations loaded from external file
GROUND_STATIONS_FILE = _resolve_ground_stations_file()


def load_ground_stations(file_path: str | None = None) -> dict[str, tuple[float, float, float]]:
    """Load ground stations from a text file.

    Each non-empty line must contain four comma-separated values:
    station name, latitude (deg), longitude (deg) and altitude (m), plus an
    optional fifth one, the antenna diameter (m), kept in
    :data:`GROUND_STATION_DIAMETERS` by :func:`reload_ground_stations`.
    Lines starting with ``#`` are treated as comments and ignored.
    """
    return _read_ground_stations(file_path)[0]


# Columns of the ground station catalogue (CSV with this header; the first four required).
STATION_COLUMNS = (
    "name", "latitude_deg", "longitude_deg", "altitude_m", "antenna_diameter_m",
    "gt_dbk", "gt_elevation_deg", "tsys_k", "antennas", "gain_dbi",
)


def write_ground_stations(file_path: str, rows: list[dict]) -> None:
    """Write a ground station catalogue as CSV with a header (empty cells for missing optional values)."""
    import csv

    with open(file_path, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(STATION_COLUMNS)
        for row in rows:
            cells = []
            for key in STATION_COLUMNS:
                value = row.get(key)
                cells.append("" if value is None or value == "" else (f"{value:g}" if isinstance(value, float) else value))
            writer.writerow(cells)


def ground_station_rows() -> list[dict]:
    """The loaded catalogue as rows of :data:`STATION_COLUMNS`."""
    rows = []
    for name, (lat, lon, alt) in GROUND_STATIONS.items():
        own = GROUND_STATION_GT.get(name) or {}
        rows.append({
            "name": name, "latitude_deg": lat, "longitude_deg": lon, "altitude_m": alt,
            "antenna_diameter_m": GROUND_STATION_DIAMETERS.get(name),
            "gt_dbk": own.get("gt_dbk"), "gt_elevation_deg": own.get("ref_elevation_deg"),
            "tsys_k": own.get("tsys_k"), "antennas": GROUND_STATION_ANTENNAS.get(name),
            "gain_dbi": GROUND_STATION_GAINS.get(name),
        })
    return rows


def _read_ground_stations(
    file_path: str | None = None,
    gt_values: Optional[dict] = None,
    antennas: Optional[dict] = None,
    gains: Optional[dict] = None,
) -> tuple[dict[str, tuple[float, float, float]], dict[str, float]]:
    """Stations and antenna diameters (when given) of a ground stations file.

    Optional columns after the diameter: the station's own G/T (dB/K), the
    elevation it refers to (deg, clear sky), the system noise temperature
    (K) and the number of antennas; filled into ``gt_values`` as {name:
    {"gt_dbk", "ref_elevation_deg", "tsys_k"}} (None for an empty field) and
    ``antennas`` as {name: count}; last, the peak gain of the antenna (dBi), filled into ``gains``
    as {name: dBi} (the Gmax of the ITU-R S.465 pattern of the 3D Beam View).
    """

    # Default to the current GROUND_STATIONS_FILE, which the GUI may have
    # updated at runtime via reload_ground_stations().
    if file_path is None:
        file_path = GROUND_STATIONS_FILE

    stations: dict[str, tuple[float, float, float]] = {}
    diameters: dict[str, float] = {}
    if not os.path.isfile(file_path):
        raise FileNotFoundError(f"Ground station file not found: {file_path}")

    with open(file_path, "r", encoding="utf-8-sig") as f:
        lines = [(n, raw.strip()) for n, raw in enumerate(f, start=1)]
    lines = [(n, line) for n, line in lines if line and not line.startswith("#")]
    # A CSV saved by Excel with a semicolon separator is accepted too.
    delimiter = ";" if lines and ";" in lines[0][1] and "," not in lines[0][1] else ","
    columns = list(STATION_COLUMNS)
    if lines and lines[0][1].split(delimiter)[0].strip().lower() == "name":
        # A header row: the columns may come in any order, the optional ones may be missing.
        header = [h.strip().lower() for h in lines[0][1].split(delimiter)]
        unknown = [h for h in header if h and h not in STATION_COLUMNS]
        if unknown or any(c not in header for c in STATION_COLUMNS[:4]):
            raise ValueError(
                f"{file_path}: the header must name the columns {', '.join(STATION_COLUMNS)} "
                f"(the first four required); unknown: {', '.join(unknown) or 'none'}"
            )
        columns = header
        lines = lines[1:]

    for line_no, line in lines:
        parts = [p.strip() for p in line.split(delimiter)]
        if not 4 <= len(parts) <= len(columns):
            raise ValueError(
                f"Line {line_no} in {file_path} must have 4 to 10 comma-separated fields: name, latitude, "
                "longitude, altitude [, diameter, G/T, G/T elevation, Tsys, antennas, peak gain]"
            )
        row = dict(zip(columns, parts))
        name = row["name"]

        def _num(key):
            text = row.get(key, "")
            return float(text) if text else None

        try:
            lat, lon, alt = (float(row[k]) for k in STATION_COLUMNS[1:4])
            if _num("antenna_diameter_m") is not None:
                diameters[name] = _num("antenna_diameter_m")
            if gt_values is not None and _num("gt_dbk") is not None:
                gt_values[name] = {"gt_dbk": _num("gt_dbk"), "ref_elevation_deg": _num("gt_elevation_deg"),
                                   "tsys_k": _num("tsys_k")}
            if gains is not None and _num("gain_dbi") is not None:
                gains[name] = _num("gain_dbi")
            if row.get("antennas"):
                count = int(float(row["antennas"]))
                if count < 1:
                    raise ValueError("the number of antennas must be at least 1")
                if antennas is not None:
                    antennas[name] = count
        except ValueError as exc:
            raise ValueError(
                f"Invalid numeric value on line {line_no} in {file_path}: {exc}"
            ) from exc
        stations[name] = (lat, lon, alt)

    if not stations:
        raise ValueError(f"No ground stations found in file: {file_path}")
    return stations, diameters


def reload_ground_stations(file_path: str) -> dict[str, tuple[float, float, float]]:
    """Reload the global ground station list from ``file_path``.

    This helper validates the file by reusing :func:`load_ground_stations`, then
    updates :data:`GROUND_STATIONS_FILE` and :data:`GROUND_STATIONS` in-place so
    other modules (e.g. the GUI) immediately see the refreshed catalogue.
    """

    global GROUND_STATIONS_FILE, GROUND_STATIONS, GROUND_STATION_DIAMETERS, GROUND_STATION_GT

    file_path = os.path.abspath(file_path)
    gt_values: dict = {}
    counts: dict = {}
    gains: dict = {}
    stations, diameters = _read_ground_stations(file_path, gt_values, counts, gains)
    GROUND_STATIONS_FILE = file_path
    GROUND_STATIONS = stations
    GROUND_STATION_DIAMETERS = diameters
    GROUND_STATION_ANTENNAS.clear()
    GROUND_STATION_ANTENNAS.update(counts)
    GROUND_STATION_GT = gt_values
    GROUND_STATION_GAINS.clear()
    GROUND_STATION_GAINS.update(gains)
    return stations


# Antenna diameter (m) of the stations whose catalogue line gives it.
GROUND_STATION_DIAMETERS: dict[str, float] = {}
# Own G/T of the stations whose catalogue line gives it (see _read_ground_stations).
GROUND_STATION_GT: dict[str, dict] = {}
# Number of antennas of the stations whose catalogue line gives it (default 1).
GROUND_STATION_ANTENNAS: dict[str, int] = {}
# Peak gain (dBi) of the stations whose catalogue line gives it: the Gmax of the S.465 pattern.
GROUND_STATION_GAINS: dict[str, float] = {}
try:
    GROUND_STATIONS, GROUND_STATION_DIAMETERS = _read_ground_stations(
        gt_values=GROUND_STATION_GT, antennas=GROUND_STATION_ANTENNAS, gains=GROUND_STATION_GAINS
    )
except Exception as exc:  # pragma: no cover - fallback for packaging/runtime errors
    print(f"Warning: using fallback ground stations: {exc}", file=sys.stderr)
    GROUND_STATIONS = {
        "Darmstadt": (49.8700, 8.6500, 144),
        "Lannion": (48.7333, -3.4542, 31),
        "Maspalomas": (27.7614, -15.5865, 250),
        "Athens": (37.9838, 23.7275, 70),
        "Kangerlussuaq": (67.0121, -50.7078, 50),
        "Svalbard": (78.2232, 15.6267, 10),
    }


# Antenna pattern data as constants
# Built-in example pattern (the one of missions/AWS/antenna_pattern.txt), used
# until a mission pattern is loaded.
ANTENNA_PATTERN_ANGLES = np.array([
    -66, -65, -55, -45, -35, -25, -15, -5, 0, 5, 15, 25, 35, 45, 55, 65, 66
])
ANTENNA_PATTERN_GAINS = np.array([
    0.5, 0.5, 1.2, 2.3, 3.5, 4.3, 5.0, 5.5, 5.6, 5.5, 5.0, 4.3, 3.5, 2.3, 1.2, 0.5, 0.5
])
PATTERN_INTERP = interp1d(ANTENNA_PATTERN_ANGLES, ANTENNA_PATTERN_GAINS,
                          kind='linear', fill_value=0.0, bounds_error=False)
MAX_ANTENNA_GAIN = 5.6


def load_antenna_pattern(file_path: str) -> None:
    """Load the satellite antenna pattern from a CSV or text file.

    The file must contain two numeric columns: angle from the antenna
    boresight (nadir) in degrees and gain in dBi, separated by a comma, a
    semicolon (then a decimal comma is accepted, as Excel writes with
    Italian settings), tabs or spaces. Lines that do not start with two numbers
    (a header, ``#`` comments) are skipped.
    Existing global pattern arrays are replaced and the interpolation function
    is updated accordingly.
    """

    rows = []
    with open(file_path, "r", encoding="utf-8-sig") as f:
        for line in f:
            text = line.strip()
            if ";" in text:
                # Semicolon-separated (e.g. Excel with Italian settings): the comma is the decimal mark.
                fields = [field.replace(",", ".") for field in re.split(r"[;\s]+", text) if field]
            else:
                fields = [field for field in re.split(r"[,\s]+", text) if field]
            try:
                rows.append((float(fields[0]), float(fields[1])))
            except (IndexError, ValueError):
                continue
    if len(rows) < 2:
        raise ValueError("Antenna pattern file must have at least two rows of angle and gain")
    data = np.array(sorted(rows))
    set_antenna_pattern(data[:, 0], data[:, 1])


def set_isotropic_antenna_pattern() -> None:
    """Use a 0 dBi pattern at every angle (a mission without antenna pattern)."""

    set_antenna_pattern(np.array([-180.0, 180.0]), np.array([0.0, 0.0]))


def set_antenna_pattern(angles: np.ndarray, gains: np.ndarray) -> None:
    """Make ``gains`` (dBi) versus ``angles`` (deg from nadir) the satellite antenna pattern."""

    global ANTENNA_PATTERN_ANGLES, ANTENNA_PATTERN_GAINS, PATTERN_INTERP, MAX_ANTENNA_GAIN

    ANTENNA_PATTERN_ANGLES = np.asarray(angles, dtype=float)
    ANTENNA_PATTERN_GAINS = np.asarray(gains, dtype=float)
    PATTERN_INTERP = interp1d(
        ANTENNA_PATTERN_ANGLES,
        ANTENNA_PATTERN_GAINS,
        kind="linear",
        fill_value=0.0,
        bounds_error=False,
    )
    MAX_ANTENNA_GAIN = float(np.max(ANTENNA_PATTERN_GAINS))
# Speed of light in km/s used for Doppler calculations
C_KM_S = 299_792.458
def satellite_antenna_gain_dbi(angle_deg: float | np.ndarray) -> float | np.ndarray:
    """Satellite antenna gain (dBi) from the pattern, at an angle from nadir (deg).

    Angles outside the pattern table give 0 dBi.
    """

    gains = PATTERN_INTERP(np.atleast_1d(angle_deg))
    if np.isscalar(angle_deg):
        return float(gains[0])
    return gains


def off_nadir_angle_deg(elevation_deg: float, sat_altitude_km: float, gs_altitude_km: float = 0.0) -> float:
    """Angle (deg) between the satellite nadir and the ground station direction.

    Spherical Earth, circular orbit: ``sin(η) = (R + h_gs)·cos(el) / (R + h_sat)``.
    It is the angle at which a nadir-pointing satellite antenna sees a
    ground station at elevation ``el``.
    """

    r_gs = EARTH_RADIUS_KM + gs_altitude_km
    r_sat = EARTH_RADIUS_KM + sat_altitude_km
    ratio = r_gs * math.cos(math.radians(elevation_deg)) / r_sat
    return math.degrees(math.asin(max(-1.0, min(1.0, ratio))))


def antenna_pattern(angle_deg: float | np.ndarray) -> float | np.ndarray:
    """Return the satellite antenna pattern loss for a given off-nadir angle.

    The loss is the peak gain of the pattern minus the gain at the angle
    between the antenna boresight (nadir) and the ground station.

    Parameters
    ----------
    angle_deg : float or ndarray
        Off-boresight angle(s) in degrees.

    Returns
    -------
    float or ndarray
        Corresponding pointing loss in dB. If an array of angles is given,
        an array of losses with the same shape is returned.
    """

    angles = np.atleast_1d(angle_deg)
    gains = PATTERN_INTERP(angles)
    losses = MAX_ANTENNA_GAIN - gains
    losses = np.clip(losses, 0.0, None)

    if np.isscalar(angle_deg):
        return float(losses[0])
    return losses



def calculate_doppler_shift(
    topocentric: "ToposAt",
    freq: u.Quantity,
) -> float:
    """Compute Doppler shift in kHz for the given topocentric position.

    Parameters
    ----------
    topocentric : :class:`~skyfield.positionlib.Geocentric`
        Relative position of satellite with respect to ground station.
    freq : :class:`~astropy.units.Quantity`
        Transmit frequency.

    Returns
    -------
    float
        Doppler frequency shift in **kHz**. Positive values indicate an
        approaching satellite (frequency increase).
    """
    los = topocentric.position.km
    rel_vel = topocentric.velocity.km_per_s
    los_unit = los / np.linalg.norm(los)
    radial_velocity = np.dot(rel_vel, los_unit)
    doppler_hz = -radial_velocity / C_KM_S * freq.to(u.Hz).value
    doppler_khz = doppler_hz/1000
    return float(doppler_khz)

def atmospheric_attenuation(
    lat: float,
    lon: float,
    freq_ghz: float,
    p: float,
    d_gs: float,
    alt_gs: float,
    include_scintillation: bool = True,
) -> float:
    """Return slant path atmospheric attenuation in dB.

    The ITU-R model internally estimates the point rainfall rate (R001) from
    Recommendation P.837 when it is not provided explicitly.

    ``include_scintillation`` toggles the ITU-R P.618 *tropospheric*
    scintillation term (relevant mainly above ~4 GHz). This is unrelated to
    ionospheric scintillation, which ``itur`` does not model.
    """
    try:
        _, _, _, _, A_tot = itu.atmospheric_attenuation_slant_path(
            lat,
            lon,
            freq_ghz,
            MIN_ELEVATION_DEG,
            p,
            d_gs,
            hs=alt_gs,
            return_contributions=True,
            include_gas=True,
            include_rain=True,
            include_clouds=True,
            include_scintillation=include_scintillation,
        )
        return float(A_tot.value if hasattr(A_tot, "value") else A_tot)
    except Exception as e:
        print(
            f"Error calculating atmospheric attenuation: {e}",
            file=sys.stderr,
        )
        print(
            "  Inputs for error: "
            f"lat={lat}, lon={lon}, freq_GHz={freq_ghz}, "
            f"elev={MIN_ELEVATION_DEG}, P={p}, "
            f"D={d_gs}, h_s={alt_gs}",
            file=sys.stderr,
        )
        return 0.0


# Elevations (deg) at which the pass analysis evaluates the ITU-R atmospheric
# model; the samples of a pass are interpolated between them.
ATMOSPHERE_ELEVATION_GRID_DEG = np.array(
    [0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0, 40.0, 50.0, 60.0, 75.0, 90.0]
)
# Mean radiating temperature of the atmosphere (ITU-R P.618 §3: 275 K) and
# cosmic background (K), for the sky noise temperature.
ATMOSPHERE_MEAN_TEMPERATURE_K = 275.0
COSMIC_BACKGROUND_K = 2.7


def atmospheric_attenuation_vs_elevation(
    lat: float,
    lon: float,
    freq_ghz: float,
    p: float,
    d_gs: float,
    alt_gs: float,
    include_scintillation: bool = True,
    elevations_deg: np.ndarray = ATMOSPHERE_ELEVATION_GRID_DEG,
    return_absorptive: bool = False,
):
    """ITU-R slant path attenuation (dB) at each of ``elevations_deg``.

    Returns ``(elevations_deg, attenuation_db)``; use
    :func:`interpolate_vs_elevation` for the samples of a pass. On a model
    error the attenuation at :data:`MIN_ELEVATION_DEG` is used everywhere.
    With ``return_absorptive`` also the absorptive part (gas + cloud + rain,
    without scintillation), the one that radiates noise:
    ``(elevations_deg, attenuation_db, absorptive_db)``.
    """
    elevations = np.asarray(elevations_deg, dtype=float)
    try:
        gas, cloud, rain, _scint, total = itu.atmospheric_attenuation_slant_path(
            lat,
            lon,
            freq_ghz,
            elevations,
            p,
            d_gs,
            hs=alt_gs,
            return_contributions=True,
            include_gas=True,
            include_rain=True,
            include_clouds=True,
            include_scintillation=include_scintillation,
        )
        values = np.asarray(getattr(total, "value", total), dtype=float) * np.ones_like(elevations)
        absorptive = sum(
            np.asarray(getattr(part, "value", part), dtype=float) for part in (gas, cloud, rain)
        ) * np.ones_like(elevations)
    except Exception as e:
        print(f"Error calculating atmospheric attenuation vs elevation: {e}", file=sys.stderr)
        values = np.full_like(
            elevations,
            atmospheric_attenuation(lat, lon, freq_ghz, p, d_gs, alt_gs, include_scintillation),
        )
        absorptive = np.full_like(elevations, atmospheric_attenuation(lat, lon, freq_ghz, p, d_gs, alt_gs, False))
    if return_absorptive:
        return elevations, values, absorptive
    return elevations, values


def interpolate_vs_elevation(
    elevation_deg: float | np.ndarray, elevations_deg: np.ndarray, values: np.ndarray
) -> float | np.ndarray:
    """Value at ``elevation_deg``, interpolated in a table built at ``elevations_deg``.

    Outside the table the end values are used (below the horizon the
    satellite is not in contact anyway).
    """
    result = np.interp(elevation_deg, elevations_deg, values)
    return float(result) if np.isscalar(elevation_deg) else result


def gt_diameter_scaling_db(diameter_m: float, reference_diameter_m: Optional[float]) -> float:
    """Change of G/T (dB) from an antenna of ``reference_diameter_m`` to one of ``diameter_m``.

    Same feed and receiver: the gain, hence the G/T, scales as the antenna
    area, 20 log10(D / D_ref). 0 without a reference diameter.
    """
    if not reference_diameter_m or diameter_m <= 0:
        return 0.0
    return float(20 * np.log10(diameter_m / reference_diameter_m))


def sky_noise_temperature_k(attenuation_db: float | np.ndarray) -> float | np.ndarray:
    """Sky noise temperature (K) seen through an atmosphere of ``attenuation_db``.

    ITU-R P.618 §3: T = Tm (1 - 10^(-A/10)) + Tc 10^(-A/10), with the mean
    radiating temperature Tm = 275 K and the cosmic background Tc = 2.7 K.
    """
    transmission = 10 ** (-np.asarray(attenuation_db, dtype=float) / 10.0)
    result = ATMOSPHERE_MEAN_TEMPERATURE_K * (1 - transmission) + COSMIC_BACKGROUND_K * transmission
    return float(result) if np.ndim(result) == 0 else result


def ground_station_gt_dbk(
    gt_ref_dbk: float,
    tsys_ref_k: float,
    sky_ref_k: float,
    sky_k: float | np.ndarray,
    radome_loss_db: float = 0.0,
) -> float | np.ndarray:
    """Ground station G/T with the sky noise of the actual elevation and weather.

    ``gt_ref_dbk`` is the G/T for a system noise temperature ``tsys_ref_k``
    that includes the sky noise ``sky_ref_k`` of the reference condition
    (clear sky at the reference elevation). At another elevation, or in
    rain, the sky noise ``sky_k`` replaces ``sky_ref_k``:
    G/T = G/T_ref - 10 log10((Tsys_ref - T_sky,ref + T_sky) / Tsys_ref) - radome loss.
    Ground spill-over of the antenna side lobes is not modelled.
    """
    tsys = tsys_ref_k - sky_ref_k + np.asarray(sky_k, dtype=float)
    result = gt_ref_dbk - 10 * np.log10(tsys / tsys_ref_k) - radome_loss_db
    return float(result) if np.ndim(result) == 0 else result


def gt_reference_sky_noise_k(
    lat: float, lon: float, freq_ghz: float, d_gs: float, alt_gs: float, ref_elevation_deg: float
) -> float:
    """Clear-sky (gas only) sky noise temperature at the G/T reference elevation."""
    atm = atmospheric_attenuation_contributions(
        lat,
        lon,
        freq_ghz,
        ref_elevation_deg,
        50.0,
        d_gs,
        alt_gs,
        include_rain=False,
        include_clouds=False,
        include_scintillation=False,
    )
    return sky_noise_temperature_k(atm["total"])


# --- Sun in the ground station beam (Sun outage) ---------------------------

SUN_ANGULAR_RADIUS_DEG = 0.2665
_SUN_SOLID_ANGLE_SR = math.pi * math.radians(SUN_ANGULAR_RADIUS_DEG) ** 2
_BOLTZMANN = 1.380649e-23
_SPEED_OF_LIGHT = 299792458.0


def sun_altaz_deg(lat_deg: float, lon_deg: float, times_utc) -> tuple[np.ndarray, np.ndarray]:
    """Elevation and azimuth (deg, from North clockwise) of the Sun seen from a place.

    Low-precision solar coordinates of the Astronomical Almanac (about 0.01°
    from 1950 to 2050), with the Greenwich mean sidereal time; no refraction.
    ``times_utc`` is a sequence of timezone-aware datetimes.
    """
    epoch = np.datetime64("2000-01-01T12:00:00")
    stamps = np.array([np.datetime64(t.astimezone(_timezone.utc).replace(tzinfo=None), "us") for t in times_utc])
    n = (stamps - epoch) / np.timedelta64(1, "D")
    mean_lon = np.radians((280.460 + 0.9856474 * n) % 360.0)
    anomaly = np.radians((357.528 + 0.9856003 * n) % 360.0)
    ecl_lon = mean_lon + np.radians(1.915) * np.sin(anomaly) + np.radians(0.020) * np.sin(2 * anomaly)
    obliquity = np.radians(23.439 - 0.0000004 * n)
    ra = np.arctan2(np.cos(obliquity) * np.sin(ecl_lon), np.cos(ecl_lon))
    dec = np.arcsin(np.sin(obliquity) * np.sin(ecl_lon))
    gmst = np.radians((280.46061837 + 360.98564736629 * n) % 360.0)
    hour_angle = gmst + math.radians(lon_deg) - ra
    lat = math.radians(lat_deg)
    elevation = np.arcsin(np.sin(lat) * np.sin(dec) + np.cos(lat) * np.cos(dec) * np.cos(hour_angle))
    azimuth = np.arctan2(
        -np.cos(dec) * np.sin(hour_angle),
        np.sin(dec) * np.cos(lat) - np.cos(dec) * np.sin(lat) * np.cos(hour_angle),
    )
    return np.degrees(elevation), np.degrees(azimuth) % 360.0


def angular_separation_deg(el1, az1, el2, az2) -> np.ndarray:
    """Angle (deg) between two directions given as elevation and azimuth (deg)."""
    el1, az1, el2, az2 = (np.radians(np.asarray(v, dtype=float)) for v in (el1, az1, el2, az2))
    cos_sep = np.sin(el1) * np.sin(el2) + np.cos(el1) * np.cos(el2) * np.cos(az1 - az2)
    return np.degrees(np.arccos(np.clip(cos_sep, -1.0, 1.0)))


def sky_circle_deg(az_deg: float, el_deg: float, radius_deg: float, n: int = 181) -> tuple[np.ndarray, np.ndarray]:
    """(azimuth, elevation) in degrees of the directions ``radius_deg`` away from (``az_deg``, ``el_deg``).

    The cone of that half-angle around a direction of the sky, e.g. the zone
    around an interferer where it falls inside the ground antenna beam.
    """
    el0, az0, d = np.radians(el_deg), np.radians(az_deg), np.radians(radius_deg)
    bearing = np.linspace(0.0, 2.0 * np.pi, n)
    el = np.arcsin(np.clip(np.sin(el0) * np.cos(d) + np.cos(el0) * np.sin(d) * np.cos(bearing), -1.0, 1.0))
    az = az0 + np.arctan2(np.sin(bearing) * np.sin(d) * np.cos(el0), np.cos(d) - np.sin(el0) * np.sin(el))
    return np.degrees(az) % 360.0, np.degrees(el)


@dataclass
class InterfererApproach:
    """Where a pass comes closest to an interferer and where it is within the zone around it.

    The pass is resampled ``samples_per_step`` times finer than its samples
    (azimuth unwrapped and elevation interpolated linearly), so a narrow zone
    is not stepped over. ``position`` is the fractional index of each fine
    point in the original samples (time = first sample + position × step);
    ``closest`` is the fine point of smallest separation and ``entry`` /
    ``exit`` the first and last fine point within the zone (None when the
    pass never enters it).
    """

    az_deg: np.ndarray
    el_deg: np.ndarray
    position: np.ndarray
    separation_deg: np.ndarray
    closest: int
    entry: Optional[int]
    exit: Optional[int]
    # Direction of a moving interferer at each fine point (None for a fixed one).
    interferer_az_deg: Optional[np.ndarray] = None
    interferer_el_deg: Optional[np.ndarray] = None

    @property
    def min_separation_deg(self) -> float:
        return float(self.separation_deg[self.closest])

    @property
    def crosses(self) -> bool:
        return self.entry is not None


def resample_pass(az_deg, el_deg, samples_per_step: int = 30) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(azimuth, elevation, position) of a pass resampled ``samples_per_step`` times finer.

    Between two samples the direction moves along the great circle joining
    them (spherical linear interpolation of the unit vectors), close to the
    real path of the antenna. Interpolating azimuth and elevation linearly
    instead bends each step into a curve, by degrees near the zenith where
    the azimuth turns fast. ``position`` is the fractional index of each
    point in the original samples.
    """
    az = np.asarray(az_deg, dtype=float)
    el = np.asarray(el_deg, dtype=float)
    if el.size == 0:
        raise ValueError("A pass with no samples.")
    position = np.linspace(0.0, el.size - 1, (el.size - 1) * max(1, int(samples_per_step)) + 1)
    if el.size == 1:
        return az % 360.0, el.copy(), position
    vectors = enu_unit_vector(az, el)
    k = np.minimum(np.floor(position).astype(int), el.size - 2)
    t = position - k
    start, end = vectors[:, k], vectors[:, k + 1]
    omega = np.arccos(np.clip(np.sum(start * end, axis=0), -1.0, 1.0))
    small = omega < 1e-9
    sin_omega = np.where(small, 1.0, np.sin(omega))
    w0 = np.where(small, 1.0 - t, np.sin((1.0 - t) * omega) / sin_omega)
    w1 = np.where(small, t, np.sin(t * omega) / sin_omega)
    v = w0 * start + w1 * end
    v /= np.linalg.norm(v, axis=0)
    fine_el = np.degrees(np.arcsin(np.clip(v[2], -1.0, 1.0)))
    fine_az = np.degrees(np.arctan2(v[0], v[1])) % 360.0
    # Exact sample directions (no rounding through the vectors).
    exact = t == 0.0
    fine_az[exact], fine_el[exact] = az[k[exact]] % 360.0, el[k[exact]]
    last = position == el.size - 1
    fine_az[last], fine_el[last] = az[-1] % 360.0, el[-1]
    return fine_az, fine_el, position


def enu_unit_vector(az_deg, el_deg) -> np.ndarray:
    """Unit vectors (East, North, Up) of directions given by azimuth and elevation in degrees, shape (3, n)."""
    az, el = np.radians(np.asarray(az_deg, dtype=float)), np.radians(np.asarray(el_deg, dtype=float))
    return np.array([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)])


def interferer_approach(
    az_deg, el_deg, interferer_az_deg: float, interferer_el_deg: float, radius_deg: float,
    samples_per_step: int = 30, track=None,
) -> InterfererApproach:
    """Separation between the antenna pointing along a pass and an interferer.

    A fixed interferer is at (``interferer_az_deg``, ``interferer_el_deg``); a moving one is given by ``track``,
    a function of the fractional sample positions returning its (azimuth, elevation) arrays: while it is below
    the horizon it does not count (infinite separation).
    """
    fine_az, fine_el, position = resample_pass(az_deg, el_deg, samples_per_step)
    moving_az = moving_el = None
    if track is not None:
        moving_az, moving_el = (np.asarray(v, dtype=float) for v in track(position))
        separation = angular_separation_deg(fine_el, fine_az, moving_el, moving_az)
        separation = np.where(moving_el > 0.0, separation, np.inf)
    else:
        separation = angular_separation_deg(fine_el, fine_az, interferer_el_deg, interferer_az_deg)
    inside = np.flatnonzero(separation <= radius_deg)
    return InterfererApproach(
        az_deg=fine_az,
        el_deg=fine_el,
        position=position,
        separation_deg=separation,
        closest=int(np.argmin(separation)),
        entry=int(inside[0]) if inside.size else None,
        exit=int(inside[-1]) if inside.size else None,
        interferer_az_deg=moving_az,
        interferer_el_deg=moving_el,
    )


def sun_brightness_temperature_k(freq_ghz: float, solar_flux_sfu: Optional[float] = None) -> float:
    """Brightness temperature (K) of the solar disk at ``freq_ghz``.

    From the solar flux density at that frequency (1 sfu = 1e-22 W/m²/Hz,
    both polarisations), T = S λ² / (2 k Ω_sun); without it, the quiet Sun
    T = 120000 f^-0.75 (f in GHz), about 49 sfu at 1.7 GHz. At solar maximum
    the flux at L/S band is typically 100-250 sfu.
    """
    if solar_flux_sfu is None:
        return 120000.0 * freq_ghz ** -0.75
    wavelength = _SPEED_OF_LIGHT / (freq_ghz * 1e9)
    return solar_flux_sfu * 1e-22 * wavelength ** 2 / (2 * _BOLTZMANN * _SUN_SOLID_ANGLE_SR)


def ground_antenna_gain_dbi(off_axis_deg, peak_gain_dbi: float, diameter_m: float, freq_ghz: float) -> np.ndarray:
    """Gain of a ground station dish ``off_axis_deg`` from its axis.

    Gaussian main beam with half-power beamwidth 70 λ/D, and outside it the
    ITU-R S.465 side-lobe envelope 32 - 25 log10(θ) dBi (at least -10 dBi)
    when it is above the main beam.
    """
    theta = np.maximum(np.asarray(off_axis_deg, dtype=float), 1e-6)
    wavelength = _SPEED_OF_LIGHT / (freq_ghz * 1e9)
    beamwidth = 70.0 * wavelength / diameter_m
    main = peak_gain_dbi - 12.0 * (theta / beamwidth) ** 2
    side = np.maximum(32.0 - 25.0 * np.log10(np.maximum(theta, 1.0)), -10.0)
    return np.where(theta < beamwidth, main, np.minimum(np.maximum(main, side), peak_gain_dbi))


def s465_phi_min_deg(diameter_m: float, freq_ghz: float, receiving: bool = True) -> float:
    """φmin of ITU-R S.465-6 (deg): where its side-lobe envelope starts.

    max(1°, 100 λ/D) for D/λ ≥ 50; max(2°, 114 (D/λ)^-1.09) for D/λ < 50; for a receiving earth
    station antenna with D/λ < 33.3, 2.5° (Note 5, the case of a ground station receiving an interferer).
    """
    d_over_lambda = diameter_m / (_SPEED_OF_LIGHT / (freq_ghz * 1e9))
    if receiving and d_over_lambda < 33.3:
        return 2.5
    if d_over_lambda >= 50.0:
        return max(1.0, 100.0 / d_over_lambda)
    return max(2.0, 114.0 * d_over_lambda ** -1.09)


def dish_peak_gain_dbi(diameter_m: float, freq_ghz: float, efficiency: float = 0.6) -> float:
    """Peak gain (dBi) of a parabolic dish: 10 log10(η (π D / λ)²)."""
    wavelength = _SPEED_OF_LIGHT / (freq_ghz * 1e9)
    return float(10.0 * np.log10(efficiency * (np.pi * diameter_m / wavelength) ** 2))


def s465_gain_dbi(off_axis_deg, peak_gain_dbi: float, diameter_m: float, freq_ghz: float) -> np.ndarray:
    """Ground station antenna gain (dBi) ``off_axis_deg`` from the axis, with the ITU-R S.465-6 side lobes.

    Side lobes (S.465-6): 32 - 25 log10(φ) dBi for φmin ≤ φ < 48°, -10 dBi from 48° to 180°
    (:func:`s465_phi_min_deg`). S.465 gives no main lobe: it is the parabola of RR Appendix 8,
    Gmax - 2.5e-3 (D/λ φ)², down to where it meets the envelope, which is held at its φmin value
    between the two. S.465 is an envelope of the side-lobe peaks (no nulls between lobes), for
    coordination; Recommendation range 2-31 GHz.
    """
    phi = np.abs(np.asarray(off_axis_deg, dtype=float))
    d_over_lambda = diameter_m / (_SPEED_OF_LIGHT / (freq_ghz * 1e9))
    phi_min = s465_phi_min_deg(diameter_m, freq_ghz)
    envelope = np.where(phi < 48.0, 32.0 - 25.0 * np.log10(np.maximum(phi, phi_min)), -10.0)
    main = peak_gain_dbi - 2.5e-3 * (d_over_lambda * phi) ** 2
    return np.minimum(np.maximum(main, envelope), peak_gain_dbi)


def s465_main_lobe_edge_deg(peak_gain_dbi: float, diameter_m: float, freq_ghz: float) -> float:
    """Off-axis angle (deg) where the main lobe of :func:`s465_gain_dbi` meets the side-lobe envelope."""
    d_over_lambda = diameter_m / (_SPEED_OF_LIGHT / (freq_ghz * 1e9))
    phi_min = s465_phi_min_deg(diameter_m, freq_ghz)
    plateau = 32.0 - 25.0 * np.log10(phi_min)
    if plateau >= peak_gain_dbi:
        return 0.0
    edge = np.sqrt((peak_gain_dbi - plateau) / 2.5e-3) / d_over_lambda
    if edge <= phi_min:
        return float(edge)
    # The parabola crosses the decreasing part of the envelope: solve numerically.
    grid = np.linspace(phi_min, 48.0, 4701)
    main = peak_gain_dbi - 2.5e-3 * (d_over_lambda * grid) ** 2
    above = np.flatnonzero(main >= 32.0 - 25.0 * np.log10(grid))
    return float(grid[above[-1]]) if above.size else float(phi_min)


def _lambda_function(p: int, u: np.ndarray) -> np.ndarray:
    """Λ_p(u) = p! (2/u)^p J_p(u), equal to 1 at u = 0 (circular aperture patterns)."""
    from math import factorial

    from scipy.special import jv

    u = np.asarray(u, dtype=float)
    small = np.abs(u) < 1e-9
    safe = np.where(small, 1.0, u)
    return np.where(small, 1.0, factorial(p) * (2.0 / safe) ** p * jv(p, safe))


def aperture_gain_dbi(
    off_axis_deg,
    peak_gain_dbi: float,
    diameter_m: float,
    freq_ghz: float,
    edge_taper_db: float = 10.0,
    floor_dbi: float = -10.0,
) -> np.ndarray:
    """Gain (dBi) of a circular aperture with a parabolic-on-pedestal illumination.

    The aperture field is C + (1 - C)(1 - r²), with C = 10^(-edge_taper/20) the field at the rim, as a
    feed illuminates a dish: its far field is C Λ1(u) + (1 - C) Λ2(u) / 2 (normalised to 1 on axis) with
    u = π D/λ sin φ, times the obliquity factor (1 + cos φ)/2. This gives the main lobe, the nulls and
    the near side lobes; the far side lobes of a real dish come from the feed spillover, blockage and
    struts, which the formula leaves out, hence the ``floor_dbi`` below which the gain is not taken.
    """
    phi = np.radians(np.abs(np.asarray(off_axis_deg, dtype=float)))
    wavelength = 0.299792458 / freq_ghz
    u = np.pi * diameter_m / wavelength * np.sin(np.minimum(phi, np.pi / 2))
    c = 10 ** (-edge_taper_db / 20.0)
    field = (c * _lambda_function(1, u) + (1 - c) * _lambda_function(2, u) / 2.0) / (c + (1 - c) / 2.0)
    field = field * (1 + np.cos(phi)) / 2.0
    gain = peak_gain_dbi + 20 * np.log10(np.maximum(np.abs(field), 1e-12))
    gain = np.where(phi > np.pi / 2, floor_dbi, gain)  # behind the dish: the floor
    return np.maximum(gain, floor_dbi)


def aperture_first_null_deg(diameter_m: float, freq_ghz: float, edge_taper_db: float = 10.0) -> float:
    """Angle (deg) of the first null of :func:`aperture_gain_dbi`: the edge of its main lobe."""
    angles = np.linspace(0.0, 30.0, 30001)
    gain = aperture_gain_dbi(angles, 0.0, diameter_m, freq_ghz, edge_taper_db, -400.0)
    rising = np.flatnonzero((gain[1:-1] < gain[:-2]) & (gain[1:-1] <= gain[2:]))
    return float(angles[rising[0] + 1]) if rising.size else 30.0


def _d_over_lambda(diameter_m: float, freq_ghz: float) -> float:
    return diameter_m / (_SPEED_OF_LIGHT / (freq_ghz * 1e9))


def sa509_angles_deg(peak_gain_dbi: float, diameter_m: float, freq_ghz: float) -> tuple[float, float, float]:
    """(φ0, φ1, φ2) of ITU-R SA.509-3 single entry: half the 3 dB beamwidth, end of the main lobe, start of
    the 32 - 25 log φ envelope. φ0 = 20√3 / (D/λ) (recommends 1.3), φ1 = φ0 √(17/3), φ2 = 10^((49 - G0)/25)."""
    phi0 = 20.0 * math.sqrt(3.0) / _d_over_lambda(diameter_m, freq_ghz)
    return phi0, phi0 * math.sqrt(17.0 / 3.0), 10 ** ((49.0 - peak_gain_dbi) / 25.0)


def sa509_gain_dbi(off_axis_deg, peak_gain_dbi: float, diameter_m: float, freq_ghz: float) -> np.ndarray:
    """ITU-R SA.509-3 single-entry pattern (space research earth stations, worst case from one source).

    G0 - 3 (φ/φ0)² to φ1, G0 - 17 to φ2, 32 - 25 log φ to 48°, -10 dBi to 80°, -5 dBi to 120°, -10 dBi
    to 180°. Specified for D/λ ≥ 100 and about 1-30 GHz.
    """
    phi = np.abs(np.asarray(off_axis_deg, dtype=float))
    phi0, phi1, phi2 = sa509_angles_deg(peak_gain_dbi, diameter_m, freq_ghz)
    envelope = 32.0 - 25.0 * np.log10(np.maximum(phi, 1e-6))
    gain = np.select(
        [phi < phi1, phi < phi2, phi < 48.0, phi < 80.0, phi < 120.0],
        [peak_gain_dbi - 3.0 * (phi / phi0) ** 2, np.full_like(phi, peak_gain_dbi - 17.0), envelope,
         np.full_like(phi, -10.0), np.full_like(phi, -5.0)],
        -10.0,
    )
    return np.minimum(gain, peak_gain_dbi)


def s1428_parameters(peak_gain_dbi: float, diameter_m: float, freq_ghz: float) -> tuple[float, float, float]:
    """(G1 dBi, φm deg, φr deg) of ITU-R S.1428-1 with the station Gmax.

    D/λ ≤ 100: G1 = 29 - 25 log(95 λ/D), φr = 95 λ/D; D/λ > 100: G1 = -1 + 15 log(D/λ), φr = 15.85 (D/λ)^-0.6;
    φm = 20 λ/D √(Gmax - G1).
    """
    d = _d_over_lambda(diameter_m, freq_ghz)
    if d <= 100.0:
        g1, phi_r = 29.0 - 25.0 * math.log10(95.0 / d), 95.0 / d
    else:
        g1, phi_r = -1.0 + 15.0 * math.log10(d), 15.85 * d ** -0.6
    phi_m = 20.0 / d * math.sqrt(max(peak_gain_dbi - g1, 0.0))
    return g1, phi_m, phi_r


def s1428_gain_dbi(off_axis_deg, peak_gain_dbi: float, diameter_m: float, freq_ghz: float) -> np.ndarray:
    """ITU-R S.1428-1 pattern, for interference from moving (non-GSO) sources.

    Gmax - 2.5e-3 (D/λ φ)² to φm, G1 to φr, then for D/λ ≤ 25: 29 - 25 log φ to 33.1°, -9 dBi to 80°,
    -5 dBi to 180°; for 25 < D/λ ≤ 100: the same to 80°, -4 dBi to 120°, -9 dBi to 180°; for D/λ > 100:
    29 - 25 log φ to 10°, 34 - 30 log φ to 34.1°, -12 dBi to 80°, -7 dBi to 120°, -12 dBi to 180°.
    Specified for D/λ ≥ 20 and 10.7-30 GHz: below D/λ 20 the 20-25 case is used.
    """
    phi = np.abs(np.asarray(off_axis_deg, dtype=float))
    d = _d_over_lambda(diameter_m, freq_ghz)
    g1, phi_m, phi_r = s1428_parameters(peak_gain_dbi, diameter_m, freq_ghz)
    log = np.log10(np.maximum(phi, 1e-6))
    main = peak_gain_dbi - 2.5e-3 * (d * phi) ** 2
    if d > 100.0:
        conditions = [phi < phi_m, phi < phi_r, phi < 10.0, phi < 34.1, phi < 80.0, phi < 120.0]
        values = [main, np.full_like(phi, g1), 29.0 - 25.0 * log, 34.0 - 30.0 * log, np.full_like(phi, -12.0),
                  np.full_like(phi, -7.0)]
        default = -12.0
    elif d > 25.0:
        conditions = [phi < phi_m, phi < phi_r, phi <= 33.1, phi <= 80.0, phi <= 120.0]
        values = [main, np.full_like(phi, g1), 29.0 - 25.0 * log, np.full_like(phi, -9.0), np.full_like(phi, -4.0)]
        default = -9.0
    else:
        conditions = [phi < phi_m, phi < phi_r, phi < 33.1, phi <= 80.0]
        values = [main, np.full_like(phi, g1), 29.0 - 25.0 * log, np.full_like(phi, -9.0)]
        default = -5.0
    return np.minimum(np.select(conditions, values, default), peak_gain_dbi)


_REFLECTOR_CACHE: dict = {}


def reflector_po_pattern(diameter_m: float, freq_ghz: float, f_over_d: float = 0.4, edge_taper_db: float = 10.0,
                         blockage_m: float = 0.0, feed_back_db: float = -30.0) -> tuple[np.ndarray, np.ndarray]:
    """(off-axis angles deg, gain dBi) of a prime-focus paraboloid by physical optics.

    The feed (at the focus, looking at the dish) has a cos^q(ψ) pattern, q giving ``edge_taper_db`` at the rim
    with the space attenuation, -``feed_back_db`` dB behind it, polarised as Ludwig's third definition. The
    currents 2 n × H induced on the dish radiate the main lobe, the side lobes with their nulls, the rim
    diffraction and the back lobe; the feed's own radiation is added (the spillover past the rim; behind the dish
    the dish currents cancel it). The centre of the dish (``blockage_m`` across) is shadowed by the feed. The
    surface integral is done ring by ring, the azimuth through Bessel functions (the currents have a few
    azimuthal harmonics), for the E- and H-plane cuts, whose powers are averaged. Left out: struts, radome,
    surface errors, the ground; right at 180° the rim caustic of physical optics overstates the back lobe.
    """
    from scipy.special import jv

    key = tuple(round(float(v), 6) for v in (diameter_m, freq_ghz, f_over_d, edge_taper_db, blockage_m, feed_back_db))
    if key in _REFLECTOR_CACHE:
        return _REFLECTOR_CACHE[key]
    if not 0.25 < f_over_d <= 2.0:
        raise ValueError("Reflector: f/D must be above 0.25 and at most 2.")
    if not 0.0 <= blockage_m < diameter_m / 2:
        raise ValueError("Reflector: the blockage must be less than half the diameter.")
    lam = _SPEED_OF_LIGHT / (freq_ghz * 1e9)
    k = 2 * math.pi / lam
    a = diameter_m / 2.0
    f = f_over_d * diameter_m
    psi0 = 2 * math.atan(a / (2 * f))
    q = max(0.0, (-edge_taper_db / 20 * math.log(10) - 2 * math.log(math.cos(psi0 / 2))) / math.log(math.cos(psi0)))
    back = 10 ** (feed_back_db / 20)

    def feed(psi):
        c = np.cos(psi)
        return np.where(c > 0, np.maximum(np.abs(c) ** q, back), back)

    def co_pol(psi, phi):  # Ludwig 3 (x polarisation) of the feed looking along -z, in the dish frame
        s_, c_ = np.sin(psi), np.cos(psi)
        return np.stack([1 - (1 - c_) * np.cos(phi) ** 2, -(1 - c_) * np.sin(phi) * np.cos(phi), s_ * np.cos(phi)])

    nodes, weights = np.polynomial.legendre.leggauss(2000)
    psis = (nodes + 1) * math.pi / 2
    p_feed = 2 * math.pi * np.sum(feed(psis) ** 2 * np.sin(psis) * weights * math.pi / 2)
    d_l = diameter_m / lam
    nodes, weights = np.polynomial.legendre.leggauss(int(4 * d_l) + 60)
    r0 = blockage_m / 2.0
    rho = r0 + (nodes + 1) / 2 * (a - r0)
    weights = weights * (a - r0) / 2
    n_phi, harmonics = 32, 6
    phi = np.arange(n_phi) * 2 * math.pi / n_phi
    rr, pp = np.meshgrid(rho, phi, indexing="ij")
    psi = 2 * np.arctan(rr / (2 * f))
    z = rho ** 2 / (4 * f)
    dist = f + z
    k_hat = np.stack([np.sin(psi) * np.cos(pp), np.sin(psi) * np.sin(pp), -np.cos(psi)])
    normal = np.stack([-rr * np.cos(pp) / (2 * f), -rr * np.sin(pp) / (2 * f), np.ones_like(rr)])  # n dS / dρ dφ ρ
    e = co_pol(psi, pp)
    current = k_hat * np.sum(normal * e, 0) - e * np.sum(normal * k_hat, 0)  # n × (k × e)
    current = current * feed(psi) / (f + rr ** 2 / (4 * f)) * rr
    coefficients = {m: np.mean(current * np.exp(-1j * m * pp), axis=2) for m in range(-harmonics, harmonics + 1)}
    beam = 70.0 / d_l
    theta = np.unique(np.concatenate([np.arange(0.0, min(30.0, 12 * beam), beam / 20),
                                      np.arange(0.0, 30.0, min(beam / 4, 0.5)), np.arange(30.0, 180.01, 0.25)]))
    th = np.radians(theta)
    powers = []
    for cut in (0.0, math.pi / 2):
        arg = k * rho[:, None] * np.sin(th)[None]
        phase = np.exp(1j * k * (np.cos(th)[None] * z[:, None] - dist[:, None])) * weights[:, None]
        integral = np.zeros((3, th.size), complex)
        for m in range(-harmonics, harmonics + 1):
            integral += (coefficients[m] @ (jv(m, arg) * phase)) * (2 * math.pi * 1j ** m * np.exp(1j * m * cut))
        r_hat = np.stack([np.sin(th) * math.cos(cut), np.sin(th) * math.sin(cut), np.cos(th)])
        field = -1j * k / (2 * math.pi) * (integral - r_hat * np.sum(r_hat * integral, 0))
        psi_d = np.arccos(np.clip(-r_hat[2], -1.0, 1.0))
        field = field + feed(psi_d) * co_pol(psi_d, np.arctan2(r_hat[1], r_hat[0])) * np.exp(1j * k * f * np.cos(th))
        powers.append(4 * math.pi * np.sum(np.abs(field) ** 2, 0) / p_feed)
    result = theta, 10 * np.log10(np.maximum(np.mean(powers, 0), 1e-30))
    _REFLECTOR_CACHE[key] = result
    return result


_PATTERN_FILES: dict = {}


def load_ground_pattern_file(path: str) -> tuple[np.ndarray, np.ndarray]:
    """(off-axis angles deg, gain dB relative to the peak) of a measured ground antenna pattern.

    A text file with an angle (deg) and a gain (dBi or dB) per line, separated by spaces, tabs, commas or
    semicolons; lines that do not start with two numbers (headers, comments) are skipped. Angles may be signed
    (both sides of the axis): the higher gain of the two sides is kept at each angle. The peak is the highest
    gain; beyond the last angle the last gain holds.
    """
    stamp = os.path.getmtime(path)
    cached = _PATTERN_FILES.get(path)
    if cached and cached[0] == stamp:
        return cached[1]
    rows = []
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            parts = [p for p in re.split(r"[\s,;]+", line.strip()) if p]
            try:
                rows.append((abs(float(parts[0])), float(parts[1])))
            except (ValueError, IndexError):
                continue
    if len(rows) < 3:
        raise ValueError(f"{os.path.basename(path)}: fewer than three lines of angle and gain.")
    angles = np.array([r[0] for r in rows])
    gains = np.array([r[1] for r in rows])
    unique = np.unique(angles)
    best = np.array([gains[angles == u].max() for u in unique])
    if unique[0] > 1.0:
        raise ValueError(f"{os.path.basename(path)}: the pattern must start within 1° of the axis.")
    if unique[-1] > 180.0:
        raise ValueError(f"{os.path.basename(path)}: angles must be within ±180°.")
    table = unique, best - best.max()
    _PATTERN_FILES[path] = (stamp, table)
    return table


def _parse_pattern_model(model: str) -> tuple[str, list]:
    """'file:<path>' -> ('file', [path]); 'reflector:<f/D>:<blockage m>' -> ('reflector', [f/D, blockage])."""
    if model.startswith("file:"):
        return "file", [model[5:]]
    if model.startswith("reflector"):
        parts = model.split(":")
        return "reflector", [float(parts[1]) if len(parts) > 1 else 0.4, float(parts[2]) if len(parts) > 2 else 0.0]
    return model, []


def _table_pattern(model: str, peak_gain_dbi: float, diameter_m: float, freq_ghz: float, edge_taper_db: float):
    """(angles, gain dBi) of a file or reflector pattern, scaled to the station Gmax."""
    kind, args = _parse_pattern_model(model)
    if kind == "file":
        angles, relative = load_ground_pattern_file(args[0])
    else:
        angles, gain = reflector_po_pattern(diameter_m, freq_ghz, args[0], edge_taper_db, args[1])
        relative = gain - gain[0]
    return angles, peak_gain_dbi + relative


GROUND_PATTERNS = ("s465", "sa509", "s1428", "aperture", "reflector", "file")
GROUND_PATTERN_NAMES = {
    "s465": "ITU-R S.465-6", "sa509": "ITU-R SA.509-3", "s1428": "ITU-R S.1428-1", "aperture": "circular aperture",
}


def ground_pattern_name(model: str) -> str:
    """Name of a ground antenna pattern, for labels and reports."""
    kind, args = _parse_pattern_model(model)
    if kind == "file":
        return f"measured ({os.path.basename(args[0])})"
    if kind == "reflector":
        return f"reflector PO (f/D {args[0]:g}" + (f", {args[1]:g} m blockage)" if args[1] else ")")
    return GROUND_PATTERN_NAMES.get(kind, kind)


def ground_pattern_gain_dbi(off_axis_deg, peak_gain_dbi: float, diameter_m: float, freq_ghz: float,
                            model: str = "s465", edge_taper_db: float = 10.0, floor_dbi: float = -10.0):
    """Ground antenna gain (dBi) off its axis: an ITU-R reference pattern or the theoretical circular aperture."""
    if model == "aperture":
        return aperture_gain_dbi(off_axis_deg, peak_gain_dbi, diameter_m, freq_ghz, edge_taper_db, floor_dbi)
    if model.startswith(("file:", "reflector")):
        angles, gains = _table_pattern(model, peak_gain_dbi, diameter_m, freq_ghz, edge_taper_db)
        phi = np.minimum(np.abs(np.asarray(off_axis_deg, dtype=float)), 180.0)
        return np.interp(phi, angles, gains)
    if model == "sa509":
        return sa509_gain_dbi(off_axis_deg, peak_gain_dbi, diameter_m, freq_ghz)
    if model == "s1428":
        return s1428_gain_dbi(off_axis_deg, peak_gain_dbi, diameter_m, freq_ghz)
    return s465_gain_dbi(off_axis_deg, peak_gain_dbi, diameter_m, freq_ghz)


def ground_pattern_main_lobe_edge_deg(peak_gain_dbi: float, diameter_m: float, freq_ghz: float,
                                      model: str = "s465", edge_taper_db: float = 10.0) -> float:
    """Edge (deg) of the main lobe: RR Appendix 8 for S.465, φ1 for SA.509, φm for S.1428, the first null
    for the aperture."""
    if model == "aperture":
        return aperture_first_null_deg(diameter_m, freq_ghz, edge_taper_db)
    if model.startswith(("file:", "reflector")):  # the first minimum after the peak
        angles, gains = _table_pattern(model, peak_gain_dbi, diameter_m, freq_ghz, edge_taper_db)
        rising = np.flatnonzero((gains[1:-1] < gains[:-2]) & (gains[1:-1] <= gains[2:]))
        return float(angles[rising[0] + 1]) if rising.size else float(angles[-1])
    if model == "sa509":
        return float(sa509_angles_deg(peak_gain_dbi, diameter_m, freq_ghz)[1])
    if model == "s1428":
        return float(s1428_parameters(peak_gain_dbi, diameter_m, freq_ghz)[1])
    return s465_main_lobe_edge_deg(peak_gain_dbi, diameter_m, freq_ghz)


def ground_pattern_back_deg(model: str, diameter_m: float, freq_ghz: float) -> Optional[float]:
    """Angle (deg) from which the pattern is at its far (spillover / back) levels; None for the aperture, a file
    and the reflector simulation."""
    if model == "aperture" or model.startswith(("file:", "reflector")):
        return None
    if model == "s1428":
        return 34.1 if _d_over_lambda(diameter_m, freq_ghz) > 100.0 else 33.1
    return 48.0


def ground_pattern_validity(model: str, diameter_m: float, freq_ghz: float) -> str:
    """Where the chosen reference pattern is outside its specified range (empty when inside)."""
    d = _d_over_lambda(diameter_m, freq_ghz)
    notes = []
    if model.startswith("reflector"):
        return ("Prime-focus physical optics: struts, radome, surface errors and the ground left out; a "
                "Cassegrain dish has other far lobes.")
    if model == "s465" and not 2.0 <= freq_ghz <= 31.0:
        notes.append("S.465 is specified for 2–31 GHz")
    if model == "sa509":
        if d < 100.0:
            notes.append(f"SA.509 is specified for D/λ ≥ 100 (here {d:.0f})")
        if not 1.0 <= freq_ghz <= 30.0:
            notes.append("SA.509 is specified for about 1–30 GHz")
    if model == "s1428":
        if d < 20.0:
            notes.append(f"S.1428 is specified for D/λ ≥ 20 (here {d:.0f}: its 20–25 case is used)")
        if not 10.7 <= freq_ghz <= 30.0:
            notes.append("S.1428 is specified for 10.7–30 GHz")
    return "; ".join(notes) + (": an approximation here." if notes else "")


GSO_RADIUS_KM = 42164.17


def gso_azel_deg(lat_deg: float, lon_deg: float, alt_m: float, sat_lon_deg: float) -> tuple[float, float]:
    """(azimuth, elevation) in degrees of a geostationary satellite at longitude ``sat_lon_deg`` (°E) seen from a
    station (WGS84), the satellite on the equator at 42164 km from the centre of the Earth."""
    a, f = 6378.137, 1 / 298.257223563
    e2 = f * (2 - f)
    lat, lon = math.radians(lat_deg), math.radians(lon_deg)
    n = a / math.sqrt(1 - e2 * math.sin(lat) ** 2)
    h = alt_m / 1000.0
    station = np.array([(n + h) * math.cos(lat) * math.cos(lon), (n + h) * math.cos(lat) * math.sin(lon),
                        (n * (1 - e2) + h) * math.sin(lat)])
    s_lon = math.radians(sat_lon_deg)
    d = np.array([GSO_RADIUS_KM * math.cos(s_lon), GSO_RADIUS_KM * math.sin(s_lon), 0.0]) - station
    east = np.array([-math.sin(lon), math.cos(lon), 0.0])
    north = np.array([-math.sin(lat) * math.cos(lon), -math.sin(lat) * math.sin(lon), math.cos(lat)])
    up = np.array([math.cos(lat) * math.cos(lon), math.cos(lat) * math.sin(lon), math.sin(lat)])
    e, nn, uu = float(d @ east), float(d @ north), float(d @ up)
    return math.degrees(math.atan2(e, nn)) % 360.0, math.degrees(math.atan2(uu, math.hypot(e, nn)))


def satellite_azel_deg(tle: tuple, lat_deg: float, lon_deg: float, alt_m: float, times) -> tuple[np.ndarray, np.ndarray]:
    """(azimuth, elevation) arrays in degrees of the satellite of ``tle`` (line 1, line 2) seen from a station
    at ``times`` (UTC datetimes or a Skyfield Time)."""
    from skyfield.api import EarthSatellite, load, wgs84

    ts = load.timescale()
    if not hasattr(times, "tt"):
        stamps = [t if getattr(t, "tzinfo", None) else t.replace(tzinfo=_timezone.utc)
                  for t in (pd_to_datetimes(times))]
        times = ts.from_datetimes(stamps)
    satellite = EarthSatellite(tle[0], tle[1], "INTERFERER", ts)
    station = wgs84.latlon(lat_deg, lon_deg, elevation_m=alt_m)
    alt, az, _distance = (satellite - station).at(times).altaz()
    return np.atleast_1d(az.degrees % 360.0), np.atleast_1d(alt.degrees)


def pd_to_datetimes(times) -> list:
    """A list of datetimes from datetimes, pandas Timestamps or a DatetimeIndex / Series."""
    out = []
    for t in list(times):
        to_py = getattr(t, "to_pydatetime", None)
        out.append(to_py() if to_py else t)
    return out


def sun_noise_temperature_k(
    separation_deg,
    sun_elevation_deg,
    peak_gain_dbi: float,
    diameter_m: float,
    freq_ghz: float,
    solar_flux_sfu: Optional[float] = None,
) -> np.ndarray:
    """Antenna noise temperature (K) added by the Sun ``separation_deg`` from the antenna axis.

    The solar disk, small compared with the beam, adds T_sun Ω_sun G(θ) / 4π;
    nothing when the Sun is below the horizon.
    """
    gain = 10 ** (ground_antenna_gain_dbi(separation_deg, peak_gain_dbi, diameter_m, freq_ghz) / 10.0)
    added = sun_brightness_temperature_k(freq_ghz, solar_flux_sfu) * _SUN_SOLID_ANGLE_SR * gain / (4 * math.pi)
    return np.where(np.asarray(sun_elevation_deg) > -SUN_ANGULAR_RADIUS_DEG, added, 0.0)


# Sections of ``parameters.json`` holding the inputs of the fixed-elevation
# (static) link budget popups, so they don't have to be retyped every time.
FIXED_LINK_BUDGET_SECTIONS = {
    "downlink": "fixed_elevation_downlink",
    "uplink": "fixed_elevation_uplink",
}


def extract_json_section(payload: Any, section: str) -> Dict[str, Any]:
    """Return ``payload[section]`` from a parameters JSON payload.

    Raises ``ValueError`` when the payload is not a JSON object or has no
    such section (or the section is not an object).
    """

    if not isinstance(payload, dict):
        raise ValueError("The file must contain a JSON object.")
    if section not in payload:
        raise ValueError(f"The file has no '{section}' section.")
    values = payload[section]
    if not isinstance(values, dict):
        raise ValueError(f"The '{section}' section must be a JSON object.")
    return values


def save_json_section(
    file_path: str,
    section: str,
    values: Dict[str, Any],
    top_level: Optional[Dict[str, Any]] = None,
) -> None:
    """Write ``values`` as ``section`` of the JSON file at ``file_path``.

    ``top_level`` keys (e.g. the main panel parameters used by the section)
    are written at the top level of the file as well, replacing only those
    keys.

    Every other key already in the file is kept, so the static link budget
    inputs can be saved straight into ``parameters.json`` alongside the main
    parameters (and are then auto-loaded at startup with it). A missing or
    empty file is created from scratch; an existing file that is not a JSON
    object raises ``ValueError`` instead of being overwritten.
    """

    payload: Dict[str, Any] = {}
    if os.path.isfile(file_path) and os.path.getsize(file_path) > 0:
        with open(file_path, "r", encoding="utf-8") as f:
            existing = json.load(f)
        if not isinstance(existing, dict):
            raise ValueError(f"'{file_path}' does not contain a JSON object; not overwriting it.")
        payload = existing
    payload.update(top_level or {})
    payload[section] = values
    with open(file_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2, ensure_ascii=False)
        f.write("\n")


def slant_range_from_elevation(
    elevation_deg: float,
    sat_altitude_km: float,
    gs_altitude_km: float = 0.0,
) -> float:
    """Return the geometric slant range (km) for a fixed elevation angle.

    Assumes a spherical Earth and a circular orbit at ``sat_altitude_km``;
    does not require a TLE. Used by the fixed-elevation "preliminary" link
    budget calculators, where the actual pass geometry is deliberately
    abstracted away in favour of a single (typically worst-case, minimum)
    elevation angle -- the standard approach for a first-pass link margin
    check before running a full TLE-based analysis.
    """

    r_gs = EARTH_RADIUS_KM + gs_altitude_km
    r_sat = EARTH_RADIUS_KM + sat_altitude_km
    el_rad = np.radians(elevation_deg)
    return float(np.sqrt(r_sat**2 - (r_gs * np.cos(el_rad)) ** 2) - r_gs * np.sin(el_rad))


def atmospheric_attenuation_contributions(
    lat: float,
    lon: float,
    freq_ghz: float,
    elevation_deg: float,
    p: float,
    d_gs: float,
    alt_gs: float,
    include_rain: bool = True,
    include_clouds: bool = True,
    include_scintillation: bool = True,
) -> Dict[str, float]:
    """Return the individual ITU-R P.618 attenuation contributions, in dB.

    Unlike :func:`atmospheric_attenuation` (which always evaluates the model
    at ``MIN_ELEVATION_DEG`` as a single conservative margin applied across a
    whole TLE-derived pass), this accepts an explicit ``elevation_deg`` and
    breaks the total down into its gas/cloud/rain/scintillation components,
    for the fixed-elevation calculators that are independent of any TLE.
    """
    try:
        A_g, A_c, A_r, A_s, A_t = itu.atmospheric_attenuation_slant_path(
            lat,
            lon,
            freq_ghz,
            elevation_deg,
            p,
            d_gs,
            hs=alt_gs,
            return_contributions=True,
            include_gas=True,
            include_rain=include_rain,
            include_clouds=include_clouds,
            include_scintillation=include_scintillation,
        )

        def _val(x):
            return float(x.value if hasattr(x, "value") else x)

        return {
            "gas": _val(A_g),
            "cloud": _val(A_c),
            "rain": _val(A_r),
            "scintillation": _val(A_s),
            "total": _val(A_t),
        }
    except Exception as e:
        print(
            f"Error calculating atmospheric attenuation contributions: {e}",
            file=sys.stderr,
        )
        return {"gas": 0.0, "cloud": 0.0, "rain": 0.0, "scintillation": 0.0, "total": 0.0}


def vswr_mismatch_loss_db(vswr: float) -> float:
    """Return the transmitter/antenna mismatch (VSWR) loss in dB.

    Standard reflection-coefficient formula: with reflection coefficient
    ``gamma = (VSWR - 1) / (VSWR + 1)``, the mismatch loss is
    ``-10*log10(1 - gamma**2)``.
    """

    reflection = (vswr - 1.0) / (vswr + 1.0)
    return float(-10 * np.log10(1 - reflection**2))


def antenna_pointing_loss_db(depointing_deg: float, beamwidth_3db_deg: float) -> float:
    """Return the antenna pointing (depointing) loss in dB.

    Standard parabolic main-lobe approximation ``12 * (theta / theta_3dB)**2``,
    valid for depointing angles well inside the main lobe.
    """

    if beamwidth_3db_deg <= 0:
        raise ValueError("The 3 dB beamwidth must be positive.")
    return float(12.0 * (depointing_deg / beamwidth_3db_deg) ** 2)


def antenna_beamwidth_3db_deg(freq_ghz: float, diameter_m: float) -> float:
    """Approximate 3 dB beamwidth (deg) of a parabolic dish: ``70 * lambda / D``."""

    wavelength_m = 0.299792458 / freq_ghz
    return float(70.0 * wavelength_m / diameter_m)


def polarisation_mismatch_loss_db(tx_axial_ratio_db: float, rx_axial_ratio_db: float) -> Dict[str, float]:
    """Polarisation mismatch loss between two co-rotating elliptical antennas.

    Uses the classic polarisation-efficiency formula for two elliptically
    polarised antennas of the same sense, with the voltage axial ratios
    ``r = 10**(AR_dB / 20)``. The loss depends on the (unknown) relative
    orientation of the polarisation ellipses: ``best`` (aligned major axes)
    and ``worst`` (orthogonal major axes) refer the loss to the antennas'
    total gains.

    ``co_polar`` is the worst case referred to the antennas' co-polar
    (circular, dBic) gains, the usual way circularly polarised antenna gains
    are specified: the cross-polar share of each antenna,
    ``10*log10(1 + rho**2)`` with ``rho = (1 - r) / (1 + r)``, is already
    excluded from its gain and is taken off the loss. This is the formula of
    the reference static link budget sheet and simplifies to
    ``-20*log10(2*(r1 + r2) / ((1 + r1) * (1 + r2)))``; it is never negative
    and is 0 for two perfectly circular antennas.
    """

    r1 = 10 ** (tx_axial_ratio_db / 20.0)
    r2 = 10 ** (rx_axial_ratio_db / 20.0)
    denom = 2 * (1 + r1**2) * (1 + r2**2)
    cross = (r1**2 - 1) * (r2**2 - 1)
    best = 0.5 + (4 * r1 * r2 + cross) / denom
    worst = 0.5 + (4 * r1 * r2 - cross) / denom
    co_polar = -20 * np.log10(2 * (r1 + r2) / ((1 + r1) * (1 + r2)))
    return {
        "best": float(-10 * np.log10(best)),
        "worst": float(-10 * np.log10(worst)),
        "co_polar": float(co_polar),
    }


TOLERANCE_DISTRIBUTIONS = ("TRI", "UNI", "GAU")


def tolerance_statistics(favourable_db: float, adverse_db: float, distribution: str) -> Dict[str, float]:
    """Mean offset and variance of a toleranced link budget contribution.

    ``favourable_db`` and ``adverse_db`` are the (non-negative) deviations of
    the parameter, expressed as their effect on the link margin, from its
    nominal value: the margin ranges over ``[-adverse_db, +favourable_db]``
    around nominal. ``distribution`` follows the usual ECSS/CCSDS link budget
    conventions:

    * ``TRI`` -- triangular, peaking at the nominal value;
    * ``UNI`` -- uniform between the adverse and favourable limits;
    * ``GAU`` -- Gaussian, with the adverse/favourable limits taken as
      +/-3 sigma.

    Returns ``mean_db`` (the offset of the mean from nominal) and
    ``variance_db2``.
    """

    a = -abs(adverse_db)
    b = abs(favourable_db)
    dist = distribution.upper()
    if dist == "TRI":
        mean = (a + b) / 3.0
        variance = (a**2 + b**2 - a * b) / 18.0
    elif dist == "UNI":
        mean = (a + b) / 2.0
        variance = (b - a) ** 2 / 12.0
    elif dist == "GAU":
        mean = (a + b) / 2.0
        variance = ((b - a) / 6.0) ** 2
    else:
        raise ValueError(f"Unknown tolerance distribution '{distribution}' (use TRI, UNI or GAU).")
    return {"mean_db": float(mean), "variance_db2": float(variance)}


def margin_statistics(nominal_margin_db: float, tolerances: list) -> Dict[str, Any]:
    """Statistical margin figures from a list of toleranced contributions.

    Each item of ``tolerances`` is a dict with ``name``, ``favourable_db``,
    ``adverse_db`` and ``distribution`` (see :func:`tolerance_statistics`).
    The contributions are assumed independent, so means add and variances
    add. Returns the favourable/adverse (all tolerances at their limits)
    margins, the mean and variance of the margin, ``mean_minus_3sigma_db``
    and ``worst_case_rss_db`` (nominal margin minus the root-sum-square of
    the adverse tolerances), plus the per-contribution breakdown under
    ``contributions``.
    """

    contributions = []
    mean_offset = 0.0
    variance = 0.0
    adverse_sq = 0.0
    fav_sum = 0.0
    adv_sum = 0.0
    for tol in tolerances:
        fav = abs(tol.get("favourable_db", 0.0))
        adv = abs(tol.get("adverse_db", 0.0))
        dist = tol.get("distribution", "TRI")
        stats = tolerance_statistics(fav, adv, dist)
        contributions.append(
            {
                "name": tol.get("name", ""),
                "key": tol.get("key"),
                "favourable_db": fav,
                "adverse_db": adv,
                "distribution": dist.upper(),
                **stats,
            }
        )
        mean_offset += stats["mean_db"]
        variance += stats["variance_db2"]
        adverse_sq += adv**2
        fav_sum += fav
        adv_sum += adv

    mean = nominal_margin_db + mean_offset
    sigma = float(np.sqrt(variance))
    return {
        "nominal_db": float(nominal_margin_db),
        "favourable_db": float(nominal_margin_db + fav_sum),
        "adverse_db": float(nominal_margin_db - adv_sum),
        "mean_db": float(mean),
        "variance_db2": float(variance),
        "sigma_db": sigma,
        "mean_minus_3sigma_db": float(mean - 3 * sigma),
        "worst_case_rss_db": float(nominal_margin_db - np.sqrt(adverse_sq)),
        "contributions": contributions,
    }


# North geomagnetic (dipole) pole, IGRF-13 epoch 2020.
GEOMAGNETIC_POLE_LAT_DEG = 80.65
GEOMAGNETIC_POLE_LON_DEG = -72.68

# Reference frequency of most published S4 statistics (GPS L1).
GPS_L1_MHZ = 1575.42


def geomagnetic_latitude_deg(lat_deg: float, lon_deg: float) -> float:
    """Approximate geomagnetic latitude from a centred dipole model.

    ``sin(phi_m) = sin(phi) sin(phi_p) + cos(phi) cos(phi_p) cos(lambda - lambda_p)``
    with the dipole pole of :data:`GEOMAGNETIC_POLE_LAT_DEG` /
    :data:`GEOMAGNETIC_POLE_LON_DEG`. Accurate to a few degrees, enough to
    tell the ionospheric scintillation zones apart.
    """

    phi = np.radians(lat_deg)
    phi_p = np.radians(GEOMAGNETIC_POLE_LAT_DEG)
    dlon = np.radians(lon_deg - GEOMAGNETIC_POLE_LON_DEG)
    sin_m = np.sin(phi) * np.sin(phi_p) + np.cos(phi) * np.cos(phi_p) * np.cos(dlon)
    return float(np.degrees(np.arcsin(np.clip(sin_m, -1.0, 1.0))))


# (zone, upper bound of |geomagnetic latitude| in deg, guidance on the S4 to use)
IONOSPHERIC_ZONES = (
    (
        "equatorial",
        20.0,
        "Strongest scintillation (after sunset, solar maximum): use local S4 statistics.",
    ),
    (
        "mid-latitude",
        58.0,
        "Usually weak scintillation: a small manual value is usually enough.",
    ),
    (
        "auroral oval",
        72.0,
        "Scintillation linked to geomagnetic activity: S4 = 0.3 (Kiruna, 99.9%) is representative.",
    ),
    (
        "polar cap",
        90.0,
        "Moderate scintillation: S4 = 0.3 (Kiruna, 99.9%) is a conservative upper bound.",
    ),
)

# Where the S4 guidance comes from, for the popup's info icon.
IONOSPHERIC_ZONES_SOURCE = (
    "Zones from the geomagnetic latitude of a centred dipole (approximate: the auroral oval moves "
    "with geomagnetic activity). S4 = 0.3 at GPS L1, exceeded 0.1% of the time, was measured in "
    "Kiruna (auroral oval) during active years of the solar cycle; ESA technical note "
    "AWS-TN-ESA-SYS-0052 uses it as an upper bound for Svalbard, which lies outside the oval."
)


def ionospheric_zone(geomagnetic_lat_deg: float) -> Dict[str, str]:
    """Ionospheric scintillation zone from the geomagnetic latitude (approximate bounds)."""

    abs_lat = abs(geomagnetic_lat_deg)
    for name, upper, guidance in IONOSPHERIC_ZONES:
        if abs_lat < upper:
            return {"zone": name, "guidance": guidance}
    name, _upper, guidance = IONOSPHERIC_ZONES[-1]
    return {"zone": name, "guidance": guidance}


def ionospheric_scintillation_fade_db(
    s4_ref: float, freq_mhz: float, ref_freq_mhz: float = GPS_L1_MHZ
) -> Dict[str, Any]:
    """Ionospheric scintillation fade from an S4 index (ITU-R P.531).

    The S4 index measured at ``ref_freq_mhz`` is scaled to ``freq_mhz`` as
    ``f**-1.5`` (valid for S4 below about 0.4); the peak-to-peak power
    fluctuation is ``27.5 * S4**1.26`` dB, and the fade is taken as half of
    it (symmetric fluctuation). This is the method of ESA technical note
    AWS-TN-ESA-SYS-0052 for the L-band downlink.
    """

    if s4_ref < 0 or freq_mhz <= 0 or ref_freq_mhz <= 0:
        raise ValueError("S4 must be non-negative and the frequencies positive.")
    s4 = s4_ref * (freq_mhz / ref_freq_mhz) ** -1.5
    fluctuation = 27.5 * s4**1.26
    return {
        "s4_ref": float(s4_ref),
        "ref_freq_mhz": float(ref_freq_mhz),
        "s4": float(s4),
        "peak_to_peak_db": float(fluctuation),
        "fade_db": float(fluctuation / 2.0),
        "valid": bool(max(s4, s4_ref) < 0.4),
    }


def tropospheric_scintillation_model_valid(freq_ghz: float, elevation_deg: float) -> bool:
    """Whether the ITU-R P.618 tropospheric scintillation method applies.

    The method is given for elevations of at least 5 deg and frequencies of
    about 4 to 20 GHz; outside that range the library extrapolates.
    """

    return elevation_deg >= 5.0 and 4.0 <= freq_ghz <= 20.0


# CCSDS TM Space Data Link Protocol (132.0-B) and TM Synchronization and
# Channel Coding (131.0-B) constants, in bytes.
CCSDS_TM_PRIMARY_HEADER_BYTES = 6
CCSDS_TM_OCF_BYTES = 4
CCSDS_TM_FECF_BYTES = 2
CCSDS_SPACE_PACKET_HEADER_BYTES = 6
CCSDS_ASM_BYTES = 4
CCSDS_RS_K = 223
CCSDS_RS_N = 255


def ccsds_tm_overheads(
    interleaving_depth: int,
    ocf: bool = True,
    fecf: bool = False,
    secondary_header_bytes: int = 0,
    convolutional: bool = True,
    packet_length_bytes: Optional[float] = None,
    packet_secondary_header_bytes: float = 0,
    packet_error_control_bytes: float = 0,
) -> Dict[str, Any]:
    """Formatting and coding factors of a CCSDS TM downlink.

    Transfer frames of ``223 * interleaving_depth`` bytes (RS(255,223)
    with interleaving depth I, no virtual fill) carry a 6-byte primary
    header, an optional secondary header, the optional OCF (4 bytes) and
    FECF (2 bytes); the rest is the data field (the First Header Pointer is
    part of the 6-byte primary header). When ``packet_length_bytes`` (total
    Space Packet length, packets spanning frames) is given, the share of
    every packet taken by its 6-byte primary header, its data field header
    (``packet_secondary_header_bytes``, e.g. a CUC time code) and its
    ``packet_error_control_bytes`` (e.g. a 16-bit CRC) is not counted as
    user data.
    Each RS codeblock
    (``255 * I`` bytes) gets a 32-bit attached sync marker, and the whole
    stream is convolutionally encoded at rate 1/2 when ``convolutional``.

    Returns ``frame_bytes``, ``data_field_bytes``, ``user_data_bytes``,
    ``codeblock_bytes``, ``formatting`` (frame / user data), ``coding``
    (channel bits per frame
    bit) and ``total`` (= formatting * coding, the coded-over-information
    bit rate ratio).
    """

    if int(interleaving_depth) != interleaving_depth or not 1 <= interleaving_depth <= 8:
        raise ValueError("The RS interleaving depth must be an integer from 1 to 8.")
    interleaving_depth = int(interleaving_depth)
    frame = CCSDS_RS_K * interleaving_depth
    data_field = (
        frame
        - CCSDS_TM_PRIMARY_HEADER_BYTES
        - int(secondary_header_bytes)
        - (CCSDS_TM_OCF_BYTES if ocf else 0)
        - (CCSDS_TM_FECF_BYTES if fecf else 0)
    )
    if data_field <= 0:
        raise ValueError("The transfer frame has no room left for data.")
    user_data = float(data_field)
    if packet_length_bytes is not None:
        packet_overhead = (
            CCSDS_SPACE_PACKET_HEADER_BYTES + packet_secondary_header_bytes + packet_error_control_bytes
        )
        if min(packet_secondary_header_bytes, packet_error_control_bytes) < 0 or (
            packet_length_bytes <= packet_overhead
        ):
            raise ValueError(
                "The packet length must exceed its header (6 bytes), data field header and "
                "error control."
            )
        user_data = data_field * (packet_length_bytes - packet_overhead) / packet_length_bytes
    codeblock = CCSDS_RS_N * interleaving_depth
    formatting = frame / user_data
    coding = (codeblock + CCSDS_ASM_BYTES) / frame * (2.0 if convolutional else 1.0)
    return {
        "interleaving_depth": interleaving_depth,
        "frame_bytes": frame,
        "data_field_bytes": data_field,
        "user_data_bytes": float(user_data),
        "codeblock_bytes": codeblock,
        "formatting": float(formatting),
        "coding": float(coding),
        "total": float(formatting * coding),
    }


def power_flux_density(
    eirp_dbw: float,
    slant_range_km: float,
    occupied_bandwidth_hz: Optional[float] = None,
) -> Dict[str, float]:
    """Power flux density (PFD) at the receiving site from EIRP and range alone.

    This is the geometric PFD (no atmospheric loss credit taken), matching
    the conservative convention used to check against regulatory PFD limits
    such as the ones in ECSS-E-ST-50-05C.

    Returns ``pfd_dbw_m2`` and, when ``occupied_bandwidth_hz`` is given,
    ``pfd_dbw_m2_per_4khz`` -- the PFD re-normalised to a 4 kHz reference
    bandwidth, assuming a uniform spectral density across the occupied
    bandwidth.
    """

    slant_range_m = slant_range_km * 1000.0
    pfd_dbw_m2 = eirp_dbw - 10 * np.log10(4 * np.pi) - 20 * np.log10(slant_range_m)
    result = {"pfd_dbw_m2": float(pfd_dbw_m2)}
    if occupied_bandwidth_hz:
        result["pfd_dbw_m2_per_4khz"] = float(pfd_dbw_m2 - 10 * np.log10(occupied_bandwidth_hz / 4000.0))
    return result


# Elevations (deg) of the ITU Radio Regulations Art. 21 PFD limit shape: the
# low-elevation limit up to 5°, the high-elevation one from 25°, linear between.
PFD_LIMIT_LOW_ELEVATION_DEG = 5.0
PFD_LIMIT_HIGH_ELEVATION_DEG = 25.0


def pfd_limit_at_elevation(
    low_limit: float,
    high_limit: Optional[float],
    elevation_deg: float | np.ndarray,
) -> float | np.ndarray:
    """PFD limit (dBW/m² in the reference bandwidth) at ``elevation_deg``.

    ITU RR Art. 21 shape: ``low_limit`` from 0 to 5°, ``high_limit`` from 25°
    to 90°, linear in between. Without ``high_limit`` the limit is
    ``low_limit`` at every elevation.
    """
    if high_limit is None:
        result = np.full(np.shape(elevation_deg), float(low_limit))
    else:
        result = np.interp(
            elevation_deg,
            [PFD_LIMIT_LOW_ELEVATION_DEG, PFD_LIMIT_HIGH_ELEVATION_DEG],
            [low_limit, high_limit],
        )
    return float(result) if np.ndim(result) == 0 else result


HORIZON_MASKS_DIR = "horizon_masks"


def horizon_mask_file(station: str) -> str | None:
    """The horizon mask file of ``station`` (horizon_masks/<station>.txt or .csv), if any."""
    for ext in (".txt", ".csv"):
        path = resolve_optional_data_file(os.path.join(HORIZON_MASKS_DIR, f"{station}{ext}"))
        if path:
            return path
    return None


def load_horizon_mask(file_path: str) -> tuple[np.ndarray, np.ndarray]:
    """Read a horizon mask: azimuth (deg from North, clockwise) and minimum elevation (deg).

    Two columns separated by a comma, a semicolon, tabs or spaces; header
    lines and ``#`` comments are skipped. Returns the points sorted by
    azimuth in 0–360°.
    """
    rows = []
    with open(file_path, "r", encoding="utf-8-sig") as f:
        for line in f:
            text = line.strip()
            if ";" in text:
                fields = [field.replace(",", ".") for field in re.split(r"[;\s]+", text) if field]
            else:
                fields = [field for field in re.split(r"[,\s]+", text) if field]
            try:
                rows.append((float(fields[0]) % 360.0, float(fields[1])))
            except (IndexError, ValueError):
                continue
    if not rows:
        raise ValueError("The horizon mask file has no rows of azimuth and elevation")
    data = np.array(sorted(rows))
    return data[:, 0], data[:, 1]


def topocentric_azimuth_deg(sat, gs, times) -> np.ndarray:
    """Azimuth (deg from North, clockwise) of the satellite seen from the station."""
    _, az, _ = (sat - gs).at(times).altaz()
    return np.asarray(az.degrees, dtype=float)


def mask_elevation_deg(
    azimuth_deg: float | np.ndarray, mask: Optional[tuple[np.ndarray, np.ndarray]]
) -> float | np.ndarray:
    """Minimum elevation of the horizon mask at ``azimuth_deg`` (0 without a mask).

    Linear between the points, wrapping around North.
    """
    if mask is None:
        result = np.zeros(np.shape(azimuth_deg))
    else:
        azimuths, elevations = mask
        result = np.interp(np.asarray(azimuth_deg) % 360.0, azimuths, elevations, period=360.0)
    return float(result) if np.ndim(result) == 0 else result


def static_link_losses(
    freq_ghz: float,
    d_gs: float,
    ionospheric_loss_db: float = 0.0,
    ionospheric_s4_ref: Optional[float] = None,
    ionospheric_s4_ref_freq_mhz: float = GPS_L1_MHZ,
    polarisation_loss_db: Optional[float] = None,
    tx_axial_ratio_db: Optional[float] = None,
    rx_axial_ratio_db: Optional[float] = None,
    multipath_loss_db: float = 0.0,
    rx_depointing_deg: Optional[float] = None,
    rx_beamwidth_3db_deg: Optional[float] = None,
) -> Dict[str, Any]:
    """Link losses that do not depend on the elevation, in dB.

    Shared by the fixed-elevation link budget and the pass analysis, so
    both subtract the same values: ionospheric loss (entered, or the
    scintillation fade from an S4 index), polarisation mismatch (entered,
    or the co-polar value from the two axial ratios), multipath and the
    receive antenna pointing loss ``12·(θ/θ3dB)²`` (beamwidth ``70·λ/D``
    from the GS dish when not given). ``total_db`` is their sum.
    """

    ionospheric_scintillation = None
    if ionospheric_s4_ref is not None:
        ionospheric_scintillation = ionospheric_scintillation_fade_db(
            ionospheric_s4_ref, freq_ghz * 1000.0, ionospheric_s4_ref_freq_mhz
        )
        ionospheric_loss_db = ionospheric_scintillation["fade_db"]

    polarisation_range = None
    if tx_axial_ratio_db is not None and rx_axial_ratio_db is not None:
        polarisation_range = polarisation_mismatch_loss_db(tx_axial_ratio_db, rx_axial_ratio_db)
    if polarisation_loss_db is None:
        polarisation_loss_db = polarisation_range["co_polar"] if polarisation_range else 0.0

    rx_pointing_loss_db = 0.0
    if rx_depointing_deg is not None:
        if rx_beamwidth_3db_deg is None:
            rx_beamwidth_3db_deg = antenna_beamwidth_3db_deg(freq_ghz, d_gs)
        rx_pointing_loss_db = antenna_pointing_loss_db(rx_depointing_deg, rx_beamwidth_3db_deg)

    return {
        "ionospheric_loss_db": float(ionospheric_loss_db),
        "ionospheric_scintillation": ionospheric_scintillation,
        "polarisation_loss_db": float(polarisation_loss_db),
        "polarisation_range": polarisation_range,
        "multipath_loss_db": float(multipath_loss_db),
        "rx_pointing_loss_db": float(rx_pointing_loss_db),
        "rx_beamwidth_3db_deg": rx_beamwidth_3db_deg,
        "total_db": float(ionospheric_loss_db + polarisation_loss_db + multipath_loss_db + rx_pointing_loss_db),
    }


def calculate_fixed_elevation_link_budget(
    freq: u.Quantity,
    elevation_deg: float,
    sat_altitude_km: float,
    lat_gs: float,
    lon_gs: float,
    alt_gs_km: float,
    d_gs: float,
    eirp: Optional[float],
    gt: float,
    demod_loss: float,
    bitrate: float,
    overhead: float,
    other_att: float,
    pointing_loss_db: float,
    link_availability_pct: float,
    include_scintillation: bool = True,
    required_ebno: Optional[float] = None,
    tx_power_w: Optional[float] = None,
    antenna_circuit_loss_db: float = 0.0,
    vswr: Optional[float] = None,
    antenna_gain_dbi: Optional[float] = None,
    ionospheric_loss_db: float = 0.0,
    polarisation_loss_db: Optional[float] = 0.0,
    multipath_loss_db: float = 0.0,
    modulation_degradation_db: float = 0.0,
    occupied_bandwidth_hz: Optional[float] = None,
    pfd_limit_dbw_m2_4khz: Optional[float] = None,
    pfd_limit_high_dbw_m2_4khz: Optional[float] = None,
    tx_axial_ratio_db: Optional[float] = None,
    rx_axial_ratio_db: Optional[float] = None,
    rx_depointing_deg: Optional[float] = None,
    rx_beamwidth_3db_deg: Optional[float] = None,
    formatting_overhead: float = 1.0,
    tolerances: Optional[list] = None,
    ionospheric_s4_ref: Optional[float] = None,
    ionospheric_s4_ref_freq_mhz: float = GPS_L1_MHZ,
    gt_model: Optional[Dict[str, float]] = None,
    gt_diameter_scaling_db: float = 0.0,
) -> Dict[str, Any]:
    """Preliminary link budget at a single, user-chosen fixed elevation angle.

    This does not require a TLE: the slant range is derived purely from
    ``elevation_deg`` and ``sat_altitude_km`` via
    :func:`slant_range_from_elevation`. This is the standard "worst case"
    check used to verify a link margin exists before running a full
    TLE-based pass analysis, typically at the minimum operational elevation.

    The budget is computed twice: once for a clear-sky reference condition
    (gas absorption only -- rain, clouds and scintillation set to zero, the
    conventional "Clear" column in a preliminary link budget) and once for
    the rain-faded condition at the configured link availability
    (``p = 100 - link_availability_pct``, with rain/clouds/scintillation
    included). ``ionospheric_loss_db``, ``polarisation_loss_db`` and
    ``multipath_loss_db`` are static extra losses (independent of the
    clear/rain condition) subtracted from the received power in both
    columns, and ``modulation_degradation_db`` is added to the implementation
    loss alongside ``demod_loss``.

    When ``tx_power_w`` is given, the EIRP is computed from the transmit chain
    (``tx_power_dbw - antenna_circuit_loss_db - vswr_loss_db + antenna_gain_dbi``)
    and used in place of ``eirp`` for the whole budget (``eirp_source`` is
    then ``"tx_chain"``, otherwise ``"input"``); ``eirp`` may be ``None`` in
    that case. The EIRP actually used is returned as ``eirp_dbw``. When ``occupied_bandwidth_hz`` is given, the power
    flux density at the receiving site is also returned (see
    :func:`power_flux_density`), together with a margin against
    ``pfd_limit_dbw_m2_4khz`` when that is provided too. With
    ``pfd_limit_high_dbw_m2_4khz`` the limit follows the elevation
    (:func:`pfd_limit_at_elevation`): ``pfd_limit_dbw_m2_4khz`` up to 5°, the
    high one from 25°.

    When ``ionospheric_s4_ref`` is given, the ionospheric loss is the
    scintillation fade derived from it (:func:`ionospheric_scintillation_fade_db`,
    returned under ``ionospheric_scintillation``) instead of
    ``ionospheric_loss_db``. The ground station's geomagnetic latitude and
    ionospheric zone, and whether the tropospheric scintillation model is
    valid at this frequency and elevation, are always returned.

    ``gt_model`` (ground station receiver only) makes ``gt`` the G/T at a
    reference elevation: a dict with ``ref_elevation_deg``, ``tsys_ref_k``
    and ``radome_loss_db``. The G/T of each condition is then corrected for
    its sky noise (:func:`ground_station_gt_dbk`): the sky noise of the clear
    or rain-faded atmosphere at ``elevation_deg`` instead of the clear-sky
    one at the reference elevation. Without it ``gt`` is used as it is.

    ``gt_diameter_scaling_db`` (see :func:`gt_diameter_scaling_db`) is added
    to ``gt`` first: ``gt`` is then the G/T of the reference antenna.

    ``polarisation_loss_db=None`` derives the polarisation mismatch loss from
    ``tx_axial_ratio_db`` and ``rx_axial_ratio_db`` (worst-case orientation,
    referred to co-polar antenna gains: the ``co_polar`` value of
    :func:`polarisation_mismatch_loss_db`) when both are given, and 0
    otherwise. ``rx_depointing_deg`` adds a receive antenna pointing loss
    (:func:`antenna_pointing_loss_db`), using ``rx_beamwidth_3db_deg`` or, if
    that is omitted, the beamwidth of a ``d_gs`` dish at ``freq``. Eb/No is
    referred to the transfer frame bit rate (formatting included, channel coding excluded),
    ``bitrate / overhead * formatting_overhead`` (``overhead`` being the
    total coded-over-information rate ratio). When ``tolerances`` (see
    :func:`margin_statistics`) and ``required_ebno`` are given, each
    condition also carries the statistical margin figures under
    ``margin_statistics``.

    Returns
    -------
    dict
        ``{"slant_range_km", "path_loss_db", "clear": {...}, "rain_faded": {...}, ...}``
        where each condition dict has ``gas_attenuation_db``,
        ``cloud_attenuation_db``, ``rain_attenuation_db``,
        ``scintillation_db``, ``atmospheric_attenuation_db``,
        ``total_propagation_loss_db``, ``rx_power_dbw``, ``cno_dbhz``,
        ``ebno_db`` and, when ``required_ebno`` is given, ``margin_db``. The
        top-level dict always carries ``ionospheric_loss_db``,
        ``polarisation_loss_db``, ``multipath_loss_db`` and
        ``modulation_degradation_db``, and conditionally
        ``tx_power_dbw``, ``vswr_loss_db``, ``effective_gain_dbi``,
        ``pfd_dbw_m2``, ``pfd_dbw_m2_per_4khz`` and ``pfd_margin_db``.
    """

    vswr_loss = vswr_mismatch_loss_db(vswr) if vswr else None
    effective_gain = None
    if antenna_gain_dbi is not None:
        effective_gain = float(antenna_gain_dbi - antenna_circuit_loss_db - (vswr_loss or 0.0))
    tx_power_dbw = None
    if tx_power_w is not None:
        if tx_power_w <= 0:
            raise ValueError("The transmitter power must be greater than 0 W.")
        if antenna_gain_dbi is None:
            raise ValueError("The antenna gain is required to compute the EIRP from the transmitter power.")
        tx_power_dbw = float(10 * np.log10(tx_power_w))
        eirp = tx_power_dbw + effective_gain
        eirp_source = "tx_chain"
    elif eirp is None:
        raise ValueError("Either the EIRP or the transmitter power (with antenna gain) is required.")
    else:
        eirp_source = "input"

    slant_range_km = slant_range_from_elevation(elevation_deg, sat_altitude_km, alt_gs_km)
    freq_ghz = freq.to(u.GHz).value
    path_loss = 20 * np.log10(slant_range_km) + 20 * np.log10(freq_ghz) + 92.45
    losses = static_link_losses(
        freq_ghz,
        d_gs,
        ionospheric_loss_db=ionospheric_loss_db,
        ionospheric_s4_ref=ionospheric_s4_ref,
        ionospheric_s4_ref_freq_mhz=ionospheric_s4_ref_freq_mhz,
        polarisation_loss_db=polarisation_loss_db,
        tx_axial_ratio_db=tx_axial_ratio_db,
        rx_axial_ratio_db=rx_axial_ratio_db,
        multipath_loss_db=multipath_loss_db,
        rx_depointing_deg=rx_depointing_deg,
        rx_beamwidth_3db_deg=rx_beamwidth_3db_deg,
    )
    ionospheric_scintillation = losses["ionospheric_scintillation"]
    ionospheric_loss_db = losses["ionospheric_loss_db"]
    polarisation_range = losses["polarisation_range"]
    polarisation_loss_db = losses["polarisation_loss_db"]
    rx_pointing_loss_db = losses["rx_pointing_loss_db"]
    rx_beamwidth_3db_deg = losses["rx_beamwidth_3db_deg"]
    geomagnetic_lat = geomagnetic_latitude_deg(lat_gs, lon_gs)
    extra_static_loss_db = losses["total_db"]
    demod_loss_total = demod_loss + modulation_degradation_db
    if bitrate > 0 and overhead > 0:
        ebno_bitrate = bitrate / overhead * (formatting_overhead or 1.0)
        bitrate_dbhz = float(10 * np.log10(ebno_bitrate))
    else:
        ebno_bitrate = 0.0
        bitrate_dbhz = float("nan")

    def _condition(p: float, include_rain: bool, include_clouds: bool, include_scint: bool) -> Dict[str, float]:
        atm = atmospheric_attenuation_contributions(
            lat_gs,
            lon_gs,
            freq_ghz,
            elevation_deg,
            p,
            d_gs,
            alt_gs_km,
            include_rain=include_rain,
            include_clouds=include_clouds,
            include_scintillation=include_scint,
        )
        rx_power = eirp - path_loss - atm["total"] - other_att - pointing_loss_db - extra_static_loss_db
        condition_gt = gt
        noise: Dict[str, float] = {}
        if gt_model is not None:
            # Only absorption radiates noise: tropospheric scintillation is left out (ITU-R P.618 §3).
            sky = sky_noise_temperature_k(atm["gas"] + atm["cloud"] + atm["rain"])
            condition_gt = ground_station_gt_dbk(
                gt, gt_model["tsys_ref_k"], sky_ref_k, sky, gt_model.get("radome_loss_db", 0.0)
            )
            noise = {
                "sky_noise_k": sky,
                "system_noise_k": gt_model["tsys_ref_k"] - sky_ref_k + sky,
            }
        received_cno_db = rx_power + condition_gt + 228.6
        cno_db = received_cno_db - demod_loss_total
        ebno = cno_db - bitrate_dbhz
        result: Dict[str, float] = {
            "gas_attenuation_db": atm["gas"],
            "cloud_attenuation_db": atm["cloud"],
            "rain_attenuation_db": atm["rain"],
            "scintillation_db": atm["scintillation"],
            "atmospheric_attenuation_db": atm["total"],
            # Every loss listed in the Propagation section of the results.
            "total_propagation_loss_db": (
                path_loss
                + atm["total"]
                + ionospheric_loss_db
                + polarisation_loss_db
                + multipath_loss_db
                + other_att
            ),
            "rx_power_dbw": rx_power,
            "gt_dbk": condition_gt,
            **noise,
            "received_cno_dbhz": received_cno_db,
            "cno_dbhz": cno_db,
            "ebno_db": ebno,
        }
        if required_ebno is not None:
            result["margin_db"] = ebno - required_ebno
            if tolerances:
                result["margin_statistics"] = margin_statistics(result["margin_db"], tolerances)
        return result

    gt_reference_dbk = gt
    gt = gt + gt_diameter_scaling_db
    sky_ref_k = 0.0
    if gt_model is not None:
        sky_ref_k = gt_reference_sky_noise_k(
            lat_gs, lon_gs, freq_ghz, d_gs, alt_gs_km, gt_model["ref_elevation_deg"]
        )
        if gt_model["tsys_ref_k"] <= sky_ref_k:
            raise ValueError("The system noise temperature must be higher than the sky noise.")
    rain_p = max(0.001, min(50.0, 100.0 - link_availability_pct))
    out: Dict[str, Any] = {
        "slant_range_km": slant_range_km,
        "path_loss_db": path_loss,
        "clear": _condition(rain_p, include_rain=False, include_clouds=False, include_scint=False),
        "rain_faded": _condition(
            rain_p, include_rain=True, include_clouds=True, include_scint=include_scintillation
        ),
        "ionospheric_loss_db": ionospheric_loss_db,
        "polarisation_loss_db": polarisation_loss_db,
        "multipath_loss_db": multipath_loss_db,
        "other_attenuation_db": other_att,
        "modulation_degradation_db": modulation_degradation_db,
        "receiver_degradation_db": demod_loss,
        "rx_pointing_loss_db": rx_pointing_loss_db,
        "eirp_dbw": float(eirp),
        "eirp_source": eirp_source,
        "gt_dbk": gt,
        "gt_reference_dbk": gt_reference_dbk,
        "gt_diameter_scaling_db": gt_diameter_scaling_db,
        "gt_model": dict(gt_model, sky_ref_k=sky_ref_k) if gt_model is not None else None,
        "frequency_mhz": freq_ghz * 1000.0,
        "bitrate_formatted_bps": ebno_bitrate,
        "bitrate_dbhz": bitrate_dbhz,
        "geomagnetic_latitude_deg": geomagnetic_lat,
        "ionospheric_zone": ionospheric_zone(geomagnetic_lat),
        "scintillation_included": bool(include_scintillation),
        "tropospheric_scintillation_valid": tropospheric_scintillation_model_valid(freq_ghz, elevation_deg),
    }
    if ionospheric_scintillation is not None:
        out["ionospheric_scintillation"] = ionospheric_scintillation
    if polarisation_range is not None:
        out["polarisation_loss_range_db"] = polarisation_range
    if rx_depointing_deg is not None:
        out["rx_depointing_deg"] = rx_depointing_deg
        out["rx_beamwidth_3db_deg"] = rx_beamwidth_3db_deg
    if required_ebno is not None:
        out["required_ebno_db"] = required_ebno

    if vswr_loss is not None:
        out["vswr_loss_db"] = vswr_loss
    if effective_gain is not None:
        out["effective_gain_dbi"] = effective_gain
    if tx_power_dbw is not None:
        out["tx_power_dbw"] = tx_power_dbw

    pfd = power_flux_density(eirp, slant_range_km, occupied_bandwidth_hz)
    out["pfd_dbw_m2"] = pfd["pfd_dbw_m2"]
    out["pfd_dbm_m2"] = pfd["pfd_dbw_m2"] + 30.0
    if pfd_limit_dbw_m2_4khz is not None:
        if pfd_limit_high_dbw_m2_4khz is not None:
            out["pfd_limit_low_dbw_m2_4khz"] = pfd_limit_dbw_m2_4khz
            out["pfd_limit_high_dbw_m2_4khz"] = pfd_limit_high_dbw_m2_4khz
        # The limit at this elevation (ITU RR Art. 21 shape).
        pfd_limit_dbw_m2_4khz = pfd_limit_at_elevation(
            pfd_limit_dbw_m2_4khz, pfd_limit_high_dbw_m2_4khz, elevation_deg
        )
        out["pfd_limit_dbw_m2_4khz"] = pfd_limit_dbw_m2_4khz
    if "pfd_dbw_m2_per_4khz" in pfd:
        out["pfd_dbw_m2_per_4khz"] = pfd["pfd_dbw_m2_per_4khz"]
        if pfd_limit_dbw_m2_4khz is not None:
            out["pfd_margin_db"] = float(pfd_limit_dbw_m2_4khz - pfd["pfd_dbw_m2_per_4khz"])

    return out


def prepare_topocentric_data(
    sat: "Satellite",
    gs: "GroundStation",
    times: "Time",
    freq: u.Quantity,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Pre-compute geometry values for a sequence of times.

    Parameters
    ----------
    sat, gs : Skyfield objects
        Satellite and ground station used for the calculations.
    times : :class:`~skyfield.timelib.Time`
        Array of times for which to compute the parameters.
    freq : :class:`~astropy.units.Quantity`
        Downlink frequency used for Doppler computation.

    Returns
    -------
    tuple of ndarrays
        ``(altitudes_deg, slant_ranges_km, doppler_khz, off_boresight_deg)``.
    """

    diff = (sat - gs).at(times)
    alt, _, dist = diff.altaz()
    altitudes_deg = alt.degrees
    slant_ranges_km = dist.km

    los = diff.position.km
    rel_vel = diff.velocity.km_per_s
    los_unit = los / np.linalg.norm(los, axis=0)
    radial_velocity = np.sum(rel_vel * los_unit, axis=0)
    doppler_hz = -radial_velocity / C_KM_S * freq.to(u.Hz).value
    doppler_khz = doppler_hz / 1000.0

    r_sat = sat.at(times).position.km
    r_gs = gs.at(times).position.km
    bore = -r_sat / np.linalg.norm(r_sat, axis=0)
    to_gs = r_gs - r_sat
    to_gs_unit = to_gs / np.linalg.norm(to_gs, axis=0)
    cos_angle = np.sum(bore * to_gs_unit, axis=0)
    cos_angle = np.clip(cos_angle, -1.0, 1.0)
    off_boresight_deg = np.degrees(np.arccos(cos_angle))

    return altitudes_deg, slant_ranges_km, doppler_khz, off_boresight_deg




EARTH_MU_KM3_S2 = 398600.4418
EARTH_ROTATION_RAD_S = 7.2921159e-5


def doppler_rate_hz_s(sat: "Satellite", gs: "GroundStation", times: "Time", freq_hz: float) -> np.ndarray:
    """Rate of change of the Doppler shift (Hz/s) of a carrier at ``freq_hz``.

    From the range acceleration, r'' = (|v|² - r'²)/r + r̂·(a_sat - a_gs),
    with the relative position and velocity of the satellite seen from the
    station (inertial frame), the satellite's two-body gravity and the
    station's centripetal acceleration: Doppler rate = -f r'' / c. Exact at
    every sample, also at the closest approach where a numerical derivative
    over the 30 s step would round off the peak.
    """
    diff = (sat - gs).at(times)
    los = diff.position.km
    rel_vel = diff.velocity.km_per_s
    distance = np.linalg.norm(los, axis=0)
    los_unit = los / distance
    range_rate = np.sum(rel_vel * los_unit, axis=0)
    r_sat = sat.at(times).position.km
    a_sat = -EARTH_MU_KM3_S2 * r_sat / np.linalg.norm(r_sat, axis=0) ** 3
    r_gs = gs.at(times).position.km
    a_gs = -EARTH_ROTATION_RAD_S ** 2 * np.vstack([r_gs[0], r_gs[1], np.zeros_like(r_gs[2])])
    range_accel = (np.sum(rel_vel ** 2, axis=0) - range_rate ** 2) / distance + np.sum(
        los_unit * (a_sat - a_gs), axis=0
    )
    return -range_accel / C_KM_S * freq_hz


def calculate_link_budget_parameters(
    t_sky: "Time",
    sat: "Satellite",
    gs: "GroundStation",
    freq: u.Quantity,
    p: float,
    d_gs: float,
    alt_gs: float,
    eirp_sat: float,
    gt_gs: float,
    demod_loss: float,
    bitrate: float,
    overhead: float,
    cisat_lin: Optional[float],
    other_att: float,
    atm_att: Optional[float] = None,
    pre_alt_deg: Optional[float] = None,
    pre_slant_range_km: Optional[float] = None,
    pre_doppler_khz: Optional[float] = None,
    pre_off_boresight_angle: Optional[float] = None,
    uplink_freq: Optional[u.Quantity] = None,
    eirp_gs: Optional[float] = None,
    gt_sat: Optional[float] = None,
    demod_loss_ul: float | None = None,
    other_att_ul: float | None = None,
    atm_att_ul: Optional[float] = None,
    uplink_bitrate: float | None = None,
    uplink_overhead: float | None = None,
    apply_antenna_pattern: bool = True,
    tx_chain_dbw: Optional[float] = None,
    link_losses_db: float = 0.0,
    modulation_degradation_db: float = 0.0,
    formatting_overhead: float = 1.0,
    ul_link_losses_db: float = 0.0,
    ul_modulation_degradation_db: float = 0.0,
    ul_formatting_overhead: float = 1.0,
) -> Dict[str, Any]:
    
    """Compute link budget parameters for a single time step.
    Parameters
    ----------
    t_sky : :class:`~skyfield.timelib.Time`
        Skyfield time object for which the link budget is evaluated.
    sat : :class:`~skyfield.api.EarthSatellite`
        Satellite for which the pass is computed.
    gs : :class:`~skyfield.api.wgs84.GeographicPosition`
        Ground station location.
    freq : :class:`~astropy.units.Quantity`
        Downlink frequency.
    p : float
        Percentage of time attenuation is exceeded (100 - link availability).
    d_gs : float
        Ground station antenna diameter in metres.
    alt_gs : float
        Ground station altitude in kilometres.
    eirp_sat : float
        Satellite EIRP in dBW.
    gt_gs : float
        Ground station G/T in dB/K.
    demod_loss : float
        Demodulator implementation loss in dB.
    bitrate : float
        Channel bit rate in bits per second.
    overhead : float
        Coding overhead factor used for Eb/No calculation.
    cisat_lin : float or None
        Satellite C/I as a linear ratio, or ``None`` if not used.
    other_att : float
        Any other static attenuation to subtract from the link budget in dB.
    atm_att : float or None
        Pre-computed atmospheric attenuation in dB. If ``None``, it will be
        calculated for each call.
    pre_alt_deg, pre_slant_range_km, pre_doppler_khz, pre_off_boresight_angle : float or None
        Optional pre-computed geometry parameters for this time step. Providing
        these values avoids repeated calls to Skyfield when iterating over many
        epochs.
    uplink_freq : :class:`~astropy.units.Quantity`, optional
        Uplink frequency used to compute the reverse link budget. If omitted,
        uplink metrics are not calculated.
    eirp_gs : float, optional
        Ground station EIRP in dBW used for the uplink budget.
    gt_sat : float, optional
        Satellite G/T in dB/K used for the uplink budget.
    demod_loss_ul : float, optional
        Implementation loss on the satellite receiver for the uplink, in dB.
    other_att_ul : float, optional
        Additional static uplink attenuations in dB.
    atm_att_ul : float, optional
        Pre-computed uplink atmospheric attenuation in dB. If ``None`` it is
        recomputed using :func:`atmospheric_attenuation` with ``uplink_freq``.
    uplink_bitrate : float, optional
        Optional uplink bit rate in bits per second used to derive uplink
        Eb/No. If omitted, the downlink ``bitrate`` is reused.
    uplink_overhead : float, optional
        Optional uplink coding overhead. If omitted, the downlink ``overhead``
        factor is reused for uplink Eb/No calculations.
    apply_antenna_pattern : bool
        Use the satellite antenna pattern (gain versus angle from nadir) at
        each time step. Downlink: with ``tx_chain_dbw`` the EIRP is
        ``tx_chain_dbw`` + the pattern gain towards the ground station;
        without it ``eirp_sat`` is taken at the pattern peak and the pattern
        loss (peak − gain) is subtracted. Uplink: ``gt_sat`` is taken at the
        pattern peak and the pattern loss is subtracted. The ground station
        antenna is assumed to track the satellite (no pointing loss).
    tx_chain_dbw : float, optional
        Satellite transmitter power minus circuit and VSWR losses, in dBW
        (the Tx chain without the antenna gain).
    link_losses_db, ul_link_losses_db : float
        Elevation-independent losses of each direction (ionospheric,
        polarisation, multipath, receive antenna pointing; see
        :func:`static_link_losses`), subtracted from the received power.
    modulation_degradation_db, ul_modulation_degradation_db : float
        Modulator/filter implementation loss, added to the demodulator loss.
    formatting_overhead, ul_formatting_overhead : float
        Frame / user data factor: Eb/No is referred to the transfer frame
        bit rate, coded bit rate × formatting / overhead, as in the
        fixed-elevation link budget.

    Returns
    -------
    dict
        Dictionary containing computed parameters with the following keys:

        ``"Time (UTC)"`` : :class:`datetime.datetime`
            Timestamp corresponding to ``t_sky``.
        ``"Elevation (°)"`` : float
            Elevation angle in degrees.
        ``"Slant Range (km)"`` : float
            Distance to the satellite.
        ``"Path Loss (dB)"`` : float
            Free-space path loss.
        ``"S/C Antenna Gain (dBi)"`` : float or None
            Satellite antenna gain towards the ground station, from the
            pattern (None when ``apply_antenna_pattern`` is off).
        ``"EIRP (dBW)"`` : float
            Downlink EIRP at this time step.
        ``"S/C Antenna Loss (dB)"`` : float
            Pattern peak gain minus the gain towards the ground station
            (0 when ``apply_antenna_pattern`` is off).
        ``"Link Losses (dB)"`` : float
            ``link_losses_db``.
        ``"Off Boresight Angle (°)"``
            Angle between satellite boresight and ground station direction.
        ``"Rx Power (dBW)"`` : float
            Received carrier power.
        ``"C/(No+Io) (dBHz)"`` : float
            Carrier-to-noise-plus-interference density.
        ``"Eb/No (dB)"`` : float
            Energy-per-bit to noise density.
        ``"Doppler Shift (kHz)"`` : float
            Instantaneous Doppler frequency shift expressed in kilohertz.
        ``"Visible"`` : str
            ``"YES"`` if the elevation is above ``MIN_ELEVATION_DEG``°; otherwise ``"NO"``.

        When all uplink parameters are provided, the dictionary also includes
        ``"UL Path Loss (dB)"``, ``"UL Atmospheric Att (dB)"``,
        ``"UL Rx Power (dBW)"``, ``"UL C/No (dBHz)"`` and ``"UL Eb/No (dB)"``.
    """
    if pre_alt_deg is None or pre_slant_range_km is None or pre_doppler_khz is None or pre_off_boresight_angle is None:
        diff = sat - gs
        topocentric = diff.at(t_sky)
    if pre_doppler_khz is None:
        doppler_khz = calculate_doppler_shift(topocentric, freq)
    else:
        doppler_khz = pre_doppler_khz
    if pre_alt_deg is None or pre_slant_range_km is None:
        alt, _, dist = topocentric.altaz()
        elev = alt.degrees
        slant_range_km = dist.km
    else:
        elev = pre_alt_deg
        slant_range_km = pre_slant_range_km
    visible = elev >= MIN_ELEVATION_DEG

    path_loss = (
        20 * np.log10(slant_range_km)
        + 20 * np.log10(freq.to(u.GHz).value)
        + 92.45
    )

    if atm_att is None:
        atm_att = atmospheric_attenuation(
            gs.latitude.degrees,
            gs.longitude.degrees,
            freq.to(u.GHz).value,
            p,
            d_gs,
            alt_gs,
        )

    if pre_off_boresight_angle is None:
        r_sat = sat.at(t_sky).position.km
        r_gs = gs.at(t_sky).position.km
        bore = -r_sat / np.linalg.norm(r_sat)
        to_gs = (r_gs - r_sat) / np.linalg.norm(r_gs - r_sat)
        angle_rad = np.arccos(np.clip(np.dot(bore, to_gs), -1.0, 1.0))
        off_boresight_angle = np.degrees(angle_rad)
    else:
        off_boresight_angle = pre_off_boresight_angle
    if apply_antenna_pattern:
        sat_antenna_gain = satellite_antenna_gain_dbi(off_boresight_angle)
        pointing_loss = antenna_pattern(off_boresight_angle)
        eirp = tx_chain_dbw + sat_antenna_gain if tx_chain_dbw is not None else eirp_sat - pointing_loss
    else:
        sat_antenna_gain = None
        pointing_loss = 0.0
        eirp = eirp_sat

    rx_power = eirp - path_loss - atm_att - other_att - link_losses_db
    cno_db = rx_power + gt_gs + 228.6 - demod_loss - modulation_degradation_db

    if cisat_lin is not None:
        cno_lin = 10 ** (cno_db / 10.0)
        cni_lin = 1.0 / (1.0 / cno_lin + 1.0 / cisat_lin)
        cn0 = 10.0 * np.log10(cni_lin)
    else:
        cn0 = cno_db

    if cn0 is not None and bitrate > 0 and overhead > 0 and formatting_overhead > 0:
        ebno = cn0 - 10 * np.log10(bitrate / overhead * formatting_overhead)
    else:
        ebno = np.nan

    results: Dict[str, Any] = {
        "Time (UTC)": t_sky.utc_datetime(),
        "Elevation (°)": elev,
        "Slant Range (km)": slant_range_km,
        "Path Loss (dB)": path_loss,
        "Atmospheric Att (dB)": atm_att,
        "S/C Antenna Gain (dBi)": sat_antenna_gain,
        "EIRP (dBW)": eirp,
        "S/C Antenna Loss (dB)": pointing_loss,
        "Off Boresight Angle (°)": off_boresight_angle,
        "Link Losses (dB)": link_losses_db,
        "Rx Power (dBW)": rx_power,
        "C/(No+Io) (dBHz)": cn0,
        "Eb/No (dB)": ebno,
        "Doppler Shift (kHz)": doppler_khz,
        "Visible": "YES" if visible else "NO",
        "UL Path Loss (dB)": None,
        "UL Atmospheric Att (dB)": None,
        "UL S/C Antenna Loss (dB)": None,
        "UL Link Losses (dB)": None,
        "UL Rx Power (dBW)": None,
        "UL C/No (dBHz)": None,
        "UL Eb/No (dB)": None,
    }

    if uplink_freq is not None and eirp_gs is not None and gt_sat is not None:
        ul_bitrate = bitrate if uplink_bitrate is None else uplink_bitrate
        ul_overhead = overhead if uplink_overhead is None else uplink_overhead

        ul_path_loss = (
            20 * np.log10(slant_range_km)
            + 20 * np.log10(uplink_freq.to(u.GHz).value)
            + 92.45
        )

        if atm_att_ul is None:
            atm_att_ul = atmospheric_attenuation(
                gs.latitude.degrees,
                gs.longitude.degrees,
                uplink_freq.to(u.GHz).value,
                p,
                d_gs,
                alt_gs,
            )

        ul_pointing_loss = pointing_loss
        ul_other_att = 0.0 if other_att_ul is None else other_att_ul
        ul_demod_loss = 0.0 if demod_loss_ul is None else demod_loss_ul

        ul_rx_power = (
            eirp_gs - ul_path_loss - atm_att_ul - ul_other_att - ul_pointing_loss - ul_link_losses_db
        )
        ul_cno = ul_rx_power + gt_sat + 228.6 - ul_demod_loss - ul_modulation_degradation_db
        ul_ebno = (
            ul_cno - 10 * np.log10(ul_bitrate / ul_overhead * ul_formatting_overhead)
            if ul_bitrate > 0 and ul_overhead > 0 and ul_formatting_overhead > 0
            else np.nan
        )

        results.update(
            {
                "UL Path Loss (dB)": ul_path_loss,
                "UL Atmospheric Att (dB)": atm_att_ul,
                "UL S/C Antenna Loss (dB)": ul_pointing_loss,
                "UL Link Losses (dB)": ul_link_losses_db,
                "UL Rx Power (dBW)": ul_rx_power,
                "UL C/No (dBHz)": ul_cno,
                "UL Eb/No (dB)": ul_ebno,
            }
        )

    return results
