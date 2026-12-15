import math
"""Unit tests for the pure calculation logic in ``calculations.py``.

These tests avoid the Tkinter GUI entirely and focus on the numerical core
of the link budget tool: ground station/antenna pattern file parsing,
Doppler shift, atmospheric attenuation error handling, and the link budget
formulas themselves.
"""

import json
import os
from datetime import datetime, timezone

import astropy.units as u
import numpy as np
import pytest

import calculations


# --------------------------------------------------------------------------
# Ground station catalogue parsing
# --------------------------------------------------------------------------


def test_load_ground_stations_valid(tmp_path):
    gs_file = tmp_path / "ground_stations.txt"
    gs_file.write_text(
        "# comment line, should be ignored\n"
        "\n"
        "Station A, 10.0, 20.0, 100\n"
        "StationB,-5.5,30.25,0\n"
    )
    stations = calculations.load_ground_stations(str(gs_file))
    assert stations == {
        "Station A": (10.0, 20.0, 100.0),
        "StationB": (-5.5, 30.25, 0.0),
    }


def test_load_ground_stations_missing_file(tmp_path):
    missing = tmp_path / "nope.txt"
    with pytest.raises(FileNotFoundError):
        calculations.load_ground_stations(str(missing))


def test_load_ground_stations_wrong_field_count(tmp_path):
    gs_file = tmp_path / "ground_stations.txt"
    gs_file.write_text("OnlyThreeFields, 1.0, 2.0\n")
    with pytest.raises(ValueError, match="4 to 10 comma-separated fields"):
        calculations.load_ground_stations(str(gs_file))


def test_load_ground_stations_bad_numeric_value(tmp_path):
    gs_file = tmp_path / "ground_stations.txt"
    gs_file.write_text("Bad, not_a_number, 2.0, 3.0\n")
    with pytest.raises(ValueError, match="Invalid numeric value"):
        calculations.load_ground_stations(str(gs_file))


def test_load_ground_stations_empty_file_raises(tmp_path):
    gs_file = tmp_path / "ground_stations.txt"
    gs_file.write_text("# only comments\n\n")
    with pytest.raises(ValueError, match="No ground stations found"):
        calculations.load_ground_stations(str(gs_file))


def test_reload_ground_stations_updates_module_globals(tmp_path):
    gs_file = tmp_path / "ground_stations.txt"
    gs_file.write_text("Custom, 1.0, 2.0, 3\n")

    original_file = calculations.GROUND_STATIONS_FILE
    original_stations = calculations.GROUND_STATIONS
    try:
        stations = calculations.reload_ground_stations(str(gs_file))
        assert stations == {"Custom": (1.0, 2.0, 3.0)}
        assert calculations.GROUND_STATIONS == {"Custom": (1.0, 2.0, 3.0)}
        assert calculations.GROUND_STATIONS_FILE == os.path.abspath(str(gs_file))
        # load_ground_stations() with no argument must reflect the reload.
        assert calculations.load_ground_stations() == {"Custom": (1.0, 2.0, 3.0)}
    finally:
        calculations.GROUND_STATIONS_FILE = original_file
        calculations.GROUND_STATIONS = original_stations


# --------------------------------------------------------------------------
# Antenna pattern
# --------------------------------------------------------------------------


@pytest.fixture
def restore_antenna_pattern():
    angles = calculations.ANTENNA_PATTERN_ANGLES
    gains = calculations.ANTENNA_PATTERN_GAINS
    interp = calculations.PATTERN_INTERP
    max_gain = calculations.MAX_ANTENNA_GAIN
    yield
    calculations.ANTENNA_PATTERN_ANGLES = angles
    calculations.ANTENNA_PATTERN_GAINS = gains
    calculations.PATTERN_INTERP = interp
    calculations.MAX_ANTENNA_GAIN = max_gain


def test_antenna_pattern_zero_loss_at_boresight():
    assert calculations.antenna_pattern(0.0) == pytest.approx(0.0, abs=1e-9)


def test_antenna_pattern_scalar_returns_python_float():
    # Regression test: on NumPy 2.x, float() on a 1-element ndarray raises
    # TypeError instead of implicitly converting, which used to break every
    # scalar call to antenna_pattern().
    result = calculations.antenna_pattern(10.0)
    assert isinstance(result, float)
    assert not isinstance(result, np.ndarray)


def test_antenna_pattern_symmetric():
    assert calculations.antenna_pattern(30.0) == pytest.approx(
        calculations.antenna_pattern(-30.0)
    )


def test_antenna_pattern_clips_at_max_loss_outside_range():
    # Beyond the pattern's angle range, interpolation falls back to
    # fill_value=0 gain, so the pointing loss saturates at MAX_ANTENNA_GAIN.
    assert calculations.antenna_pattern(1000.0) == pytest.approx(
        calculations.MAX_ANTENNA_GAIN
    )


def test_antenna_pattern_array_input_preserves_shape():
    result = calculations.antenna_pattern(np.array([0.0, 65.0, 1000.0]))
    assert isinstance(result, np.ndarray)
    assert result.shape == (3,)
    assert result[0] == pytest.approx(0.0, abs=1e-9)


def test_load_antenna_pattern_replaces_globals(tmp_path, restore_antenna_pattern):
    pattern_file = tmp_path / "pattern.csv"
    pattern_file.write_text("-10,1.0\n0,2.0\n10,1.0\n")
    calculations.load_antenna_pattern(str(pattern_file))
    assert calculations.MAX_ANTENNA_GAIN == pytest.approx(2.0)
    assert calculations.antenna_pattern(0.0) == pytest.approx(0.0, abs=1e-9)


def test_load_antenna_pattern_other_separators_and_header(tmp_path, restore_antenna_pattern):
    pattern_file = tmp_path / "antenna_pattern.txt"
    pattern_file.write_text("# AWS pattern\nAngle (deg)\tGain (dBi)\n66\t-1.0\n0  3.0\n30;2.0\n")
    calculations.load_antenna_pattern(str(pattern_file))
    assert list(calculations.ANTENNA_PATTERN_ANGLES) == [0.0, 30.0, 66.0]
    assert calculations.satellite_antenna_gain_dbi(15.0) == pytest.approx(2.5)


def test_load_antenna_pattern_excel_semicolon_decimal_comma(tmp_path, restore_antenna_pattern):
    pattern_file = tmp_path / "AWS Antenna Pattern.csv"
    pattern_file.write_text("Angle;Gain\n-66;0,5\n0;-2,25\n66;0,5\n", encoding="utf-8-sig")
    calculations.load_antenna_pattern(str(pattern_file))
    assert list(calculations.ANTENNA_PATTERN_GAINS) == [0.5, -2.25, 0.5]


def test_load_antenna_pattern_rejects_single_column_file(tmp_path):
    pattern_file = tmp_path / "pattern.csv"
    pattern_file.write_text("1.0\n2.0\n3.0\n")
    with pytest.raises(ValueError):
        calculations.load_antenna_pattern(str(pattern_file))


# --------------------------------------------------------------------------
# Doppler shift
# --------------------------------------------------------------------------


class _FakeVector:
    def __init__(self, values):
        self.km = np.array(values, dtype=float)


class _FakeVelocity:
    def __init__(self, values):
        self.km_per_s = np.array(values, dtype=float)


class _FakeTopocentric:
    """Minimal stand-in for a Skyfield relative-position object."""

    def __init__(self, position_km, velocity_km_s):
        self.position = _FakeVector(position_km)
        self.velocity = _FakeVelocity(velocity_km_s)


def test_calculate_doppler_shift_approaching_is_positive():
    topo = _FakeTopocentric([1000.0, 0.0, 0.0], [-7.5, 0.0, 0.0])
    shift = calculations.calculate_doppler_shift(topo, 1.0 * u.GHz)
    assert shift > 0


def test_calculate_doppler_shift_receding_is_negative():
    topo = _FakeTopocentric([1000.0, 0.0, 0.0], [7.5, 0.0, 0.0])
    shift = calculations.calculate_doppler_shift(topo, 1.0 * u.GHz)
    assert shift < 0


def test_calculate_doppler_shift_matches_closed_form():
    topo = _FakeTopocentric([1000.0, 0.0, 0.0], [-7.5, 0.0, 0.0])
    freq = 2.0 * u.GHz
    shift_khz = calculations.calculate_doppler_shift(topo, freq)
    expected_khz = 7.5 / calculations.C_KM_S * freq.to(u.Hz).value / 1000.0
    assert shift_khz == pytest.approx(expected_khz)


def test_calculate_doppler_shift_purely_tangential_motion_is_zero():
    topo = _FakeTopocentric([1000.0, 0.0, 0.0], [0.0, 7.5, 0.0])
    shift = calculations.calculate_doppler_shift(topo, 1.0 * u.GHz)
    assert shift == pytest.approx(0.0, abs=1e-9)


# --------------------------------------------------------------------------
# Atmospheric attenuation
# --------------------------------------------------------------------------


def test_atmospheric_attenuation_falls_back_to_zero_on_error(monkeypatch):
    def _raise(*args, **kwargs):
        raise RuntimeError("boom")

    monkeypatch.setattr(calculations.itu, "atmospheric_attenuation_slant_path", _raise)
    result = calculations.atmospheric_attenuation(45.0, 8.0, 12.0, 0.1, 5.0, 0.1)
    assert result == 0.0


def test_atmospheric_attenuation_returns_nonnegative_float():
    result = calculations.atmospheric_attenuation(49.87, 8.65, 8.4, 0.1, 5.5, 0.144)
    assert isinstance(result, float)
    assert result >= 0.0


# --------------------------------------------------------------------------
# calculate_link_budget_parameters
# --------------------------------------------------------------------------


class _FakeTime:
    """Minimal stand-in for a Skyfield Time object."""

    def __init__(self, dt):
        self._dt = dt

    def utc_datetime(self):
        return self._dt


def _base_kwargs(**overrides):
    kwargs = dict(
        t_sky=_FakeTime(datetime(2024, 1, 1, tzinfo=timezone.utc)),
        sat=None,
        gs=None,
        freq=8.4 * u.GHz,
        p=0.1,
        d_gs=5.5,
        alt_gs=0.144,
        eirp_sat=20.0,
        gt_gs=15.0,
        demod_loss=1.0,
        bitrate=1e6,
        overhead=1.2,
        cisat_lin=None,
        other_att=0.5,
        atm_att=2.0,
        pre_alt_deg=45.0,
        pre_slant_range_km=1000.0,
        pre_doppler_khz=1.234,
        pre_off_boresight_angle=0.0,
    )
    kwargs.update(overrides)
    return kwargs


def test_link_budget_path_loss_matches_free_space_formula():
    params = calculations.calculate_link_budget_parameters(**_base_kwargs())
    expected_path_loss = 20 * np.log10(1000.0) + 20 * np.log10(8.4) + 92.45
    assert params["Path Loss (dB)"] == pytest.approx(expected_path_loss)


def test_link_budget_visible_above_min_elevation():
    params = calculations.calculate_link_budget_parameters(**_base_kwargs())
    assert params["Visible"] == "YES"


def test_link_budget_not_visible_below_min_elevation():
    params = calculations.calculate_link_budget_parameters(
        **_base_kwargs(pre_alt_deg=1.0)
    )
    assert params["Visible"] == "NO"


def test_link_budget_uses_precomputed_geometry_without_touching_sat_or_gs():
    # sat/gs are None here; if the function fell back to Skyfield calls it
    # would raise AttributeError, so a successful call proves the pre_*
    # shortcuts are honoured.
    params = calculations.calculate_link_budget_parameters(**_base_kwargs())
    assert params["Doppler Shift (kHz)"] == pytest.approx(1.234)
    assert params["Off Boresight Angle (°)"] == pytest.approx(0.0)


def test_link_budget_ebno_is_nan_when_bitrate_is_zero():
    params = calculations.calculate_link_budget_parameters(**_base_kwargs(bitrate=0))
    assert np.isnan(params["Eb/No (dB)"])


def test_link_budget_interference_reduces_cno():
    without_interference = calculations.calculate_link_budget_parameters(**_base_kwargs())
    with_interference = calculations.calculate_link_budget_parameters(
        **_base_kwargs(cisat_lin=10 ** (5.0 / 10.0))
    )
    assert (
        with_interference["C/(No+Io) (dBHz)"]
        < without_interference["C/(No+Io) (dBHz)"]
    )


def test_link_budget_uplink_fields_are_none_by_default():
    params = calculations.calculate_link_budget_parameters(**_base_kwargs())
    assert params["UL Path Loss (dB)"] is None
    assert params["UL Rx Power (dBW)"] is None
    assert params["UL Eb/No (dB)"] is None


def test_link_budget_uplink_computed_when_fully_specified():
    params = calculations.calculate_link_budget_parameters(
        **_base_kwargs(
            uplink_freq=6.0 * u.GHz,
            eirp_gs=50.0,
            gt_sat=-5.0,
            atm_att_ul=1.5,
        )
    )
    expected_ul_path_loss = 20 * np.log10(1000.0) + 20 * np.log10(6.0) + 92.45
    assert params["UL Path Loss (dB)"] == pytest.approx(expected_ul_path_loss)
    assert params["UL Rx Power (dBW)"] is not None
    assert params["UL Eb/No (dB)"] is not None
    assert np.isfinite(params["UL Eb/No (dB)"])


# --------------------------------------------------------------------------
# Integration: prepare_topocentric_data vs. calculate_link_budget_parameters
# --------------------------------------------------------------------------


@pytest.fixture(scope="module")
def iss_context():
    from skyfield.api import load, EarthSatellite, wgs84

    tle1 = "1 25544U 98067A   24001.50000000  .00016717  00000-0  10270-3 0  9994"
    tle2 = "2 25544  51.6416 339.6194 0006317  58.1900 302.0968 15.49560328 32345"
    ts = load.timescale()
    sat = EarthSatellite(tle1, tle2, "ISS", ts)
    gs = wgs84.latlon(49.87, 8.65, elevation_m=144)
    return ts, sat, gs


def test_prepare_topocentric_data_shapes(iss_context):
    ts, sat, gs = iss_context
    times = ts.utc(2024, 1, 1, 0, 0, [0, 600, 1200])
    altitudes, slant_ranges, dopplers, off_boresight = calculations.prepare_topocentric_data(
        sat, gs, times, 8.4 * u.GHz
    )
    assert altitudes.shape == (3,)
    assert slant_ranges.shape == (3,)
    assert dopplers.shape == (3,)
    assert off_boresight.shape == (3,)
    assert np.all((off_boresight >= 0.0) & (off_boresight <= 180.0))


def test_link_budget_matches_prepare_topocentric_data(iss_context):
    """The two code paths the GUI relies on must agree with each other.

    ``run_analysis`` pre-computes geometry in bulk via
    ``prepare_topocentric_data`` and feeds the per-step values into
    ``calculate_link_budget_parameters``. Other call sites let the latter
    compute geometry itself. Both must produce the same numbers for the
    same time step.
    """

    ts, sat, gs = iss_context
    t_sky = ts.utc(2024, 1, 1, 12, 0, 0)
    freq = 8.4 * u.GHz

    params = calculations.calculate_link_budget_parameters(
        t_sky,
        sat,
        gs,
        freq,
        p=0.1,
        d_gs=5.5,
        alt_gs=0.144,
        eirp_sat=20.0,
        gt_gs=15.0,
        demod_loss=1.0,
        bitrate=1e6,
        overhead=1.2,
        cisat_lin=None,
        other_att=0.5,
    )

    altitudes, slant_ranges, dopplers, off_boresight = calculations.prepare_topocentric_data(
        sat, gs, ts.utc(2024, 1, 1, 12, 0, [0]), freq
    )

    assert params["Elevation (°)"] == pytest.approx(altitudes[0])
    assert params["Slant Range (km)"] == pytest.approx(slant_ranges[0])
    assert params["Doppler Shift (kHz)"] == pytest.approx(dopplers[0])
    assert params["Off Boresight Angle (°)"] == pytest.approx(off_boresight[0], abs=1e-6)


# --------------------------------------------------------------------------
# Fixed-elevation "static" link budget helpers
# --------------------------------------------------------------------------


def test_vswr_mismatch_loss_db_matches_reference_value():
    # EPS-STERNA-DDB-USERS reference sheet: VSWR 1.50:1 -> 0.18 dB.
    assert calculations.vswr_mismatch_loss_db(1.50) == pytest.approx(0.18, abs=1e-2)


def test_vswr_mismatch_loss_db_zero_for_perfect_match():
    assert calculations.vswr_mismatch_loss_db(1.0) == pytest.approx(0.0, abs=1e-9)


def test_power_flux_density_matches_reference_values():
    # EPS-STERNA-DDB-USERS reference sheet DESIGN column.
    result = calculations.power_flux_density(
        eirp_dbw=4.51, slant_range_km=2396.10, occupied_bandwidth_hz=5176.5e3
    )
    assert result["pfd_dbw_m2"] == pytest.approx(-134.07, abs=1e-2)
    assert result["pfd_dbw_m2_per_4khz"] == pytest.approx(-165.19, abs=1e-2)


def test_power_flux_density_omits_4khz_key_without_bandwidth():
    result = calculations.power_flux_density(eirp_dbw=4.51, slant_range_km=2396.10)
    assert "pfd_dbw_m2_per_4khz" not in result


@pytest.fixture
def _stub_atmospheric_contributions(monkeypatch):
    """Deterministic gas/cloud/rain/scintillation contributions for the fixed-budget tests."""

    def _fake(lat, lon, freq_ghz, elevation_deg, p, d_gs, hs, **kwargs):
        return (0.5, 0.0, 0.0, 0.0, 0.5)

    monkeypatch.setattr(calculations.itu, "atmospheric_attenuation_slant_path", _fake)


def test_fixed_elevation_link_budget_basic(_stub_atmospheric_contributions):
    budget = calculations.calculate_fixed_elevation_link_budget(
        freq=1.707 * u.GHz,
        elevation_deg=5.0,
        sat_altitude_km=628,
        lat_gs=78.9,
        lon_gs=11.9,
        alt_gs_km=0.1,
        d_gs=3.0,
        eirp=4.51,
        gt=5.0,
        demod_loss=1.0,
        bitrate=3570e3,
        overhead=2.29,
        other_att=0.0,
        pointing_loss_db=0.01,
        link_availability_pct=99.99,
        required_ebno=2.60,
    )

    assert budget["ionospheric_loss_db"] == 0.0
    assert budget["polarisation_loss_db"] == 0.0
    assert budget["multipath_loss_db"] == 0.0
    assert budget["modulation_degradation_db"] == 0.0
    assert "tx_power_dbw" not in budget
    assert "pfd_dbw_m2_per_4khz" not in budget
    assert budget["pfd_dbw_m2"] == pytest.approx(
        4.51 - 10 * np.log10(4 * np.pi) - 20 * np.log10(budget["slant_range_km"] * 1000.0)
    )
    clear = budget["clear"]
    assert clear["total_propagation_loss_db"] == pytest.approx(budget["path_loss_db"] + 0.5)
    assert clear["margin_db"] == pytest.approx(clear["ebno_db"] - 2.60)


def test_fixed_elevation_link_budget_extra_losses_reduce_rx_power(_stub_atmospheric_contributions):
    base = calculations.calculate_fixed_elevation_link_budget(
        freq=1.707 * u.GHz,
        elevation_deg=5.0,
        sat_altitude_km=628,
        lat_gs=78.9,
        lon_gs=11.9,
        alt_gs_km=0.1,
        d_gs=3.0,
        eirp=4.51,
        gt=5.0,
        demod_loss=1.0,
        bitrate=3570e3,
        overhead=2.29,
        other_att=0.0,
        pointing_loss_db=0.0,
        link_availability_pct=99.99,
    )
    with_losses = calculations.calculate_fixed_elevation_link_budget(
        freq=1.707 * u.GHz,
        elevation_deg=5.0,
        sat_altitude_km=628,
        lat_gs=78.9,
        lon_gs=11.9,
        alt_gs_km=0.1,
        d_gs=3.0,
        eirp=4.51,
        gt=5.0,
        demod_loss=1.0,
        bitrate=3570e3,
        overhead=2.29,
        other_att=0.0,
        pointing_loss_db=0.0,
        link_availability_pct=99.99,
        ionospheric_loss_db=0.01,
        polarisation_loss_db=0.04,
        multipath_loss_db=0.20,
        modulation_degradation_db=0.50,
    )

    total_extra_loss = 0.01 + 0.04 + 0.20 + 0.50
    assert with_losses["clear"]["rx_power_dbw"] == pytest.approx(
        base["clear"]["rx_power_dbw"] - 0.01 - 0.04 - 0.20
    )
    assert with_losses["clear"]["cno_dbhz"] == pytest.approx(
        base["clear"]["cno_dbhz"] - total_extra_loss
    )


def test_fixed_elevation_link_budget_tx_chain_breakdown(_stub_atmospheric_contributions):
    budget = calculations.calculate_fixed_elevation_link_budget(
        freq=1.707 * u.GHz,
        elevation_deg=5.0,
        sat_altitude_km=628,
        lat_gs=78.9,
        lon_gs=11.9,
        alt_gs_km=0.1,
        d_gs=3.0,
        eirp=4.51,
        gt=5.0,
        demod_loss=1.0,
        bitrate=3570e3,
        overhead=2.29,
        other_att=0.0,
        pointing_loss_db=0.0,
        link_availability_pct=99.99,
        tx_power_w=3.30,
        antenna_circuit_loss_db=0.50,
        vswr=1.50,
        antenna_gain_dbi=0.0,
        occupied_bandwidth_hz=5176.5e3,
        pfd_limit_dbw_m2_4khz=-154.0,
    )

    assert budget["tx_power_dbw"] == pytest.approx(10 * np.log10(3.30))
    assert budget["vswr_loss_db"] == pytest.approx(0.18, abs=1e-2)
    assert budget["eirp_source"] == "tx_chain"
    assert budget["eirp_dbw"] == pytest.approx(
        budget["tx_power_dbw"] - 0.50 - budget["vswr_loss_db"]
    )
    assert budget["pfd_dbw_m2_per_4khz"] == pytest.approx(-165.19, abs=1e-2)
    assert budget["pfd_margin_db"] == pytest.approx(-154.0 - budget["pfd_dbw_m2_per_4khz"])


def test_fixed_elevation_link_budget_ebno_nan_without_bitrate(_stub_atmospheric_contributions):
    budget = calculations.calculate_fixed_elevation_link_budget(
        freq=1.707 * u.GHz,
        elevation_deg=5.0,
        sat_altitude_km=628,
        lat_gs=78.9,
        lon_gs=11.9,
        alt_gs_km=0.1,
        d_gs=3.0,
        eirp=4.51,
        gt=5.0,
        demod_loss=1.0,
        bitrate=0.0,
        overhead=2.29,
        other_att=0.0,
        pointing_loss_db=0.0,
        link_availability_pct=99.99,
    )
    assert np.isnan(budget["clear"]["ebno_db"])


def test_antenna_pointing_loss_db_matches_reference_value():
    # Reference sheet: 3 m dish, theta_3dB 3.97 deg, depointing 0.1 deg -> 0.01 dB.
    assert calculations.antenna_pointing_loss_db(0.1, 3.97) == pytest.approx(0.0076, abs=1e-4)
    assert calculations.antenna_pointing_loss_db(0.0, 3.97) == 0.0


def test_antenna_beamwidth_3db_deg_for_3m_dish_at_l_band():
    assert calculations.antenna_beamwidth_3db_deg(1.707, 3.0) == pytest.approx(4.10, abs=1e-2)


def test_polarisation_mismatch_loss_zero_for_perfect_circular_antennas():
    result = calculations.polarisation_mismatch_loss_db(0.0, 0.0)
    assert result["best"] == pytest.approx(0.0, abs=1e-12)
    assert result["worst"] == pytest.approx(0.0, abs=1e-12)


def test_polarisation_mismatch_loss_worst_exceeds_best():
    result = calculations.polarisation_mismatch_loss_db(3.0, 1.0)
    assert 0.0 < result["best"] < result["worst"]


@pytest.mark.parametrize(
    "dist, mean, variance",
    [
        # Reference sheet: antenna gain 0 dBi +/-1.5 dB TRI -> variance 0.38.
        ("TRI", 0.0, 0.375),
        # Reference sheet: effective gain range 3 dB UNI -> variance 0.75.
        ("UNI", 0.0, 0.75),
        ("GAU", 0.0, 0.25),
    ],
)
def test_tolerance_statistics_symmetric(dist, mean, variance):
    stats = calculations.tolerance_statistics(1.5, 1.5, dist)
    assert stats["mean_db"] == pytest.approx(mean)
    assert stats["variance_db2"] == pytest.approx(variance)


def test_tolerance_statistics_asymmetric_triangular_mean_shift():
    stats = calculations.tolerance_statistics(0.0, 1.5, "TRI")
    assert stats["mean_db"] == pytest.approx(-0.5)
    assert stats["variance_db2"] == pytest.approx(1.5**2 / 18)


def test_tolerance_statistics_rejects_unknown_distribution():
    with pytest.raises(ValueError):
        calculations.tolerance_statistics(1.0, 1.0, "FOO")


def test_margin_statistics_combines_contributions():
    stats = calculations.margin_statistics(
        5.0,
        [
            {"name": "gain", "favourable_db": 1.5, "adverse_db": 1.5, "distribution": "TRI"},
            {"name": "atm", "favourable_db": 0.0, "adverse_db": 2.0, "distribution": "UNI"},
        ],
    )
    assert stats["favourable_db"] == pytest.approx(6.5)
    assert stats["adverse_db"] == pytest.approx(1.5)
    assert stats["mean_db"] == pytest.approx(5.0 - 1.0)
    assert stats["variance_db2"] == pytest.approx(0.375 + 4.0 / 12)
    assert stats["mean_minus_3sigma_db"] == pytest.approx(4.0 - 3 * np.sqrt(0.375 + 4.0 / 12))
    assert stats["worst_case_rss_db"] == pytest.approx(5.0 - np.sqrt(1.5**2 + 2.0**2))
    assert [c["name"] for c in stats["contributions"]] == ["gain", "atm"]


def test_fixed_elevation_link_budget_reproduces_reference_sheet(monkeypatch):
    """Nominal column of the reference S/C -> E/S static link budget sheet."""

    monkeypatch.setattr(
        calculations.itu,
        "atmospheric_attenuation_slant_path",
        lambda *args, **kwargs: (3.0, 0.0, 0.0, 0.0, 3.0),
    )
    budget = calculations.calculate_fixed_elevation_link_budget(
        freq=1.707 * u.GHz,
        elevation_deg=3.0,
        sat_altitude_km=627.99,
        lat_gs=78.2,
        lon_gs=15.4,
        alt_gs_km=0.0,
        d_gs=3.0,
        eirp=4.51,
        gt=7.0,
        demod_loss=1.0,
        bitrate=3570e3,
        overhead=3570 / 1559,
        other_att=0.0,
        pointing_loss_db=0.0,
        link_availability_pct=99.99,
        required_ebno=2.60,
        tx_power_w=3.30,
        antenna_circuit_loss_db=0.50,
        vswr=1.50,
        antenna_gain_dbi=0.0,
        ionospheric_loss_db=0.05,
        polarisation_loss_db=0.09,
        modulation_degradation_db=0.50,
        occupied_bandwidth_hz=5176.5e3,
        pfd_limit_dbw_m2_4khz=-154.0,
        formatting_overhead=1590.13 / 1559,
        tolerances=[{"name": "gain", "favourable_db": 1.5, "adverse_db": 1.5, "distribution": "TRI"}],
    )

    assert budget["slant_range_km"] == pytest.approx(2584.52, abs=0.1)
    assert budget["path_loss_db"] == pytest.approx(165.34, abs=1e-2)
    assert budget["effective_gain_dbi"] == pytest.approx(-0.68, abs=1e-2)
    assert budget["pfd_dbm_m2"] == pytest.approx(-104.73, abs=1e-2)
    assert budget["pfd_dbw_m2_per_4khz"] == pytest.approx(-165.85, abs=1e-2)
    assert budget["pfd_margin_db"] == pytest.approx(11.85, abs=1e-2)
    assert budget["bitrate_dbhz"] == pytest.approx(62.01, abs=1e-2)
    clear = budget["clear"]
    assert clear["total_propagation_loss_db"] == pytest.approx(168.48, abs=1e-2)
    assert clear["received_cno_dbhz"] == pytest.approx(71.63, abs=2e-2)
    assert clear["ebno_db"] == pytest.approx(8.12, abs=2e-2)
    assert clear["margin_db"] == pytest.approx(5.52, abs=2e-2)
    stats = clear["margin_statistics"]
    assert stats["favourable_db"] == pytest.approx(7.01, abs=2e-2)
    assert stats["adverse_db"] == pytest.approx(4.01, abs=2e-2)


def test_fixed_elevation_link_budget_polarisation_and_rx_pointing(_stub_atmospheric_contributions):
    common = dict(
        freq=1.707 * u.GHz,
        elevation_deg=5.0,
        sat_altitude_km=628,
        lat_gs=78.9,
        lon_gs=11.9,
        alt_gs_km=0.1,
        d_gs=3.0,
        eirp=4.51,
        gt=5.0,
        demod_loss=1.0,
        bitrate=3570e3,
        overhead=2.29,
        other_att=0.0,
        pointing_loss_db=0.0,
        link_availability_pct=99.99,
    )
    base = calculations.calculate_fixed_elevation_link_budget(**common)
    derived = calculations.calculate_fixed_elevation_link_budget(
        **common,
        polarisation_loss_db=None,
        tx_axial_ratio_db=3.0,
        rx_axial_ratio_db=1.0,
        rx_depointing_deg=0.5,
    )

    worst = calculations.polarisation_mismatch_loss_db(3.0, 1.0)["co_polar"]
    assert derived["polarisation_loss_db"] == pytest.approx(worst)
    assert derived["rx_beamwidth_3db_deg"] == pytest.approx(
        calculations.antenna_beamwidth_3db_deg(1.707, 3.0)
    )
    pointing = calculations.antenna_pointing_loss_db(0.5, derived["rx_beamwidth_3db_deg"])
    assert derived["rx_pointing_loss_db"] == pytest.approx(pointing)
    assert derived["clear"]["rx_power_dbw"] == pytest.approx(
        base["clear"]["rx_power_dbw"] - worst - pointing
    )


def test_fixed_elevation_link_budget_formatting_overhead_lowers_ebno(_stub_atmospheric_contributions):
    common = dict(
        freq=1.707 * u.GHz,
        elevation_deg=5.0,
        sat_altitude_km=628,
        lat_gs=78.9,
        lon_gs=11.9,
        alt_gs_km=0.1,
        d_gs=3.0,
        eirp=4.51,
        gt=5.0,
        demod_loss=1.0,
        bitrate=3570e3,
        overhead=2.29,
        other_att=0.0,
        pointing_loss_db=0.0,
        link_availability_pct=99.99,
    )
    base = calculations.calculate_fixed_elevation_link_budget(**common)
    formatted = calculations.calculate_fixed_elevation_link_budget(**common, formatting_overhead=1.02)
    assert formatted["clear"]["ebno_db"] == pytest.approx(base["clear"]["ebno_db"] - 10 * np.log10(1.02))
    assert "margin_statistics" not in formatted["clear"]


def test_fixed_elevation_link_budget_tx_chain_eirp_drives_rx_power(_stub_atmospheric_contributions):
    common = dict(
        freq=1.707 * u.GHz,
        elevation_deg=5.0,
        sat_altitude_km=628,
        lat_gs=78.9,
        lon_gs=11.9,
        alt_gs_km=0.1,
        d_gs=3.0,
        gt=5.0,
        demod_loss=1.0,
        bitrate=3570e3,
        overhead=2.29,
        other_att=0.0,
        pointing_loss_db=0.0,
        link_availability_pct=99.99,
    )
    from_input = calculations.calculate_fixed_elevation_link_budget(eirp=4.51, **common)
    from_chain = calculations.calculate_fixed_elevation_link_budget(
        eirp=None, tx_power_w=3.30, antenna_circuit_loss_db=0.50, vswr=1.50, antenna_gain_dbi=0.0, **common
    )
    assert from_input["eirp_source"] == "input"
    assert from_chain["eirp_source"] == "tx_chain"
    assert from_chain["clear"]["rx_power_dbw"] == pytest.approx(
        from_input["clear"]["rx_power_dbw"] + from_chain["eirp_dbw"] - 4.51
    )
    with pytest.raises(ValueError):
        calculations.calculate_fixed_elevation_link_budget(eirp=None, **common)
    with pytest.raises(ValueError):
        calculations.calculate_fixed_elevation_link_budget(eirp=None, tx_power_w=3.3, **common)


def test_save_json_section_keeps_other_keys(tmp_path):
    path = tmp_path / "parameters.json"
    path.write_text('{"frequency_ghz": 1.707, "fixed_elevation_downlink": {"elevation_deg": 5}}')
    calculations.save_json_section(str(path), "fixed_elevation_downlink", {"elevation_deg": 3.0})
    calculations.save_json_section(str(path), "fixed_elevation_uplink", {"tx_power_w": 10.0})
    payload = json.loads(path.read_text())
    assert payload == {
        "frequency_ghz": 1.707,
        "fixed_elevation_downlink": {"elevation_deg": 3.0},
        "fixed_elevation_uplink": {"tx_power_w": 10.0},
    }


def test_save_json_section_creates_missing_file(tmp_path):
    path = tmp_path / "new.json"
    calculations.save_json_section(str(path), "fixed_elevation_downlink", {"vswr": 1.5})
    assert json.loads(path.read_text()) == {"fixed_elevation_downlink": {"vswr": 1.5}}


def test_save_json_section_refuses_non_object_file(tmp_path):
    path = tmp_path / "list.json"
    path.write_text("[1, 2]")
    with pytest.raises(ValueError):
        calculations.save_json_section(str(path), "fixed_elevation_downlink", {})
    assert path.read_text() == "[1, 2]"


def test_extract_json_section():
    payload = {"fixed_elevation_downlink": {"elevation_deg": 3.0}, "bad": 1}
    assert calculations.extract_json_section(payload, "fixed_elevation_downlink") == {"elevation_deg": 3.0}
    with pytest.raises(ValueError):
        calculations.extract_json_section(payload, "fixed_elevation_uplink")
    with pytest.raises(ValueError):
        calculations.extract_json_section(payload, "bad")
    with pytest.raises(ValueError):
        calculations.extract_json_section([1], "fixed_elevation_downlink")


def test_repository_parameters_file_has_valid_fixed_elevation_section():
    path = os.path.join(os.path.dirname(calculations.__file__), "missions", "AWS", "parameters.json")
    with open(path, encoding="utf-8") as f:
        section = calculations.extract_json_section(json.load(f), "fixed_elevation_downlink")
    assert section["elevation_deg"] == 3.0


def test_save_json_section_writes_top_level_values(tmp_path):
    path = tmp_path / "parameters.json"
    path.write_text('{"gt_gs_dbk": 8.5, "rolloff": 0.35}')
    calculations.save_json_section(
        str(path), "fixed_elevation_downlink", {"elevation_deg": 3.0}, top_level={"gt_gs_dbk": 7.0}
    )
    assert json.loads(path.read_text()) == {
        "gt_gs_dbk": 7.0,
        "rolloff": 0.35,
        "fixed_elevation_downlink": {"elevation_deg": 3.0},
    }


def test_fixed_elevation_total_propagation_loss_includes_all_path_losses(_stub_atmospheric_contributions):
    budget = calculations.calculate_fixed_elevation_link_budget(
        freq=1.707 * u.GHz,
        elevation_deg=5.0,
        sat_altitude_km=628,
        lat_gs=78.9,
        lon_gs=11.9,
        alt_gs_km=0.1,
        d_gs=3.0,
        eirp=4.51,
        gt=5.0,
        demod_loss=1.0,
        bitrate=3570e3,
        overhead=2.29,
        other_att=3.0,
        pointing_loss_db=0.0,
        link_availability_pct=99.99,
        ionospheric_loss_db=0.05,
        polarisation_loss_db=0.09,
        multipath_loss_db=0.2,
    )
    clear = budget["clear"]
    total = budget["path_loss_db"] + 0.5 + 0.05 + 0.09 + 0.2 + 3.0
    assert clear["total_propagation_loss_db"] == pytest.approx(total)
    # Rx power = EIRP - total propagation loss (no pointing losses here).
    assert clear["rx_power_dbw"] == pytest.approx(4.51 - total)


def _reference_sheet_polarisation_loss(d26, d48):
    """The reference sheet's Excel formula, D26/D48 being the axial ratios in dB."""

    a, b = 10 ** (d26 / 20), 10 ** (d48 / 20)
    return (
        -10 * np.log10(((a + b) ** 2) / ((1 + 10 ** (d26 / 10)) * (1 + 10 ** (d48 / 10))))
        - 10 * np.log10(1 + ((1 - a) / (1 + a)) ** 2)
        - 10 * np.log10(1 + ((1 - b) / (1 + b)) ** 2)
    )


@pytest.mark.parametrize("tx_ar, rx_ar", [(3.0, 1.0), (0.0, 0.0), (3.0, 3.0), (6.0, 1.0), (0.5, 2.0)])
def test_polarisation_co_polar_matches_reference_sheet_formula(tx_ar, rx_ar):
    result = calculations.polarisation_mismatch_loss_db(tx_ar, rx_ar)
    assert result["co_polar"] == pytest.approx(_reference_sheet_polarisation_loss(tx_ar, rx_ar), abs=1e-12)
    assert 0.0 <= result["co_polar"] <= result["worst"] + 1e-12


def test_polarisation_co_polar_reference_value():
    # Reference sheet: Tx axial ratio 3 dB, E/S axial ratio 1 dB -> 0.09 dB.
    assert calculations.polarisation_mismatch_loss_db(3.0, 1.0)["co_polar"] == pytest.approx(0.09, abs=5e-3)


@pytest.mark.parametrize(
    "lat, lon, zone",
    [
        (78.2232, 15.6267, "polar cap"),  # Svalbard
        (67.86, 20.22, "auroral oval"),  # Kiruna
        (49.87, 8.65, "mid-latitude"),  # Darmstadt
        (5.0, -52.0, "equatorial"),  # Kourou
    ],
)
def test_geomagnetic_zone_of_reference_sites(lat, lon, zone):
    geomag = calculations.geomagnetic_latitude_deg(lat, lon)
    assert calculations.ionospheric_zone(geomag)["zone"] == zone


def test_geomagnetic_latitude_of_dipole_pole_is_90():
    assert calculations.geomagnetic_latitude_deg(
        calculations.GEOMAGNETIC_POLE_LAT_DEG, calculations.GEOMAGNETIC_POLE_LON_DEG
    ) == pytest.approx(90.0)


def test_ionospheric_scintillation_fade_matches_esa_technical_note():
    # AWS-TN-ESA-SYS-0052: S4 = 0.3 at L1 -> 0.266 at 1707 MHz -> 5.2 dB peak-to-peak.
    scint = calculations.ionospheric_scintillation_fade_db(0.3, 1707.0)
    assert scint["s4"] == pytest.approx(0.266, abs=1e-3)
    assert scint["peak_to_peak_db"] == pytest.approx(5.2, abs=0.05)
    assert scint["fade_db"] == pytest.approx(scint["peak_to_peak_db"] / 2)
    assert scint["valid"]
    assert not calculations.ionospheric_scintillation_fade_db(0.5, 1707.0)["valid"]
    with pytest.raises(ValueError):
        calculations.ionospheric_scintillation_fade_db(-0.1, 1707.0)


def test_tropospheric_scintillation_model_validity():
    assert calculations.tropospheric_scintillation_model_valid(12.0, 10.0)
    assert not calculations.tropospheric_scintillation_model_valid(1.707, 10.0)
    assert not calculations.tropospheric_scintillation_model_valid(12.0, 3.0)


def test_fixed_elevation_link_budget_ionospheric_loss_from_s4(_stub_atmospheric_contributions):
    common = dict(
        freq=1.707 * u.GHz,
        elevation_deg=3.0,
        sat_altitude_km=628,
        lat_gs=78.2232,
        lon_gs=15.6267,
        alt_gs_km=0.01,
        d_gs=3.0,
        eirp=4.51,
        gt=7.0,
        demod_loss=1.0,
        bitrate=3570e3,
        overhead=2.29,
        other_att=0.0,
        pointing_loss_db=0.0,
        link_availability_pct=99.99,
        ionospheric_loss_db=0.05,
    )
    manual = calculations.calculate_fixed_elevation_link_budget(**common)
    from_s4 = calculations.calculate_fixed_elevation_link_budget(**common, ionospheric_s4_ref=0.3)
    fade = calculations.ionospheric_scintillation_fade_db(0.3, 1707.0)["fade_db"]
    assert "ionospheric_scintillation" not in manual
    assert from_s4["ionospheric_loss_db"] == pytest.approx(fade)
    assert from_s4["clear"]["rx_power_dbw"] == pytest.approx(manual["clear"]["rx_power_dbw"] - fade + 0.05)
    assert from_s4["ionospheric_zone"]["zone"] == "polar cap"
    assert not from_s4["tropospheric_scintillation_valid"]


def test_ccsds_tm_overheads_for_1115_byte_frames():
    framing = calculations.ccsds_tm_overheads(5, ocf=True, fecf=False)
    assert framing["frame_bytes"] == 1115
    assert framing["data_field_bytes"] == 1115 - 6 - 4
    assert framing["formatting"] == pytest.approx(1115 / 1105)
    # 32-bit ASM per 1275-byte RS codeblock, convolutional rate 1/2.
    assert framing["coding"] == pytest.approx((1275 + 4) / 1115 * 2)
    assert framing["total"] == pytest.approx(framing["formatting"] * framing["coding"])
    # Never below the bare RS(255,223) + conv 1/2 expansion.
    assert framing["coding"] > 2 * 255 / 223


def test_ccsds_tm_overheads_options_and_validation():
    with_fecf = calculations.ccsds_tm_overheads(5, ocf=True, fecf=True)
    assert with_fecf["data_field_bytes"] == 1115 - 12
    rs_only = calculations.ccsds_tm_overheads(5, convolutional=False)
    assert rs_only["coding"] == pytest.approx((1275 + 4) / 1115)
    for depth in (0, 9, 2.5):
        with pytest.raises(ValueError):
            calculations.ccsds_tm_overheads(depth)


def test_ccsds_tm_overheads_packet_headers_per_packet():
    plain = calculations.ccsds_tm_overheads(5, ocf=True)
    packets = calculations.ccsds_tm_overheads(5, ocf=True, packet_length_bytes=1000, packet_secondary_header_bytes=10)
    assert packets["data_field_bytes"] == plain["data_field_bytes"] == 1105
    # Packets span frames: each packet loses 6 + 10 header bytes out of 1000.
    assert packets["user_data_bytes"] == pytest.approx(1105 * (1000 - 16) / 1000)
    assert packets["formatting"] == pytest.approx(1115 / packets["user_data_bytes"])
    # The channel coding (and so the Eb/No reference rate) does not change.
    assert packets["coding"] == pytest.approx(plain["coding"])
    with pytest.raises(ValueError):
        calculations.ccsds_tm_overheads(5, packet_length_bytes=16, packet_secondary_header_bytes=10)


def test_ccsds_tm_overheads_packet_error_control():
    framing = calculations.ccsds_tm_overheads(
        5, ocf=True, packet_length_bytes=1000, packet_secondary_header_bytes=7, packet_error_control_bytes=2
    )
    assert framing["user_data_bytes"] == pytest.approx(1105 * (1000 - 6 - 7 - 2) / 1000)


def test_link_budget_antenna_pattern_switch():
    # 40° off nadir: the default pattern gives a loss of a few dB.
    with_pattern = calculations.calculate_link_budget_parameters(**_base_kwargs(pre_off_boresight_angle=40.0))
    without = calculations.calculate_link_budget_parameters(
        **_base_kwargs(pre_off_boresight_angle=40.0, apply_antenna_pattern=False)
    )
    loss = calculations.antenna_pattern(40.0)
    assert loss > 1.0
    assert with_pattern["S/C Antenna Loss (dB)"] == pytest.approx(loss)
    assert without["S/C Antenna Loss (dB)"] == 0.0
    assert without["Rx Power (dBW)"] - with_pattern["Rx Power (dBW)"] == pytest.approx(loss)


def test_link_budget_static_losses_and_frame_rate_reference():
    base = calculations.calculate_link_budget_parameters(**_base_kwargs())
    params = calculations.calculate_link_budget_parameters(
        **_base_kwargs(link_losses_db=2.5, modulation_degradation_db=0.5, formatting_overhead=1.02)
    )
    assert params["Link Losses (dB)"] == pytest.approx(2.5)
    assert base["Rx Power (dBW)"] - params["Rx Power (dBW)"] == pytest.approx(2.5)
    assert base["C/(No+Io) (dBHz)"] - params["C/(No+Io) (dBHz)"] == pytest.approx(3.0)
    # Eb/No referred to coded rate × formatting / overhead.
    expected = params["C/(No+Io) (dBHz)"] - 10 * np.log10(1e6 / 1.2 * 1.02)
    assert params["Eb/No (dB)"] == pytest.approx(expected)


def test_link_budget_uplink_static_losses():
    kwargs = _base_kwargs(uplink_freq=2.0 * u.GHz, eirp_gs=30.0, gt_sat=0.5, atm_att_ul=0.4)
    base = calculations.calculate_link_budget_parameters(**kwargs)
    params = calculations.calculate_link_budget_parameters(
        **kwargs, ul_link_losses_db=1.5, ul_modulation_degradation_db=0.2
    )
    assert params["UL Link Losses (dB)"] == pytest.approx(1.5)
    assert base["UL C/No (dBHz)"] - params["UL C/No (dBHz)"] == pytest.approx(1.7)


def test_static_link_losses_matches_fixed_budget_terms():
    losses = calculations.static_link_losses(
        1.707,
        3.0,
        ionospheric_s4_ref=0.3,
        ionospheric_s4_ref_freq_mhz=calculations.GPS_L1_MHZ,
        tx_axial_ratio_db=3.0,
        rx_axial_ratio_db=1.0,
        multipath_loss_db=0.2,
        rx_depointing_deg=0.1,
    )
    fade = calculations.ionospheric_scintillation_fade_db(0.3, 1707.0, calculations.GPS_L1_MHZ)["fade_db"]
    assert losses["ionospheric_loss_db"] == pytest.approx(fade)
    assert losses["polarisation_loss_db"] == pytest.approx(
        calculations.polarisation_mismatch_loss_db(3.0, 1.0)["co_polar"]
    )
    beamwidth = calculations.antenna_beamwidth_3db_deg(1.707, 3.0)
    assert losses["rx_pointing_loss_db"] == pytest.approx(calculations.antenna_pointing_loss_db(0.1, beamwidth))
    assert losses["total_db"] == pytest.approx(
        losses["ionospheric_loss_db"] + losses["polarisation_loss_db"] + 0.2 + losses["rx_pointing_loss_db"]
    )


def test_off_nadir_angle_geometry():
    # Overhead pass: the station is at nadir.
    assert calculations.off_nadir_angle_deg(90.0, 628.0) == pytest.approx(0.0, abs=1e-6)
    # Low elevation from 628 km: about 65°, consistent with the slant range.
    angle = calculations.off_nadir_angle_deg(3.0, 628.0)
    r = calculations.EARTH_RADIUS_KM
    slant = calculations.slant_range_from_elevation(3.0, 628.0)
    # Law of sines in the Earth centre / station / satellite triangle.
    assert np.sin(np.radians(angle)) / r == pytest.approx(np.sin(np.radians(93.0)) / (r + 628.0))
    assert 60.0 < angle < 70.0 and slant > 0


def test_link_budget_eirp_from_tx_chain_and_pattern_gain():
    params = calculations.calculate_link_budget_parameters(
        **_base_kwargs(pre_off_boresight_angle=40.0, tx_chain_dbw=4.51)
    )
    gain = calculations.satellite_antenna_gain_dbi(40.0)
    assert params["S/C Antenna Gain (dBi)"] == pytest.approx(gain)
    assert params["EIRP (dBW)"] == pytest.approx(4.51 + gain)
    # Without the Tx chain, EIRP SAT is taken at the pattern peak.
    peak = calculations.calculate_link_budget_parameters(**_base_kwargs(pre_off_boresight_angle=40.0))
    assert peak["EIRP (dBW)"] == pytest.approx(20.0 - calculations.antenna_pattern(40.0))


# --------------------------------------------------------------------------
# Ground station G/T versus elevation and antenna diameter
# --------------------------------------------------------------------------


def test_sky_noise_temperature():
    assert calculations.sky_noise_temperature_k(0.0) == pytest.approx(2.7)
    # 0.7 dB of attenuation (L-band, 3° elevation at Svalbard): about 43 K.
    assert calculations.sky_noise_temperature_k(0.7) == pytest.approx(43.2, abs=0.1)
    assert calculations.sky_noise_temperature_k(100.0) == pytest.approx(275.0)


def test_ground_station_gt_follows_the_sky_noise():
    # Reference: 9.9 dB/K with 120 K of system noise, of which 25 K of sky.
    assert calculations.ground_station_gt_dbk(9.9, 120.0, 25.0, 25.0) == pytest.approx(9.9)
    lower = calculations.ground_station_gt_dbk(9.9, 120.0, 25.0, 41.0, radome_loss_db=0.25)
    assert lower == pytest.approx(9.9 - 10 * math.log10(136.0 / 120.0) - 0.25)


def test_gt_diameter_scaling():
    assert calculations.gt_diameter_scaling_db(2.4, 3.0) == pytest.approx(-1.938, abs=1e-3)
    assert calculations.gt_diameter_scaling_db(3.0, 3.0) == 0.0
    assert calculations.gt_diameter_scaling_db(2.4, None) == 0.0


def test_interpolate_vs_elevation():
    grid = np.array([5.0, 10.0, 90.0])
    values = np.array([1.0, 0.5, 0.1])
    assert calculations.interpolate_vs_elevation(7.5, grid, values) == pytest.approx(0.75)
    assert calculations.interpolate_vs_elevation(1.0, grid, values) == pytest.approx(1.0)
    assert list(calculations.interpolate_vs_elevation(np.array([5.0, 90.0]), grid, values)) == [1.0, 0.1]


def test_ground_station_file_with_diameter(tmp_path):
    gs_file = tmp_path / "ground_stations.txt"
    gs_file.write_text("A,1.0,2.0,3\nB,4.0,5.0,6,2.4\n")
    stations, diameters = calculations._read_ground_stations(str(gs_file))
    assert stations["B"] == (4.0, 5.0, 6.0)
    assert diameters == {"B": 2.4}


# --------------------------------------------------------------------------
# PFD limit versus elevation and horizon masks
# --------------------------------------------------------------------------


def test_pfd_limit_at_elevation():
    assert calculations.pfd_limit_at_elevation(-154.0, -144.0, 3.0) == -154.0
    assert calculations.pfd_limit_at_elevation(-154.0, -144.0, 15.0) == pytest.approx(-149.0)
    assert calculations.pfd_limit_at_elevation(-154.0, -144.0, 60.0) == -144.0
    assert calculations.pfd_limit_at_elevation(-154.0, None, 60.0) == -154.0
    assert list(calculations.pfd_limit_at_elevation(-154.0, -144.0, np.array([5.0, 25.0]))) == [-154.0, -144.0]


def test_static_budget_uses_the_pfd_limit_at_its_elevation():
    kwargs = dict(
        freq=1.707 * u.GHz, sat_altitude_km=600.0, lat_gs=78.2, lon_gs=15.6, alt_gs_km=0.0, d_gs=3.0,
        eirp=10.0, gt=9.9, demod_loss=1.0, bitrate=3.57e6, overhead=2.3, other_att=0.0, pointing_loss_db=0.0,
        link_availability_pct=99.9, include_scintillation=False, occupied_bandwidth_hz=3.57e6,
        pfd_limit_dbw_m2_4khz=-154.0, pfd_limit_high_dbw_m2_4khz=-144.0,
    )
    low = calculations.calculate_fixed_elevation_link_budget(elevation_deg=3.0, **kwargs)
    mid = calculations.calculate_fixed_elevation_link_budget(elevation_deg=15.0, **kwargs)
    assert low["pfd_limit_dbw_m2_4khz"] == -154.0
    assert mid["pfd_limit_dbw_m2_4khz"] == pytest.approx(-149.0)
    assert mid["pfd_margin_db"] == pytest.approx(-149.0 - mid["pfd_dbw_m2_per_4khz"])


def test_horizon_mask(tmp_path):
    mask_file = tmp_path / "Station.txt"
    mask_file.write_text("# az el\nAzimuth;Elevation\n350;4,0\n10;2,0\n180;8,0\n")
    mask = calculations.load_horizon_mask(str(mask_file))
    assert list(mask[0]) == [10.0, 180.0, 350.0]
    assert calculations.mask_elevation_deg(0.0, mask) == pytest.approx(3.0)  # wraps around North
    assert calculations.mask_elevation_deg(95.0, mask) == pytest.approx(5.0)
    assert calculations.mask_elevation_deg(95.0, None) == 0.0


def test_sun_position_at_equinox_and_solstice():
    import datetime as dt

    utc = dt.timezone.utc
    el, _az = calculations.sun_altaz_deg(0.0, 0.0, [dt.datetime(2026, 3, 20, 12, 7, tzinfo=utc)])
    assert el[0] == pytest.approx(90.0, abs=0.3)
    # Solstice, local noon at 45° N: 90 - 45 + 23.44, Sun due South.
    el, az = calculations.sun_altaz_deg(45.0, 0.0, [dt.datetime(2026, 6, 21, 12, 2, tzinfo=utc)])
    assert el[0] == pytest.approx(68.44, abs=0.1)
    assert az[0] == pytest.approx(180.0, abs=1.5)


def test_sun_noise_model():
    # Quiet Sun at 1.707 GHz and its flux: about 49 sfu.
    t_quiet = calculations.sun_brightness_temperature_k(1.707)
    assert t_quiet == pytest.approx(80354, rel=1e-3)
    assert calculations.sun_brightness_temperature_k(1.707, 49.0) == pytest.approx(t_quiet, rel=0.02)
    # 3 m dish: 70 λ/D = 4.1° beamwidth, -3 dB at half of it.
    gain = calculations.ground_antenna_gain_dbi(np.array([0.0, 2.05, 20.0]), 30.7, 3.0, 1.707)
    assert gain[0] == pytest.approx(30.7) and gain[1] == pytest.approx(27.7, abs=0.05)
    assert gain[2] == pytest.approx(32 - 25 * np.log10(20.0))
    on_axis = calculations.sun_noise_temperature_k(0.0, 30.0, 30.7, 3.0, 1.707)
    assert on_axis == pytest.approx(t_quiet * 6.8e-5 * 10 ** 3.07 / (4 * np.pi), rel=0.01)
    assert calculations.sun_noise_temperature_k(0.0, -5.0, 30.7, 3.0, 1.707) == 0.0
    assert calculations.angular_separation_deg(10, 0, 10, 180) == pytest.approx(160.0)


def test_ground_station_own_gt_and_antennas(tmp_path):
    path = tmp_path / "stations.txt"
    path.write_text(
        "# comment\n"
        "A,10,20,30\n"
        "B,11,21,31,2.4,8.1,,135,2\n"
        "C,12,22,32,,,,,3\n",
        encoding="utf-8",
    )
    gt, antennas = {}, {}
    stations, diameters = calculations._read_ground_stations(str(path), gt, antennas)
    assert list(stations) == ["A", "B", "C"]
    assert diameters == {"B": 2.4}
    assert gt == {"B": {"gt_dbk": 8.1, "ref_elevation_deg": None, "tsys_k": 135.0}}
    assert antennas == {"B": 2, "C": 3}


def test_ground_stations_csv_with_header(tmp_path):
    path = tmp_path / "stations.csv"
    rows = [
        {"name": "A", "latitude_deg": 10.0, "longitude_deg": 20.0, "altitude_m": 30.0},
        {"name": "B", "latitude_deg": 11.0, "longitude_deg": 21.0, "altitude_m": 31.0, "antenna_diameter_m": 2.4,
         "gt_dbk": 8.1, "tsys_k": 135.0, "antennas": 2},
    ]
    calculations.write_ground_stations(str(path), rows)
    assert path.read_text(encoding="utf-8").splitlines()[0].startswith("name,latitude_deg")
    gt, antennas = {}, {}
    stations, diameters = calculations._read_ground_stations(str(path), gt, antennas)
    assert stations == {"A": (10.0, 20.0, 30.0), "B": (11.0, 21.0, 31.0)}
    assert diameters == {"B": 2.4} and antennas == {"B": 2}
    assert gt == {"B": {"gt_dbk": 8.1, "ref_elevation_deg": None, "tsys_k": 135.0}}
    # Excel with a semicolon separator, columns in another order, optional ones missing.
    excel = tmp_path / "excel.csv"
    excel.write_text("﻿name;altitude_m;latitude_deg;longitude_deg;antennas\nC;5;1.5;2.5;3\n", encoding="utf-8")
    antennas = {}
    stations, _ = calculations._read_ground_stations(str(excel), {}, antennas)
    assert stations == {"C": (1.5, 2.5, 5.0)} and antennas == {"C": 3}


def test_ground_stations_peak_gain_column(tmp_path):
    path = tmp_path / "stations.csv"
    calculations.write_ground_stations(str(path), [
        {"name": "A", "latitude_deg": 1.0, "longitude_deg": 2.0, "altitude_m": 3.0, "gain_dbi": 32.0},
        {"name": "B", "latitude_deg": 4.0, "longitude_deg": 5.0, "altitude_m": 6.0},
    ])
    gains = {}
    calculations._read_ground_stations(str(path), {}, {}, gains)
    assert gains == {"A": 32.0}


def test_bundled_catalogue_punta_arenas_gmax():
    gains = {}
    calculations._read_ground_stations(
        os.path.join(os.path.dirname(calculations.__file__), "ground_stations.csv"), {}, {}, gains)
    assert gains.get("Punta Arenas") == 32.0


def test_sky_circle_is_at_the_radius():
    az, el = calculations.sky_circle_deg(120.0, 30.0, 5.0)
    sep = calculations.angular_separation_deg(el, az, 30.0, 120.0)
    assert np.allclose(sep, 5.0, atol=1e-6)


def test_interferer_approach_entry_closest_exit():
    # Pass along the horizon at 20° elevation, azimuth 0 to 180; interferer at az 90, el 22.
    az = np.arange(0.0, 181.0, 1.0)
    el = np.full_like(az, 20.0)
    approach = calculations.interferer_approach(az, el, 90.0, 22.0, 4.0, samples_per_step=1)
    assert approach.crosses
    assert approach.closest == 90
    assert approach.min_separation_deg == pytest.approx(2.0)
    assert az[approach.entry] < 90.0 < az[approach.exit]
    assert approach.separation_deg[approach.entry] <= 4.0 < approach.separation_deg[approach.entry - 1]


def test_interferer_approach_resampling_catches_a_zone_between_samples():
    # Samples 10° apart in azimuth; the 2° zone at az 95 lies between two of them.
    az = np.arange(0.0, 181.0, 10.0)
    el = np.full_like(az, 30.0)
    coarse = calculations.interferer_approach(az, el, 95.0, 30.0, 2.0, samples_per_step=1)
    fine = calculations.interferer_approach(az, el, 95.0, 30.0, 2.0)
    assert not coarse.crosses
    assert fine.crosses
    assert fine.az_deg[fine.closest] == pytest.approx(95.0, abs=0.5)
    assert fine.position[fine.closest] == pytest.approx(9.5, abs=0.05)


def test_interferer_approach_far_pass_does_not_cross():
    az = np.arange(0.0, 91.0, 1.0)
    approach = calculations.interferer_approach(az, np.full_like(az, 60.0), 270.0, 5.0, 3.0)
    assert not approach.crosses and approach.entry is None


def test_resample_pass_crosses_north_the_short_way():
    az, el, position = calculations.resample_pass([350.0, 10.0], [20.0, 20.0], samples_per_step=4)
    assert az[0] == pytest.approx(350.0) and az[-1] == pytest.approx(10.0)
    assert np.all((az > 349.0) | (az < 11.0))  # never the long way round
    assert az[2] == pytest.approx(0.0, abs=1e-9) or az[2] == pytest.approx(360.0)
    assert np.allclose(position, [0.0, 0.25, 0.5, 0.75, 1.0])


def test_resample_pass_follows_the_great_circle_over_the_zenith():
    # Two samples 10° either side of the zenith on the same vertical: the path goes through the zenith,
    # where interpolating azimuth would swing round the horizon instead.
    az, el, _position = calculations.resample_pass([90.0, 270.0], [80.0, 80.0], samples_per_step=2)
    assert el[1] == pytest.approx(90.0, abs=1e-6)
    steps = calculations.angular_separation_deg(el[:-1], az[:-1], el[1:], az[1:])
    assert np.allclose(steps, 10.0)  # evenly spaced along the arc


def test_enu_unit_vector():
    v = calculations.enu_unit_vector([0.0, 90.0, 0.0], [0.0, 0.0, 90.0])
    assert np.allclose(v[:, 0], [0.0, 1.0, 0.0])  # North
    assert np.allclose(v[:, 1], [1.0, 0.0, 0.0])  # East
    assert np.allclose(v[:, 2], [0.0, 0.0, 1.0], atol=1e-12)  # zenith
    assert np.allclose(np.linalg.norm(v, axis=0), 1.0)


def test_s465_phi_min_both_regimes():
    # 3 m at 1.707 GHz: D/λ = 17.1 < 50, φmin = max(2°, 114 (D/λ)^-1.09) = 5.17°; a receiving antenna with
    # D/λ < 33.3 takes 2.5° (Note 5).
    plain = calculations.s465_phi_min_deg(3.0, 1.707, receiving=False)
    assert plain == pytest.approx(114 * (3.0 / (299792458 / 1.707e9)) ** -1.09)
    assert plain == pytest.approx(5.17, abs=0.01)
    assert calculations.s465_phi_min_deg(3.0, 1.707) == pytest.approx(2.5)
    # 9 m at 12 GHz: D/λ = 360 ≥ 50, φmin = max(1°, 100 λ/D) = 1°.
    assert calculations.s465_phi_min_deg(9.0, 12.0) == pytest.approx(1.0)


def test_s465_gain_envelope():
    peak = calculations.dish_peak_gain_dbi(3.0, 1.707)
    assert peak == pytest.approx(32.4, abs=0.1)
    gain = calculations.s465_gain_dbi([0.0, 10.0, 30.0, 60.0, 180.0], peak, 3.0, 1.707)
    assert gain[0] == pytest.approx(peak)
    assert gain[1] == pytest.approx(32.0 - 25.0 * np.log10(10.0))
    assert gain[2] == pytest.approx(32.0 - 25.0 * np.log10(30.0))
    assert gain[3] == pytest.approx(-10.0) and gain[4] == pytest.approx(-10.0)
    edge = calculations.s465_main_lobe_edge_deg(peak, 3.0, 1.707)
    assert calculations.s465_phi_min_deg(3.0, 1.707) < edge < 10.0  # the parabola meets 32 - 25 log φ
    # Continuous at the edge of the main lobe; never above the peak.
    near = calculations.s465_gain_dbi([edge - 1e-6, edge + 1e-6], peak, 3.0, 1.707)
    assert near[0] == pytest.approx(near[1], abs=1e-3)
    assert np.all(calculations.s465_gain_dbi(np.linspace(0, 180, 1801), peak, 3.0, 1.707) <= peak + 1e-9)


def test_aperture_pattern_shape():
    # 3 m at 1.707 GHz (D/λ = 17.1), 10 dB edge taper: HPBW about 3.8°, first null about 4.8°, first side
    # lobe about 22 dB under the peak; the floor holds far off axis and behind the dish.
    angles = np.linspace(0.0, 30.0, 30001)
    gain = calculations.aperture_gain_dbi(angles, 32.0, 3.0, 1.707, 10.0, -60.0)
    assert gain[0] == pytest.approx(32.0)
    half_width = angles[np.argmax(gain < 29.0)]
    assert 1.7 < half_width < 2.1
    null = calculations.aperture_first_null_deg(3.0, 1.707, 10.0)
    assert 4.5 < null < 5.1
    beyond = angles > null
    first_lobe = gain[beyond][: np.argmax(np.diff(gain[beyond]) < 0) + 1].max()
    assert 32.0 - first_lobe == pytest.approx(22.3, abs=1.0)
    # Less taper, narrower beam: uniform illumination has its first null at 1.22 λ/D.
    uniform = calculations.aperture_first_null_deg(3.0, 1.707, 0.0)
    assert uniform == pytest.approx(np.degrees(np.arcsin(1.2197 * 0.299792458 / 1.707 / 3.0)), abs=0.02)
    assert calculations.aperture_gain_dbi(120.0, 32.0, 3.0, 1.707, 10.0, -10.0) == -10.0
    assert calculations.ground_pattern_gain_dbi(20.0, 32.0, 3.0, 1.707, "s465") == pytest.approx(-0.53, abs=0.01)


def test_sa509_single_entry_pattern():
    # 9 m at 8 GHz (D/λ 240), G0 from SA.509 recommends 1.3 with η 0.6.
    peak = calculations.dish_peak_gain_dbi(9.0, 8.0)
    phi0, phi1, phi2 = calculations.sa509_angles_deg(peak, 9.0, 8.0)
    d = 9.0 / (299792458 / 8e9)
    assert phi0 == pytest.approx(20 * np.sqrt(3) / d)
    assert phi1 == pytest.approx(phi0 * np.sqrt(17 / 3)) and phi1 < phi2
    gain = calculations.sa509_gain_dbi([0.0, phi0, (phi1 + phi2) / 2, 10.0, 60.0, 100.0, 150.0], peak, 9.0, 8.0)
    assert gain[0] == pytest.approx(peak) and gain[1] == pytest.approx(peak - 3.0)
    assert gain[2] == pytest.approx(peak - 17.0)
    assert gain[3] == pytest.approx(32.0 - 25.0)
    assert list(gain[4:]) == pytest.approx([-10.0, -5.0, -10.0])


def test_s1428_pattern_cases():
    # 25 < D/λ ≤ 100: 3 m at 4 GHz (D/λ 40).
    peak = calculations.dish_peak_gain_dbi(3.0, 4.0)
    g1, phi_m, phi_r = calculations.s1428_parameters(peak, 3.0, 4.0)
    d = 3.0 / (299792458 / 4e9)
    assert g1 == pytest.approx(29 - 25 * np.log10(95 / d)) and phi_r == pytest.approx(95 / d)
    assert phi_m == pytest.approx(20 / d * np.sqrt(peak - g1))
    gain = calculations.s1428_gain_dbi([20.0, 50.0, 100.0, 150.0], peak, 3.0, 4.0)
    assert list(gain) == pytest.approx([29 - 25 * np.log10(20.0), -9.0, -4.0, -9.0])
    # D/λ > 100: 9 m at 12 GHz.
    gain = calculations.s1428_gain_dbi([5.0, 20.0, 50.0, 100.0, 150.0], 58.0, 9.0, 12.0)
    assert list(gain) == pytest.approx([29 - 25 * np.log10(5.0), 34 - 30 * np.log10(20.0), -12.0, -7.0, -12.0])
    # Below D/λ 20 (3 m at 1.707 GHz) the 20-25 case: -9 dBi to 80°, then -5 dBi.
    gain = calculations.s1428_gain_dbi([60.0, 100.0], 32.0, 3.0, 1.707)
    assert list(gain) == pytest.approx([-9.0, -5.0])
    assert "D/λ ≥ 20" in calculations.ground_pattern_validity("s1428", 3.0, 1.707)


def test_gso_direction():
    # A station on the equator under the satellite sees it at the zenith; 30° of longitude east of it, low in the
    # west (el = atan((cos Δ - R/r) / sin Δ) for a spherical Earth).
    az, el = calculations.gso_azel_deg(0.0, 0.0, 0.0, 0.0)
    assert el == pytest.approx(90.0, abs=1e-6)
    az, el = calculations.gso_azel_deg(0.0, 30.0, 0.0, 0.0)
    delta = np.radians(30.0)
    expected = np.degrees(np.arctan((np.cos(delta) - 6378.137 / calculations.GSO_RADIUS_KM) / np.sin(delta)))
    assert az == pytest.approx(270.0, abs=1e-6) and el == pytest.approx(expected, abs=1e-6)
    # Southern hemisphere: the GSO is to the north.
    az, el = calculations.gso_azel_deg(-53.0, -70.9, 0.0, -70.9)
    assert az == pytest.approx(0.0, abs=1e-6) or az == pytest.approx(360.0, abs=1e-6)
    assert 25.0 < el < 30.0


def test_reflector_physical_optics():
    # 3 m prime-focus dish at 1.707 GHz, f/D 0.4, 10 dB edge taper: aperture efficiency about 0.8, HPBW about
    # 68 λ/D, side lobes under the S.465 envelope near the axis, a spillover lobe past the rim (about 100-116°).
    angles, gain = calculations.reflector_po_pattern(3.0, 1.707, 0.4, 10.0, 0.0)
    wavelength = 299792458 / 1.707e9
    ideal = 10 * np.log10((np.pi * 3.0 / wavelength) ** 2)
    assert 0.7 < 10 ** ((gain[0] - ideal) / 10) < 0.9
    half = angles[np.argmax(gain < gain[0] - 3.0)]
    assert 2 * half == pytest.approx(68 * wavelength / 3.0, rel=0.06)
    near = (angles > 10.0) & (angles < 45.0)
    envelope = calculations.s465_gain_dbi(angles[near], gain[0], 3.0, 1.707)
    assert np.all(gain[near] <= envelope + 1.0)
    spill = (angles > 95.0) & (angles < 116.0)
    assert gain[spill].max() > -8.0 and gain[(angles > 50.0) & (angles < 80.0)].max() < -8.0
    # As a model of ground_pattern_gain_dbi: scaled to the station Gmax, cached.
    model = "reflector:0.4:0"
    assert float(calculations.ground_pattern_gain_dbi(0.0, 32.0, 3.0, 1.707, model)) == pytest.approx(32.0)
    edge = calculations.ground_pattern_main_lobe_edge_deg(32.0, 3.0, 1.707, model)
    assert 4.0 < edge < 6.0
    assert calculations.ground_pattern_name(model).startswith("reflector PO")


def test_ground_pattern_file(tmp_path):
    path = tmp_path / "dish.csv"
    path.write_text("# angle;gain\nangle,gain dBi\n-10;5\n0;30\n2;27\n10;3\n90;-12\n", encoding="utf-8")
    angles, relative = calculations.load_ground_pattern_file(str(path))
    assert list(angles) == [0.0, 2.0, 10.0, 90.0]
    assert list(relative) == [0.0, -3.0, -25.0, -42.0]  # 10°: the higher of the two sides
    model = f"file:{path}"
    gain = calculations.ground_pattern_gain_dbi([0.0, 1.0, 10.0, 120.0], 32.0, 3.0, 1.707, model)
    assert list(np.round(gain, 3)) == [32.0, 30.5, 7.0, -10.0]
    bad = tmp_path / "bad.txt"
    bad.write_text("5 3\n10 2\n20 1\n", encoding="utf-8")
    with pytest.raises(ValueError):
        calculations.load_ground_pattern_file(str(bad))
