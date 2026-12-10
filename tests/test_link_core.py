"""Regression tests of the pass analysis (link_core), on a frozen AWS case.

Reference: AWS over Svalbard on 14 October 2026, with the parameters and
antenna pattern of tests/data/aws_reference and the TLE below. The expected
values are those of the program at version 1.1.0 (the window gave the same
before the pass analysis moved to link_core).
"""
import datetime
import json
import os

import numpy as np
import pytest

import calculations
import link_core
from skyfield.api import load, wgs84

DATA = os.path.join(os.path.dirname(__file__), "data", "aws_reference")
TLE = (
    "1 60543U 24149CD  26287.16919301  .00000688  00000-0  77235-4 0  9993",
    "2 60543  97.6685 354.1550 0003585  83.9816 276.1810 14.89818822117016",
)
SVALBARD = link_core.Station("Svalbard", 78.2232, 15.6267, 10.0, d_gs=3.0)
DAY = datetime.datetime(2026, 10, 14, tzinfo=datetime.timezone.utc)


@pytest.fixture(scope="module")
def params():
    with open(os.path.join(DATA, "parameters.json"), encoding="utf-8") as f:
        return json.load(f)


@pytest.fixture(scope="module")
def aws_day(params):
    saved = (calculations.ANTENNA_PATTERN_ANGLES, calculations.ANTENNA_PATTERN_GAINS)
    calculations.load_antenna_pattern(os.path.join(DATA, "antenna_pattern.txt"))
    try:
        link = link_core.link_inputs_from_parameters(params)
        analysis = link_core.PassAnalysis(TLE, SVALBARD, link)
        frame = analysis.day(DAY)
        contacts = analysis.contacts(frame)
        yield link, analysis, frame, contacts
    finally:
        calculations.set_antenna_pattern(*saved)


def _at(frame, hh, mm, ss=0):
    t = DAY.replace(hour=hh, minute=mm, second=ss)
    return frame[frame["Time (UTC)"] == t].iloc[0]


def test_static_values_from_the_parameters(params):
    link = link_core.link_inputs_from_parameters(params)
    assert link.loss_kwargs["tx_chain_dbw"] == pytest.approx(4.5079, abs=1e-4)  # 3.3 W - 0.5 dB - VSWR 1.5
    assert link.loss_kwargs["link_losses_db"] == pytest.approx(2.6820, abs=1e-4)  # iono S4 + polarisation
    assert link.loss_kwargs["formatting_overhead"] == 1.00905
    assert link.info_bitrate_bps == pytest.approx(3.57e6 / 2.31493)
    assert (link.pfd_limit_low, link.pfd_limit_high) == (-154.0, -144.0)
    assert link.occupied_bandwidth_hz == pytest.approx(3.57e6)


def test_contacts(aws_day):
    _link, _analysis, _frame, contacts = aws_day
    assert len(contacts) == 15
    start, end, direction = contacts[0]
    assert (start.strftime("%H:%M:%S"), end.strftime("%H:%M:%S"), direction) == ("01:11:00", "01:15:00", "A")
    assert contacts[1][0].strftime("%H:%M:%S") == "02:50:30"


def test_link_budget_samples(aws_day):
    _link, _analysis, frame, _contacts = aws_day
    low = _at(frame, 1, 12)
    assert low["Elevation (°)"] == pytest.approx(6.71, abs=0.01)
    assert low["Eb/No (dB)"] == pytest.approx(13.01, abs=0.011)
    assert low["G/T GS (dB/K)"] == pytest.approx(9.79, abs=0.011)
    assert low["EIRP (dBW)"] == pytest.approx(5.01, abs=0.011)
    assert low["PFD Margin (dB)"] == pytest.approx(9.22, abs=0.011)
    high = _at(frame, 10, 58)
    assert high["Elevation (°)"] == pytest.approx(59.73, abs=0.01)
    assert high["Eb/No (dB)"] == pytest.approx(27.60, abs=0.011)
    assert high["EIRP (dBW)"] == pytest.approx(8.62, abs=0.011)
    assert high["PFD Margin (dB)"] == pytest.approx(4.72, abs=0.011)


def test_visibility_and_budget_rows(aws_day):
    _link, _analysis, frame, _contacts = aws_day
    visible = frame["Visible"].to_numpy()
    assert np.all(frame.loc[visible, "Elevation (°)"] >= 5.0)
    # The link budget is computed above the horizon only.
    assert frame.loc[frame["Elevation (°)"] <= 0, "Eb/No (dB)"].isna().all()
    assert frame.loc[visible, "Eb/No (dB)"].notna().all()


def test_horizon_mask_shortens_the_contacts(params):
    mask = (np.array([0.0, 90.0, 180.0, 270.0]), np.array([3.0, 12.0, 2.0, 4.0]))
    station = link_core.Station("Svalbard", 78.2232, 15.6267, 10.0, d_gs=3.0, mask=mask)
    plain = link_core.PassAnalysis(TLE, SVALBARD, None).day(DAY)
    masked = link_core.PassAnalysis(TLE, station, None).day(DAY)
    assert masked["Visible"].sum() < plain["Visible"].sum()
    assert masked["Min Elevation (°)"].max() == pytest.approx(12.0, abs=0.01)


def test_contact_analysis_without_link_budget():
    frame = link_core.PassAnalysis(TLE, SVALBARD, None).day(DAY)
    assert "Eb/No (dB)" not in frame
    assert len(link_core.PassAnalysis(TLE, SVALBARD, None).contacts(frame)) == 15


def test_command_line_lists_the_missions(capsys):
    import lbtool

    lbtool.main(["missions"])
    out = capsys.readouterr().out
    assert "AWS" in out and "EPS-Sterna" in out


def test_sun_noise_lowers_gt_and_ebno(params):
    # 17 May 2026 ~20:53:30 UTC: the Sun is about 0.2° from AWS seen from Svalbard.
    import datetime as dt

    link = link_core.link_inputs_from_parameters(params)
    quiet = link_core.link_inputs_from_parameters(dict(params, sun_noise=False))
    day = link_core.utc_midnight(dt.date(2026, 5, 17))
    with_sun = link_core.PassAnalysis(TLE, SVALBARD, link).day(day)
    without = link_core.PassAnalysis(TLE, SVALBARD, quiet).day(day)
    assert "Sun Noise (dB)" not in without and "Sun Separation (°)" in without
    sample = with_sun["Sun Noise (dB)"].idxmax()
    assert with_sun.at[sample, "Sun Separation (°)"] < 1.0
    assert with_sun.at[sample, "Sun Noise (dB)"] > 5.0
    drop = without.at[sample, "Eb/No (dB)"] - with_sun.at[sample, "Eb/No (dB)"]
    assert drop == pytest.approx(with_sun.at[sample, "Sun Noise (dB)"], abs=0.02)
    # Far from the Sun the noise is negligible.
    far = with_sun["Sun Separation (°)"] > 30
    assert with_sun.loc[far, "Sun Noise (dB)"].max() < 0.02


def test_scintillation_adds_no_sky_noise(params):
    # Tropospheric scintillation is a fade, not an absorption: it lowers C but not G/T.
    plain = link_core.link_inputs_from_parameters(dict(params, sun_noise=False))
    scint = link_core.link_inputs_from_parameters(dict(params, sun_noise=False))
    scint.scintillation = True
    a = link_core.PassAnalysis(TLE, SVALBARD, plain).day(DAY, budget="visible")
    b = link_core.PassAnalysis(TLE, SVALBARD, scint).day(DAY, budget="visible")
    seen = a["Visible"]
    assert (b.loc[seen, "Atmospheric Att (dB)"] > a.loc[seen, "Atmospheric Att (dB)"]).all()
    assert np.allclose(b.loc[seen, "G/T GS (dB/K)"], a.loc[seen, "G/T GS (dB/K)"], atol=0.011)


def test_doppler_rate_matches_the_derivative_of_the_doppler(params):
    link = link_core.link_inputs_from_parameters(params)
    analysis = link_core.PassAnalysis(TLE, SVALBARD, link, step_s=1)
    start = datetime.datetime(2026, 10, 14, 1, 11, tzinfo=datetime.timezone.utc)
    times = [start + datetime.timedelta(seconds=k) for k in range(240)]
    frame = analysis.day(DAY, budget="visible", times=times)
    numeric = np.gradient(frame["Doppler Shift (kHz)"].to_numpy(dtype=float) * 1000.0, 1.0)
    rate = frame["Doppler Rate (Hz/s)"].to_numpy(dtype=float)
    inside = np.isfinite(numeric)
    inside[:5] = False  # edges of the one-sided differences
    assert inside.sum() > 100
    assert np.allclose(rate[inside], numeric[inside], atol=6.0)  # Doppler rounded to 0.01 kHz in the frame
    assert (rate < 0).all()  # a downlink carrier always drifts down along a pass


def test_station_own_gt_replaces_the_scaled_mission_gt(params):
    link = link_core.link_inputs_from_parameters(params)
    small = link_core.Station("X", 78.2232, 15.6267, 10.0, d_gs=2.4)
    own = link_core.Station("X", 78.2232, 15.6267, 10.0, d_gs=2.4, gt_dbk=8.0, tsys_k=150.0)
    assert link.gt_for(small) == pytest.approx(9.9 - 1.938, abs=0.01)
    assert link.gt_for(own) == 8.0
    model = link.gt_model_for(own)
    assert model["tsys_ref_k"] == 150.0 and model["ref_elevation_deg"] == 5.0  # elevation: the mission's
    frame = link_core.PassAnalysis(TLE, own, link).day(DAY, budget="visible")
    low = frame.loc[frame["Visible"]].iloc[0]
    # Near 5° the G/T is close to the station's own value (minus the radome).
    assert low["G/T GS (dB/K)"] == pytest.approx(8.0 - 0.25, abs=0.2)


def test_constellation_with_extra_satellites():
    orbit = {"altitude_km": 595.6, "ltan": ["15:30", "19:30"], "satellites_per_plane": 2, "phasing_deg": 90.0,
             "extra_satellites": ["19:30@45", "02:00@10"]}
    members = link_core.constellation_members(orbit)
    assert members == [("15:30", 1, 0.0), ("15:30", 2, 180.0), ("19:30", 1, 90.0), ("19:30", 2, 270.0),
                       ("19:30", 3, 45.0), ("02:00", 1, 10.0)]
    sats = link_core.constellation_tles(orbit, DAY, "TEST")
    assert [name for name, _ in sats][-2:] == ["TEST 19:30 #3", "TEST 02:00 #1"]
    with pytest.raises(ValueError):
        link_core.constellation_members(dict(orbit, extra_satellites=["19:30"]))


def test_interference_degradation_is_the_power_sum():
    # N0 -173 dBm/Hz and I0 -162.9 dBm/Hz at the receiver: N0+I0 = -162.5, C/N0 down by 10.5 dB.
    tsys = 10 ** ((-173.0 - 30.0) / 10.0) / link_core.BOLTZMANN_J_K
    assert float(link_core.interference_degradation_db(-162.9, tsys)) == pytest.approx(10.5, abs=0.05)
    assert float(link_core.interference_degradation_db(-250.0, tsys)) == pytest.approx(0.0, abs=1e-6)


def test_interference_lowers_ebno_by_its_degradation(params):
    link = link_core.link_inputs_from_parameters(dict(params, sun_noise=False))
    plain = link_core.PassAnalysis(TLE, SVALBARD, link).day(DAY, budget="visible")
    seen = plain["Visible"]
    first = plain.loc[seen].iloc[0]
    jammer = link_core.Interference(az_deg=float(first["Azimuth (°)"]), el_deg=0.0, i0_dbm_hz=-147.9,
                                    peak_gain_dbi=32.0, rejection_db=22.0)
    hit = link_core.PassAnalysis(TLE, SVALBARD, link, interference=jammer).day(DAY, budget="visible")
    assert "Interference (dB)" not in plain and "Interference (dB)" in hit
    drop = plain.loc[seen, "Eb/No (dB)"] - hit.loc[seen, "Eb/No (dB)"]
    assert np.allclose(drop, hit.loc[seen, "Interference (dB)"], atol=0.02)
    # I0 at the receiver = I0 at 0 dBi + S.465 gain towards the interferer - rejection.
    row = hit.loc[seen].iloc[0]
    expected_gain = calculations.s465_gain_dbi(row["Interferer Separation (°)"], 32.0, 3.0, link.freq_ghz)
    assert row["GS Gain to Interferer (dBi)"] == pytest.approx(float(expected_gain), abs=0.05)
    assert row["Interference I0 (dBm/Hz)"] == pytest.approx(row["GS Gain to Interferer (dBi)"] - 147.9 - 22.0, abs=0.02)
    # Low in the interferer's direction the degradation is larger than high up.
    assert hit.loc[seen, "Interference (dB)"].iloc[0] > hit.loc[seen, "Interference (dB)"].min()


def test_interference_polarisation_loss(params):
    link = link_core.link_inputs_from_parameters(dict(params, sun_noise=False))
    base = dict(az_deg=180.0, el_deg=0.0, i0_dbm_hz=-147.9, peak_gain_dbi=32.0, rejection_db=22.0)
    frames = {}
    for key, extra in (("none", {}), ("linear", {"polarisation_loss_db": 3.0}),
                       ("main", {"polarisation_loss_db": 3.0, "polarisation_main_lobe_only": True})):
        analysis = link_core.PassAnalysis(TLE, SVALBARD, link, interference=link_core.Interference(**base, **extra))
        frames[key] = analysis.day(DAY, budget="visible")
    seen = frames["none"]["Visible"]
    i0 = {key: frame.loc[seen, "Interference I0 (dBm/Hz)"] for key, frame in frames.items()}
    assert np.allclose(i0["none"] - i0["linear"], 3.0, atol=0.011)
    edge = calculations.s465_main_lobe_edge_deg(32.0, SVALBARD.d_gs, link.freq_ghz)
    outside = frames["main"].loc[seen, "Interferer Separation (°)"] >= edge
    assert outside.any()
    assert np.allclose(i0["main"][outside], i0["none"][outside], atol=0.011)


def test_orbit_epoch_given_or_default():
    utc = datetime.timezone.utc
    assert link_core.orbit_epoch({"epoch": "2026-12-03"}, datetime.date(2027, 1, 1)) == \
        datetime.datetime(2026, 12, 3, tzinfo=utc)
    assert link_core.orbit_epoch({"epoch": None}, datetime.date(2027, 1, 1)) == \
        datetime.datetime(2027, 1, 1, tzinfo=utc)
    assert link_core.orbit_epoch(None, datetime.date(2027, 1, 1)) == datetime.datetime(2027, 1, 1, tzinfo=utc)
    with pytest.raises(ValueError):
        link_core.orbit_epoch({"epoch": "03/12/2026"}, datetime.date(2027, 1, 1))


def test_one_epoch_gives_passes_that_move_from_day_to_day():
    """Propagated from one epoch, a sun-synchronous satellite does not repeat the same passes every day
    (the passes of a day must not depend on which day the TLE was built for)."""
    orbit = {"altitude_km": 595.6, "ltan": ["15:30"], "inclination_deg": 97.794}
    epoch = link_core.orbit_epoch({"epoch": "2026-12-03"}, None)
    (_name, tle), = link_core.constellation_tles(orbit, epoch, "S")
    station = link_core.Station("Punta Arenas", -52.93, -70.85, 20.0)
    analysis = link_core.PassAnalysis(tle, station, None, 3.0)

    def first_start(day):
        frame = analysis.day(link_core.utc_midnight(day))
        return analysis.contacts(frame)[0][0]

    day1, day3 = first_start(datetime.date(2026, 12, 3)), first_start(datetime.date(2026, 12, 5))
    assert abs((day3 - day1).total_seconds() - 2 * 86400) > 600  # not the same time of day


def test_leo_interferer_moves_and_counts_only_above_the_horizon(params):
    link = link_core.link_inputs_from_parameters(dict(params, sun_noise=False))
    # The satellite itself as the interferer: the antenna points right at it at every sample.
    jammer = link_core.Interference(az_deg=0.0, el_deg=0.0, i0_dbm_hz=-160.0, peak_gain_dbi=32.0,
                                    pattern_model="s1428", kind="leo", tle=TLE, label="TEST")
    frame = link_core.PassAnalysis(TLE, SVALBARD, link, interference=jammer).day(DAY, budget="above_horizon")
    up = frame["Elevation (°)"] > 0.0
    assert np.allclose(frame.loc[up, "Interferer Separation (°)"], 0.0, atol=0.05)
    assert np.allclose(frame.loc[up, "Interferer El (°)"], frame.loc[up, "Elevation (°)"], atol=0.02)
    assert np.allclose(frame.loc[up, "GS Gain to Interferer (dBi)"], 32.0, atol=0.01)
    # A geostationary-like fixed direction never below the horizon; a LEO one is ignored below it.
    other = link_core.Interference(az_deg=0.0, el_deg=0.0, i0_dbm_hz=-160.0, peak_gain_dbi=32.0, kind="leo",
                                   tle=TLE)
    i_az, i_el = other.directions(load.timescale().from_datetimes([DAY]), wgs84.latlon(0.0, 0.0))
    assert i_az.shape == i_el.shape == (1,)
