#!/usr/bin/env python3
"""Link Budget Tool from the command line: passes and statistics without the window.

Uses the missions of satellites.json (parameters.json, antenna pattern,
tle.txt or custom orbit of each mission folder) and the same calculations as
the window (link_core).

Examples:
    python lbtool.py passes --mission AWS --station Svalbard --date 2026-10-14 -o passes.csv
    python lbtool.py statistics --mission AWS --stations Svalbard,Kangerlussuaq \\
        --start 2026-10-14 --days 30 --instruments 100 --hktm 4 -o stats.csv
    python lbtool.py missions
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from datetime import date, datetime, timedelta, timezone

import calculations
import link_core
import missions
import pass_statistics
import tle_source


def _catalogue() -> missions.Catalogue:
    path = calculations.resolve_optional_data_file(missions.CATALOGUE_FILE, env_var="SATELLITES_FILE")
    if not path:
        raise SystemExit("satellites.json not found.")
    return missions.load_catalogue(path)


def _mission(name: str, day: date, plane: str | None, download: bool = False, sat_number: int = 1):
    """(satellite, parameters or None, TLE lines) of a mission; loads its antenna pattern."""
    catalogue = _catalogue()
    sat = catalogue.find(name)
    if sat is None:
        names = ", ".join(s.name for s in catalogue.satellites)
        raise SystemExit(f"Unknown mission '{name}'. Missions: {names}")
    params_path = catalogue.parameters_path(sat)
    params = None
    if params_path:
        with open(params_path, encoding="utf-8") as f:
            params = json.load(f)
    pattern = catalogue.pattern_path(sat)
    if pattern:
        calculations.load_antenna_pattern(pattern)
    else:
        calculations.set_isotropic_antenna_pattern()
    if sat.custom_orbit:
        orbit = (params or {}).get("orbit") or {}
        members = link_core.constellation_members(orbit)
        plane = plane or members[0][0]
        chosen = [m for m in members if m[0] == plane and m[1] == sat_number]
        if not chosen:
            numbers = [m[1] for m in members if m[0] == plane]
            raise SystemExit(f"--plane {plane} --sat {sat_number}: no such satellite (plane {plane}: "
                             f"{', '.join(map(str, numbers)) or 'none'}).")
        _plane, _number, arg_latitude = chosen[0]
        tle = tle_source.synthetic_tle(
            float(orbit.get("altitude_km") or 628.0),
            tle_source.ltan_hours(plane),
            link_core.orbit_epoch(orbit, day),  # the orbit epoch, else the day analysed
            orbit.get("inclination_deg"),
            name=sat.name.upper(),
            eccentricity=float(orbit.get("eccentricity") or 0.0),
            arg_perigee_deg=float(orbit.get("arg_perigee_deg") or 0.0),
            arg_latitude_deg=arg_latitude,
        )
        lines = (tle.line1, tle.line2)
    else:
        path = catalogue.mission_file(sat, missions.TLE_FILE)
        if download and sat.norad_id is not None:
            tle = tle_source.fetch_tle(sat.norad_id)
            os.makedirs(os.path.dirname(path), exist_ok=True)
            with open(path, "w", encoding="utf-8") as f:
                f.write(tle.text())
            print(f"TLE downloaded from {tle.source}, saved in {path}", file=sys.stderr)
        try:
            with open(path, encoding="utf-8") as f:
                rows = [line.strip() for line in f if line.strip()]
        except OSError:
            raise SystemExit(f"No TLE for {sat.name}: {path} (use --download, or download it from the window).") from None
        lines = tuple(rows[-2:])
    return sat, params, lines


def _link(params, args):
    if params is None:
        print("No link budget parameters for this mission: contact analysis only.", file=sys.stderr)
        return None
    return link_core.link_inputs_from_parameters(params)


def _stations(names: str, params) -> list[link_core.Station]:
    default_d = float((params or {}).get("antenna_diameter_m") or 3.0)
    result = []
    for name in [n.strip() for n in names.split(",") if n.strip()]:
        if name not in calculations.GROUND_STATIONS:
            raise SystemExit(f"Unknown station '{name}'. Stations: {', '.join(calculations.GROUND_STATIONS)}")
        result.append(link_core.station_from_catalogue(name, default_d))
    return result


def _min_elevation(args, params, statistics: bool = False) -> float:
    if args.min_elevation is not None:
        return args.min_elevation
    value = (params or {}).get("statistics_min_elevation_deg") if statistics else None
    if value is None:
        value = (params or {}).get("min_elevation_deg")
    return float(value) if value is not None else calculations.MIN_ELEVATION_DEG


def cmd_missions(_args) -> None:
    for sat in _catalogue().satellites:
        print(sat.label)


def cmd_passes(args) -> None:
    day = date.fromisoformat(args.date)
    _sat, params, tle = _mission(args.mission, day, args.plane, args.download, args.sat)
    link = _link(params, args)
    (station,) = _stations(args.station, params)
    analysis = link_core.PassAnalysis(tle, station, link, _min_elevation(args, params))
    frame = analysis.day(link_core.utc_midnight(day))
    contacts = analysis.contacts(frame)
    if link:
        print(analysis.atmosphere_summary())
    for k, (start, end, direction) in enumerate(contacts, 1):
        in_pass = (frame["Time (UTC)"] >= start) & (frame["Time (UTC)"] <= end)
        text = (f"Contact {k:2d}: {start:%H:%M:%S} - {end:%H:%M:%S} ({direction})  "
                f"max El {frame.loc[in_pass, 'Elevation (°)'].max():5.1f}°")
        if "Eb/No (dB)" in frame:
            text += f"  min Eb/No {frame.loc[in_pass & frame['Visible'], 'Eb/No (dB)'].min():6.2f} dB"
        if "PFD Margin (dB)" in frame:
            text += f"  min PFD margin {frame.loc[in_pass & frame['Visible'], 'PFD Margin (dB)'].min():+5.1f} dB"
        if "Doppler Rate (Hz/s)" in frame:
            text += (f"  Doppler ±{frame.loc[in_pass & frame['Visible'], 'Doppler Shift (kHz)'].abs().max():.1f} kHz,"
                     f" max {frame.loc[in_pass & frame['Visible'], 'Doppler Rate (Hz/s)'].abs().max():.0f} Hz/s")
        if "Sun Noise (dB)" in frame and frame.loc[in_pass & frame["Visible"], "Sun Noise (dB)"].max() >= 0.5:
            text += f"  SUN NOISE up to {frame.loc[in_pass & frame['Visible'], 'Sun Noise (dB)'].max():.1f} dB"
        print(text)
    if args.output:
        frame[frame["Elevation (°)"] > 0].to_csv(args.output, index=False)
        print(f"Samples above the horizon written to {args.output}")


def cmd_statistics(args) -> None:
    start = date.fromisoformat(args.start)
    _sat, params, tle = _mission(args.mission, start, args.plane, args.download, args.sat)
    link = _link(params, args)
    stations = _stations(args.stations, params)
    budget_kwargs = {}
    required_ebno = None
    if link:
        section = params.get(calculations.FIXED_LINK_BUDGET_SECTIONS["downlink"]) or {}
        required_ebno = args.required_ebno if args.required_ebno is not None else section.get("required_ebno_db")
        margin = args.required_margin if args.required_margin is not None else section.get("required_margin_db")
        if required_ebno is None:
            raise SystemExit("Give --required-ebno (no Required Eb/No in the mission parameters).")
        rates = [r for r in (args.instruments, args.hktm, args.other) if r]
        budget_kwargs = dict(
            info_bitrate_bps=link.info_bitrate_bps - (args.realtime or 0.0) * 1e3,
            min_margin_db=float(margin or 0.0),
            generated_bps=sum(rates) * 1e3 if rates else None,
            latency_requirement=(args.latency, args.latency_pct) if args.latency else None,
            latency_at_pass_end=bool(args.latency_at_pass_end or (params or {}).get("latency_at_pass_end")),
            memory_bits=8e9 * (args.memory_gb if args.memory_gb is not None
                               else float((params or {}).get("memory_gb") or 0.0)) or None,
            product_s=60.0 * (args.product_length if args.product_length is not None
                              else float((params or {}).get("product_length_min") or 0.0)) or None,
            product_reference=args.product_reference or (params or {}).get("product_latency_reference") or "data",
        )
    satellites = [("SAT", tle)]
    if args.constellation:
        orbit = (params or {}).get("orbit")
        if not _sat.custom_orbit or not orbit:
            raise SystemExit("--constellation needs a custom-orbit mission (e.g. EPS-Sterna).")
        satellites = link_core.constellation_tles(orbit, link_core.orbit_epoch(orbit, start), _sat.name)
    analyses = {
        name: [link_core.PassAnalysis(lines, st, link, _min_elevation(args, params, statistics=True))
               for st in stations]
        for name, lines in satellites
    }

    def day_samples(day_start):
        result = {}
        for name, per_station in analyses.items():
            result[name] = {}
            for analysis in per_station:
                frame = analysis.day(day_start, budget="visible")
                margin_db = frame["Eb/No (dB)"].to_numpy(dtype=float) - float(required_ebno) if link else None
                result[name][analysis.station.name] = pass_statistics.DaySamples(
                    day_start, frame["Elevation (°)"].to_numpy(dtype=float),
                    frame["Visible"].to_numpy(dtype=bool), margin_db,
                )
        return result

    days = []
    for k in range(args.days):
        days.append(day_samples(link_core.utc_midnight(start + timedelta(days=k))))
        print(f"\r{k + 1}/{args.days} days", end="", file=sys.stderr, flush=True)
    if link and (args.min_pass or 0) > 0:
        days = pass_statistics.drop_short_contacts(days, link_core.STEP_S, args.min_pass * 60.0,
                                                   budget_kwargs["min_margin_db"])
    if args.constellation and link:
        kwargs = dict(budget_kwargs, generated_bps=budget_kwargs.get("generated_bps") or 0.0)
        result = pass_statistics.simulate_constellation(
            days, link_core.STEP_S,
            antennas=dict(calculations.GROUND_STATION_ANTENNAS) if args.backup_antennas else {},
            setup_s=60.0 * (args.setup if args.setup is not None else float((params or {}).get("antenna_setup_min") or 0.0)),
            **kwargs
        )
    else:
        result = pass_statistics.aggregate(
            [pass_statistics.combine_stations(day["SAT"]) for day in days], link_core.STEP_S, **budget_kwargs
        )
    print(file=sys.stderr)
    for key, value in result.summary.items():
        print(f"{key}: {value:.3f}" if isinstance(value, float) else f"{key}: {value}")
    for sat in getattr(result, "satellites", []):
        print("  " + ", ".join(f"{k}={v:.1f}" if isinstance(v, float) else f"{k}={v}" for k, v in sat.items()))
    for st in getattr(result, "stations", []):
        print("  " + ", ".join(f"{k}={v:.1f}" if isinstance(v, float) else f"{k}={v}" for k, v in st.items()))
    if args.output:
        with open(args.output, "w", newline="", encoding="utf-8") as f:
            writer = csv.writer(f)
            writer.writerow(["Date", "Contacts", "Contact [min]", "Usable [min]", "Capacity [MB]",
                             "Downloaded [MB]", "Max Gap [min]", "On Board [MB]"])
            for d in result.days:
                writer.writerow([d.date, d.contacts, d.contact_min, d.usable_min, d.capacity_mb, d.downloaded_mb,
                                 d.max_gap_min, d.on_board_mb])
            writer.writerow([])
            writer.writerow(["Start (UTC)", "End (UTC)", "Stations", "Max El [deg]", "Contact [min]",
                             "Usable [min]", "Capacity [MB]", "Downloaded [MB]", "Min Margin [dB]"])
            for p in result.passes:
                writer.writerow([p.start.isoformat(), p.end.isoformat(), p.stations, p.max_elevation_deg,
                                 p.contact_min, p.usable_min, p.capacity_mb, p.downloaded_mb, p.min_margin_db])
        print(f"Per-day and per-pass tables written to {args.output}")


def main(argv=None) -> None:
    parser = argparse.ArgumentParser(description="Link Budget Tool without the window.")
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("missions", help="list the missions of satellites.json").set_defaults(func=cmd_missions)

    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--mission", required=True, help="mission name in satellites.json, e.g. AWS")
    common.add_argument("--min-elevation", type=float,
                        help="minimum elevation of a contact [deg] (default: min_elevation_deg of the mission "
                             "parameters, for the statistics statistics_min_elevation_deg first; else 5)")
    common.add_argument("--plane", help="LTAN hh:mm of the orbital plane (custom-orbit missions)")
    common.add_argument("--sat", type=int, default=1, help="satellite number in the plane (custom-orbit missions)")
    common.add_argument("-o", "--output", help="CSV file to write")
    common.add_argument("--download", action="store_true",
                        help="download the latest TLE (SatNOGS / N2YO) into the mission folder first")

    passes = sub.add_parser("passes", parents=[common], help="passes of one day over one station")
    passes.add_argument("--station", required=True)
    passes.add_argument("--date", default=datetime.now(timezone.utc).date().isoformat(), help="YYYY-MM-DD (UTC)")
    passes.set_defaults(func=cmd_passes)

    stats = sub.add_parser("statistics", parents=[common], help="statistics over several days and stations")
    stats.add_argument("--stations", required=True, help="comma-separated, e.g. Svalbard,Kangerlussuaq")
    stats.add_argument("--start", required=True, help="first day, YYYY-MM-DD (UTC)")
    stats.add_argument("--days", type=int, default=7)
    stats.add_argument("--required-ebno", type=float, help="dB (default: mission parameters)")
    stats.add_argument("--required-margin", type=float, help="dB (default: mission parameters)")
    stats.add_argument("--instruments", type=float, help="instrument data rate on the downlink [kbps]")
    stats.add_argument("--hktm", type=float, help="HKTM rate on the downlink [kbps]")
    stats.add_argument("--realtime", type=float,
                       help="telemetry sent live during the passes [kbps], taken from the downlink bit rate")
    stats.add_argument("--other", type=float, help="other data rate on the downlink [kbps]")
    stats.add_argument("--constellation", action="store_true",
                       help="all satellites of a custom-orbit constellation (stations shared, one satellite at a time)")
    stats.add_argument("--backup-antennas", action="store_true",
                       help="with --constellation: every antenna of a station serves a satellite at the same "
                            "time (default: one antenna per site, the others backups)")
    stats.add_argument("--latency-at-pass-end", action="store_true",
                       help="data on ground at the end of their pass (dump complete); default: the mission "
                            "parameters' latency_at_pass_end")
    stats.add_argument("--memory-gb", type=float,
                       help="on-board memory per satellite for these data [GB] (default: memory_gb of the "
                            "mission parameters)")
    stats.add_argument("--min-pass", type=float,
                       help="contacts shorter than this are not used [min] (default 0: all)")
    stats.add_argument("--setup", type=float,
                       help="with --constellation: antenna setup time between satellites [min] "
                            "(default: antenna_setup_min of the mission parameters)")
    stats.add_argument("--product-length", type=float,
                       help="ground products of this many minutes of on-board data, e.g. 30 (default: "
                            "product_length_min of the mission parameters; none: each datum counts when on ground)")
    stats.add_argument("--product-reference", choices=("data", "start", "end"),
                       help="with --product-length: latency from each datum's sensing (data, default), or from "
                            "the start or end of the product's sensing")
    stats.add_argument("--latency", type=float, help="latency requirement [min], e.g. 60")
    stats.add_argument("--latency-pct", type=float, default=100.0,
                       help="share of the data that must meet it [%%] (default 100)")
    stats.set_defaults(func=cmd_statistics)

    args = parser.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
