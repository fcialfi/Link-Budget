# Changelog

## Unreleased
- Ground antenna pattern from a file: a measured or manufacturer's pattern (angle and gain per line, headers skipped, signed angles allowed), its shape scaled to the station Gmax (Load Pattern... in the Interferer panel; saved as `pattern_file`).
- Ground antenna pattern by simulation: physical optics of a prime-focus dish (edge taper, f/D, feed blockage), with the real side lobes and nulls, the spillover past the rim and the back lobe, instead of an envelope mask (saved as `reflector_f_over_d`, `reflector_blockage_m`). Struts, radome, surface errors and the ground are left out.
- Interferer: a Type, Terrestrial (fixed point: azimuth and elevation), GSO satellite (its orbital longitude: azimuth and elevation computed from the station) or LEO satellite (its TLE, pasted or loaded from a file: its direction at each sample, I0 counted only while it is above the horizon; I0 stays typed, not computed). Sky plot, 3D Beam View, downlink budget, statistics and the HTML report follow the moving interferer (its path and where it is at each moment). Saved in the mission as `type`, `gso_longitude_deg` and `leo_tle`.
- Ground antenna patterns from the ITU-R texts: S.465-6 (fixed source; now with φmin 2.5° for a receiving antenna with D/λ < 33.3, Note 5), SA.509-3 single entry (space research earth stations) and S.1428-1 (moving, non-GSO sources), besides the circular aperture. Each type of interferer proposes its pattern (S.465 for terrestrial and GSO, S.1428 for LEO); the 3D Beam View says when a pattern is used outside its specified range (D/λ, frequency).
- 3D Beam View: with no active interferer the view shows only the pass and the beam; the Gmax and Pattern controls and the gain plot (the gain towards the interferer) appear only when an interferer is active.
- Statistics: new Min Elevation field (empty: the Min Elevation of Orbit & Passes), saved as `statistics_min_elevation_deg` (also used by `lbtool statistics`); the report says where the value comes from, and changing it marks the results out of date.
- Interference: a pass cut at midnight UTC (the samples are computed day by day) is now one pass, not two (it was counted twice, often with a short piece left out). The Listed line and the hint give the passes considered, the total and the short ones left out (e.g. 154 of the 321 passes of at least 5 min over Punta Arenas, 355 in all, 34 shorter left out).
- HTML statistics report: the 3D view of a pass opens from a visible blue "▶ 3D" button in the View column, or from a click anywhere on the row (highlighted on hover).
- Static link budget: Export HTML next to Export PDF, the same report (constraints, summary, inputs, link budget, PFD, tolerances, legend, method) as one HTML file.
- Static link budget PDF: a Constraints table at the top (station, geometry, orbit epoch, analysis period, weather, required Eb/No and margins, PFD limit) and a Legend of the columns and key figures. Statistics reports: the analysis period with its end and the orbit epoch (custom orbit: the epoch used, an arbitrary start; else the TLE epoch) among the inputs.
- Statistics reports (PDF and HTML): a legend of the columns under each table, with the same texts as the tooltips of the window (in HTML also on the headings). The Interference section opens with its constraints (interferer, I0 and rejection, ground antenna and pattern, the usable threshold, which passes are listed) instead of a long note.
- HTML report, 3D view of a pass: the view stays centred whatever the tilt and fits small windows; releasing a drag outside the box no longer closes it (only a click on the dark background, Close or Esc); Reset view (or a double-click) brings the view back.
- Statistics: Export PDF and the new Export HTML ask which sections to include. The HTML report is one self-contained file; each pass of its Interference table has a 3D link that opens the pass around the station (beam, interferer, gain of the ground antenna towards it, a slider along the pass).
- PDF reports: each table stays whole on one page with its title when it fits (it is split only when longer than a page). The statistics report adds the Interference table (the passes listed in the window).
- 3D Beam View: the station is drawn as a small dish on its pedestal, turning with the beam towards the satellite (was a triangle).
- Custom orbits: one orbit epoch (new Epoch field, `orbit.epoch` in parameters.json; empty: the Statistics start date). The pass analysis, the statistics and Show Constellation all propagate from it, so a day gives the same passes everywhere and the passes move from day to day. Before, each analysed day rebuilt the TLE at its own midnight and showed the same passes every day (up to about an hour off the statistics). The single-satellite statistics of a custom orbit now use the satellite chosen (plane and position in it), not always #1. `lbtool` uses `orbit.epoch` too (else the day analysed or the statistics start).
- Statistics: a double-click on a pass of the Interference table loads it in Orbit & Passes and the Downlink tab (station, date and constellation satellite of the pass, with the TLE epoch of the statistics so that the pass is the same) and opens its 3D Beam View. The out-of-date warning of the statistics no longer reacts to the TLE shown for a custom orbit.
- Statistics: the Interference table hides the passes shorter than 5 min (editable; 0: all); the summary and the CSV count them all.
- Statistics: every column of the tables (per station, satellite, day, pass and interference) explained on the pointer over its heading.
- Statistics: the Interference table shows by default only the passes that go below the required margin with the interferer (a box shows them all; the CSV keeps them all).
- Statistics: the ground station list shows every station of the catalogue (Punta Arenas was hidden below Svalbard), with a scroll bar beyond 12.
- Interferer, simpler: one panel (Orbit & Passes → Interferer) with a single Active switch, its own station, Az/El, I0 (empty: shown only, not in the budget), rejection, N0, Gmax, pattern and polarisation; the same switch in the Downlink tab, a badge in the header (on/off, where, I0; a click opens the panel), Save to Mission (section 'interferer' of parameters.json, loaded with the mission). The statistics offer to add the interferer's station when it is not selected, and say when their results are out of date. Statistics days saved with the mission; EPS-Sterna: 9 days (revisit time).
- Statistics with the interferer: when it is in the DL budget (Interferer Check), its station's samples include it, so usable minutes, volume and latency are those with the interference; the summary gives the usable minutes there without → with it (min/day lost, share, passes hit, worst pass) and a new Interference table lists every pass over that station (satellite, start/end, max elevation, closest angle to the interferer, max degradation, usable minutes without/with, minutes lost, min margin without/with), the most degraded first, sortable by any column, also in the CSV export.
- Statistics: double-click a pass in the Interference table to open its 3D Beam View (the station must be the one selected in Orbit & Passes).
- Statistics: the Interference table sits right under the summary, and the summary says why the interferer is not applied (station not selected, not added to the DL budget, no link budget).
- Fix: a Gmax applied in the 3D Beam View now also re-runs the DL budget when the interferer is in it (it was used only at the next refresh); turning 'Interferer in the budget' on with incomplete inputs no longer leaves 'Show interferer' ticked.
- Interference polarisation: the default is now no loss (0 dB), the worst case for an unknown source and the right value for a level measured with a linear probe from a dual-polarised or depolarised source; 'Linear into circular (3 dB)' stays available.
- Ground antenna pattern: besides the ITU-R S.465 mask, a theoretical circular aperture (parabolic-on-pedestal illumination with an edge taper, 10 dB by default: main lobe, nulls and side lobes, not below a floor, −10 dBi by default), chosen in Interferer Check or in the 3D Beam View and used by the interference in the DL budget; the G(φ) plot shows both, the one not chosen dotted.
- Interference: polarisation of the interferer against the circular downlink (Linear into circular 3 dB by default, same sense 0 dB, opposite sense or other with the loss typed), taken off I0 at the receiver everywhere or only within the main lobe of the ground antenna.
- Downlink and Uplink tabs: the pass is chosen on the Pass row itself (list of the passes and ◀ ▶), not only in the Orbit & Passes tab; the Downlink tab adds 'Interferer in the budget' to add or remove the interferer and compare, with the Eb/No without the interferer dotted in the Link Quality plot. Fix: a refresh of the analysis (e.g. after changing the interference) kept pass 1 selected instead of the chosen one for a custom-orbit satellite.
- Interferer added to the downlink budget ('Add to DL budget' in Interferer Check): the expected interference density at the antenna (I0, dBm/Hz at 0 dBi) enters the receiver with the ground antenna gain towards the interferer (ITU-R S.465, Gmax of the station) less a rejection (e.g. 22 dB LTE filter), and adds to N0 sample by sample (k·Tsys with Tsys = Gmax − G/T of the pass, so that I0 and N0 are both at the antenna output with the carrier's gain; or an N0 given); G/T, Eb/N0 and C/(N0+I0) of the Downlink tab drop by 10 log(1 + I0/N0). New columns Interf. Sep., G→Interf., I0 and Interf. [dB] in the pass table, a ⚡ note on the passes degraded by 0.5 dB or more, and the interferer in the Downlink summary.
- 3D Beam View: the satellite shown (e.g. EPS-Sterna 15:30 #2) in the window title and in a short header, instead of the long explanation; the dot on the G(φ) plot labelled 'towards interferer' with its gain and angle.
- Ground station catalogue: new optional last column gain_dbi, the antenna peak gain (Gmax of the ITU-R S.465 pattern in the 3D Beam View, which otherwise takes G/T + 10 log Tsys); shown as 'Gmax [dBi]' in Edit Stations. Punta Arenas set to 32 dBi and its own G/T to 8 dB/K at 5° (Tsys 251.2 K = Gmax − G/T; 3 m antenna, matching the STERNA off-axis discrimination table: 25.0 dB at 10°, 32.5 dB at 20°, 42 dB beyond 48°).
- 3D Beam View: ground antenna gain of ITU-R S.465 against the angle from the beam axis, in a G(φ) plot beside the 3D scene: main lobe Gmax − 2.5·10⁻³ (D/λ·φ)² (RR Appendix 8, orange), side-lobe envelope 32 − 25 log φ from φmin to 48° (yellow), −10 dBi beyond (grey). A red dot on the curve follows the interferer as the slider moves, and the title gives the gain towards it (dBi, region, dB from the peak). Gmax from the station's G/T + 10 log Tsys (a 60 % efficient dish when G/T is not set), editable in the window (kept per station for the session). S.465 is specified for 2–31 GHz: an approximation at L-band. New calculations s465_gain_dbi, s465_phi_min_deg, s465_main_lobe_edge_deg, dish_peak_gain_dbi.
- Constellation 3D View: the Earth drawn with land and sea (assets/world_land.json on a 2° grid) instead of an empty wireframe, turned into the inertial frame with skyfield's Earth rotation (ITRS to GCRS, the one of the stations and satellites), so it turns under the orbits with the time slider. The orbits, satellites and stations behind the Earth are drawn under it (faded beyond the limb) and those in front over it, recomputed when the view is rotated; the scene is larger.
- Fix: the pass resampled for the interferer check and the 3D Beam View follows the great circle between two samples (spherical interpolation of the pointing directions) instead of interpolating azimuth and elevation linearly, which bent each 30 s step into a curve: a wavy track in the 3D view and up to 3.4° of error near the zenith (EPS-Sterna over Punta Arenas, max El 77°), more than the 2° interferer zone; now 0.5° at most against a 1 s propagation.
- Orbit & Passes aligned as a form: one label column for all four sections (Satellite, Custom orbit, Constellation, Project name, Mission files; TLE of, Line 1, Line 2, Source; Date (UTC), Ground station, Min elevation, Simultaneous; Analysis), the fields and the grey status lines on the same vertical; Ground Station & Date one row per setting; the contact-analysis-only note shown only when it applies (no empty line).
- Orbit & Passes reorganised in the order of the work: 1 · Satellite & Mission (satellite, custom orbit and constellation, project name, and the mission files: Import Link Budget Parameters and the satellite antenna pattern, moved here; the parameters file path shown once), 2 · Orbit (TLE), 3 · Ground Station & Date (date, station, minimum elevation, horizon mask, and Simultaneous with station, moved here from the results), 4 · Pass Analysis (Start/Refresh, contact table with the Interferer Check under it, sky plot with Save Sky Plot... and 3D Beam View beside it). The TLE status line wraps instead of being cut.
- TLE of: line at the top of the Orbit (TLE) section naming the satellite the two lines describe (name and NORAD; for a constellation the plane and number, and how many satellites it has), in red when the NORAD number of the TLE is not the one of the selected satellite (e.g. the TLE file of another satellite loaded). The contact table title names the satellite, station and date analysed.
- Custom orbit: the synthetic TLE of the analysed satellite has the same catalogue number as in the constellation (99900 + its index; 99901 for EPS-Sterna 15:30 #2) instead of 99999.
- 3D Beam View (button under the sky plot): the selected pass in 3D around the station (sky dome, compass points, minimum elevation and horizon mask dotted), the ground antenna beam as a cone pointing at the satellite (half-angle: the interferer's Within zone, or half the 3 dB beamwidth), the interferer with its direction and zone. A slider moves along the pass about every second; the title gives time, beam azimuth and elevation and the distance from the interferer, and the cone turns red inside the zone. Opens at the closest approach; Beam ×5 widens the cone in the drawing only. calculations.resample_pass and enu_unit_vector.
- Sky plot: Interferer (check box, Az, El, Within): a fixed interferer seen from the station, drawn as a red × with its zone (Within degrees around it; empty: half the 3 dB beamwidth of the ground antenna, 70 λ/D). The passes of the day that bring the antenna into the zone are drawn in red and listed; for the selected pass the stretch inside the zone is red and the window gives the azimuth, elevation and time at which the antenna enters and leaves the zone and of the closest approach (also marked on the plot). The pass is resampled every second or so (calculations.interferer_approach), so a narrow zone is not stepped over between the samples.
- Orbit & Passes: sky plot next to the contact table, a small polar plot of azimuth (North up, clockwise) and elevation (centre 90°): every pass of the day in grey, the selected one in blue (start, end, highest point), the area below the minimum elevation and the horizon mask shaded; Save Sky Plot... exports it as PNG, PDF or SVG.
- Show Constellation: the ground tracks are drawn over a world map (land masses of Natural Earth 1:110m, public domain, in assets/world_land.json; packaged with the other assets).
- Orbit & Passes: Simultaneous with station: a second station (e.g. the one the satellite dumps to) and the elevation above which it counts there (e.g. 3°, above which the satellite transmits to it; empty: the Min Elevation); the contact table gives the minutes of each contact during which the satellite sees both stations, and that common window; with Analyse the common minutes only, the contacts, plots, tables and link budgets cover only those common minutes.
- ground_stations.csv: TSS Tromso, Tromsø Satellite Station (69.6625° N, 18.9408° E, 100 m).
- PFD limit and margin no longer shown as columns of the contact and pass tables (still in the exported CSV): a pass, or a sample, above the limit is red, and hovering the contact row says by how much.
- Contact windows as a table, one row per pass: start, end, direction, duration, max elevation, azimuth at the start, at the max elevation and at the end (degrees and compass direction) and Doppler shift/rate; Columns check boxes choose what is shown, each column as wide as its content; a pass exceeding the PFD limit is red, one with Sun noise orange (hover the row for the detail).
- Pass plots: the first plot also shows the azimuth (dashed, right axis, 0–360° from North clockwise, broken where the satellite crosses North); title "Elevation and Azimuth".
- Statistics: ground products. Product Length [min] (product_length_min, lbtool.py --product-length): the ground processes the data in products of that many minutes of on-board data (fixed blocks from 00:00 UTC), ready when the last of their data is on ground; only complete products count. Product Latency From (product_latency_reference, --product-reference): each datum's sensing, or the start or end of the product's sensing. EPS-Sterna: 30 min.
- User manual Issue 1.5: new chapters 10 (Parameter and calculation reference) and 11 (Statistics reference): every input with its parameters.json key, unit, value used when empty and the formula through which it reaches the results; every result of the pass analysis, the static link budget and the statistics with its formula and the function that computes it; worked examples on an invented mission and station (G/T versus elevation in clear sky and rain, with the effect of the reference elevation; static S-band downlink; memory and latency of the statistics) computed by the program when the manual is built. The manual text no longer names AWS. Formulas typeset as mathematics (TeX notation drawn as vector outlines with the STIX fonts), in displayed equation blocks with notes and in the formula columns of the tables; chapter 9 rewritten with displayed equations. List of symbols (section 10.2): every symbol of the formulas with its meaning, unit and the section where it is defined. The parameters.json table lists every key with name, unit and meaning; chapter references updated.
- User manual screenshots retaken on an invented example mission (docs/manual/example: Example-Sat, S-band 2.25 GHz over Svalbard, and Example-Constellation, 2 planes × 3 satellites at 650 km); take_screenshots.py uses this catalogue (SATELLITES_FILE) without downloading TLEs. The manual text no longer names EPS-Sterna.
- Constellation: Extra sats (orbit.extra_satellites, "LTAN@deg", e.g. 19:30@120) adds single satellites to the regular planes, in the statistics, Show Constellation, 3D View, the satellite selector and lbtool.py --plane/--sat.
- parameters.json in a standard form: every known parameter, in the same order for every mission, null when unused (e.g. AWS shows where to enter the instrument data rate); every save writes this form. A null sun_noise means on.
- Ground stations in ground_stations.csv, a CSV with a header that opens in Excel (semicolon separator accepted; the old ground_stations.txt is still read); Edit Stations... edits the catalogue as a table.
- Mission Parameters...: the parameters.json of the selected mission as a table grouped by subject, with units and descriptions, edited and saved from the window (mission_schema.py).
- Statistics: "Contacts shown" also for a single satellite (one day in detail), with a note saying why it is greyed out (no statistics yet, or one day only).
- Statistics, whole constellation: the contact timeline covers the whole period (one row per satellite, the days on the time axis) instead of the first day only; "Contacts shown" picks one day in detail.
- Fix: selecting another mission clears every parameter its parameters.json does not give (link, statistics, station network, static link budgets back to their defaults), and all of them for a mission without parameters.json, instead of keeping the values of the mission before.
- Fix: the statistics results are cleared when another satellite (mission, or plane / sat # for a single-satellite run) is selected, instead of staying on screen.
- missions/EPS-Sterna/README.md: data sheet of the EPS-Sterna values (orbit, link, on-board data, memory, ground segment, requirement) with their sources and the latest results.
- Statistics: Save to Mission and Reload buttons: the statistics inputs are saved in and reloaded from the parameters.json of the selected mission.

## 1.4.0

### Statistics
- On-board memory per satellite (On-board Memory [GB], lbtool.py --memory-gb): largest share used, autonomy without contacts, data lost when full.
- Real-time telemetry during the passes (Real-time TM [kbps], lbtool.py --realtime), taken from the downlink bit rate available for the stored data.

### EPS-Sterna
- L-band downlink data: payload 55.076 kbps (instrument data rate budget), stored HKTM 3.105 kbps (388.1 B/s), events and system logs 1.216 kbps (882 kB per orbit), real-time HKTM 4.616 kbps (577 B/s) during the passes.
- On-board memory 4 GB (Mission Data partition).

## 1.3.0

### Statistics
- Minimum pass duration (Min Pass Duration [min], lbtool.py --min-pass): contacts shorter than it are not used, per satellite and station, also across midnight.
- Latency at end of pass (lbtool.py --latency-at-pass-end): the data of a pass count as on ground when the dump is complete, the convention for product timeliness.
- Plots without on-board data rates: revisit gaps of each satellite and contact time by station.
- Fix: the on-board data rates and the latency requirement of a mission are cleared when another mission without them is selected.

### EPS-Sterna
- Mission parameters: 64 kbps generated on board, minimum SDA pass 4.7 min, minimum elevation 3°, latency at end of pass. AWS: minimum elevation 5°.
- lbtool.py takes the minimum elevation from the mission parameters unless --min-elevation is given.

### Validation
- EPS-Sterna data latency against the reference SMD latency table (validation/eps_sterna_latency.md): with the data counted at the end of the dump, within 1-3 min for SVL+MCM, SVL+OHI, SVL+TRO and SVL+INU; sensitivity to time step, minimum elevation, margin and minimum pass.

## 1.2.0

### Constellation
- Statistics of a whole constellation (custom orbit: planes × satellites per plane, phasing): stations tracking one satellite per antenna, conflicts, per-satellite and per-station figures; also in lbtool.py (--constellation).
- Orbit & Passes: Constellation row with editable planes (LTAN list), satellites per plane and phasing; choice of the satellite analysed (plane, sat #); Show Constellation (table, ground tracks, satellites in their planes) and 3D View with a time slider. lbtool.py: --sat.
- EPS-Sterna: phasing 60° between the planes (the 6 satellites 60° apart).
- Antenna setup time between satellites (Antenna Setup [min], lbtool.py --setup; 0 by default, 7 min is the requirement's worst case).

### Ground stations
- Own measured G/T (with its elevation and Tsys) and number of antennas per station in ground_stations.txt; one antenna per site is used, the others are backups, unless Use backup antennas (--backup-antennas) is checked.
- Svalbard with 3 antennas; Punta Arenas (Ruta 9 Norte km 28, 2 antennas) added.
- Statistics network per mission (statistics_stations): Svalbard + Punta Arenas for the global data of AWS and EPS-Sterna.

### Link budget
- Sun outage: Sun noise in the ground antenna beam along the passes (Sun position, dish pattern, solar flux), lowering G/T and Eb/No; Sun Separation and Sun Noise columns, passes marked in the contact list and in lbtool.py, included in the statistics.
- Doppler rate (Hz/s) along the passes, from the range acceleration: table column, Doppler plot, largest shift and rate per pass in the contact list and in lbtool.py.
- Fix: tropospheric scintillation no longer adds sky noise (only gas, cloud and rain absorption radiate noise, ITU-R P.618 §3).

### Statistics
- Latency requirement (share of the data on ground within a time) and use of each station of the network.
- New plots: contact timeline (per day, or per satellite for a constellation) coloured by station, data on board over time, data latency with the requirement.
- PDF report of the statistics (Export PDF…): verdict, inputs, summary, plots, tables per station, satellite, day and pass.
- Fix: crash of the statistics on Windows (garbage collection in the worker thread).

### Validation
- AWS downlink at Svalbard against SatMaster Pro (validation/satmaster_aws_svalbard.md): C/N0 within 0.12 dB in clear sky at 3° and 10°, 0.13 dB in rain at 10°.

## 1.1.0

### Missions and orbits
- Satellite menu (`satellites.json`, EUMETSAT missions) with one folder per mission in `missions/`: parameters, antenna pattern, last TLE. A satellite without parameters gets the contact analysis only.
- TLE download by NORAD ID (SatNOGS, then N2YO), with epoch and age of the TLE.
- Custom orbit for missions not launched yet, from mean elements (altitude, eccentricity, argument of perigee, inclination or sun-synchronous, LTAN of each plane); the synthetic TLE keeps the J2 nodal period. EPS-Sterna with its reference orbit.
- Antenna pattern of each mission only from its folder (any `*pattern*.txt/csv`, Excel CSV accepted); isotropic 0 dBi when missing.

### Link budget
- Atmospheric attenuation at the elevation of every sample of the passes.
- Ground station G/T versus elevation and weather (sky noise, ITU-R P.618), radome loss, scaling with the antenna diameter (5th column of `ground_stations.txt`).
- PFD limit versus elevation (ITU RR Art. 21 shape), checked along the passes; 1700–1710 MHz limits of Table 21-4 for AWS and EPS-Sterna.
- Horizon mask per station (`horizon_masks/`) and editable minimum elevation.

### Statistics
- Statistics tab: contacts, usable minutes, capacity and gaps over several days and a network of ground stations; on-board memory model (instrument, HKTM and other data rates) with downloaded volume, memory occupation and data latency.

### Usability
- Pass table with short headings, fitted columns and column groups.
- Author and About box (F1); project name only in the window title.
- `build.bat`: zip only with `build.bat zip`, clear message when `dist` is in use.
- User manual (PDF) with screenshots.

### Quality
- Proprietary licence (LICENSE), replacing the MIT licence of the repository.
- Pass analysis moved out of the window into `link_core.py`, used by the window, the statistics and the new command line tool `lbtool.py`.
- Regression tests on a frozen AWS case, validation kit against StatPro (`validation/`), tests on GitHub Actions at every change.

## 1.0.0
- First delivered version: pass analysis, static link budgets (ECSS layout, tolerances, PFD, PDF report), licence check, Windows executable.
