"""Tkinter GUI for the satellite link budget tool."""
import tkinter as tk
from tkinter import ttk, messagebox, filedialog
import tkinter.font as tkfont
import csv
import gc
import math
import os
import re
import sys
import threading
from typing import Callable, Optional

from version import APP_AUTHOR, APP_VERSION

# ---------------------------------------------------------------------------
# Visual theme
# ---------------------------------------------------------------------------
# Defined up here, before the slower imports below, because the startup
# splash screen needs it immediately.
# MATLAB-like look: light grey panels, white fields, MATLAB blue accents, a
# toolstrip-style tab bar under a dark header carrying the logo.
PALETTE = {
    "bg": "#f0f0f0",
    "surface": "#ffffff",
    "surface_alt": "#f7f7f7",
    "border": "#c8c8c8",
    "toolstrip": "#e6e6e6",
    "toolstrip_hover": "#d6d6d6",
    "header_bg": "#1f2a36",
    "header_fg": "#ffffff",
    "header_fg_muted": "#b8c4d0",
    "header_hover": "#2c3b4b",
    "accent": "#0072bd",
    "accent_dark": "#005a96",
    "accent_light": "#e3f0fa",
    "text": "#1a1a1a",
    "text_muted": "#5f5f5f",
    "danger": "#d64545",
    "success": "#2e7d32",
    "danger_dark": "#b23434",
    "row_odd": "#ffffff",
    "row_even": "#f5f9fd",
    "selection": "#cfe5f7",
    "warning": "#c77700",
    "warning_on_dark": "#ffb74d",
    "success_light": "#e8f5e9",
    "danger_light": "#fdecec",
    "danger_border": "#f1b5b5",
    "nav_disabled": "#aab3c0",
}

# MATLAB's default line colour order, for the plots.
MATLAB_COLORS = {
    "blue": "#0072BD",
    "orange": "#D95319",
    "yellow": "#EDB120",
    "purple": "#7E2F8E",
    "green": "#77AC30",
    "cyan": "#4DBEEE",
    "red": "#A2142F",
}


# Logo and icon images (assets/), found next to this file or, in the packaged
# executable, in PyInstaller's extraction folder.
_ASSETS_DIR = os.path.join(
    getattr(sys, "_MEIPASS", os.path.dirname(os.path.abspath(__file__))), "assets"
)
LOGO_HEADER_FILE = "exostaff_logo_header.png"  # 44 px high, for the window headers
LOGO_SPLASH_FILE = "exostaff_logo_splash.png"  # 60 px high, for the startup splash
LOGO_FILE = "exostaff_logo.png"  # full size, for the PDF report
ICON_FILE = "exostaff_icon.ico"
ICON_PNG_FILE = "exostaff_icon_64.png"


def _asset_path(name: str) -> str | None:
    """Path of an assets/ file, or None when it is missing."""

    path = os.path.join(_ASSETS_DIR, name)
    return path if os.path.isfile(path) else None


WORLD_LAND_FILE = "world_land.json"  # Natural Earth 1:110m land polygons (public domain)


def _world_rings() -> list | None:
    """Land polygons of assets/world_land.json as lists of [lon, lat], or None when missing or unreadable."""

    path = _asset_path(WORLD_LAND_FILE)
    if path is None:
        return None
    try:
        with open(path, encoding="utf-8") as handle:
            return json.load(handle)["rings"]
    except (OSError, ValueError, KeyError):
        return None


_LAND_GRIDS: dict = {}


def _land_grid(step_deg: float = 2.0):
    """(lon edges, lat edges, land) in degrees: True where the cell centre is on land; None without the map."""

    if step_deg in _LAND_GRIDS:
        return _LAND_GRIDS[step_deg]
    rings = _world_rings()
    if rings is None:
        return None
    from matplotlib.path import Path

    lon_edges = np.arange(-180.0, 180.0 + step_deg / 2, step_deg)
    lat_edges = np.arange(-90.0, 90.0 + step_deg / 2, step_deg)
    lon_c, lat_c = np.meshgrid((lon_edges[:-1] + lon_edges[1:]) / 2, (lat_edges[:-1] + lat_edges[1:]) / 2)
    points = np.column_stack([lon_c.ravel(), lat_c.ravel()])
    land = np.zeros(len(points), dtype=bool)
    for ring in rings:
        land |= Path(ring).contains_points(points)
    _LAND_GRIDS[step_deg] = (lon_edges, lat_edges, land.reshape(lon_c.shape))
    return _LAND_GRIDS[step_deg]


def _draw_world_map(ax) -> None:
    """Land masses of assets/world_land.json as the background of a longitude/latitude plot.

    Nothing is drawn when the file is missing or unreadable: the plot keeps
    its plain background.
    """

    rings = _world_rings()
    if rings is None:
        return
    ax.set_facecolor("#DCEBF5")  # sea
    for ring in rings:
        lon, lat = zip(*ring)
        ax.fill(lon, lat, facecolor="#F2EFE6", edgecolor="#A9A493", linewidth=0.4, zorder=0)


def _load_image(name: str, master=None) -> "tk.PhotoImage | None":
    """An assets/ PNG as a Tk image, or None when missing or unreadable.

    The caller must keep a reference to the image (e.g. on the widget that
    shows it), or Tk discards it.
    """

    path = _asset_path(name)
    if path is None:
        return None
    try:
        return tk.PhotoImage(file=path, master=master)
    except tk.TclError:
        return None


def _pick_font(preferred: list[str], fallback: str = "TkDefaultFont") -> str:
    """Return the first available font family from ``preferred``.

    Requires a Tk root to already exist; falls back silently otherwise so
    the GUI still starts on platforms missing every preferred family.
    """

    try:
        available = set(tkfont.families())
    except tk.TclError:
        return fallback
    for name in preferred:
        if name in available:
            return name
    return fallback


# ---------------------------------------------------------------------------
# Startup splash screen
# ---------------------------------------------------------------------------
# ``matplotlib``/``pandas``/``skyfield``/``astropy``/``itur`` (imported right
# below) can take several seconds to load -- especially the first time a
# frozen PyInstaller build unpacks them -- during which the app would
# otherwise show nothing at all and look hung. This splash uses only
# ``tkinter`` (already imported above) so it can appear before any of those
# heavier imports even start, then gets reused as the main window once the
# real UI is ready (see ``LinkBudgetApp._build_ui``).


def _show_startup_splash():
    """Create and immediately display a "Loading..." popup."""

    root = tk.Tk()
    root.overrideredirect(True)
    root.attributes("-topmost", True)
    root.configure(bg=PALETTE["header_bg"])

    font_family = _pick_font(["Segoe UI", "Helvetica Neue", "Helvetica", "Arial"])

    width, height = 420, 200
    screen_w = root.winfo_screenwidth()
    screen_h = root.winfo_screenheight()
    root.geometry(f"{width}x{height}+{(screen_w - width) // 2}+{(screen_h - height) // 2}")

    logo = _load_image(LOGO_SPLASH_FILE, master=root)
    if logo is not None:
        logo_label = tk.Label(root, image=logo, bg=PALETTE["header_bg"])
        logo_label.image = logo
        logo_label.pack(pady=(20, 8))
    else:
        tk.Label(
            root, text="LB", bg=PALETTE["accent"], fg="white", font=(font_family, 16, "bold"), width=3
        ).pack(pady=(24, 10))
    tk.Label(
        root,
        text="Satellite Link Budget Tool",
        bg=PALETTE["header_bg"],
        fg=PALETTE["header_fg"],
        font=(font_family, 12, "bold"),
    ).pack()
    tk.Label(
        root,
        text=f"Version {APP_VERSION}  ·  Loading, please wait...",
        bg=PALETTE["header_bg"],
        fg=PALETTE["header_fg_muted"],
        font=(font_family, 9),
    ).pack(pady=(4, 2))
    tk.Label(
        root,
        text=f"Author: {APP_AUTHOR}",
        bg=PALETTE["header_bg"],
        fg=PALETTE["header_fg_muted"],
        font=(font_family, 8),
    ).pack(pady=(0, 12))

    style = ttk.Style(root)
    style.theme_use("clam")
    style.configure(
        "Splash.Horizontal.TProgressbar",
        troughcolor=PALETTE["header_bg"],
        background=PALETTE["accent"],
        bordercolor=PALETTE["header_bg"],
        lightcolor=PALETTE["accent"],
        darkcolor=PALETTE["accent"],
    )
    progress = ttk.Progressbar(
        root, mode="indeterminate", length=280, style="Splash.Horizontal.TProgressbar"
    )
    progress.pack()
    progress.start(15)

    root.update()
    return root, progress


def _splash_tick(root, progress):
    """Pump the Tk event loop once so the splash stays responsive/animated.

    Safe to call even after the splash has been torn down.
    """

    try:
        progress.step(8)
        root.update()
    except tk.TclError:
        pass


_SPLASH_ROOT, _SPLASH_PROGRESS = _show_startup_splash()

# The packaged executable shows the bootloader's splash screen from the
# moment it is started (see gui.spec); hand over to the loading window above
# now that it is up. The module only exists in a PyInstaller build with a
# splash screen.
try:
    import pyi_splash  # type: ignore[import-not-found]

    pyi_splash.close()
except Exception:
    pass

from datetime import datetime, timedelta, timezone

_splash_tick(_SPLASH_ROOT, _SPLASH_PROGRESS)
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import matplotlib.colors as mcolors
from matplotlib.dates import MinuteLocator
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure

# Plots in the MATLAB style: white axes with a full box, light solid grid,
# bold titles and MATLAB's line colours.
plt.rcParams.update(
    {
        "axes.facecolor": "white",
        "axes.edgecolor": "#262626",
        "axes.linewidth": 0.8,
        "axes.titleweight": "bold",
        "axes.titlesize": 11,
        "axes.prop_cycle": plt.cycler(color=list(MATLAB_COLORS.values())),
        "grid.color": "#dcdcdc",
        "grid.linestyle": "-",
        "grid.linewidth": 0.6,
        "lines.linewidth": 1.6,
        "legend.fontsize": 8,
        "legend.framealpha": 0.9,
    }
)

_splash_tick(_SPLASH_ROOT, _SPLASH_PROGRESS)
import pandas as pd
import numpy as np

_splash_tick(_SPLASH_ROOT, _SPLASH_PROGRESS)
import skyfield.api  # noqa: F401  (slow import, done behind the splash)

_splash_tick(_SPLASH_ROOT, _SPLASH_PROGRESS)
import astropy.units as u
import json

_splash_tick(_SPLASH_ROOT, _SPLASH_PROGRESS)
import calculations
import tle_source
import missions
import pass_statistics
import link_core
import licensing
import static_report
import statistics_report
import html_report
import mission_schema

# Add path of the current script (works also in PyInstaller .exe)
if getattr(sys, 'frozen', False):
    base_path = sys._MEIPASS  # PyInstaller temp path
else:
    base_path = os.path.dirname(os.path.abspath(__file__))

sys.path.insert(0, base_path)
if os.environ.get("GUI_DEBUG"):
    print(f"Running from base_path: {base_path}")
    print("Current directory content:", os.listdir(base_path))


from calculations import (
    calculate_fixed_elevation_link_budget,
    load_antenna_pattern,
    reload_ground_stations,
    MIN_ELEVATION_DEG,
)

_splash_tick(_SPLASH_ROOT, _SPLASH_PROGRESS)


def _run_in_background(root, work, on_done, on_tick=None, poll_ms: int = 200) -> None:
    """Run ``work`` in a worker thread; call ``on_done`` (and ``on_tick``) in the Tk thread.

    Tk objects must only be touched, and freed, by the Tk thread. Python's
    cyclic garbage collector runs in whichever thread allocates when it
    triggers, so a worker thread could free leftover Tk variables or images
    and crash Tcl ("main thread is not in main loop", "Tcl_AsyncDelete").
    The garbage is therefore collected here first and the collector stays
    off while the worker runs.
    """

    gc.collect()
    gc.disable()
    worker = threading.Thread(target=work, daemon=True)
    worker.start()

    def _poll():
        if on_tick is not None:
            on_tick()
        if worker.is_alive():
            root.after(poll_ms, _poll)
            return
        gc.enable()
        on_done()

    root.after(poll_ms, _poll)


def _format_optional(value, default: str) -> str:
    """``value`` as entry text, or ``default`` when it is missing (None)."""

    return default if value is None else f"{value:g}" if isinstance(value, (int, float)) else str(value)


def _get_optional_float(entry: ttk.Entry) -> float | None:
    """Return ``float(entry.get())`` or ``None`` when the field is empty."""

    text = entry.get().strip()
    return float(text) if text else None


class _Tooltip:
    """A small hover tooltip shown after a short delay over ``widget``."""

    def __init__(self, widget, text: str, delay: int = 500):
        self.widget = widget
        self.text = text
        self.delay = delay
        self._after_id: str | None = None
        self._tip: tk.Toplevel | None = None
        widget.bind("<Enter>", self._schedule)
        widget.bind("<Leave>", self._hide)
        widget.bind("<ButtonPress>", self._hide)

    def _schedule(self, _event=None):
        self._cancel()
        self._after_id = self.widget.after(self.delay, self._show)

    def _cancel(self):
        if self._after_id is not None:
            self.widget.after_cancel(self._after_id)
            self._after_id = None

    def _show(self):
        if self._tip is not None or not self.widget.winfo_viewable():
            return
        x = self.widget.winfo_rootx() + 12
        y = self.widget.winfo_rooty() + self.widget.winfo_height() + 6
        self._tip = tk.Toplevel(self.widget)
        self._tip.wm_overrideredirect(True)
        self._tip.wm_geometry(f"+{x}+{y}")
        tk.Label(
            self._tip,
            text=self.text,
            background=PALETTE["header_bg"],
            foreground=PALETTE["header_fg"],
            font=("TkDefaultFont", 9),
            padx=8,
            pady=5,
            wraplength=560,
            justify="left",
        ).pack()

    def _hide(self, _event=None):
        self._cancel()
        if self._tip is not None:
            self._tip.destroy()
            self._tip = None


def _add_tooltip(widget, text: str) -> None:
    """Attach a hover tooltip with ``text`` to ``widget``."""

    _Tooltip(widget, text)


def _info_icon(parent, text: str) -> ttk.Label:
    """A small "ⓘ" label showing ``text`` when the pointer rests on it."""

    icon = ttk.Label(parent, text="ⓘ", foreground=PALETTE["accent"], cursor="question_arrow")
    # Kept on the icon so the text can be updated (e.g. with a live breakdown).
    icon.tooltip = _Tooltip(icon, text, delay=150)
    return icon


# Statistics tab: what each column of its tables means (tooltips over the headings).
STATS_STATION_COLUMN_TIPS = statistics_report.COLUMN_NOTES["stations"]
STATS_SAT_COLUMN_TIPS = statistics_report.COLUMN_NOTES["satellites"]
STATS_DAY_COLUMN_TIPS = statistics_report.COLUMN_NOTES["days"]
STATS_PASS_COLUMN_TIPS = statistics_report.COLUMN_NOTES["passes"]
STATS_INTERFERENCE_COLUMN_TIPS = statistics_report.COLUMN_NOTES["interference"]

class _TreeviewRowTooltip:
    """Hover tooltip showing a per-row text for a ``ttk.Treeview``.

    ``texts`` maps item ids to the text shown while the pointer rests on
    that row; rows without an entry show nothing.
    """

    def __init__(self, tree: ttk.Treeview, texts: dict[str, str], delay: int = 400):
        self.tree = tree
        self.texts = texts
        self.delay = delay
        self._row: str | None = None
        self._after_id: str | None = None
        self._tip: tk.Toplevel | None = None
        tree.bind("<Motion>", self._on_motion, add="+")
        tree.bind("<Leave>", self._on_leave, add="+")
        tree.bind("<ButtonPress>", self._on_leave, add="+")

    def _on_motion(self, event):
        row = self.tree.identify_row(event.y)
        if row == self._row:
            return
        self._hide()
        self._row = row
        if row and self.texts.get(row):
            x, y = event.x_root + 14, event.y_root + 16
            self._after_id = self.tree.after(self.delay, lambda: self._show(row, x, y))

    def _on_leave(self, _event=None):
        self._hide()
        self._row = None

    def _show(self, row: str, x: int, y: int):
        self._after_id = None
        if self._tip is not None or not self.tree.winfo_viewable():
            return
        self._tip = tk.Toplevel(self.tree)
        self._tip.wm_overrideredirect(True)
        self._tip.wm_geometry(f"+{x}+{y}")
        tk.Label(
            self._tip,
            text=self.texts[row],
            background=PALETTE["header_bg"],
            foreground=PALETTE["header_fg"],
            font=("TkDefaultFont", 9),
            padx=8,
            pady=5,
            wraplength=360,
            justify="left",
        ).pack()

    def _hide(self):
        if self._after_id is not None:
            self.tree.after_cancel(self._after_id)
            self._after_id = None
        if self._tip is not None:
            self._tip.destroy()
            self._tip = None


class _TreeviewHeadingTooltip(_TreeviewRowTooltip):
    """Hover tooltip over the column headings of a ``ttk.Treeview``.

    ``texts`` maps column ids to their text (e.g. the full name and unit
    of an abbreviated heading).
    """

    def _on_motion(self, event):
        column = None
        if self.tree.identify_region(event.x, event.y) == "heading":
            index = int(self.tree.identify_column(event.x).lstrip("#") or 0) - 1
            shown = self.tree["displaycolumns"]
            columns = self.tree["columns"] if shown in ("#all", ("#all",)) else shown
            if 0 <= index < len(columns):
                column = columns[index]
        if column == self._row:
            return
        self._hide()
        self._row = column
        if column and self.texts.get(column):
            x, y = event.x_root + 14, event.y_root + 16
            self._after_id = self.tree.after(self.delay, lambda: self._show(column, x, y))


def _set_entry_text(entry: ttk.Entry, text: str) -> None:
    """Replace an entry's text, keeping a placeholder entry's hint consistent."""

    if isinstance(entry, _PlaceholderEntry):
        entry.set_text(text)
        return
    entry.delete(0, tk.END)
    if text:
        entry.insert(0, text)


def _configure_result_tags(table: ttk.Treeview) -> None:
    """Zebra rows plus green/red text for rows checked against a requirement."""

    table.tag_configure("evenrow", background=PALETTE["row_even"])
    table.tag_configure("oddrow", background=PALETTE["row_odd"])
    table.tag_configure("pass", foreground=PALETTE["success"])
    table.tag_configure("fail", foreground=PALETTE["danger"])
    family = _pick_font(["Segoe UI", "Helvetica Neue", "Helvetica", "Arial"])
    table.tag_configure("emphasis", font=(family, 10, "bold"))
    table.tag_configure(
        "group", background=PALETTE["accent_light"], foreground=PALETTE["accent_dark"], font=(family, 9, "bold")
    )


def _format_checked(value: float, status: str | None, digits: int = 2) -> str:
    """Format a result value, with a check / cross mark when it was checked."""

    text = f"{value:.{digits}f}"
    if status == "pass":
        return f"{text}  ✓"
    if status == "fail":
        return f"{text}  ✗"
    return text


def _project_slug(project: str) -> str:
    """File name prefix from a project name ("AWS L-band" -> "AWS_L-band_"), or ""."""

    slug = re.sub(r"[^A-Za-z0-9._-]+", "_", project.strip()).strip("_")
    return f"{slug}_" if slug else ""


def _header_logo(parent, font_family: str) -> tk.Label:
    """The company logo at the left of a navy window header ("LB" badge if missing)."""

    logo = _load_image(LOGO_HEADER_FILE, master=parent)
    if logo is not None:
        label = tk.Label(parent, image=logo, bg=PALETTE["header_bg"], bd=0)
        label.image = logo
        return label
    return tk.Label(
        parent,
        text="LB",
        bg=PALETTE["accent"],
        fg="white",
        font=(font_family, 13, "bold"),
        width=3,
        padx=4,
        pady=4,
    )


# Hover definitions for the rows of the fixed-elevation link budget results.
_FIXED_LB_ROW_HELP = {
    "EIRP [dBW]": (
        "Effective isotropic radiated power: from the Tx chain (Tx power + effective gain) when "
        "Transmitter Power is set, otherwise the EIRP of the parameters panel."
    ),
    "Free Space Loss [dB]": "Spreading loss over the slant range d: 20·log10(4π·d / λ).",
    "Gas Attenuation [dB]": "Oxygen and water-vapour absorption (ITU-R P.676) at this elevation.",
    "Cloud Attenuation [dB]": (
        "Cloud and fog attenuation (ITU-R P.840), exceeded for p% of the time. Not included in "
        "the Clear Sky column."
    ),
    "Rain Attenuation [dB]": (
        "Rain attenuation (ITU-R P.618) exceeded for p% of the time, p = 100 − link availability. "
        "Not included in the Clear Sky column."
    ),
    "Scintillation [dB]": (
        "Tropospheric scintillation fade (ITU-R P.618), included in the Rain Faded column when "
        "Scintillation is enabled."
    ),
    "Total Atmospheric Attenuation [dB]": "Combined gas, cloud, rain and scintillation attenuation (ITU-R P.618).",
    "Ionospheric Loss [dB]": (
        "Ionospheric loss: the manual value, or the scintillation fade derived from S4 "
        "(ITU-R P.531, half of the peak-to-peak fluctuation)."
    ),
    "Polarisation Mismatch Loss [dB]": (
        "Loss due to the different polarisation of Tx and Rx antennas: the entered value, or the "
        "worst case computed from the two axial ratios."
    ),
    "Multipath Losses [dB]": "Multipath allowance entered in the Propagation section.",
    "Other Attenuations [dB]": "Other static attenuation (Propagation section), subtracted from Rx Power.",
    "Total Propagation Loss [dB]": (
        "Free space loss + atmospheric attenuation + ionospheric, polarisation and multipath losses "
        "+ other attenuations."
    ),
    "Rx G/T [dB/K]": "Receiving figure of merit: antenna gain over system noise temperature.",
    "Rx Antenna Pointing Loss [dB]": "Receive antenna depointing loss: 12·(depointing angle / 3 dB beamwidth)².",
    "Rx Power [dBW]": (
        "Power at the receive antenna: EIRP − total propagation loss − multipath − other "
        "attenuations − Tx and Rx pointing losses."
    ),
    "Received S/No [dBHz]": (
        "Signal-to-noise density before implementation losses: Rx Power + G/T − k, with "
        "k = −228.6 dBW/K/Hz (Boltzmann constant)."
    ),
    "Modulation Degradation [dB]": "Modulator/filter implementation loss entered in the Receiver section.",
    "Receiver Degradation [dB]": "Demodulator implementation loss from the parameters panel.",
    "C/No after Degradations [dBHz]": "Received S/No minus modulation and receiver degradations.",
    "Transfer Frame Bit Rate [dBHz]": (
        "10·log10 of the bit rate Eb/No is referred to: the transfer frame bit rate, i.e. the "
        "coded bit rate without channel coding (= information bit rate × formatting factor)."
    ),
    "Received Eb/No [dB]": "Energy per bit over noise density: C/No after degradations − bit rate [dBHz].",
    "Required Eb/No [dB]": "Eb/No threshold of the modulation/coding for the required error rate.",
    "Data Recovery Margin [dB]": "Received Eb/No − required Eb/No.",
    "Margin – All Favourable [dB]": "Nominal margin with every tolerance at its favourable limit.",
    "Margin – All Adverse [dB]": "Nominal margin with every tolerance at its adverse limit.",
    "Margin Mean [dB]": "Nominal margin plus the mean offsets of the tolerance distributions.",
    "Margin σ [dB]": "Standard deviation of the margin: square root of the sum of the tolerance variances.",
    "MEAN – 3σ [dB]": "Statistical margin: mean − 3σ, required ≥ 0 dB (≈ 99.87% probability of closing the link).",
    "MARGIN – Worst Case RSS [dB]": (
        "Nominal margin − root-sum-square of the adverse tolerances, required ≥ 0 dB."
    ),
    "Power Flux Density [dBm/m²]": "PFD = EIRP − 10·log10(4π·d²), expressed in dBm/m².",
    "Power Flux Density [dBW/m²]": "PFD = EIRP − 10·log10(4π·d²), d = slant range, no atmospheric loss credit.",
    "Occupied Bandwidth [kHz]": "Coded bit rate × (1 + roll-off) / spectral efficiency, from the parameters panel.",
    "Power Flux Density in 4 kHz [dBW/m²/4kHz]": (
        "PFD referred to the 4 kHz reference bandwidth of the ITU limits: "
        "PFD − 10·log10(occupied bandwidth / 4 kHz)."
    ),
    "PFD Limit [dBW/m²/4kHz]": "Regulatory limit entered in the Data Rate & PFD Limit section.",
    "PFD Margin [dB]": "PFD limit − PFD in 4 kHz; must be ≥ 0 dB.",
}


class _PlaceholderEntry(ttk.Entry):
    """A ``ttk.Entry`` that shows a greyed-out example until the user types.

    ``get()`` is overridden to return ``""`` while the placeholder is
    showing, so callers can keep treating an untouched field exactly like
    an empty one -- no other code needs to know the placeholder exists.
    """

    def __init__(self, master, placeholder: str, **kwargs):
        super().__init__(master, **kwargs)
        self._placeholder = placeholder
        self._showing_placeholder = False
        self.bind("<FocusIn>", self._clear_placeholder)
        self.bind("<FocusOut>", self._show_placeholder)
        self._show_placeholder()

    def _show_placeholder(self, _event=None):
        if not ttk.Entry.get(self):
            self._showing_placeholder = True
            self.insert(0, self._placeholder)
            self.configure(foreground=PALETTE["text_muted"])

    def _clear_placeholder(self, _event=None):
        if self._showing_placeholder:
            self._showing_placeholder = False
            self.delete(0, tk.END)
            self.configure(foreground=PALETTE["text"])

    def get(self):
        return "" if self._showing_placeholder else ttk.Entry.get(self)

    def set_text(self, text: str) -> None:
        """Replace the real text; an empty ``text`` shows the placeholder again."""

        self._showing_placeholder = False
        self.delete(0, tk.END)
        self.configure(foreground=PALETTE["text"])
        if text:
            self.insert(0, text)
        else:
            try:
                focused = self.focus_get()
            except KeyError:  # focus inside a Tk-internal widget (e.g. combobox popdown)
                focused = None
            if focused is not self:
                self._show_placeholder()


def _stop_for_invalid_license(status) -> None:
    """Tell the user the licence is not valid, then exit."""

    global _SPLASH_ROOT
    root = _SPLASH_ROOT or tk.Tk()
    _SPLASH_ROOT = None
    root.withdraw()
    messagebox.showerror(
        f"{licensing.PRODUCT}: licence not valid",
        f"{status.message}\n\nContact the supplier for a new licence file.",
        parent=root,
    )
    root.destroy()
    raise SystemExit(1)


def _style_skyplot_axes(ax) -> None:
    """Polar axes of a sky plot: North up, azimuth clockwise, elevation 90° at the centre, 0° at the edge."""

    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_ylim(0.0, 90.0)
    ax.set_yticks([30.0, 60.0, 90.0])
    ax.set_yticklabels(["60°", "30°", "0°"], fontsize=6)
    ax.set_rlabel_position(135)
    ax.set_xticks(np.radians(np.arange(0, 360, 45)))
    ax.set_xticklabels(["N", "NE", "E", "SE", "S", "SW", "W", "NW"], fontsize=7)
    ax.tick_params(pad=1)
    ax.grid(True, linewidth=0.5)


FORM_LABEL_WIDTH = 15  # characters: the label column of the Orbit & Passes sections


def _form_row(parent, label: str, pady=(0, 6), font=None) -> ttk.Frame:
    """A row of a form section: the label in the common label column, the widgets packed after it."""

    row = ttk.Frame(parent)
    row.pack(fill=tk.X, pady=pady)
    kwargs = {"font": font} if font is not None else {}
    ttk.Label(row, text=label, width=FORM_LABEL_WIDTH, anchor="w", **kwargs).pack(side=tk.LEFT, padx=(5, 6))
    return row


def _form_note(parent, textvariable, foreground=None, pady=(0, 6), wraplength=1050) -> ttk.Label:
    """A grey status line aligned under the fields of a form section (the label column left empty)."""

    row = ttk.Frame(parent)
    row.pack(fill=tk.X, pady=pady)
    ttk.Label(row, text="", width=FORM_LABEL_WIDTH).pack(side=tk.LEFT, padx=(5, 6))
    label = ttk.Label(row, textvariable=textvariable, foreground=foreground or PALETTE["text_muted"],
                      wraplength=wraplength, justify="left")
    label.pack(side=tk.LEFT, anchor="w")
    return label


def _compass(azimuth_deg: float) -> str:
    """8-point compass direction (N, NE, E, ...) of an azimuth from North clockwise."""
    return ("N", "NE", "E", "SE", "S", "SW", "W", "NW")[int(((azimuth_deg % 360.0) + 22.5) // 45.0) % 8]


class _ContactTable(ttk.Frame):
    """Table of the contact windows, one row per pass, with the calls of a ``tk.Listbox`` used by the app.

    Rows are indexed from 0 as in a listbox; ``get(i)`` returns the one-line summary of row i. The select
    callback runs when the user picks another row, not when the program selects one (as with a listbox).
    """

    # (column id, heading, anchor, heading tooltip); the first three are always shown.
    COLUMNS = (
        ("n", "#", "center", "Number of the contact on the day."),
        ("start", "Start", "center", "Start of the contact (UTC): the satellite rises above the minimum "
                                     "elevation and the horizon mask."),
        ("end", "End", "center", "End of the contact (UTC)."),
        ("pass", "Pass", "center", "Asc.: ascending pass (satellite moving north); Desc.: descending."),
        ("minutes", "Duration [min]", "e", "Length of the contact in minutes."),
        ("max_el", "Max El [°]", "e", "Highest elevation of the satellite during the contact."),
        ("azimuth", "Azimuth: start → max El → end", "center",
         "Azimuth of the satellite (degrees from North, clockwise, with the compass direction) at the start "
         "of the contact, at the highest elevation and at the end: where to point the antenna."),
        ("doppler", "Doppler [kHz] / rate [Hz/s]", "center", "Largest Doppler shift and Doppler rate during "
                                                             "the contact."),
        ("sim", "Simultaneous [min]", "center", "Minutes of the contact during which the satellite is also in "
                                                "contact with the station chosen in 'Simultaneous with station', "
                                                "and that common window (UTC): when a dump to that station can be "
                                                "received here too."),
    )
    FIXED = 3
    # Optional columns shown when the window opens (the check boxes above the table change them).
    SHOWN = ("pass", "minutes", "max_el", "azimuth")

    def __init__(self, master, height: int = 6, **kwargs):
        super().__init__(master, **kwargs)
        chooser = ttk.Frame(self)
        chooser.grid(row=0, column=0, columnspan=2, sticky="w", pady=(0, 4))
        ttk.Label(chooser, text="Columns:").pack(side=tk.LEFT, padx=(0, 6))
        self._show = {}
        for key, heading, _anchor, _tip in self.COLUMNS[self.FIXED:]:
            var = tk.BooleanVar(value=key in self.SHOWN)
            self._show[key] = var
            ttk.Checkbutton(chooser, text=heading.split(" [")[0].split(":")[0], variable=var,
                            command=self._update_columns).pack(side=tk.LEFT, padx=(0, 8))
        self.tree = ttk.Treeview(self, columns=[c[0] for c in self.COLUMNS], show="headings", height=height,
                                 selectmode="browse")
        for key, heading, anchor, _tip in self.COLUMNS:
            self.tree.heading(key, text=heading)
            self.tree.column(key, anchor=anchor, stretch=False)
        _TreeviewHeadingTooltip(self.tree, {c[0]: c[3] for c in self.COLUMNS})
        yscroll = ttk.Scrollbar(self, orient=tk.VERTICAL, command=self.tree.yview)
        xscroll = ttk.Scrollbar(self, orient=tk.HORIZONTAL, command=self.tree.xview)
        self.tree.configure(yscrollcommand=yscroll.set, xscrollcommand=xscroll.set)
        self.tree.grid(row=1, column=0, sticky="nsew")
        yscroll.grid(row=1, column=1, sticky="ns")
        xscroll.grid(row=2, column=0, sticky="ew")
        self.columnconfigure(0, weight=1)
        self.tree.tag_configure("bad", foreground=PALETTE["danger"])
        self.tree.tag_configure("warn", foreground=PALETTE["warning"])
        self._rows: list[tuple] = []
        self._summaries: list[str] = []
        self._warnings: dict[str, str] = {}  # row id -> warnings, shown when the pointer rests on the row
        _TreeviewRowTooltip(self.tree, self._warnings)
        self._handled: tuple = ()
        self._callback = None
        self.tree.bind("<<TreeviewSelect>>", self._on_select)
        self._update_columns()

    def show_column(self, key: str, shown: bool, heading: str | None = None) -> None:
        """Tick or untick an optional column (and change its heading)."""
        if heading is not None:
            self.tree.heading(key, text=heading)
            self.COLUMNS = tuple((k, heading if k == key else h, a, t) for k, h, a, t in self.COLUMNS)
        self._show[key].set(shown)
        self._update_columns()

    def _update_columns(self) -> None:
        """Show the columns ticked, each as wide as its heading and its widest value."""
        shown = [c[0] for c in self.COLUMNS[:self.FIXED]] + [k for k, var in self._show.items() if var.get()]
        self.tree.configure(displaycolumns=shown)
        self._autosize()

    def _autosize(self) -> None:
        style = ttk.Style(self)
        heading_font = tkfont.Font(self, font=style.lookup("Treeview.Heading", "font") or "TkHeadingFont")
        body_font = tkfont.Font(self, font=style.lookup("Treeview", "font") or "TkDefaultFont")
        for k, (key, heading, _anchor, _tip) in enumerate(self.COLUMNS):
            widest = max([heading_font.measure(heading) + 24] + [body_font.measure(str(r[k])) + 18
                                                                 for r in self._rows])
            self.tree.column(key, width=widest, minwidth=widest)

    # The calls of a tk.Listbox used by the application.
    def delete(self, _first=0, _last=None) -> None:
        self.tree.delete(*self.tree.get_children())
        self._rows.clear()
        self._summaries.clear()
        self._warnings.clear()
        self._handled = ()

    def insert(self, _index, values: tuple, summary: str, tag: str = "", warnings: str = "") -> None:
        """A row; ``tag`` "bad" (red) or "warn" (orange) colours it, ``warnings`` is its hover text."""
        iid = str(len(self._summaries))
        self.tree.insert("", tk.END, iid=iid, values=values, tags=(tag,) if tag else ())
        if warnings:
            self._warnings[iid] = warnings
        self._rows.append(values)
        self._summaries.append(summary)
        self._autosize()

    def curselection(self) -> tuple:
        return tuple(int(item) for item in self.tree.selection())

    def selection_set(self, index: int) -> None:
        self._handled = (index,)
        self.tree.selection_set(str(index))
        self.tree.see(str(index))

    def selection_clear(self, _first=0, _last=None) -> None:
        self._handled = ()
        self.tree.selection_set(())

    def get(self, index: int) -> str:
        return self._summaries[index]

    def bind(self, sequence=None, func=None, add=None):
        if sequence == "<<ListboxSelect>>":
            self._callback = func
            return None
        return super().bind(sequence, func, add)

    def _on_select(self, event) -> None:
        current = self.curselection()
        if current == self._handled:  # selected by the program, or the same row again
            return
        self._handled = current
        if self._callback is not None:
            self._callback(event)


NO_PASS_SELECTED = "none (run Start/Refresh Analysis)"
# Polarisation of an interferer against a circularly polarised downlink: (choice, loss dB; None: typed).
GROUND_PATTERN_CHOICES = (
    ("ITU-R S.465-6 (peak envelope)", "s465"),
    ("ITU-R SA.509-3 (space research, single entry)", "sa509"),
    ("ITU-R S.1428-1 (moving, non-GSO sources)", "s1428"),
    ("Circular aperture (theoretical)", "aperture"),
    ("Reflector simulation (physical optics)", "reflector"),
    ("Measured pattern (file)", "file"),
)
# Kinds of interferer: (choice, key, default ground antenna pattern).
INTERFERER_KINDS = (
    ("Terrestrial (fixed point)", "terrestrial", "s465"),
    ("GSO satellite", "gso", "s465"),
    ("LEO satellite (moving)", "leo", "s1428"),
)
INTERFERER_POLARISATIONS = (
    ("None: unknown source or same sense (0 dB)", 0.0),
    ("Linear into circular (3 dB)", 3.0),
    ("Opposite circular sense (type the XPD)", None),
    ("Other (type the loss)", None),
)


def _utc(when):
    """A timezone-aware UTC datetime (naive ones are UTC)."""
    return when if getattr(when, "tzinfo", None) else when.replace(tzinfo=timezone.utc)


def _parse_tle_text(text: str) -> tuple:
    """(name, line 1, line 2) from a pasted TLE, the name line optional (empty name then)."""
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    for k in range(len(lines) - 1):
        if lines[k].startswith("1 ") and lines[k + 1].startswith("2 "):
            name = lines[k - 1] if k > 0 else ""
            line1, line2 = lines[k], lines[k + 1]
            if len(line1) < 69 or len(line2) < 69:
                raise ValueError("The TLE lines must be 69 characters long.")
            try:
                tle_source.epoch(line1)
            except Exception:
                raise ValueError("Line 1 of the TLE is not valid.") from None
            return name.removeprefix("0 "), line1, line2
    raise ValueError("No TLE found: two lines starting with '1 ' and '2 '.")


SIM_NONE = "(none)"  # no station for 'Simultaneous with station'
# Satellite antenna pattern loaded at startup (next to the executable, in the
# working directory or next to the source), like tle.txt and parameters.json.
ANTENNA_PATTERN_FILE = "Antenna Pattern Default.txt"


class LinkBudgetApp:
    """Tkinter application for the satellite link budget tool.

    Everything that used to live in module-level globals (widgets, the
    current analysis DataFrame, contact windows, staleness flags, ...) is
    kept here as instance attributes instead, so a single object owns the
    application's state rather than a collection of free functions mutating
    shared globals.
    """

    def __init__(self):
        self.contact_windows = []
        self.df_all = pd.DataFrame()
        self.analysis_needs_refresh = True
        self.uplink_needs_refresh = False
        self.current_table_df = pd.DataFrame()
        self.current_gs_file = ""
        self.gs_menu: ttk.Combobox | None = None
        self.gs_file_var: tk.StringVar | None = None
        self.tle_file_var: tk.StringVar | None = None
        self.tle_file_path: str | None = None
        self.tle_info_label: ttk.Label | None = None
        self.pfd_note = ""
        self.pattern_info_label: ttk.Label | None = None
        # Satellite catalogue (satellites.json) and the satellite selected.
        self.catalogue: missions.Catalogue | None = None
        self.current_sat: missions.Satellite | None = None
        # False for a satellite without link budget parameters: contact analysis only.
        self.link_budget_enabled = True
        self.param_file_var: tk.StringVar | None = None
        self.uplink_bitrate_entry: ttk.Entry | None = None
        self.uplink_rolloff_entry: ttk.Entry | None = None
        self.uplink_overhead_entry: ttk.Entry | None = None
        self.uplink_spectral_eff_entry: ttk.Entry | None = None
        self.info_bitrate_ul_var: tk.StringVar | None = None
        self.channel_bw_ul_var: tk.StringVar | None = None
        self.uplink_table_frame: ttk.Frame | None = None
        self.uplink_recalc_button: ttk.Button | None = None
        self._mousewheel_stack: list = []
        # Inputs of the static (fixed-elevation) link budget tabs, per
        # parameters.json section, as last saved, calculated or loaded.
        self.static_lb_values: dict[str, dict] = {}
        # parameters.json section -> function refilling that static link budget tab.
        self._static_lb_appliers: dict[str, Callable[[dict], None]] = {}
        # parameters.json section -> function returning that tab's
        # elevation-independent losses, applied to the pass analysis.
        self._static_lb_loss_providers: dict[str, Callable[[], dict]] = {}
        # Functions refreshing the static tabs (e.g. after a new antenna pattern).
        self._static_lb_refreshers: list[Callable[[], None]] = []
        # str(tab frame) -> function returning the canvas the mouse wheel scrolls.
        self._wheel_targets: dict[str, Callable[[], tk.Canvas | None]] = {}
        self.current_param_file: str | None = None
        # Packaged executable only (see licensing.py): stop here with an
        # explanation if the licence is missing, invalid or expired.
        self.license_status = licensing.check_license()
        if not self.license_status.valid:
            _stop_for_invalid_license(self.license_status)

        self._build_ui()

    def run(self):
        """Enter the Tk event loop; blocks until the window is closed."""
        self.root.mainloop()

    # ------------------------------------------------------------------
    # File loading callbacks
    # ------------------------------------------------------------------

    def _apply_tle_file(self, file_path: str) -> None:
        """Parse ``file_path`` as a TLE and populate the TLE entries.

        Raises on any parsing problem; the caller decides how to surface
        that (a dialog for the manual "Load TLE from file" button, a
        silent skip for the best-effort startup auto-load).
        """

        with open(file_path, "r", encoding="utf-8") as f:
            lines = [line.strip() for line in f if line.strip()]
        if len(lines) < 2:
            raise ValueError("TLE file must contain at least two non-empty lines.")

        name = None
        if lines[0].startswith("1 ") and lines[1].startswith("2 "):
            tle1, tle2 = lines[0], lines[1]
        elif len(lines) >= 3 and lines[1].startswith("1 ") and lines[2].startswith("2 "):
            name, tle1, tle2 = lines[0], lines[1], lines[2]
        else:
            tle1, tle2 = lines[0], lines[1]
            if not (tle1.startswith("1 ") and tle2.startswith("2 ")):
                raise ValueError("TLE lines must start with '1 ' and '2 '.")

        self.tle_file_path = os.path.abspath(file_path)
        self._set_tle_lines(tle1, tle2, f"TLE: {self.tle_file_path}", name=name)

    def _tle_owner(self, tle1: str, name: str | None) -> tuple[str, bool]:
        """(text, warning) saying which satellite the TLE belongs to.

        A TLE whose NORAD number is not the one of the selected satellite is
        flagged (e.g. the TLE file of another satellite loaded by mistake).
        A synthetic TLE (custom orbit) is named after the satellite of the
        constellation it was generated for.
        """

        name = (name or "").strip()
        sat = self.current_sat
        if name.endswith("(synthetic)"):
            label = name[: -len("(synthetic)")].strip()
            if sat is not None and label.upper().startswith(sat.name.upper()):
                label = sat.name + label[len(sat.name):]
            try:
                count = len(self._orbit_members())
            except (ValueError, AttributeError):
                count = 1
            if count > 1:
                return (f"{label} – synthetic TLE, 1 of the {count} satellites of the constellation (the others: "
                        "Show Constellation, Statistics → Whole constellation)"), False
            return f"{label} – synthetic TLE of the custom orbit (not launched)", False
        norad = tle1[2:7].strip()
        try:
            norad_id = int(norad)
        except ValueError:
            norad_id = None
        if sat is not None and sat.norad_id is not None and norad_id is not None:
            if norad_id == sat.norad_id:
                return f"{sat.name} (NORAD {norad_id})", False
            return (f"NORAD {norad_id}{' – ' + name if name else ''}: not {sat.name} (NORAD {sat.norad_id}), "
                    "the satellite selected above", True)
        if name:
            return f"{name}" + (f" (NORAD {norad_id})" if norad_id else ""), False
        return (f"NORAD {norad_id}" if norad_id else "a satellite with no NORAD number"), False

    def _set_tle_lines(self, tle1: str, tle2: str, origin: str, show_age: bool = True,
                       name: str | None = None) -> None:
        """Fill the TLE entries and show which satellite the TLE is of, where it comes from and its age."""

        if getattr(self, "tle_owner_var", None) is not None:
            owner, mismatch = self._tle_owner(tle1, name)
            self.tle_owner_var.set(owner)
            self.tle_owner_label.configure(foreground=PALETTE["danger"] if mismatch else PALETTE["accent_dark"])

        self.tle1_entry.delete(0, tk.END)
        self.tle1_entry.insert(0, tle1)
        self.tle2_entry.delete(0, tk.END)
        self.tle2_entry.insert(0, tle2)
        if self.tle_file_var is not None:
            text, old = origin, False
            try:
                if not show_age:
                    raise ValueError("synthetic TLE: no age")
                age = tle_source.age_days(tle1)
                text += f"  ·  epoch {tle_source.epoch(tle1):%Y-%m-%d %H:%M} UTC ({age:.1f} days old)"
                old = age > tle_source.MAX_AGE_DAYS
                if old:
                    text += " – old TLE, download a new one: the pass times may be off"
            except ValueError:
                pass
            self.tle_file_var.set(text)
            if self.tle_info_label is not None:
                self.tle_info_label.configure(
                    foreground=PALETTE["warning"] if old else PALETTE["text_muted"]
                )
        self.set_analysis_stale()

    def download_tle(self, auto: bool = False):
        """Download the TLE of the NORAD ID from the internet and save it in tle.txt.

        The download runs in a thread so that the window does not freeze
        while waiting for the server (up to a few tens of seconds). With
        ``auto`` (download on satellite selection) an error is shown in the
        TLE status line instead of a dialog.
        """

        text = self.norad_var.get().strip()
        try:
            norad_id = int(text)
            if norad_id <= 0:
                raise ValueError
        except ValueError:
            if not auto:
                messagebox.showerror(
                    "TLE Download", "Enter the NORAD catalogue number of the satellite (e.g. 60543)."
                )
            return
        target_path = self.tle_file_path or os.path.join(os.getcwd(), "tle.txt")

        self.tle_download_button.state(["disabled"])
        self.tle_file_var.set(f"Downloading the TLE of NORAD {norad_id}...")
        result: dict = {}

        def _work():
            try:
                result["tle"] = tle_source.fetch_tle(norad_id)
            except Exception as exc:
                result["error"] = exc

        def _done():
            self.tle_download_button.state(["!disabled"])
            if self.norad_var.get().strip() != text:
                # Another satellite was selected meanwhile: just keep the file.
                if "tle" in result:
                    self._save_tle(result["tle"], target_path)
                return
            if "error" in result:
                if os.path.isfile(target_path):
                    self._apply_tle_file(target_path)
                else:
                    self._clear_tle("TLE: none loaded")
                if auto:
                    reasons = "; ".join(
                        line.lstrip("- ") for line in str(result["error"]).splitlines()[1:]
                    ) or str(result["error"])
                    self.tle_file_var.set(self.tle_file_var.get() + f"  ·  download failed: {reasons}")
                    return
                messagebox.showerror(
                    "TLE Download",
                    f"{result['error']}\n\nThe TLE already loaded is kept. Without internet access, "
                    "copy the TLE from a web page (e.g. db.satnogs.org or n2yo.com) into tle.txt "
                    "and load it with \"Load TLE from file\".",
                )
                return
            tle = result["tle"]
            origin = f"TLE of {tle.name or norad_id}: downloaded from {tle.source}"
            error = self._save_tle(tle, target_path)
            if error:
                origin += f" (not saved: {error})"
            else:
                self.tle_file_path = os.path.abspath(target_path)
                origin += f", saved in {self.tle_file_path}"
            self._set_tle_lines(tle.line1, tle.line2, origin, name=tle.name)

        _run_in_background(self.root, _work, _done, poll_ms=150)

    @staticmethod
    def _save_tle(tle, path: str) -> str | None:
        """Write ``tle`` to ``path`` (creating its folder); return the error text, if any."""

        try:
            os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
            with open(path, "w", encoding="utf-8") as f:
                f.write(tle.text())
        except OSError as exc:
            return str(exc)
        return None

    def _clear_tle(self, status: str) -> None:
        """Empty the TLE entries (no TLE for the selected satellite yet)."""

        self.tle1_entry.delete(0, tk.END)
        self.tle2_entry.delete(0, tk.END)
        self.tle_file_var.set(status)
        if getattr(self, "tle_owner_var", None) is not None:
            self.tle_owner_var.set("no TLE")
            self.tle_owner_label.configure(foreground=PALETTE["text_muted"])
        if self.tle_info_label is not None:
            self.tle_info_label.configure(foreground=PALETTE["text_muted"])
        self.set_analysis_stale()

    # ------------------------------------------------------------------
    # Satellite selection (satellites.json and the missions folders)
    # ------------------------------------------------------------------

    def _load_catalogue(self, path: str) -> None:
        """Read the satellite catalogue and select its default satellite."""

        self.catalogue = missions.load_catalogue(path)
        labels = [sat.label for sat in self.catalogue.satellites]
        self.satellite_combo.configure(values=labels)
        self.satellite_frame_rows["select"].grid()
        default = self.catalogue.default or self.catalogue.satellites[0].name
        self.select_satellite(default)

    def _on_satellite_chosen(self, _event=None) -> None:
        index = self.satellite_combo.current()
        if self.catalogue is not None and index >= 0:
            self.select_satellite(self.catalogue.satellites[index].name)

    def select_satellite(self, name: str) -> None:
        """Make ``name`` the current satellite: its parameters, orbit and TLE.

        With ``missions/<name>/parameters.json`` the link budget parameters
        are loaded; without it only the contact analysis is available. A
        launched satellite uses its TLE (the copy kept in the mission
        folder, downloaded again when older than a day); a custom-orbit one
        a synthetic TLE built from the orbit section.
        """

        sat = self.catalogue.find(name) if self.catalogue else None
        if sat is None:
            return
        if self.current_sat is not sat:
            self._clear_statistics(f"Satellite changed to {sat.name}: press Compute Statistics.")
        self.current_sat = sat
        self.satellite_combo.set(sat.label)
        self.norad_var.set("" if sat.norad_id is None else str(sat.norad_id))
        self.df_all = pd.DataFrame()
        self.contact_windows.clear()

        params_path = self.catalogue.parameters_path(sat)
        orbit = {}
        if params_path:
            try:
                self._apply_parameters_file(params_path)
                with open(params_path, "r", encoding="utf-8") as f:
                    orbit = json.load(f).get("orbit") or {}
                self._set_link_budget_enabled(True)
                self.mission_status_var.set(f"Link budget parameters: {params_path}")
            except Exception as exc:
                self._set_link_budget_enabled(False)
                self.mission_status_var.set(f"Parameters not valid ({exc}): contact analysis only.")
        else:
            # Nothing of the previous mission stays in the fields.
            self._apply_parameters({})
            self.current_param_file = self.catalogue.mission_file(sat, missions.PARAMETERS_FILE)
            if hasattr(self, "stats_source_var"):
                self.stats_source_var.set(self._statistics_source_text())
            if self.param_file_var is not None:
                self.param_file_var.set("Parameters: none")
            self._set_link_budget_enabled(False)
            self.mission_status_var.set(
                f"No link budget parameters for {sat.name}: contact analysis only. To add the link budget, "
                f"put a parameters.json in {self.catalogue.mission_dir(sat)} (e.g. a copy of the AWS one)."
            )
        if not params_path or self.project_var.get().strip() == "":
            self.project_var.set(sat.name)
        # Sat-norad from the catalogue wins over the one in the parameters.
        self.norad_var.set("" if sat.norad_id is None else str(sat.norad_id))

        self._load_mission_pattern(sat)

        self.tle_file_path = self.catalogue.mission_file(sat, missions.TLE_FILE)
        if sat.custom_orbit:
            self.orbit_alt_var.set(_format_optional(orbit.get("altitude_km"), "628"))
            self.orbit_ecc_var.set(_format_optional(orbit.get("eccentricity"), "0"))
            self.orbit_argp_var.set(_format_optional(orbit.get("arg_perigee_deg"), "0"))
            self.orbit_inc_var.set(_format_optional(orbit.get("inclination_deg"), ""))
            self.orbit_epoch_var.set(str(orbit.get("epoch") or ""))
            self.orbit_spp_var.set(_format_optional(orbit.get("satellites_per_plane"), "1"))
            self.orbit_phasing_var.set(_format_optional(orbit.get("phasing_deg"), "0"))
            planes = orbit.get("ltan") or ["22:20"]
            planes = [str(p) for p in (planes if isinstance(planes, list) else [planes])]
            self.orbit_planes_var.set(", ".join(planes))
            self.orbit_extra_var.set(", ".join(str(e) for e in (orbit.get("extra_satellites") or [])))
            self.orbit_ltan_var.set(planes[0])
            self.orbit_satnum_var.set("1")
            self._refresh_orbit_choices()
            self.satellite_frame_rows["orbit"].grid()
            self.tle_download_button.state(["disabled"])
            self.generate_custom_tle(show_errors=False)
        else:
            self.satellite_frame_rows["orbit"].grid_remove()
            self.tle_download_button.state(["!disabled"])
            age = None
            if os.path.isfile(self.tle_file_path):
                try:
                    self._apply_tle_file(self.tle_file_path)
                    age = tle_source.age_days(self.tle1_entry.get().strip())
                except Exception as exc:
                    self._clear_tle(f"TLE file not valid: {exc}")
            else:
                self._clear_tle(f"No TLE of {sat.name} saved yet")
            if age is None or age > 1.0:
                self.download_tle(auto=True)
        self.set_analysis_stale()

    def _load_mission_pattern(self, sat) -> None:
        """Load the antenna pattern from the mission folder.

        There is no fallback to a pattern of another mission: a mission
        without a readable pattern gets an isotropic 0 dBi antenna, reported
        in orange next to the pattern buttons.
        """

        folder = self.catalogue.mission_dir(sat)
        mission_pattern = self.catalogue.pattern_path(sat)
        if mission_pattern:
            try:
                load_antenna_pattern(mission_pattern)
                self._show_pattern_source(f"Pattern: {mission_pattern}")
                return
            except Exception as exc:
                problem = f"{os.path.basename(mission_pattern)} not loaded ({exc})"
        else:
            problem = f"no antenna pattern in {folder} (put an antenna_pattern.txt there)"
        calculations.set_isotropic_antenna_pattern()
        warning = self.link_budget_enabled
        self._show_pattern_source(f"Pattern: isotropic 0 dBi  ·  {problem}", warning)

    def _show_pattern_source(self, text: str, warning: bool = False) -> None:
        self.pattern_file_var.set(text)
        if self.pattern_info_label is not None:
            self.pattern_info_label.configure(foreground=PALETTE["warning"] if warning else PALETTE["text_muted"])

    def _gt_model(self) -> dict | None:
        """The G/T-versus-elevation inputs, or None for a constant G/T GS.

        Raises ValueError when they are not valid numbers.
        """

        tsys_text = self.tsys_ref_entry.get().strip()
        if not tsys_text:
            return None
        tsys = float(tsys_text)
        ref_el = float(self.gt_ref_el_entry.get().strip() or MIN_ELEVATION_DEG)
        radome = float(self.radome_loss_entry.get().strip() or 0.0)
        if tsys <= 0 or not 0 < ref_el <= 90:
            raise ValueError("System Noise Temperature must be > 0 K and the reference elevation 0–90°.")
        return {"ref_elevation_deg": ref_el, "tsys_ref_k": tsys, "radome_loss_db": radome}

    def _gt_scaling_db(self, d_gs: float) -> float:
        """G/T change from the reference antenna (G/T Reference Diameter) to a ``d_gs`` antenna."""

        text = self.gt_ref_diameter_entry.get().strip()
        return calculations.gt_diameter_scaling_db(d_gs, float(text)) if text else 0.0

    def _set_link_budget_enabled(self, enabled: bool) -> None:
        """Enable the link budget tabs, or leave only the contact analysis."""

        self.link_budget_enabled = enabled
        if not enabled:
            self.main_tabs.select(0)
        for tab_id in self.main_tabs.tabs()[1:]:
            if self.main_tabs.tab(tab_id, "text") == "Statistics":
                continue  # contacts and gaps need no link budget
            self.main_tabs.tab(tab_id, state="normal" if enabled else "disabled")
        if enabled:
            self.contact_mode_var.set("")
        else:
            self.contact_mode_var.set(
                "Contact analysis only: the passes are listed with their duration and maximum elevation."
            )

    def _orbit_planes(self) -> list[str]:
        """The LTAN of each plane, as typed (validated)."""

        planes = [p.strip() for p in self.orbit_planes_var.get().replace(";", ",").split(",") if p.strip()]
        if not planes:
            raise ValueError("enter the LTAN of at least one plane")
        for plane in planes:
            tle_source.ltan_hours(plane)
        return planes

    def _orbit_constellation(self) -> tuple[int, float]:
        """(satellites per plane, phasing in degrees)."""

        per_plane = int(float(self.orbit_spp_var.get().strip() or 1))
        if per_plane < 1:
            raise ValueError("Sats/plane must be at least 1")
        return per_plane, float(self.orbit_phasing_var.get().strip() or 0.0)

    def _orbit_extras(self) -> list[str]:
        """The extra satellites typed (LTAN@deg), validated."""

        extras = [e.strip() for e in self.orbit_extra_var.get().replace(";", ",").split(",") if e.strip()]
        for extra in extras:
            link_core.parse_extra_satellite(extra)
        return extras

    def _orbit_members(self) -> list[tuple[str, int, float]]:
        """(plane, number, argument of latitude) of every satellite of the constellation typed."""

        per_plane, phasing = self._orbit_constellation()
        return link_core.constellation_members({
            "ltan": self._orbit_planes(), "satellites_per_plane": per_plane, "phasing_deg": phasing,
            "extra_satellites": self._orbit_extras(),
        })

    def _refresh_orbit_choices(self) -> None:
        """Update the plane and satellite menus after the planes, Sats/plane or extra satellites changed."""

        try:
            members = self._orbit_members()
        except ValueError:
            return
        planes = list(dict.fromkeys(plane for plane, _n, _a in members))
        self.orbit_ltan_combo.configure(values=planes)
        if self.orbit_ltan_var.get() not in planes:
            self.orbit_ltan_var.set(planes[0])
        numbers = [str(n) for plane, n, _a in members if plane == self.orbit_ltan_var.get()]
        self.orbit_satnum_combo.configure(values=numbers)
        if self.orbit_satnum_var.get() not in numbers:
            self.orbit_satnum_var.set("1")
        if self.current_sat is not None and self.current_sat.custom_orbit:
            self.generate_custom_tle(show_errors=False)

    def _custom_orbit(self) -> dict:
        """The custom orbit inputs; raise ValueError when one is not valid."""

        altitude = float(self.orbit_alt_var.get())
        ltan = tle_source.ltan_hours(self.orbit_ltan_var.get())
        inclination_text = self.orbit_inc_var.get().strip()
        inclination = float(inclination_text) if inclination_text else None
        eccentricity = float(self.orbit_ecc_var.get().strip() or 0.0)
        arg_perigee = float(self.orbit_argp_var.get().strip() or 0.0)
        members = self._orbit_members()
        plane = self.orbit_ltan_var.get()
        number = int(self.orbit_satnum_var.get() or 1)
        chosen = [m for m in members if m[0] == plane and m[1] == number] or [members[0]]
        plane, number, arg_latitude = chosen[0]
        ltan = tle_source.ltan_hours(plane)
        return {
            "altitude_km": altitude,
            "ltan_h": ltan,
            "arg_latitude_deg": arg_latitude,
            "satellite_label": f"{plane} #{number}",
            "inclination_deg": inclination,
            "eccentricity": eccentricity,
            "arg_perigee_deg": arg_perigee,
        }

    def _on_analysed_satellite_changed(self) -> None:
        """Plane or satellite number changed: new TLE; the single-satellite statistics are out of date."""

        self._refresh_orbit_choices()  # the sat # choices depend on the plane
        self.generate_custom_tle(show_errors=False)
        inputs = getattr(self, "stats_inputs", None)
        if inputs is not None and not inputs.get("constellation"):
            self._clear_statistics("Satellite analysed changed: press Compute Statistics.")

    def _orbit_epoch(self) -> datetime:
        """Epoch of the synthetic TLEs of the custom orbit: the Epoch field, else the Statistics start date
        (else the analysed date, else today). ValueError when the Epoch field is not a date."""
        default = None
        for text in (getattr(self, "stats_start_var", None) and self.stats_start_var.get(), self.date_entry.get()):
            try:
                default = datetime.strptime((text or "").strip(), "%Y-%m-%d").date()
                break
            except ValueError:
                continue
        if default is None:
            default = datetime.now(timezone.utc).date()
        return link_core.orbit_epoch({"epoch": self.orbit_epoch_var.get()}, default)

    def _orbit_epoch_text(self, tle1: str = "") -> str:
        """The orbit epoch for the reports: the custom orbit's (its synthetic TLEs start there), else the TLE's."""
        try:
            if self.current_sat is not None and self.current_sat.custom_orbit:
                given = "Epoch field" if self.orbit_epoch_var.get().strip() else "the Statistics start date"
                return (f"{self._orbit_epoch():%Y-%m-%d} 00:00 UTC (custom orbit, from {given}; an arbitrary start: "
                        "dates and pass times follow from it)")
            line1 = tle1 or self.tle1_entry.get().strip()
            return f"{tle_source.epoch(line1):%Y-%m-%d %H:%M} UTC (TLE)" if line1 else ""
        except (ValueError, IndexError):
            return ""

    def generate_custom_tle(self, show_errors: bool = True) -> bool:
        """Build the synthetic TLE of the custom orbit, at the orbit epoch (the same for every day analysed)."""

        try:
            orbit = self._custom_orbit()
            when = self._orbit_epoch()
            name = self.current_sat.name if self.current_sat else "CUSTOM ORBIT"
            # The same catalogue number as in the constellation (Show Constellation, Statistics).
            members = [f"{plane} #{number}" for plane, number, _arg in self._orbit_members()]
            norad_id = 99900 + members.index(orbit["satellite_label"]) if orbit["satellite_label"] in members \
                else 99999
            tle = tle_source.synthetic_tle(
                orbit["altitude_km"],
                orbit["ltan_h"],
                when,
                orbit["inclination_deg"],
                name=name.upper(),
                eccentricity=orbit["eccentricity"],
                arg_perigee_deg=orbit["arg_perigee_deg"],
                arg_latitude_deg=orbit["arg_latitude_deg"],
                norad_id=norad_id,
            )
        except ValueError as exc:
            if show_errors:
                messagebox.showerror("Custom Orbit", f"Invalid orbit: {exc}")
            self._clear_tle(f"Custom orbit not valid: {exc}")
            return False
        inclination = float(tle.line2[8:16])
        kind = "sun-synchronous" if orbit["inclination_deg"] is None else "inclination given"
        # Kept in the mission folder, like the TLE downloaded for a launched satellite.
        tle.name = f"{tle.name} {orbit['satellite_label']} (synthetic)"
        saved = ""
        if self.tle_file_path:
            error = self._save_tle(tle, self.tle_file_path)
            saved = f" (not saved: {error})" if error else f", saved in {self.tle_file_path}"
        self._set_tle_lines(
            tle.line1,
            tle.line2,
            f"Synthetic TLE{saved}: mean altitude {orbit['altitude_km']:g} km, e = {orbit['eccentricity']:g}, "
            f"i = {inclination:.3f}° ({kind}), satellite {orbit['satellite_label']} (LTAN, # in plane), "
            f"epoch {when:%Y-%m-%d}, nodal period {1440.0 / float(tle.line2[52:63]):.3f} min",
            show_age=False,
            name=tle.name,
        )
        return True

    def _custom_orbit_for_file(self) -> dict | None:
        """The custom orbit as saved in parameters.json, or None for a launched satellite."""

        if not (self.current_sat and self.current_sat.custom_orbit):
            return None
        try:
            orbit = self._custom_orbit()
        except ValueError:
            return None
        planes = self._orbit_planes()
        per_plane, phasing = self._orbit_constellation()
        return {
            "altitude_km": orbit["altitude_km"],
            "eccentricity": orbit["eccentricity"],
            "arg_perigee_deg": orbit["arg_perigee_deg"],
            "inclination_deg": orbit["inclination_deg"],
            "ltan": planes,
            "satellites_per_plane": per_plane,
            "phasing_deg": phasing,
            "extra_satellites": self._orbit_extras(),
            "epoch": self.orbit_epoch_var.get().strip() or None,
        }

    def load_tle_from_file(self):
        """Let the user pick a TLE file and populate the GUI fields."""

        file_path = filedialog.askopenfilename(
            title="Select TLE file",
            filetypes=[("Text Files", "*.txt"), ("All Files", "*.*")],
        )
        if not file_path:
            return

        try:
            self._apply_tle_file(file_path)
        except Exception as exc:
            messagebox.showerror("TLE Error", f"Failed to load TLE: {exc}")

    def _apply_parameters_file(self, file_path: str) -> None:
        """Parse ``file_path`` as a parameters JSON and fill matching entries.

        The JSON structure should provide keys such as ``eirp_sat_dbw`` or
        ``frequency_ghz``. See the README for the full schema and example.
        Missing keys leave their fields empty (or at their defaults), so
        nothing is carried over from the mission loaded before. The optional
        ``fixed_elevation_downlink`` / ``fixed_elevation_uplink`` sections
        hold the inputs of the static (fixed-elevation) link budget tabs,
        which are refilled from them (reset to the defaults when missing).
        Raises on any parsing problem, mirroring :meth:`_apply_tle_file`.
        """

        with open(file_path, "r", encoding="utf-8") as f:
            payload = json.load(f)
        if not isinstance(payload, dict):
            raise ValueError("the parameters file does not hold a JSON object")
        self._apply_parameters(payload)
        self.current_param_file = os.path.abspath(file_path)
        if hasattr(self, "stats_source_var"):
            self.stats_source_var.set(self._statistics_source_text())
        if self.param_file_var is not None:
            self.param_file_var.set(f"Parameters: {os.path.abspath(file_path)}")

    def _apply_parameters(self, payload: dict) -> None:
        """Fill every parameter field from ``payload``; a field it does not give is cleared."""

        field_map = self._parameter_entries()

        for key, entry in field_map.items():
            if entry is None:
                continue
            entry.delete(0, tk.END)
            # Missing or null leaves the field empty (e.g. C/Io: no interferer).
            if payload.get(key) is not None:
                entry.insert(0, str(payload[key]))

        self.project_var.set(str(payload.get("project_name") or ""))
        # The statistics fields belong to the mission: cleared when its file does not give them.
        latency = payload.get("latency_requirement")
        if hasattr(self, "stats_latency_var"):
            latency = latency if isinstance(latency, dict) else {}
            self.stats_latency_var.set("" if latency.get("minutes") is None else f"{latency['minutes']:g}")
            self.stats_latency_pct_var.set("" if latency.get("percent") is None else f"{latency['percent']:g}")
        setup = payload.get("antenna_setup_min")
        if hasattr(self, "stats_setup_var"):
            self.stats_setup_var.set("" if setup is None else f"{setup:g}")
            min_pass = payload.get("min_pass_min")
            self.stats_min_pass_var.set("" if min_pass is None else f"{min_pass:g}")
            self.stats_pass_end_var.set(bool(payload.get("latency_at_pass_end", False)))
            memory = payload.get("memory_gb")
            self.stats_memory_var.set("" if memory is None else f"{memory:g}")
            product = payload.get("product_length_min")
            self.stats_product_var.set("" if product is None else f"{product:g}")
            reference = payload.get("product_latency_reference")
            self.stats_product_ref_var.set(self._PRODUCT_REFERENCES.get(reference, self._PRODUCT_REFERENCES["data"]))
        self._apply_interferer_parameters(payload.get("interferer"))
        if hasattr(self, "stats_days_var"):
            days = payload.get("statistics_days")
            self.stats_days_var.set(str(int(days)) if isinstance(days, (int, float)) and days >= 1 else "7")
            min_el = payload.get("statistics_min_elevation_deg")
            self.stats_min_el_var.set(f"{min_el:g}" if isinstance(min_el, (int, float)) else "")
        network = payload.get("statistics_stations")
        if hasattr(self, "stats_station_list"):
            # The mission's station network (e.g. Svalbard + Punta Arenas for the global data); none when not given.
            network = network if isinstance(network, list) else []
            self.stats_station_list.selection_clear(0, tk.END)
            for k, name in enumerate(self.stats_station_list.get(0, tk.END)):
                if name in network:
                    self.stats_station_list.selection_set(k)
        flows = payload.get("downlink_data_kbps")
        if hasattr(self, "stats_instrument_var"):
            flows = flows if isinstance(flows, dict) else {}
            for key, var in (
                ("instruments", self.stats_instrument_var),
                ("hktm", self.stats_hktm_var),
                ("other", self.stats_other_var),
                ("realtime", self.stats_realtime_var),
            ):
                var.set("" if flows.get(key) is None else f"{flows[key]:g}")
        self.norad_var.set("" if payload.get("norad_id") is None else str(payload["norad_id"]))

        for section in calculations.FIXED_LINK_BUDGET_SECTIONS.values():
            # A missing section resets the static link budget to its defaults.
            values = payload.get(section) if isinstance(payload.get(section), dict) else {}
            self.static_lb_values[section] = values
            if section in self._static_lb_appliers:
                self._static_lb_appliers[section](values)

        self.update_link_budget_derived()
        self.set_analysis_stale()

    def _parameter_entries(self) -> dict:
        """``parameters.json`` key -> parameters panel entry."""

        return {
            "eirp_sat_dbw": self.eirp_sat_entry,
            "eirp_gs_dbw": self.eirp_gs_entry,
            "frequency_ghz": self.freq_entry,
            "uplink_frequency_ghz": self.uplink_freq_entry,
            "c_io_dbhz": self.CIo_entry,
            "gt_gs_dbk": self.gt_gs_entry,
            "gt_sat_dbk": self.gt_sat_entry,
            "antenna_diameter_m": self.d_gs_entry,
            "min_elevation_deg": self.min_el_entry,
            "gt_ref_diameter_m": self.gt_ref_diameter_entry,
            "gt_ref_elevation_deg": self.gt_ref_el_entry,
            "tsys_ref_k": self.tsys_ref_entry,
            "radome_loss_db": self.radome_loss_entry,
            "solar_flux_sfu": self.solar_flux_entry,
            "link_availability_pct": self.LA_entry,
            "other_attenuations_db": self.other_att_entry,
            "uplink_other_attenuations_db": self.other_att_ul_entry,
            "bitrate_mbps": self.bitrate_entry,
            "rolloff": self.rolloff_entry,
            "demod_loss_db": self.demod_loss_entry,
            "demod_loss_sat_db": self.demod_loss_ul_entry,
            "overhead": self.overhead_entry,
            "spectral_efficiency_bpshz": self.spectral_eff_entry,
            "uplink_bitrate_mbps": self.uplink_bitrate_entry,
            "uplink_rolloff": self.uplink_rolloff_entry,
            "uplink_overhead": self.uplink_overhead_entry,
            "uplink_spectral_efficiency_bpshz": self.uplink_spectral_eff_entry,
        }

    def _linked_var(self, entry: ttk.Entry) -> tk.StringVar:
        """A StringVar shared by a parameters panel entry and its copies.

        Created on first use and attached to ``entry`` as its textvariable,
        so another widget using the same variable edits the panel value
        directly, and the other way round.
        """

        var = getattr(entry, "_linked_var", None)
        if var is None:
            var = tk.StringVar(value=entry.get())
            entry.configure(textvariable=var)
            entry._linked_var = var
        return var

    def load_parameters_from_file(self):
        """Let the user pick a parameters JSON file and load it."""

        file_path = filedialog.askopenfilename(
            title="Select Parameters File",
            filetypes=[("JSON Files", "*.json"), ("All Files", "*.*")],
        )
        if not file_path:
            return

        try:
            self._apply_parameters_file(file_path)
        except Exception as exc:
            messagebox.showerror("Parameters", f"Unable to load parameters: {exc}")

    def load_ground_stations_from_file(self):
        """Let the user pick a ground station catalogue and refresh the UI."""

        file_path = filedialog.askopenfilename(
            title="Select Ground Stations File",
            filetypes=[("CSV Files", "*.csv"), ("Text Files", "*.txt"), ("All Files", "*.*")],
        )
        if not file_path:
            return

        try:
            stations = reload_ground_stations(file_path)
        except Exception as exc:
            messagebox.showerror("Ground Stations", f"Unable to load ground stations: {exc}")
            return

        self._after_ground_stations_loaded(stations, file_path)

    def _after_ground_stations_loaded(self, stations: dict, file_path: str) -> None:
        """Refresh the station menus and lists after (re)loading the catalogue."""

        self.current_gs_file = os.path.abspath(file_path)
        self._refresh_statistics_stations()
        if self.gs_file_var is not None:
            self.gs_file_var.set(f"Ground stations: {self.current_gs_file}")
        if self.gs_menu is not None:
            self.gs_menu["values"] = list(stations.keys())
        if stations:
            selected = self.gs_var.get()
            if selected not in stations:
                self.gs_var.set(next(iter(stations)))
        self.set_analysis_stale()

    # ------------------------------------------------------------------
    # Editors: ground stations and mission parameters
    # ------------------------------------------------------------------

    def _write_parameters(self, path: str, payload: dict) -> None:
        """Write a parameters.json in the standard form: every known key, null when unused."""

        custom = bool(self.current_sat.custom_orbit) if self.current_sat is not None else "orbit" in payload
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        with open(path, "w", encoding="utf-8") as f:
            json.dump(mission_schema.standardize(payload, custom), f, indent=2, ensure_ascii=False)
            f.write("\n")

    def edit_ground_stations(self) -> None:
        """Table of the ground station catalogue: add, edit, delete, save as CSV."""

        columns = calculations.STATION_COLUMNS
        headings = {
            "name": "Name", "latitude_deg": "Latitude [deg]", "longitude_deg": "Longitude [deg]",
            "altitude_m": "Altitude [m]", "antenna_diameter_m": "Diameter [m]", "gt_dbk": "G/T [dB/K]",
            "gt_elevation_deg": "G/T El. [deg]", "tsys_k": "Tsys [K]", "antennas": "Antennas",
            "gain_dbi": "Gmax [dBi]",
        }
        rows = calculations.ground_station_rows()
        win = tk.Toplevel(self.root)
        win.title("Ground Stations")
        win.geometry("1320x460")
        ttk.Label(
            win,
            text="Optional columns may be left empty: Diameter scales the mission G/T; G/T, G/T El. and Tsys "
                 "are the station's own measured values (they replace the mission G/T); Antennas counts the "
                 "backups too; Gmax is the antenna peak gain of the ITU-R S.465 pattern (3D Beam View; else "
                 "from G/T + 10 log Tsys). Double-click a row to edit it. Saved as CSV (opens in Excel).",
            wraplength=1280, justify="left", foreground=PALETTE["text_muted"],
        ).pack(anchor="w", padx=10, pady=(8, 4))
        table = ttk.Treeview(win, columns=columns, show="headings", height=12)
        for col in columns:
            table.heading(col, text=headings[col])
            table.column(col, width=150 if col == "name" else 118, anchor="w" if col == "name" else "center")
        table.pack(fill=tk.BOTH, expand=True, padx=10)
        status = tk.StringVar(value=f"File: {calculations.GROUND_STATIONS_FILE}")

        def _fmt(value):
            return "" if value is None else (f"{value:g}" if isinstance(value, float) else str(value))

        def _fill():
            table.delete(*table.get_children())
            for k, row in enumerate(rows):
                table.insert("", tk.END, iid=str(k), values=[_fmt(row.get(c)) for c in columns])

        def _form(row=None):
            dialog = tk.Toplevel(win)
            dialog.title("Ground Station")
            dialog.transient(win)
            entries = {}
            for k, col in enumerate(columns):
                ttk.Label(dialog, text=headings[col] + ("" if k < 4 else "  (optional)")).grid(
                    row=k, column=0, sticky="w", padx=8, pady=3)
                entry = ttk.Entry(dialog, width=24)
                entry.insert(0, _fmt((row or {}).get(col)))
                entry.grid(row=k, column=1, padx=8, pady=3)
                entries[col] = entry
            result = {}

            def _ok():
                values = {}
                try:
                    for k, col in enumerate(columns):
                        text = entries[col].get().strip()
                        if col == "name":
                            if not text:
                                raise ValueError("The name is required.")
                            values[col] = text
                        elif not text:
                            if k < 4:
                                raise ValueError(f"{headings[col]} is required.")
                            values[col] = None
                        elif col == "antennas":
                            values[col] = int(float(text))
                        else:
                            values[col] = float(text.replace(",", "."))
                except ValueError as exc:
                    messagebox.showerror("Ground Station", str(exc), parent=dialog)
                    return
                result.update(values)
                dialog.destroy()

            buttons = ttk.Frame(dialog)
            buttons.grid(row=len(columns), column=0, columnspan=2, pady=8)
            ttk.Button(buttons, text="OK", command=_ok).pack(side=tk.LEFT, padx=4)
            ttk.Button(buttons, text="Cancel", command=dialog.destroy).pack(side=tk.LEFT, padx=4)
            dialog.grab_set()
            win.wait_window(dialog)
            return result or None

        def _selected():
            sel = table.selection()
            return int(sel[0]) if sel else None

        def _add():
            row = _form()
            if row:
                rows.append(row)
                _fill()
                status.set("Station added: press Save to keep it.")

        def _edit(_event=None):
            k = _selected()
            if k is None:
                return
            row = _form(rows[k])
            if row:
                rows[k] = row
                _fill()
                status.set("Station changed: press Save to keep it.")

        def _delete():
            k = _selected()
            if k is not None and messagebox.askyesno("Ground Stations", f"Delete {rows[k]['name']}?", parent=win):
                rows.pop(k)
                _fill()
                status.set("Station deleted: press Save to keep it.")

        def _save():
            path = calculations.GROUND_STATIONS_FILE
            if not path.lower().endswith(".csv"):
                path = os.path.splitext(path)[0] + ".csv"
            try:
                calculations.write_ground_stations(path, rows)
                stations = reload_ground_stations(path)
            except Exception as exc:
                messagebox.showerror("Ground Stations", f"Could not save: {exc}", parent=win)
                return
            self._after_ground_stations_loaded(stations, path)
            status.set(f"Saved to {path}")

        table.bind("<Double-1>", _edit)
        bar = ttk.Frame(win)
        bar.pack(fill=tk.X, padx=10, pady=8)
        for text, command in (("Add...", _add), ("Edit...", _edit), ("Delete", _delete), ("Save", _save),
                              ("Close", win.destroy)):
            ttk.Button(bar, text=text, command=command).pack(side=tk.LEFT, padx=(0, 6))
        ttk.Label(bar, textvariable=status, foreground=PALETTE["text_muted"]).pack(side=tk.LEFT, padx=(12, 0))
        _fill()

    def edit_mission_parameters(self) -> None:
        """Table of the selected mission's parameters.json, grouped, with units and descriptions."""

        path = self.current_param_file
        if self.current_sat is not None and self.catalogue is not None:
            path = self.catalogue.mission_file(self.current_sat, missions.PARAMETERS_FILE)
        if not path:
            messagebox.showinfo("Mission Parameters", "Select a mission first.")
            return
        payload = {}
        if os.path.exists(path):
            try:
                with open(path, encoding="utf-8") as f:
                    payload = json.load(f)
            except Exception as exc:
                messagebox.showerror("Mission Parameters", f"Could not read {path}: {exc}")
                return
        win = tk.Toplevel(self.root)
        name = self.current_sat.name if self.current_sat else os.path.basename(os.path.dirname(path))
        win.title(f"Mission Parameters – {name}")
        win.geometry("1100x640")
        ttk.Label(
            win,
            text=f"{path}\nDouble-click a value to change it (empty removes it); Save writes the file and "
                 "loads the values in the window. The static link budget sections are listed by key.",
            justify="left", foreground=PALETTE["text_muted"], wraplength=1060,
        ).pack(anchor="w", padx=10, pady=(8, 4))
        body = ttk.Frame(win)
        body.pack(fill=tk.BOTH, expand=True, padx=10)
        table = ttk.Treeview(body, columns=("value", "unit", "description"), show="tree headings")
        table.heading("#0", text="Parameter")
        table.heading("value", text="Value")
        table.heading("unit", text="Unit")
        table.heading("description", text="Description")
        table.column("#0", width=260)
        table.column("value", width=170)
        table.column("unit", width=70, anchor="center")
        table.column("description", width=560)
        scroll = ttk.Scrollbar(body, orient="vertical", command=table.yview)
        table.configure(yscrollcommand=scroll.set)
        table.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        scroll.pack(side=tk.RIGHT, fill=tk.Y)
        status = tk.StringVar(value="")
        rows: dict[str, dict] = {}

        def _fill():
            table.delete(*table.get_children())
            rows.clear()
            groups = {}
            for k, row in enumerate(mission_schema.rows(payload)):
                if row["group"] not in groups:
                    groups[row["group"]] = table.insert("", tk.END, text=row["group"], open=True)
                iid = f"r{k}"
                rows[iid] = row
                table.insert(groups[row["group"]], tk.END, iid=iid, text=row["label"],
                             values=(mission_schema.format_value(row["value"]), row["unit"], row["description"]))

        def _edit(_event=None):
            sel = table.selection()
            if not sel or sel[0] not in rows:
                return
            row = rows[sel[0]]
            dialog = tk.Toplevel(win)
            dialog.title(row["label"])
            dialog.transient(win)
            hint = {"list": "values separated by commas", "bool": "yes or no"}.get(row["kind"], "")
            ttk.Label(dialog, text=f"{row['group']} · {row['label']}" + (f" [{row['unit']}]" if row["unit"] else "")
                      ).pack(anchor="w", padx=10, pady=(10, 2))
            if row["description"] or hint:
                ttk.Label(dialog, text="  ".join(t for t in (row["description"], f"({hint})" if hint else "") if t),
                          foreground=PALETTE["text_muted"], wraplength=420).pack(anchor="w", padx=10)
            entry = ttk.Entry(dialog, width=48)
            entry.insert(0, mission_schema.format_value(row["value"]))
            entry.pack(padx=10, pady=8)
            entry.focus_set()

            def _ok(_e=None):
                try:
                    value = mission_schema.parse_value(entry.get(), row["kind"])
                except ValueError as exc:
                    messagebox.showerror("Mission Parameters", str(exc), parent=dialog)
                    return
                mission_schema.set_path(payload, row["path"], value)
                dialog.destroy()
                _fill()
                status.set("Changed: press Save to write the file.")

            entry.bind("<Return>", _ok)
            bar = ttk.Frame(dialog)
            bar.pack(pady=(0, 10))
            ttk.Button(bar, text="OK", command=_ok).pack(side=tk.LEFT, padx=4)
            ttk.Button(bar, text="Cancel", command=dialog.destroy).pack(side=tk.LEFT, padx=4)
            dialog.grab_set()

        def _save():
            try:
                self._write_parameters(path, payload)
            except Exception as exc:
                messagebox.showerror("Mission Parameters", f"Could not save: {exc}", parent=win)
                return
            if self.current_sat is not None:
                self.select_satellite(self.current_sat.name)
            else:
                self._apply_parameters_file(path)
            status.set(f"Saved and loaded: {path}")

        table.bind("<Double-1>", _edit)
        bar = ttk.Frame(win)
        bar.pack(fill=tk.X, padx=10, pady=8)
        for text, command in (("Edit...", _edit), ("Save", _save), ("Close", win.destroy)):
            ttk.Button(bar, text=text, command=command).pack(side=tk.LEFT, padx=(0, 6))
        ttk.Label(bar, textvariable=status, foreground=PALETTE["text_muted"]).pack(side=tk.LEFT, padx=(12, 0))
        _fill()

    def _load_startup_defaults(self):
        """Auto-load a default TLE and parameters file at startup.

        Mirrors how the ground station catalogue is already picked up
        automatically from ``ground_stations.csv``: on launch, look for a
        ``tle.txt`` and a ``parameters.json`` next to the executable / in
        the working directory / next to the source, and pre-fill the TLE
        and parameter fields if found. Either file is entirely optional --
        a missing or invalid one is silently skipped so it never blocks
        startup, and the user can still override everything from the
        "Load TLE from file" / "Import Link Budget Parameters" buttons.
        """

        self._update_mask_label()
        # The ground station catalogue is read when calculations is imported.
        if self.gs_file_var is not None:
            gs_path = calculations.GROUND_STATIONS_FILE
            self.gs_file_var.set(
                f"Ground stations: {os.path.abspath(gs_path)}"
                if gs_path and os.path.isfile(gs_path)
                else "Ground stations: built-in list (ground_stations.csv not found)"
            )

        catalogue_path = calculations.resolve_optional_data_file(
            missions.CATALOGUE_FILE, env_var="SATELLITES_FILE"
        )
        tle_path = calculations.resolve_optional_data_file("tle.txt", env_var="TLE_FILE")
        # (The satellite antenna pattern file is picked up the same way.)
        if tle_path and not catalogue_path:
            try:
                self._apply_tle_file(tle_path)
            except Exception as exc:
                print(f"Warning: could not auto-load default TLE '{tle_path}': {exc}", file=sys.stderr)

        # Without satellites.json: a single pattern file, as before.
        pattern_path = calculations.resolve_optional_data_file(
            ANTENNA_PATTERN_FILE, env_var="ANTENNA_PATTERN_FILE"
        )
        if pattern_path and not catalogue_path:
            try:
                load_antenna_pattern(pattern_path)
                self._show_pattern_source(f"Pattern: {os.path.abspath(pattern_path)}")
            except Exception as exc:
                print(
                    f"Warning: could not auto-load the antenna pattern '{pattern_path}': {exc}",
                    file=sys.stderr,
                )

        if catalogue_path:
            try:
                self._load_catalogue(catalogue_path)
                return
            except Exception as exc:
                print(f"Warning: could not load the satellite list '{catalogue_path}': {exc}", file=sys.stderr)

        # Without satellites.json: a single tle.txt and parameters.json, as before.
        params_path = calculations.resolve_optional_data_file(
            "parameters.json", env_var="PARAMETERS_FILE"
        )
        if params_path:
            try:
                self._apply_parameters_file(params_path)
            except Exception as exc:
                print(
                    f"Warning: could not auto-load default parameters '{params_path}': {exc}",
                    file=sys.stderr,
                )

    def _bind_scroll_wheel(
        self,
        canvas: tk.Canvas,
        owner: tk.Widget | None = None,
        target: Callable[[], tk.Canvas | None] | None = None,
    ) -> None:
        """Route mouse-wheel scrolling to ``canvas``.

        Mouse-wheel events are delivered to a single widget determined by
        the platform (not simply "whatever the pointer is over"), so a
        scrollable canvas has to grab them globally via ``bind_all``. That
        would let a second scrollable area (e.g. a popup opened on top of
        the main window) permanently steal wheel-scrolling from the first
        one -- an ``<Enter>``/``<Leave>`` toggle doesn't fix this either,
        since those fire on every child-widget boundary, not just the
        canvas's own edge. Instead this keeps a small stack: binding pushes
        this canvas on top, and if ``owner`` is given (a popup
        ``Toplevel``), its ``<Destroy>`` pops this canvas back off so
        wheel-scrolling reverts to whichever one -- the main window or an
        outer popup -- was active underneath it.

        ``target``, if given, returns the canvas to scroll at the time of
        the event (e.g. the one on the page currently shown), instead of
        ``canvas``.
        """

        wheel_event = "<Mousewheel>" if sys.platform == "darwin" else "<MouseWheel>"

        def _scroll(event):
            scrolled = target() if target is not None else canvas
            if scrolled is None:
                return
            if sys.platform == "darwin":
                scrolled.yview_scroll(-1 * event.delta, "units")
            else:
                scrolled.yview_scroll(int(-1 * (event.delta / 120)), "units")

        self._mousewheel_stack.append(_scroll)
        canvas.bind_all(wheel_event, _scroll)

        if owner is not None:
            def _on_destroy(event):
                if event.widget is not owner:
                    return
                if _scroll in self._mousewheel_stack:
                    self._mousewheel_stack.remove(_scroll)
                if self._mousewheel_stack:
                    canvas.bind_all(wheel_event, self._mousewheel_stack[-1])
                else:
                    canvas.unbind_all(wheel_event)

            owner.bind("<Destroy>", _on_destroy)

    def _make_scrollable_window_body(self, win: tk.Toplevel) -> ttk.Frame:
        """Wrap ``win``'s content area in a vertically scrollable canvas.

        Returns the frame that should be used as the parent for the
        window's widgets -- everything packed/gridded into it becomes
        scrollable, with a vertical scrollbar plus mouse-wheel support
        (see :meth:`_bind_scroll_wheel`).
        """

        canvas_frame, body, canvas = self._make_scrollable_frame(win)
        canvas_frame.pack(fill=tk.BOTH, expand=True)
        self._bind_scroll_wheel(canvas, owner=win)
        return body

    def _make_scrollable_frame(self, parent: tk.Widget) -> tuple[ttk.Frame, ttk.Frame, tk.Canvas]:
        """A vertically scrollable area inside ``parent``.

        Returns ``(container, body, canvas)``: the caller places
        ``container`` and puts its widgets in ``body``; mouse-wheel
        scrolling is left to the caller (see :meth:`_bind_scroll_wheel`).
        The scrollbar is shown only when the content is taller than the
        area.
        """

        container = ttk.Frame(parent)
        container.grid_rowconfigure(0, weight=1)
        container.grid_columnconfigure(0, weight=1)

        canvas = tk.Canvas(container, bg=PALETTE["bg"], highlightthickness=0)
        canvas.grid(row=0, column=0, sticky="nsew")
        vscroll = ttk.Scrollbar(container, orient="vertical", command=canvas.yview)
        vscroll.grid(row=0, column=1, sticky="ns")

        def _set_scrollbar(first, last):
            vscroll.set(first, last)
            if float(first) <= 0.0 and float(last) >= 1.0:
                vscroll.grid_remove()
            else:
                vscroll.grid()

        canvas.configure(yscrollcommand=_set_scrollbar)

        body = ttk.Frame(canvas)
        window_id = canvas.create_window((0, 0), window=body, anchor="nw")

        def _on_canvas_configure(event):
            canvas.itemconfig(window_id, width=event.width)
            canvas.configure(scrollregion=canvas.bbox("all"))

        canvas.bind("<Configure>", _on_canvas_configure)
        body.bind("<Configure>", lambda e: canvas.configure(scrollregion=canvas.bbox("all")))

        return container, body, canvas

    # ------------------------------------------------------------------
    # Staleness tracking
    # ------------------------------------------------------------------

    def clear_uplink_table(self):
        """Remove any existing uplink-only table widgets."""

        if self.uplink_table_frame is None:
            return
        for widget in self.uplink_table_frame.winfo_children():
            widget.destroy()

    def set_analysis_stale(self):
        """Mark the analysis as stale so the user must recompute."""
        if not self.analysis_needs_refresh:
            self.analysis_needs_refresh = True
            self.start_refresh_button.config(style="Accent.TButton")
            self.recalc_button.config(state="disabled")
            self.clear_plot_and_table()
            self.clear_uplink_table()
            self.contact_listbox.delete(0, tk.END)
            self.selected_pass_var.set(NO_PASS_SELECTED)
            self._draw_skyplot()
            if hasattr(self, "contact_title_var"):
                self.contact_title_var.set("Contact Windows (UTC Time) – press Start/Refresh Analysis")

    def set_uplink_budget_stale(self):
        """Mark the uplink-only link budget as stale."""

        if not self.uplink_needs_refresh:
            self.uplink_needs_refresh = True
            self.clear_uplink_table()
            if self.uplink_recalc_button is not None:
                self.uplink_recalc_button.config(style="Accent.TButton")

    def set_uplink_budget_fresh(self):
        """Reset the uplink-only link budget stale flag."""

        if self.uplink_needs_refresh:
            self.uplink_needs_refresh = False
            if self.uplink_recalc_button is not None:
                self.uplink_recalc_button.config(style="TButton")

    def _pass_loss_settings(self) -> dict:
        """Values the pass analysis takes from the static link budget tabs,
        as keyword arguments of :func:`calculate_link_budget_parameters`.

        The satellite antenna pattern is always applied: on the downlink the
        EIRP is the Tx chain of the Static LB · Downlink tab plus the pattern
        gain towards the station (or EIRP SAT at the pattern peak when that
        tab uses an EIRP value); on the uplink G/T SAT is taken at the
        pattern peak. The ground station antenna tracks the satellite, so
        it has no pointing loss. Also writes what is applied into the
        Downlink and Uplink tabs.
        """

        used: dict = {"downlink": None, "uplink": None}
        directions = (
            ("Downlink", "downlink", self.include_static_dl_var, self.dl_losses_var, ""),
            ("Uplink", "uplink", self.include_static_ul_var, self.ul_losses_var, "ul_"),
        )
        for title, key, include_var, text_var, prefix in directions:
            if title == "Downlink":
                antenna = (
                    "EIRP: EIRP SAT at the peak of the satellite antenna pattern, minus the pattern "
                    "roll-off towards the station."
                )
            else:
                antenna = (
                    "G/T SAT at the peak of the satellite antenna pattern, minus the pattern roll-off "
                    "towards the station."
                )
            if not include_var.get():
                text_var.set(
                    f"{antenna}\nStatic link budget losses not included: only the losses of this tab "
                    "(atmospheric, other attenuations, demodulator loss); Eb/No referred to the "
                    "information bit rate."
                )
                continue
            provider = self._static_lb_loss_providers.get(calculations.FIXED_LINK_BUDGET_SECTIONS[key])
            try:
                values = provider() if provider else None
            except ValueError as exc:
                text_var.set(f"{antenna}\nNot applied: an input of the Static LB · {title} tab is not valid ({exc})")
                continue
            if values is None:
                continue
            if title == "Downlink" and values["tx_chain_dbw"] is not None:
                antenna = (
                    f"EIRP: Tx chain of the Static LB · Downlink tab ({values['tx_chain_dbw']:.2f} dBW: "
                    "power − circuit − VSWR losses) + satellite antenna gain from the pattern at each "
                    "time step."
                )
            parts = [
                ("ionospheric", values["ionospheric_loss_db"]),
                ("polarisation", values["polarisation_loss_db"]),
                ("multipath", values["multipath_loss_db"]),
            ]
            total = sum(value for _name, value in parts)
            used[key] = values
            text_var.set(
                f"{antenna}\n"
                + "Link losses: "
                + " + ".join(f"{name} {value:.2f}" for name, value in parts)
                + f" = {total:.2f} dB (GS antenna tracking: no pointing loss).   "
                + f"Modulation degradation: {values['modulation_degradation_db']:.2f} dB.   "
                + "Eb/No referred to the transfer frame bit rate (formatting factor "
                + f"{values['formatting_overhead']:.6g})."
            )
        return link_core.pass_loss_kwargs(used["downlink"], used["uplink"])

    def _statistics_min_elevation(self) -> tuple[float, str]:
        """(minimum elevation of the statistics, where it comes from): the Statistics field, else Orbit & Passes."""
        text = self.stats_min_el_var.get().strip().replace(",", ".") if hasattr(self, "stats_min_el_var") else ""
        if not text:
            return self._min_elevation(), "Orbit & Passes"
        try:
            value = float(text)
        except ValueError:
            raise ValueError("Statistics: Min Elevation must be a number of degrees.") from None
        if not -5.0 <= value < 90.0:
            raise ValueError("Statistics: Min Elevation must be between -5° and 90°.")
        return value, "Statistics"

    def _min_elevation(self) -> float:
        """Minimum elevation of a contact (Observation Settings), in degrees."""

        text = self.min_el_entry.get().strip()
        value = float(text) if text else MIN_ELEVATION_DEG
        if not -5.0 <= value < 90.0:
            raise ValueError("Min Elevation must be between -5° and 90°.")
        return value

    def _station_mask(self, gs_name: str):
        """(file, mask) of the horizon mask of ``gs_name``; (None, None) without one."""

        path = calculations.horizon_mask_file(gs_name)
        if not path:
            return None, None
        return path, calculations.load_horizon_mask(path)

    def _update_mask_label(self) -> None:
        name = self.gs_var.get()
        try:
            path, mask = self._station_mask(name)
        except Exception as exc:
            self.mask_var.set(f"Horizon mask of {name} not read: {exc}")
            return
        self.mask_var.set(
            f"Horizon mask: {path}" if path else
            f"Horizon mask: none for {name} (put horizon_masks\\{name}.txt next to the program to add one)"
        )

    def show_horizon_mask(self) -> None:
        """Plot the horizon mask of the selected station with the minimum elevation."""

        name = self.gs_var.get()
        try:
            path, mask = self._station_mask(name)
            min_el = self._min_elevation()
        except Exception as exc:
            messagebox.showerror("Horizon Mask", str(exc))
            return
        popup = tk.Toplevel(self.root)
        popup.title(f"Horizon Mask – {name}")
        popup.geometry("640x440")
        fig, ax = plt.subplots(figsize=(6, 4))
        azimuth = np.arange(0.0, 360.5, 0.5)
        required = np.maximum(min_el, calculations.mask_elevation_deg(azimuth, mask))
        ax.fill_between(azimuth, 0, required, color=MATLAB_COLORS["blue"], alpha=0.25, label="No contact")
        ax.plot(azimuth, required, color=MATLAB_COLORS["blue"])
        if mask is not None:
            ax.plot(*mask, "o", color=MATLAB_COLORS["orange"], markersize=3, label="Mask points")
        ax.set_xlim(0, 360)
        ax.set_ylim(0, max(10.0, float(required.max()) + 2))
        ax.set_xticks(range(0, 361, 45))
        ax.set_xlabel("Azimuth [deg from North]", fontsize=8)
        ax.set_ylabel("Elevation [deg]", fontsize=8)
        ax.set_title(f"{name}: {os.path.basename(path) if path else 'no mask file'}, min elevation {min_el:g}°", fontsize=8)
        ax.tick_params(axis="both", labelsize=8)
        ax.grid(True)
        ax.legend(fontsize=8)
        canvas = FigureCanvasTkAgg(fig, master=popup)
        canvas.draw()
        canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        plt.close(fig)  # embedded in Tk: no pyplot figure left behind

    def show_constellation(self) -> None:
        """Table and ground tracks of every satellite of the custom-orbit constellation."""

        if self.current_sat is None or not self.current_sat.custom_orbit:
            messagebox.showinfo("Constellation", "Select a mission with a custom orbit (e.g. EPS-Sterna) first.")
            return
        try:
            orbit = self._custom_orbit_for_file()
            orbit_epoch = self._orbit_epoch()
            try:
                day = datetime.strptime(self.date_entry.get().strip(), "%Y-%m-%d")
            except ValueError:
                day = datetime.now(timezone.utc)
            epoch = link_core.utc_midnight(day.date())  # the day shown
            satellites = link_core.constellation_tles(orbit, orbit_epoch, self.current_sat.name)
        except ValueError as exc:
            messagebox.showerror("Constellation", f"Invalid orbit: {exc}")
            return

        popup = tk.Toplevel(self.root)
        popup.title(f"Constellation – {self.current_sat.name}")
        popup.geometry("1100x720")
        ttk.Label(
            popup,
            text=(
                f"{len(satellites)} satellites: {len(orbit['ltan'])} plane(s) × {orbit['satellites_per_plane']} "
                f"satellite(s), phasing {orbit['phasing_deg']:g}°"
                + (f", extra {', '.join(orbit['extra_satellites'])}" if orbit.get("extra_satellites") else "")
                + f"; altitude {orbit['altitude_km']:g} km, orbit epoch {orbit_epoch:%Y-%m-%d} 00:00 UTC (table: "
                f"RAAN and argument of latitude at the epoch), shown on {epoch:%Y-%m-%d}. "
                "Change the planes, Sats/plane, Phasing and Extra sats in the Constellation row and save with "
                "Mission Parameters (or Save in Static Link Budget); Statistics → Whole constellation uses all "
                "these satellites."
            ),
            wraplength=1060, justify="left",
        ).pack(anchor="w", padx=10, pady=(8, 4))
        ttk.Button(
            popup, text="3D View", command=lambda: self._show_constellation_3d(satellites, epoch, orbit)
        ).pack(anchor="w", padx=10, pady=(0, 6))
        columns = ("Satellite", "LTAN", "RAAN (°)", "Arg. of latitude (°)", "Inclination (°)")
        table = ttk.Treeview(popup, columns=columns, show="headings", height=min(len(satellites), 8))
        for col in columns:
            table.heading(col, text=col)
            table.column(col, width=180 if col == "Satellite" else 120, anchor="center")
        table.pack(fill=tk.X, padx=10)

        ts = link_core.load.timescale()
        times = ts.utc(epoch.year, epoch.month, epoch.day, 0, np.arange(0, 100, 0.5))
        fig, (ax_map, ax_phase) = plt.subplots(1, 2, figsize=(11, 4.6), gridspec_kw={"width_ratios": [2.2, 1]})
        _draw_world_map(ax_map)
        colors = list(MATLAB_COLORS.values())
        plane_order = list(dict.fromkeys(name.rsplit(" ", 2)[-2] for name, _lines in satellites))
        for k, (name, lines) in enumerate(satellites):
            raan = float(lines[1][17:25])
            arg_lat = (float(lines[1][34:42]) + float(lines[1][43:51])) % 360.0
            plane = name.rsplit(" ", 2)[-2]
            table.insert("", tk.END, values=(name, plane, f"{raan:.2f}", f"{arg_lat:.1f}", lines[1][8:16].strip()))
            color = colors[plane_order.index(plane) % len(colors)]
            sat = link_core.EarthSatellite(lines[0], lines[1], name, ts)
            point = link_core.wgs84.subpoint_of(sat.at(times))
            lon, lat = point.longitude.degrees, point.latitude.degrees
            jumps = np.flatnonzero(np.abs(np.diff(lon)) > 180) + 1
            for seg_lon, seg_lat in zip(np.split(lon, jumps), np.split(lat, jumps)):
                ax_map.plot(seg_lon, seg_lat, color=color, linewidth=0.9)
            ax_map.plot(lon[0], lat[0], "o", color=color, markersize=5)
            ax_map.annotate(name.split(" ", 1)[-1], (lon[0], lat[0]), fontsize=6, xytext=(3, 3),
                            textcoords="offset points")
            ax_phase.plot(arg_lat, raan, "o", color=color, markersize=7)
            ax_phase.annotate(f"#{name.rsplit('#', 1)[-1]}", (arg_lat, raan), fontsize=7, xytext=(4, 4),
                              textcoords="offset points")
        for gs, (lat_gs, lon_gs, _alt) in calculations.GROUND_STATIONS.items():
            ax_map.plot(lon_gs, lat_gs, "^", color="black", markersize=5)
            ax_map.annotate(gs, (lon_gs, lat_gs), fontsize=6, xytext=(3, -8), textcoords="offset points")
        ax_map.set_xlim(-180, 180)
        ax_map.set_ylim(-90, 90)
        ax_map.set_xticks(range(-180, 181, 60))
        ax_map.set_yticks(range(-90, 91, 30))
        ax_map.set_xlabel("Longitude [deg]", fontsize=8)
        ax_map.set_ylabel("Latitude [deg]", fontsize=8)
        ax_map.set_title("Ground tracks, first 100 min of the day (dot: position at 00:00 UTC)", fontsize=8)
        ax_phase.set_xlim(-15, 375)
        ax_phase.set_xticks(range(0, 361, 90))
        ax_phase.set_xlabel("Argument of latitude at epoch [deg]", fontsize=8)
        ax_phase.set_ylabel("RAAN [deg]", fontsize=8)
        ax_phase.set_title("Satellites in their planes", fontsize=8)
        for ax in (ax_map, ax_phase):
            ax.tick_params(axis="both", labelsize=8)
            ax.grid(True)
        fig.tight_layout()
        canvas = FigureCanvasTkAgg(fig, master=popup)
        canvas.draw()
        canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True, padx=10, pady=(6, 10))
        plt.close(fig)

    def _show_constellation_3d(self, satellites, epoch, orbit) -> None:
        """The orbits around the Earth, the satellites and the stations, with a time slider."""

        from matplotlib.figure import Figure
        from matplotlib.widgets import Slider

        ts = link_core.load.timescale()
        minutes = np.arange(0, 101, 1.0)
        times = ts.utc(epoch.year, epoch.month, epoch.day, 0, minutes)
        radius = calculations.EARTH_RADIUS_KM
        colors = list(MATLAB_COLORS.values())
        plane_order = list(dict.fromkeys(name.rsplit(" ", 2)[-2] for name, _lines in satellites))
        tracks = []
        for name, lines in satellites:
            sat = link_core.EarthSatellite(lines[0], lines[1], name, ts)
            plane = name.rsplit(" ", 2)[-2]
            color = colors[plane_order.index(plane) % len(colors)]
            tracks.append((name, color, sat.at(times).position.km))
        stations = [
            (gs, link_core.wgs84.latlon(lat, lon, elevation_m=alt).at(times).position.km)
            for gs, (lat, lon, alt) in calculations.GROUND_STATIONS.items()
        ]

        popup = tk.Toplevel(self.root)
        popup.title(f"Constellation 3D – {self.current_sat.name}")
        popup.geometry("900x820")
        ttk.Label(
            popup,
            text="Inertial frame (the Earth turns under the orbits). Drag to rotate; move the slider to follow "
                 "the satellites over the first 100 min of the analysed day (UTC).",
            wraplength=860, justify="left",
        ).pack(anchor="w", padx=10, pady=(8, 0))
        # A plain Figure on its Tk canvas first: the slider and the 3D rotation
        # connect to the canvas the figure has when they are created.
        fig = Figure(figsize=(9, 8))
        canvas = FigureCanvasTkAgg(fig, master=popup)
        canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        ax = fig.add_axes([0.0, 0.08, 1.0, 0.85], projection="3d")
        # Drawing order by hand: what is behind the Earth first (hidden by it, visible beyond the limb), then the
        # Earth, then what is in front. Matplotlib's own depth sorting puts the whole Earth over the orbits.
        ax.computed_zorder = False
        BEHIND, EARTH, FRONT = 1, 2, 3

        # The Earth: land and sea on a sphere turned into the inertial frame with the same Earth rotation
        # (ITRS to GCRS) skyfield gives the stations and the satellites.
        from skyfield.framelib import itrs

        grid = _land_grid(2.0)
        to_inertial = np.moveaxis(itrs.rotation_at(times), -1, 0).transpose(0, 2, 1)  # (time, 3, 3), GCRS = R ITRS
        earth = {"surface": None}
        if grid is not None:
            lon_edges, lat_edges, land = grid
            lon_e, lat_e = np.meshgrid(np.radians(lon_edges), np.radians(lat_edges))
            earth_colors = np.empty(land.shape + (4,))
            earth_colors[...] = mcolors.to_rgba("#A9CBE6")  # sea
            earth_colors[land] = mcolors.to_rgba("#D6C795")  # land
            light = np.array([0.3, -0.5, 0.8]) / np.linalg.norm([0.3, -0.5, 0.8])  # soft light from above

        def _draw_earth(k: int) -> None:
            if earth["surface"] is not None:
                earth["surface"].remove()
            if grid is None:
                u_grid, v_grid = np.mgrid[0:2 * np.pi:36j, 0:np.pi:18j]
                earth["surface"] = ax.plot_wireframe(
                    radius * np.cos(u_grid) * np.sin(v_grid), radius * np.sin(u_grid) * np.sin(v_grid),
                    radius * np.cos(v_grid), color="#9AA5B1", linewidth=0.3, zorder=EARTH)
                return
            fixed = np.stack([np.cos(lat_e) * np.cos(lon_e), np.cos(lat_e) * np.sin(lon_e), np.sin(lat_e)])
            unit = np.einsum("ij,jab->iab", to_inertial[k], fixed)
            centres = (unit[:, :-1, :-1] + unit[:, 1:, 1:]) / 2
            normal = centres / np.linalg.norm(centres, axis=0)
            brightness = 0.75 + 0.25 * np.clip(np.einsum("i,iab->ab", light, normal), 0.0, 1.0)
            shaded = earth_colors.copy()
            shaded[..., :3] *= brightness[..., None]
            earth["surface"] = ax.plot_surface(
                *(radius * unit), facecolors=shaded, rstride=1, cstride=1, linewidth=0,
                antialiased=False, shade=False, zorder=EARTH)

        _draw_earth(0)
        # Each orbit as two lines, the part behind the Earth (seen from the viewpoint) and the part in front.
        orbit_lines = []
        markers, labels = [], []
        for name, color, pos in tracks:
            back = ax.plot(pos[0], pos[1], pos[2], color=color, linewidth=1.0, alpha=0.55, zorder=BEHIND)[0]
            front = ax.plot(pos[0], pos[1], pos[2], color=color, linewidth=1.4, zorder=FRONT)[0]
            orbit_lines.append((back, front, pos))
            markers.append(ax.plot([pos[0, 0]], [pos[1, 0]], [pos[2, 0]], "o", color=color, markersize=7,
                                   markeredgecolor="white", markeredgewidth=0.8, zorder=FRONT)[0])
            labels.append(ax.text(pos[0, 0], pos[1, 0], pos[2, 0], "  " + name.split(" ", 1)[-1], fontsize=7,
                                  zorder=FRONT))
        station_marks = []
        for gs, pos in stations:
            station_marks.append((
                ax.plot([pos[0, 0]], [pos[1, 0]], [pos[2, 0]], "^", color="black", markersize=5, zorder=FRONT)[0],
                ax.text(pos[0, 0], pos[1, 0], pos[2, 0], " " + gs, fontsize=6, zorder=FRONT),
                pos,
            ))
        limit = radius + float(orbit["altitude_km"]) + 500
        for setter in (ax.set_xlim, ax.set_ylim, ax.set_zlim):
            setter(-limit, limit)
        ax.set_box_aspect((1, 1, 1), zoom=1.3)
        ax.set_axis_off()
        title = ax.set_title(f"{epoch:%Y-%m-%d} 00:00 UTC", fontsize=9)
        slider_ax = fig.add_axes([0.15, 0.03, 0.7, 0.03])
        slider = Slider(slider_ax, "min", 0, minutes[-1], valinit=0, valstep=1)
        state = {"k": 0, "view": None}

        def _toward_viewer() -> np.ndarray:
            elev, azim = np.radians(ax.elev), np.radians(ax.azim)
            return np.array([np.cos(elev) * np.cos(azim), np.cos(elev) * np.sin(azim), np.sin(elev)])

        def _place(artist, label, point, eye) -> None:
            """Draw a satellite or station under the Earth when it is behind it, over it when in front."""
            front = float(point @ eye) >= 0.0
            for item in (artist, label):
                item.set_zorder(FRONT if front else BEHIND)
            artist.set_alpha(1.0 if front else 0.55)
            label.set_alpha(1.0 if front else 0.4)

        def _layer() -> None:
            """Split the orbits into the part behind and the part in front of the Earth, for the current view."""
            eye = _toward_viewer()
            state["view"] = (ax.elev, ax.azim)
            k = state["k"]
            for back, front, pos in orbit_lines:
                ahead = pos.T @ eye >= 0.0
                # One point of overlap at each switch so the two lines join.
                edge = ahead | np.r_[ahead[1:], False] | np.r_[False, ahead[:-1]]
                front_pos = np.where(edge, pos, np.nan)
                back_pos = np.where(~ahead | ~np.r_[ahead[1:], True] | ~np.r_[True, ahead[:-1]], pos, np.nan)
                front.set_data_3d(*front_pos)
                back.set_data_3d(*back_pos)
            for marker, label, (_name, _color, pos) in zip(markers, labels, tracks):
                _place(marker, label, pos[:, k], eye)
            for marker, label, pos in station_marks:
                _place(marker, label, pos[:, k], eye)

        def _on_draw(_event) -> None:
            # Rotating the view with the mouse: layer again once the view has changed.
            if state["view"] != (ax.elev, ax.azim):
                _layer()
                fig.canvas.draw_idle()

        def _update(value):
            k = int(value)
            state["k"] = k
            for marker, label, (_name, _color, pos) in zip(markers, labels, tracks):
                marker.set_data_3d([pos[0, k]], [pos[1, k]], [pos[2, k]])
                label.set_position_3d((pos[0, k], pos[1, k], pos[2, k]))
            for marker, label, pos in station_marks:
                marker.set_data_3d([pos[0, k]], [pos[1, k]], [pos[2, k]])
                label.set_position_3d((pos[0, k], pos[1, k], pos[2, k]))
            title.set_text(f"{epoch + timedelta(minutes=k):%Y-%m-%d %H:%M} UTC")
            _draw_earth(k)
            _layer()
            fig.canvas.draw_idle()

        slider.on_changed(_update)
        fig.canvas.mpl_connect("draw_event", _on_draw)
        _layer()
        canvas.draw()
        popup._keep = (fig, slider)  # the slider must stay referenced to keep working

    def _on_pass_losses_changed(self) -> None:
        """A loss checkbox changed: show what is applied and flag the budgets."""

        self._pass_loss_settings()
        self.set_uplink_budget_stale()

    # ------------------------------------------------------------------
    # Statistics over several days
    # ------------------------------------------------------------------

    def _build_statistics_tab(self, parent) -> None:
        """Contacts, usable minutes, data volume, memory and gaps over several days and stations."""

        bold_font = tkfont.nametofont("TkDefaultFont").copy()
        bold_font.configure(weight="bold")
        ttk.Label(
            parent,
            text=(
                "Adds up the pass analysis over several days and ground stations, for the satellite, minimum "
                "elevation and horizon masks of the Orbit & Passes tab and the link budget of the Downlink tab. "
                "A minute is usable when the margin, Eb/No minus the Required Eb/No, is at least the Required "
                "Margin; with several stations the best one is used. Without on-board data the volume is the "
                "downlink capacity (information bit rate over the usable minutes); with the rates of the data "
                "sent on this downlink (instruments, HKTM, other) the on-board memory is simulated: downloaded "
                "volume, memory occupation and data latency. The uplink (telecommands) is not included."
            ),
            foreground=PALETTE["text_muted"],
            wraplength=1100,
            justify="left",
        ).pack(anchor="w", pady=(0, 10))

        inputs = ttk.LabelFrame(parent, text="Period, Stations and Data", padding=10)
        inputs.pack(fill=tk.X)
        self.stats_start_var = tk.StringVar(value=datetime.now(timezone.utc).strftime("%Y-%m-%d"))
        self.stats_days_var = tk.StringVar(value="7")
        self.stats_min_el_var = tk.StringVar(value="")
        self.stats_ebno_var = tk.StringVar(value="")
        self.stats_margin_var = tk.StringVar(value="")
        self.stats_instrument_var = tk.StringVar(value="")
        self.stats_hktm_var = tk.StringVar(value="")
        self.stats_other_var = tk.StringVar(value="")
        self.stats_realtime_var = tk.StringVar(value="")
        self.stats_latency_var = tk.StringVar(value="")
        self.stats_latency_pct_var = tk.StringVar(value="")
        self.stats_setup_var = tk.StringVar(value="")
        self.stats_min_pass_var = tk.StringVar(value="")
        self.stats_memory_var = tk.StringVar(value="")
        self.stats_product_var = tk.StringVar(value="")
        self.stats_product_ref_var = tk.StringVar(value=self._PRODUCT_REFERENCES["data"])
        fields = (
            ("Start Date (YYYY-MM-DD)", self.stats_start_var, "First day of the period (UTC)."),
            ("Days", self.stats_days_var, "Number of days, 1 to 366. About a second per day and station."),
            ("Min Elevation [°]", self.stats_min_el_var,
             "Minimum elevation of a contact for the statistics, for every station (their horizon masks apply "
             "too). Empty: the Min Elevation of Orbit & Passes."),
            ("Required Eb/No [dB]", self.stats_ebno_var,
             "Empty: the Required Eb/No of the Static LB · Downlink tab."),
            ("Required Margin [dB]", self.stats_margin_var,
             "Minimum margin of a usable minute. Empty: the Required Nominal Margin of the Static LB · "
             "Downlink tab."),
            ("Instrument Data [kbps]", self.stats_instrument_var,
             "Optional: orbit-average rate of the data produced by the instruments (all instruments, after "
             "on-board compression), stored on board and sent on this downlink."),
            ("HKTM Rate [kbps]", self.stats_hktm_var,
             "Optional: housekeeping telemetry stored on board and sent on this downlink."),
            ("Real-time TM [kbps]", self.stats_realtime_var,
             "Optional: telemetry sent live during the passes, not stored: it takes this part of the "
             "downlink bit rate, leaving less for the stored data."),
            ("Other Data [kbps]", self.stats_other_var,
             "Optional: anything else sent on this downlink band (e.g. ancillary data). The uplink "
             "(telecommands) is not part of the volume."),
            ("Latency Requirement [min]", self.stats_latency_var,
             "Optional, with the on-board data rates: maximum time from generation on board to arrival "
             "on ground, e.g. 60."),
            ("Within [% of data]", self.stats_latency_pct_var,
             "Share of the downloaded data that must meet the latency requirement, e.g. 90. Empty: 100."),
            ("On-board Memory [GB]", self.stats_memory_var,
             "Optional, with the on-board data rates: memory of each satellite for these data, in gigabytes "
             "(e.g. 4 for one 4 GB partition). Gives the share used, the hours without contacts until it "
             "is full, and the data lost when it fills (new data discarded)."),
            ("Min Pass Duration [min]", self.stats_min_pass_var,
             "Contacts (usable minutes of one satellite over one station) shorter than this are not used: "
             "too short to be worth scheduling (acquisition, lock, start of the dump). Empty: 0, all used."),
            ("Antenna Setup [min]", self.stats_setup_var,
             "Time to configure an antenna for another satellite (whole constellation): after a pass the "
             "antenna cannot take a different satellite for this long. Empty: 0."),
            ("Product Length [min]", self.stats_product_var,
             "Optional: the ground processes the data in products of this many minutes of on-board data "
             "(e.g. 30), fixed blocks from 00:00 UTC. A product is ready when the last of its data is on "
             "ground; only complete products count. Empty: each datum counts when it is on ground."),
        )
        grid = ttk.Frame(inputs)
        grid.pack(side=tk.LEFT, anchor="n")
        for k, (label, var, tip) in enumerate(fields):
            row, col = divmod(k, 2)
            ttk.Label(grid, text=label).grid(row=row, column=col * 2, sticky="w", padx=(0, 6), pady=2)
            entry = ttk.Entry(grid, textvariable=var, width=12)
            entry.grid(row=row, column=col * 2 + 1, sticky="w", padx=(0, 18), pady=2)
            _add_tooltip(entry, tip)
        row = (len(fields) + 1) // 2
        ttk.Label(grid, text="Product Latency From").grid(row=row, column=0, sticky="w", padx=(0, 6), pady=2)
        reference_box = ttk.Combobox(grid, textvariable=self.stats_product_ref_var, state="readonly", width=22,
                                     values=list(self._PRODUCT_REFERENCES.values()))
        reference_box.grid(row=row, column=1, columnspan=3, sticky="w", pady=2)
        _add_tooltip(
            reference_box,
            "With a Product Length: the instant the latency of the data of a product is counted from. Each "
            "datum's sensing: every datum from the time it was acquired (share of the data volume). Product "
            "sensing start / end: every product from the start (strictest) or the end of its sensing.",
        )

        station_box = ttk.Frame(inputs)
        station_box.pack(side=tk.LEFT, anchor="n", padx=(10, 0))
        ttk.Label(station_box, text="Ground Stations (select one or more)").pack(anchor="w")
        list_row = ttk.Frame(station_box)
        list_row.pack(anchor="w", pady=(2, 0))
        self.stats_station_list = tk.Listbox(
            list_row,
            selectmode=tk.MULTIPLE,
            height=6,
            width=24,
            exportselection=False,
            bg=PALETTE["surface"],
            fg=PALETTE["text"],
            selectbackground=PALETTE["accent"],
            selectforeground="white",
            relief="flat",
            highlightthickness=1,
            highlightbackground=PALETTE["border"],
        )
        self.stats_station_list.pack(side=tk.LEFT)
        # Shown only when the catalogue is longer than the list (see _refresh_statistics_stations).
        self.stats_station_scroll = ttk.Scrollbar(list_row, orient=tk.VERTICAL,
                                                  command=self.stats_station_list.yview)
        self.stats_station_list.configure(yscrollcommand=self.stats_station_scroll.set)
        _add_tooltip(
            self.stats_station_list,
            "The stations of the network. Each one uses its horizon mask and antenna diameter "
            "(ground_stations.csv); at each instant the best station is used.",
        )
        self._refresh_statistics_stations()
        self.stats_constellation_var = tk.BooleanVar(value=True)
        constellation_check = ttk.Checkbutton(
            station_box, text="Whole constellation", variable=self.stats_constellation_var
        )
        constellation_check.pack(anchor="w", pady=(6, 0))
        _add_tooltip(
            constellation_check,
            "For a custom-orbit mission with several satellites (planes × satellites per plane): all "
            "satellites together. Each station tracks one satellite at a time; when several are in view, "
            "the one with more data on board is served and the others wait (conflict).",
        )
        self.stats_pass_end_var = tk.BooleanVar(value=False)
        pass_end_check = ttk.Checkbutton(
            station_box, text="Latency at end of pass", variable=self.stats_pass_end_var
        )
        pass_end_check.pack(anchor="w", pady=(2, 0))
        _add_tooltip(
            pass_end_check,
            "Checked: the data downloaded during a pass count as on ground at the end of that pass, when the "
            "dump is complete and a product can be processed (the usual convention for product timeliness). "
            "Unchecked: each bit counts as on ground when it comes down. Saved in the parameters file.",
        )
        self.stats_backup_var = tk.BooleanVar(value=False)
        backup_check = ttk.Checkbutton(
            station_box, text="Use backup antennas", variable=self.stats_backup_var
        )
        backup_check.pack(anchor="w", pady=(2, 0))
        _add_tooltip(
            backup_check,
            "Normally one antenna per site is used and the others are backups. Checked: every antenna of a "
            "station (antennas column of ground_stations.csv) serves a satellite at the same time, a what-if "
            "for the constellation statistics.",
        )

        buttons = ttk.Frame(inputs)
        buttons.pack(side=tk.RIGHT, anchor="n")
        self.stats_button = ttk.Button(
            buttons, text="Compute Statistics", style="Accent.TButton", command=self.compute_statistics
        )
        self.stats_button.pack(fill=tk.X)
        self.stats_export_button = ttk.Button(
            buttons, text="Export CSV...", width=14, command=self.export_statistics_csv
        )
        self.stats_export_button.pack(fill=tk.X, pady=(6, 0))
        self.stats_export_button.state(["disabled"])
        self.stats_pdf_button = ttk.Button(
            buttons, text="Export PDF...", width=14, command=self.export_statistics_pdf
        )
        self.stats_pdf_button.pack(fill=tk.X, pady=(6, 0))
        self.stats_pdf_button.state(["disabled"])
        self.stats_html_button = ttk.Button(
            buttons, text="Export HTML...", width=14, command=self.export_statistics_html
        )
        self.stats_html_button.pack(fill=tk.X, pady=(6, 0))
        self.stats_html_button.state(["disabled"])
        ttk.Button(buttons, text="Save to Mission", width=14, command=self.save_statistics_to_mission).pack(
            fill=tk.X, pady=(14, 0)
        )
        ttk.Button(buttons, text="Reload", width=14, command=self.reload_statistics_from_mission).pack(
            fill=tk.X, pady=(6, 0)
        )
        self.stats_source_var = tk.StringVar(value="")
        ttk.Label(buttons, textvariable=self.stats_source_var, foreground=PALETTE["text_muted"],
                  wraplength=170, justify="left", font=("TkDefaultFont", 8)).pack(anchor="w", pady=(4, 0))

        self.stats_progress = ttk.Progressbar(parent, mode="determinate", maximum=1.0)
        self.stats_progress.pack(fill=tk.X, pady=(10, 0))
        self.stats_status_var = tk.StringVar(value="")
        ttk.Label(parent, textvariable=self.stats_status_var, foreground=PALETTE["text_muted"]).pack(
            anchor="w", pady=(4, 0)
        )
        self.stats_stale_var = tk.StringVar(value="")
        ttk.Label(parent, textvariable=self.stats_stale_var, foreground=PALETTE["danger"], font=bold_font).pack(
            anchor="w")

        summary_frame = ttk.LabelFrame(parent, text="Summary", padding=10)
        summary_frame.pack(fill=tk.X, pady=(10, 0))
        self.stats_summary_var = tk.StringVar(value="No statistics yet: press Compute Statistics.")
        ttk.Label(
            summary_frame, textvariable=self.stats_summary_var, justify="left", font=bold_font, wraplength=1100
        ).pack(anchor="w")

        day_row = ttk.Frame(parent)
        day_row.pack(fill=tk.X, pady=(10, 0))
        ttk.Label(day_row, text="Contacts shown:").pack(side=tk.LEFT)
        self.stats_day_var = tk.StringVar(value=self._STATS_ALL_DAYS)
        self.stats_day_combo = ttk.Combobox(day_row, textvariable=self.stats_day_var, state="disabled", width=16,
                                            values=[self._STATS_ALL_DAYS])
        self.stats_day_combo.pack(side=tk.LEFT, padx=(6, 0))
        self.stats_day_combo.bind("<<ComboboxSelected>>", lambda _e: self._redraw_statistics_plot())
        self.stats_day_hint_var = tk.StringVar(value="(after Compute Statistics, for more than one day)")
        ttk.Label(day_row, textvariable=self.stats_day_hint_var,
                  foreground=PALETTE["text_muted"]).pack(side=tk.LEFT, padx=(6, 0))

        self.stats_plot_frame = ttk.Frame(parent, height=720)
        self.stats_plot_frame.pack(fill=tk.X, pady=(10, 0))
        self.stats_plot_frame.pack_propagate(False)

        usage = ttk.Frame(parent)
        usage.pack(fill=tk.X, pady=(10, 0))
        station_frame = ttk.LabelFrame(usage, text="Per Station", padding=6)
        station_frame.pack(side=tk.LEFT, fill=tk.BOTH, expand=True, padx=(0, 6))
        self.stats_sat_frame = ttk.LabelFrame(usage, text="Per Satellite (constellation)", padding=6)
        self.stats_sat_frame.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)

        def _small_table(frame, columns, widths):
            table = ttk.Treeview(frame, columns=columns, show="headings", height=6)
            for col, width in zip(columns, widths):
                table.heading(col, text=col)
                table.column(col, anchor="center", width=width)
            table.tag_configure("evenrow", background=PALETTE["row_even"])
            table.tag_configure("oddrow", background=PALETTE["row_odd"])
            table.pack(fill=tk.BOTH, expand=True)
            return table

        self.stats_station_table = _small_table(
            station_frame,
            ("Station", "Antennas", "Served [min/day]", "Volume [MB/day]", "Busy [%]", "Contention [min/day]"),
            (110, 70, 110, 110, 70, 135),
        )
        self.stats_sat_table = _small_table(
            self.stats_sat_frame,
            ("Satellite", "Served [min/day]", "Conflicts [min/day]", "Volume [MB/day]", "Max On Board [MB]",
             "Latency mean/max [min]", "Within Req. [%]"),
            (150, 105, 115, 105, 115, 140, 100),
        )

        tables = ttk.Frame(parent)
        tables.pack(fill=tk.BOTH, expand=True, pady=(10, 0))
        day_frame = ttk.LabelFrame(tables, text="Per Day", padding=6)
        day_frame.pack(fill=tk.BOTH, expand=True, pady=(0, 8))
        pass_frame = ttk.LabelFrame(tables, text="Per Pass", padding=6)
        pass_frame.pack(fill=tk.BOTH, expand=True)

        def _table(frame, columns, widths):
            table = ttk.Treeview(frame, columns=columns, show="headings", height=12)
            for col, width in zip(columns, widths):
                table.heading(col, text=col)
                table.column(col, anchor="center", width=width)
            table.tag_configure("evenrow", background=PALETTE["row_even"])
            table.tag_configure("oddrow", background=PALETTE["row_odd"])
            table.tag_configure("warn", foreground=PALETTE["warning"])
            scroll = ttk.Scrollbar(frame, orient=tk.VERTICAL, command=table.yview)
            table.configure(yscrollcommand=scroll.set)
            scroll.pack(side=tk.RIGHT, fill=tk.Y)
            table.pack(fill=tk.BOTH, expand=True)
            return table

        self.stats_day_table = _table(
            day_frame,
            ("Date", "Contacts", "Contact [min]", "Usable [min]", "Capacity [MB]", "Downloaded [MB]",
             "Max Gap [min]", "On Board [MB]"),
            (100, 80, 105, 105, 110, 125, 110, 115),
        )
        self.stats_pass_table = _table(
            pass_frame,
            ("Start (UTC)", "End", "Stations", "Max El [deg]", "Contact [min]", "Usable [min]",
             "Capacity [MB]", "Downloaded [MB]", "Min Margin [dB]"),
            (135, 65, 150, 95, 100, 95, 105, 120, 115),
        )
        # Right under the summary, not at the bottom of the tab where it is easily missed.
        interf_frame = ttk.LabelFrame(parent, text="Interference (Orbit & Passes → Interferer)", padding=6)
        interf_frame.pack(fill=tk.X, pady=(10, 0), after=summary_frame)
        self.stats_interf_hint_var = tk.StringVar(
            value="No interferer: in Orbit & Passes → Interferer tick Active and enter its "
                  "station, Az, El and I0, then Compute Statistics.")
        ttk.Label(interf_frame, textvariable=self.stats_interf_hint_var, foreground=PALETTE["text_muted"],
                  wraplength=1250, justify="left").pack(
            anchor="w", pady=(0, 4))
        filters = ttk.Frame(interf_frame)
        filters.pack(anchor="w", fill=tk.X, pady=(0, 4))

        def _refill(_event=None):
            self._fill_interference_table(getattr(self, "stats_inputs", None) or {})

        self.stats_interf_below_var = tk.BooleanVar(value=True)
        below = ttk.Checkbutton(
            filters, text="Only the passes that go below the required margin with the interferer",
            variable=self.stats_interf_below_var, command=_refill)
        below.pack(side=tk.LEFT)
        _add_tooltip(below, "Unticked: every pass over the interferer's station. The CSV export has them all.")
        ttk.Label(filters, text="Hide passes shorter than [min]").pack(side=tk.LEFT, padx=(24, 4))
        self.stats_interf_min_var = tk.StringVar(value="5")
        min_entry = ttk.Entry(filters, textvariable=self.stats_interf_min_var, width=5)
        min_entry.pack(side=tk.LEFT)
        min_entry.bind("<Return>", _refill)
        min_entry.bind("<FocusOut>", _refill)
        _add_tooltip(min_entry, "Passes shorter than this (start to end, above the minimum elevation) are not "
                                "listed here; empty or 0: all. The summary and the CSV export count them all.")
        self.stats_interf_table = _table(
            interf_frame,
            ("Satellite", "Start (UTC)", "End", "Max El [deg]", "Min Sep. [deg]", "Max Degr. [dB]",
             "Usable w/o [min]", "Usable with [min]", "Lost [min]", "Min Margin w/o / with [dB]"),
            (130, 140, 70, 90, 100, 105, 115, 120, 80, 190),
        )

        def _sort_interference(column, table=self.stats_interf_table):
            rows = [(table.set(iid, column), iid) for iid in table.get_children()]

            def _key(item):
                text = item[0].split(" / ")[-1]
                try:
                    return (0, float(text))
                except ValueError:
                    return (1, text)

            descending = getattr(table, "_sorted", None) != (column, True)
            rows.sort(key=_key, reverse=descending)
            for k, (_value, iid) in enumerate(rows):
                table.move(iid, "", k)
            table._sorted = (column, descending)

        for column in self.stats_interf_table["columns"]:
            self.stats_interf_table.heading(column, command=lambda c=column: _sort_interference(c))
        # What each column means, on the pointer over its heading.
        for table, texts in (
            (self.stats_station_table, STATS_STATION_COLUMN_TIPS), (self.stats_sat_table, STATS_SAT_COLUMN_TIPS),
            (self.stats_day_table, STATS_DAY_COLUMN_TIPS), (self.stats_pass_table, STATS_PASS_COLUMN_TIPS),
            (self.stats_interf_table, STATS_INTERFERENCE_COLUMN_TIPS),
        ):
            _TreeviewHeadingTooltip(table, {column: f"{column}: {text}" for column, text in texts.items()})
        self.stats_interf_table.bind("<Double-1>", lambda _e: self._interference_pass_3d())
        self.stats_result = None

    def _clear_statistics(self, message: str) -> None:
        """Remove the results of the last statistics (they belong to another satellite)."""

        if not hasattr(self, "stats_pass_table") or getattr(self, "stats_result", None) is None:
            return
        self.stats_result = None
        self.stats_inputs = None
        for table in (self.stats_station_table, self.stats_sat_table, self.stats_day_table, self.stats_pass_table,
                      self.stats_interf_table):
            table.delete(*table.get_children())
        for widget in self.stats_plot_frame.winfo_children():
            widget.destroy()
        self.stats_figure = None
        self._stats_plot_args = None
        self.stats_day_combo.configure(values=[self._STATS_ALL_DAYS], state="disabled")
        self.stats_day_var.set(self._STATS_ALL_DAYS)
        self.stats_day_hint_var.set("(after Compute Statistics, for more than one day)")
        self.stats_summary_var.set(message)
        self.stats_status_var.set("")
        self.stats_export_button.state(["disabled"])
        self.stats_pdf_button.state(["disabled"])
        self.stats_html_button.state(["disabled"])

    STATS_STATION_ROWS = 12

    def _refresh_statistics_stations(self) -> None:
        """Fill the station list of the Statistics tab, keeping the selection."""

        if not hasattr(self, "stats_station_list"):
            return
        selected = {self.stats_station_list.get(i) for i in self.stats_station_list.curselection()}
        if not selected:
            selected = {self.gs_var.get()}
        self.stats_station_list.delete(0, tk.END)
        for k, name in enumerate(calculations.GROUND_STATIONS):
            self.stats_station_list.insert(tk.END, name)
            if name in selected:
                self.stats_station_list.selection_set(k)
        # Every station in view: the list grows with the catalogue, with a scroll bar beyond 12.
        count = len(calculations.GROUND_STATIONS)
        self.stats_station_list.configure(height=max(3, min(count, self.STATS_STATION_ROWS)))
        if count > self.STATS_STATION_ROWS:
            self.stats_station_scroll.pack(side=tk.LEFT, fill=tk.Y)
        else:
            self.stats_station_scroll.pack_forget()

    def _statistics_signature(self):
        """What the statistics depend on, to tell when the results shown are out of date."""
        try:
            interferer = (self._interferer_parameters() if self.interferer_var.get() else None,)
        except Exception:
            interferer = ("invalid",)
        stations = tuple(self.stats_station_list.get(i) for i in self.stats_station_list.curselection())
        constellation = bool(self.stats_constellation_var.get())
        if self.current_sat is not None and self.current_sat.custom_orbit:
            # The statistics build their own TLE from the orbit (at their start date), not the one shown.
            orbit = tuple(var.get().strip() for var in (self.orbit_alt_var, self.orbit_ecc_var, self.orbit_argp_var,
                                                        self.orbit_inc_var, self.orbit_epoch_var))
            try:
                orbit += (tuple(self._orbit_members()),)
            except ValueError:
                pass
            if not constellation:
                orbit += (self.orbit_ltan_var.get(), self.orbit_satnum_var.get())
        else:
            orbit = (self.tle1_entry.get().strip(),)
        min_el = (self.stats_min_el_var.get().strip() or self.min_el_entry.get().strip(),)
        return (self.stats_start_var.get().strip(), self.stats_days_var.get().strip(), min_el, stations,
                self.current_sat.name if self.current_sat else None, constellation, orbit, interferer)

    def _check_statistics_current(self) -> None:
        """Warn in the Statistics tab when its inputs changed after the results shown were computed."""
        computed = getattr(self, "_stats_signature", None)
        if computed is None or not hasattr(self, "stats_stale_var"):
            return
        try:
            current = self._statistics_signature()
        except Exception:
            return
        self.stats_stale_var.set(
            "" if current == computed else
            "⚠ Inputs changed since these results (interferer, stations, days or satellite): press Compute "
            "Statistics.")

    def _statistics_inputs(self) -> dict:
        """Everything the statistics need, read from the window (main thread only).

        Raises ValueError with a message for the user.
        """

        start = datetime.strptime(self.stats_start_var.get().strip(), "%Y-%m-%d").date()
        days = int(self.stats_days_var.get().strip())
        if not 1 <= days <= 366:
            raise ValueError("Days must be between 1 and 366.")
        names = [self.stats_station_list.get(i) for i in self.stats_station_list.curselection()]
        if not names:
            raise ValueError("Select at least one ground station.")
        if self.current_sat is not None and self.current_sat.custom_orbit:
            # The satellite analysed (plane, position in it) at the orbit epoch, as in Orbit & Passes.
            orbit = self._custom_orbit()
            tle = tle_source.synthetic_tle(
                orbit["altitude_km"],
                orbit["ltan_h"],
                self._orbit_epoch(),
                orbit["inclination_deg"],
                eccentricity=orbit["eccentricity"],
                arg_perigee_deg=orbit["arg_perigee_deg"],
                arg_latitude_deg=orbit["arg_latitude_deg"],
            )
            tle1, tle2 = tle.line1, tle.line2
        else:
            tle1, tle2 = self.tle1_entry.get().strip(), self.tle2_entry.get().strip()
        if not (tle1 and tle2):
            raise ValueError("No TLE: load or download one in the Orbit & Passes tab.")

        def _number(var, label):
            text = var.get().strip()
            if not text:
                return None
            try:
                return float(text)
            except ValueError:
                raise ValueError(f"'{label}' is not a number.") from None

        constellation = None
        if self.current_sat is not None and self.current_sat.custom_orbit and self.stats_constellation_var.get():
            orbit_file = self._custom_orbit_for_file()
            if orbit_file is not None:
                sats = link_core.constellation_tles(orbit_file, self._orbit_epoch(), self.current_sat.name)
                if len(sats) > 1:
                    constellation = sats
        inputs = {
            "start": start,
            "days": days,
            "stations": [self._station(name) for name in names],
            "tle": (tle1, tle2),
            "constellation": constellation,
            "min_el": self._statistics_min_elevation()[0],
            "min_el_source": self._statistics_min_elevation()[1],
            "link": None,
            "budget": None,
        }
        if not self.link_budget_enabled:
            if self.interferer_var.get():
                inputs["interference_note"] = ("The interferer is not applied: the statistics have no link budget "
                                               "for this satellite (contact analysis only).")
            return inputs

        link = self._link_inputs()
        # The interferer of the Interferer panel, at its own station.
        interferer_station = self._interferer_station()
        interference = self._interference(interferer_station)
        inputs["interference"] = None
        inputs["sat_label"] = self.current_sat.name if self.current_sat else "SAT"
        if interference is not None:
            if interferer_station in names:
                inputs["interference"] = (interferer_station, interference)
            else:
                inputs["interference_note"] = (
                    f"The interferer (at {interferer_station}) is not applied: that station is not selected here.")
        elif self.interferer_var.get():
            inputs["interference_note"] = ("The interferer is shown only, not applied: enter its I0 in Orbit & "
                                           "Passes → Interferer, then Compute Statistics.")
        provider = self._static_lb_loss_providers.get(calculations.FIXED_LINK_BUDGET_SECTIONS["downlink"])
        static_values = provider() if provider else {}
        required_ebno = _number(self.stats_ebno_var, "Required Eb/No [dB]")
        if required_ebno is None:
            required_ebno = static_values.get("required_ebno_db")
        required_margin = _number(self.stats_margin_var, "Required Margin [dB]")
        if required_margin is None:
            required_margin = static_values.get("required_margin_db")
        if required_ebno is None:
            raise ValueError("Enter the Required Eb/No (here or in the Static LB · Downlink tab).")
        flows = {
            "instruments": _number(self.stats_instrument_var, "Instrument Data [kbps]"),
            "HKTM": _number(self.stats_hktm_var, "HKTM Rate [kbps]"),
            "other": _number(self.stats_other_var, "Other Data [kbps]"),
        }
        if any(v is not None and v < 0 for v in flows.values()):
            raise ValueError("The on-board data rates must be positive.")
        given = {name: value for name, value in flows.items() if value}
        realtime_kbps = _number(self.stats_realtime_var, "Real-time TM [kbps]") or 0.0
        if realtime_kbps < 0 or realtime_kbps * 1e3 >= link.info_bitrate_bps:
            raise ValueError("The real-time TM must be positive and below the information bit rate.")
        latency = _number(self.stats_latency_var, "Latency Requirement [min]")
        latency_pct = _number(self.stats_latency_pct_var, "Within [% of data]")
        if latency is not None and (latency <= 0 or not 0 < (latency_pct or 100.0) <= 100):
            raise ValueError("The latency requirement must be > 0 min, for 0–100 % of the data.")
        setup_min = _number(self.stats_setup_var, "Antenna Setup [min]") or 0.0
        if setup_min < 0:
            raise ValueError("The antenna setup time must be positive.")
        memory_gb = _number(self.stats_memory_var, "On-board Memory [GB]")
        if memory_gb is not None and memory_gb <= 0:
            raise ValueError("The on-board memory must be greater than 0 GB.")
        min_pass = _number(self.stats_min_pass_var, "Min Pass Duration [min]") or 0.0
        if min_pass < 0:
            raise ValueError("The minimum pass duration must be positive.")
        product_min = _number(self.stats_product_var, "Product Length [min]")
        if product_min is not None and product_min <= 0:
            raise ValueError("The product length must be greater than 0 min.")
        reference = {text: key for key, text in self._PRODUCT_REFERENCES.items()}.get(
            self.stats_product_ref_var.get(), "data")
        inputs["link"] = link
        inputs["budget"] = {
            "latency_requirement": (latency, latency_pct or 100.0) if latency is not None else None,
            "required_ebno": float(required_ebno),
            "required_margin": float(required_margin) if required_margin is not None else 0.0,
            # The real-time telemetry takes its share of the downlink during the passes.
            "info_bitrate_bps": link.info_bitrate_bps - realtime_kbps * 1e3,
            "realtime_kbps": realtime_kbps,
            "generated_bps": sum(given.values()) * 1e3 if given else None,
            "flows_kbps": given,
            "setup_s": setup_min * 60.0,
            "min_pass_s": min_pass * 60.0,
            "memory_bits": memory_gb * 8e9 if memory_gb else None,
            "product_s": product_min * 60.0 if product_min else None,
            "product_reference": reference,
        }
        return inputs

    @staticmethod
    def _statistics_day_function(inputs: dict):
        """The per-day sample function of the statistics (pure: runs in a worker thread).

        Returns day_samples(day_start) -> {satellite: {station: DaySamples}}.
        """

        satellites = inputs["constellation"] or [("SAT", inputs["tle"])]
        interfered, interference = inputs.get("interference") or (None, None)
        analyses = {
            name: [link_core.PassAnalysis(tle, station, inputs["link"], inputs["min_el"],
                                          interference=interference if station.name == interfered else None)
                   for station in inputs["stations"]]
            for name, tle in satellites
        }
        budget = inputs["budget"]
        log = inputs.setdefault("interference_log", [])

        def day_samples(day_start):
            result = {}
            for name, per_station in analyses.items():
                result[name] = {}
                for analysis in per_station:
                    frame = analysis.day(day_start, budget="visible")
                    margin = None
                    if budget:
                        margin = frame["Eb/No (dB)"].to_numpy(dtype=float) - budget["required_ebno"]
                        if analysis.interference is not None and "Interference (dB)" in frame:
                            log.extend(pass_statistics.interference_passes(
                                inputs.get("sat_label", "SAT") if name == "SAT" else name, analysis.station.name,
                                day_start, analysis.step_s, frame["Elevation (°)"].to_numpy(dtype=float),
                                frame["Visible"].to_numpy(dtype=bool), margin,
                                frame["Interference (dB)"].to_numpy(dtype=float),
                                frame["Interferer Separation (°)"].to_numpy(dtype=float),
                                budget["required_margin"], frame["Azimuth (°)"].to_numpy(dtype=float),
                            ))
                    result[name][analysis.station.name] = pass_statistics.DaySamples(
                        day_start,
                        frame["Elevation (°)"].to_numpy(dtype=float),
                        frame["Visible"].to_numpy(dtype=bool),
                        margin,
                    )
            return result

        return day_samples, link_core.STEP_S

    def compute_statistics(self) -> None:
        """Run the statistics in a worker thread, with a progress bar."""

        station = self._interferer_station()
        names = [self.stats_station_list.get(i) for i in self.stats_station_list.curselection()]
        if (self.interferer_var.get() and self.link_budget_enabled and names and station not in names
                and self.interference_entries["i0"].get().strip()):
            if messagebox.askyesno("Statistics", f"The interferer is at {station}, which is not among the stations "
                                                 f"selected here.\n\nAdd {station} to the stations?"):
                for k, name in enumerate(self.stats_station_list.get(0, tk.END)):
                    if name == station:
                        self.stats_station_list.selection_set(k)
        signature = self._statistics_signature()
        try:
            inputs = self._statistics_inputs()
        except Exception as exc:
            messagebox.showerror("Statistics", str(exc))
            return
        self.stats_button.state(["disabled"])
        self.stats_export_button.state(["disabled"])
        self.stats_pdf_button.state(["disabled"])
        self.stats_html_button.state(["disabled"])
        state = {"done": 0, "total": inputs["days"]}
        use_backups = self.stats_backup_var.get()  # read here: Tk variables stay in the main thread
        inputs["use_backups"] = use_backups
        inputs["latency_at_pass_end"] = self.stats_pass_end_var.get()
        names = ", ".join(st.name for st in inputs["stations"])
        self.stats_status_var.set(f"Computing {inputs['days']} days for {names}...")

        def _progress(done, total):
            state["done"] = done

        def _work():
            try:
                day_samples, step_s = self._statistics_day_function(inputs)
                budget = inputs["budget"]
                days = []
                for k in range(inputs["days"]):
                    days.append(day_samples(link_core.utc_midnight(inputs["start"] + timedelta(days=k))))
                    _progress(k + 1, inputs["days"])
                if budget and budget["min_pass_s"] > 0:
                    days = pass_statistics.drop_short_contacts(
                        days, step_s, budget["min_pass_s"], budget["required_margin"]
                    )
                kwargs = dict(
                    info_bitrate_bps=budget["info_bitrate_bps"] if budget else None,
                    min_margin_db=budget["required_margin"] if budget else 0.0,
                    latency_requirement=budget["latency_requirement"] if budget else None,
                    latency_at_pass_end=inputs["latency_at_pass_end"],
                    memory_bits=budget["memory_bits"] if budget else None,
                    product_s=budget["product_s"] if budget else None,
                    product_reference=budget["product_reference"] if budget else "data",
                )
                # One antenna per site, the others backups, unless the backups are used too.
                antennas = dict(calculations.GROUND_STATION_ANTENNAS) if use_backups else {}
                if inputs["constellation"] and budget:
                    state["result"] = pass_statistics.simulate_constellation(
                        days, step_s, generated_bps=budget["generated_bps"] or 0.0, antennas=antennas,
                        setup_s=budget["setup_s"], **kwargs
                    )
                else:
                    combined = [pass_statistics.combine_stations(day["SAT"]) for day in days]
                    state["result"] = pass_statistics.aggregate(
                        combined, step_s, generated_bps=budget["generated_bps"] if budget else None, **kwargs
                    )
                    if budget:
                        # Use of each station of the network (one satellite: no conflicts).
                        state["result"].stations = pass_statistics.simulate_constellation(
                            days, step_s, generated_bps=budget["generated_bps"] or 0.0, antennas=antennas,
                        setup_s=budget["setup_s"], **kwargs
                        ).stations
            except Exception as exc:  # shown to the user in the main thread
                state["error"] = exc

        def _tick():
            self.stats_progress["value"] = state["done"] / state["total"]

        def _done():
            self.stats_button.state(["!disabled"])
            if "error" in state:
                self.stats_status_var.set("")
                messagebox.showerror("Statistics", f"Statistics not computed: {state['error']}")
                return
            self.stats_inputs = inputs
            self._stats_signature = signature
            self.stats_stale_var.set("")
            self._show_statistics(state["result"], inputs)

        _run_in_background(self.root, _work, _done, on_tick=_tick)

    def _show_statistics(self, result, inputs) -> None:
        self.stats_result = result
        if inputs.get("interference_log"):  # a pass cut at midnight is one pass
            inputs["interference_log"] = pass_statistics.merge_split_passes(
                inputs["interference_log"], float(inputs.get("step_s") or link_core.STEP_S))
        self.stats_export_button.state(["!disabled"])
        self.stats_pdf_button.state(["!disabled"])
        self.stats_html_button.state(["!disabled"])
        s = result.summary
        budget = inputs["budget"]
        sat_name = self.current_sat.name if self.current_sat else "satellite"
        constellation = inputs.get("constellation") and budget
        if constellation:
            sat_name = f"{sat_name} constellation ({len(inputs['constellation'])} satellites)"
        end = inputs["start"] + timedelta(days=inputs["days"] - 1)
        names = " + ".join(st.name for st in inputs["stations"])
        masks = [st.name for st in inputs["stations"] if st.mask is not None]
        self.stats_status_var.set(
            f"{sat_name} over {names}, {inputs['start']} to {end}, min elevation {inputs['min_el']:g}°"
            + (f", horizon mask of {', '.join(masks)}" if masks else "")
            + ("" if budget else "  ·  contact analysis only (no link budget parameters)")
        )

        def _fmt(value, digits=1):
            return "–" if value is None else f"{value:.{digits}f}"

        def _latency_line():
            return (
                f"Latency requirement: {s['latency_requirement_pct']:g}% of the data within "
                f"{s['latency_requirement_min']:g} min  →  {s['latency_within_pct']:.1f}% within "
                f"{s['latency_requirement_min']:g} min; {s['latency_requirement_pct']:g}% within "
                f"{s['latency_at_required_pct_min']:.1f} min  "
                + ("✓ met" if s["latency_requirement_met"] else "✗ NOT met")
            )

        def _memory_line():
            if "memory_mb" not in s:
                return None
            text = (
                f"Memory ({s['memory_mb'] / 1000:g} GB per satellite): max {s['max_memory_use_pct']:.1f} % used, "
                f"full after {s['memory_autonomy_h']:.1f} h without contacts"
            )
            if s.get("lost_mb"):
                text += f"    ✗ MEMORY FULL: {s['lost_mb']:.0f} MB lost ({s['lost_pct']:.1f} % of the data)"
            else:
                text += "    ✓ no data lost"
            return text

        interference_lines = self._interference_summary(inputs)
        self._fill_interference_table(inputs)

        if constellation:
            lines = [
                f"{s['satellites']} satellites, {s['stations']} stations: served {s['served_min_per_day']:.1f} "
                f"min/day in total    Conflicts (satellite ready, stations busy): "
                f"{s['conflict_min_per_day']:.1f} min/day    Downloaded: {s['downloaded_mb_per_day']:.0f} MB/day"
            ]
            if "generated_bps" in s:
                lines.append(
                    f"Generated on board: {s['generated_mb_per_day']:.0f} MB/day by the constellation "
                    f"({s['generated_bps'] / 1e3:g} kbps per satellite)    On board: max "
                    f"{s['max_on_board_mb']:.0f} MB, {s['final_on_board_mb']:.0f} MB at the end    "
                    f"Latency: mean {_fmt(s['mean_latency_min'])} min, max {_fmt(s['max_latency_min'])} min"
                )
                if "latency_requirement_min" in s:
                    lines.append(_latency_line())
                if _memory_line():
                    lines.append(_memory_line())
            else:
                lines.append("Enter the on-board data rates for the memory, the volume and the latency.")
            self.stats_summary_var.set("\n".join(lines + interference_lines))
            self._fill_statistics_tables(result, _fmt)
            self._draw_statistics_plot(result, budget)
            return

        lines = [
            f"Passes: {s['passes']} ({s['passes_per_day']:.1f} per day)    "
            f"Contact time: {s['contact_min_per_day']:.1f} min/day    "
            f"Max gap between contacts: {_fmt(s['max_gap_min'])} min (mean {_fmt(s['mean_gap_min'])})"
        ]
        if budget:
            lines.append(
                f"Usable time (margin ≥ {s['min_margin_db']:g} dB): {s['usable_min_per_day']:.1f} min/day    "
                f"Downlink capacity at {s['info_bitrate_bps'] / 1e6:.3f} Mbps: "
                f"{s['capacity_mb_per_day_mean']:.0f} MB/day (min {s['capacity_mb_per_day_min']:.0f}, "
                f"max {s['capacity_mb_per_day_max']:.0f})"
            )
            if "generated_bps" in s:
                parts = [f"{name} {value:g} kbps" for name, value in budget["flows_kbps"].items()]
                keeps_up = s["capacity_mb_per_day_mean"] >= s["generated_mb_per_day"]
                lines.append(
                    f"Generated on board: {s['generated_mb_per_day']:.0f} MB/day ({' + '.join(parts)}"
                    + (f" = {s['generated_bps'] / 1e3:g} kbps" if len(parts) > 1 else "")
                    + ")    "
                    f"Downloaded: {s['downloaded_mb_per_day_mean']:.0f} MB/day"
                )
                if "latency_requirement_min" in s:
                    lines.append(_latency_line())
                lines.append(
                    f"On board: max {s['max_on_board_mb']:.0f} MB, {s['final_on_board_mb']:.0f} MB at the end    "
                    f"Data latency: mean {_fmt(s['mean_latency_min'])} min, max {_fmt(s['max_latency_min'])} min    "
                    + ("✓ the downlink keeps up" if keeps_up else "✗ the memory keeps filling: the downlink does not keep up")
                )
                if _memory_line():
                    lines.append(_memory_line())
            else:
                lines.append(
                    "Downloaded = capacity (no on-board data given: enter the instrument, HKTM and other data "
                    "rates for the memory, the actual volume and the latency)."
                )
        self.stats_summary_var.set("\n".join(lines + interference_lines))
        self._fill_statistics_tables(result, _fmt)
        self._draw_statistics_plot(result, budget)

    @staticmethod
    def _interference_summary(inputs) -> list[str]:
        """Summary lines on the interferer of the statistics: minutes usable with and without it."""
        if inputs.get("interference_note"):
            return [inputs["interference_note"]]
        if not inputs.get("interference"):
            return []
        station, it = inputs["interference"]
        log = inputs.get("interference_log") or []
        days = max(1, inputs["days"])
        without = sum(p.usable_without_min for p in log)
        with_it = sum(p.usable_with_min for p in log)
        lost = without - with_it
        hit = [p for p in log if p.lost_min > 0]
        worst = max(log, key=lambda p: (p.lost_min, p.max_degradation_db), default=None)
        text = (f"Interferer at {station} (Az {it.az_deg:g}°, El {it.el_deg:g}°, I0 {it.i0_dbm_hz:g} dBm/Hz): "
                f"usable there {without / days:.1f} → {with_it / days:.1f} min/day without → with it "
                f"(−{lost / days:.1f} min/day"
                + (f", {100 * lost / without:.1f} %" if without else "") + f"); {len(hit)} of {len(log)} passes "
                "lose usable minutes")
        if worst is not None and worst.max_degradation_db > 0:
            text += (f"; worst {worst.start:%Y-%m-%d %H:%M} {worst.satellite}: up to "
                     f"{worst.max_degradation_db:.1f} dB, {worst.lost_min:.1f} min lost")
        return [text]

    def _interference_pass_3d(self) -> None:
        """Double-click in the Interference table: that pass in Orbit & Passes and the Downlink tab, and in 3D.

        The analysed station, date and (constellation) satellite become those of the pass.
        """
        table = self.stats_interf_table
        selection = table.selection()
        inputs = getattr(self, "stats_inputs", None) or {}
        records = getattr(self, "_interference_records", {})
        if not selection or selection[0] not in records:
            return
        record = records[selection[0]]
        step_s = float(inputs.get("step_s") or link_core.STEP_S)
        index = self._load_pass(record.satellite, record.station,
                                record.start + (record.end - record.start) / 2)
        if index is not None:
            self._show_in_tab("Downlink", self.downlink_pass_row)
            self.show_beam_3d()
            return
        if record.azimuth_deg is None:
            return
        times = [record.start + timedelta(seconds=k * step_s) for k in range(len(record.azimuth_deg))]
        seen = pd.DataFrame({"Time (UTC)": times, "Azimuth (°)": record.azimuth_deg,
                             "Elevation (°)": record.elevation_deg})
        self.show_beam_3d(seen, step_s, f"{record.start:%Y-%m-%d}", record.satellite)

    def _load_pass(self, satellite: str, station: str, when) -> Optional[int]:
        """Analyse ``station`` on the day of ``when`` for ``satellite`` and select the pass in view at ``when``.

        ``satellite`` may name a member of the constellation ("<name> 15:30 #1"). Returns the index of the pass selected, or None when the analysis has no pass at that time.
        """
        match = re.search(r"(\d{1,2}:\d{2}) #(\d+)$", satellite or "")
        if match and self.current_sat is not None and self.current_sat.custom_orbit:
            plane, number = match.group(1), match.group(2)
            if (self.orbit_ltan_var.get(), self.orbit_satnum_var.get()) != (plane, number):
                self.orbit_ltan_var.set(plane)
                self._refresh_orbit_choices()
                self.orbit_satnum_var.set(number)
        self.gs_var.set(station)
        self.date_entry.delete(0, tk.END)
        self.date_entry.insert(0, f"{when:%Y-%m-%d}")
        self.run_analysis()
        moment = pd.Timestamp(when)
        for k, (start, end, _direction) in enumerate(getattr(self, "contact_windows", None) or []):
            if pd.Timestamp(start) <= moment <= pd.Timestamp(end):
                self._select_pass(k)
                return k
        return None

    def _interference_report(self, inputs, max_rows: int = 400) -> dict:
        """The Interference section of the PDF report: the passes listed in the window, in their order."""
        if not inputs.get("interference"):
            note = inputs.get("interference_note") or ""
            return {"interference_note": note, "interference_rows": []}
        table = self.stats_interf_table
        self._interference_report_iids = list(table.get_children())[:max_rows]
        rows = [list(map(str, table.item(iid)["values"])) for iid in table.get_children()]
        for row in rows:  # "EPS-Sterna 15:30 #2" -> "15:30 #2": the mission is in the title
            match = re.search(r"\d{1,2}:\d{2} #\d+$", row[0])
            row[0] = match.group(0) if match else row[0]
        note = f"First {max_rows} of {len(rows)} passes; all of them are in the CSV export." if len(rows) > max_rows else ""
        return {"interference_note": note, "interference_rows": rows[:max_rows],
                "interference_constraints": list(getattr(self, "_interference_constraints", []))}

    def _interference_constraint_rows(self, inputs, below: int, total: int, hidden: int, min_minutes: float) -> list:
        """(name, value) of what the Interference table was computed with and which passes it lists."""
        station, interference = inputs["interference"]
        budget = inputs.get("budget") or {}
        pattern = interference.pattern_label()
        interferer = f"{station}, {interference.where()}"
        level = f"I0 {interference.i0_dbm_hz:g} dBm/Hz, rejection {interference.rejection_db:g} dB"
        if interference.polarisation_loss_db:
            level += (f", polarisation loss {interference.polarisation_loss_db:g} dB"
                      + (" (main lobe only)" if interference.polarisation_main_lobe_only else ""))
        level += (f", N0 {interference.n0_dbm_hz:g} dBm/Hz" if interference.n0_dbm_hz is not None
                  else ", N0 = k·Tsys (Tsys = Gmax / (G/T))")
        rows = [
            ("Interferer", interferer),
            ("Interference", level),
            ("Ground antenna", f"Gmax {interference.peak_gain_dbi:.1f} dBi, pattern {pattern}"),
        ]
        if budget:
            rows.append(("Usable", f"margin (Eb/No minus the required Eb/No, {budget.get('required_ebno', 0.0):g} dB) "
                                   f"at least the required margin ({budget.get('required_margin', 0.0):g} dB)"))
        considered = (f"the {total} passes of at least {min_minutes:g} min over {station} "
                      f"({total + hidden} in all, {hidden} shorter left out)" if hidden
                      else f"the {total} passes over {station}")
        listed = (f"{below} of {considered}, those going below the required margin with the interferer"
                  if self.stats_interf_below_var.get()
                  else f"all {considered}; {below} go below the required margin with the interferer")
        rows.append(("Listed", listed + "; the most degraded first"))
        return rows

    def _fill_interference_table(self, inputs) -> None:
        """Passes over the interferer's station, the most degraded first."""
        table = self.stats_interf_table
        table.delete(*table.get_children())
        log = inputs.get("interference_log") or []
        if not inputs.get("interference"):
            self.stats_interf_hint_var.set(
                inputs.get("interference_note")
                or "No interferer: in Orbit & Passes → Interferer tick Active and enter its "
                   "station, Az, El and I0, then Compute Statistics.")
            return
        required = (inputs.get("budget") or {}).get("required_margin", 0.0)
        try:
            min_s = max(0.0, float(self.stats_interf_min_var.get().strip().replace(",", ".") or 0.0)) * 60.0
        except ValueError:
            min_s = 0.0
        step_s = float(inputs.get("step_s") or link_core.STEP_S)
        # Duration as the samples of the pass (end is the last sample).
        long_enough = [p for p in log if (p.end - p.start).total_seconds() + step_s >= min_s - 1e-6]
        below = [p for p in long_enough if p.min_margin_with_db < required]
        shown = below if self.stats_interf_below_var.get() else long_enough
        hidden = len(log) - len(long_enough)
        # The same list in the reports, with what it was computed with.
        self._interference_constraints = self._interference_constraint_rows(
            inputs, len(below), len(long_enough), hidden, min_s / 60.0)
        self.stats_interf_hint_var.set(
            f"{len(below)} of the {len(long_enough)} passes"
            + (f" of at least {min_s / 60:g} min" if hidden else "")
            + f" over {inputs['interference'][0]} go below the required margin ({required:g} dB) with the "
              "interferer"
            + (f" ({len(log)} passes in all, {hidden} shorter hidden)" if hidden else "")
            + (", " + ("shown here" if self.stats_interf_below_var.get() else "all shown")
               if long_enough else "")
            + ": the most degraded first (click a heading to sort, double-click a pass to load it in the Downlink "
            "tab and see it in 3D). "
            "Usable: margin ≥ the required margin; 'without' adds back the C/N0 loss of the interference.")
        ordered = sorted(shown, key=lambda p: (p.max_degradation_db, p.lost_min), reverse=True)
        self._interference_records = {}
        for i, p in enumerate(ordered):
            tags = ["evenrow" if i % 2 == 0 else "oddrow"]
            if p.lost_min > 0:
                tags.append("warn")
            self._interference_records[str(i)] = p
            table.insert("", "end", iid=str(i), tags=tuple(tags), values=(
                p.satellite, f"{p.start:%Y-%m-%d %H:%M:%S}", f"{p.end:%H:%M:%S}", f"{p.max_elevation_deg:.1f}",
                f"{p.min_separation_deg:.1f}", f"{p.max_degradation_db:.1f}", f"{p.usable_without_min:.1f}",
                f"{p.usable_with_min:.1f}", f"{p.lost_min:.1f}",
                f"{p.min_margin_without_db:.1f} / {p.min_margin_with_db:.1f}"))

    def _fill_statistics_tables(self, result, _fmt) -> None:
        for table in (self.stats_station_table, self.stats_sat_table):
            table.delete(*table.get_children())
        for i, st in enumerate(getattr(result, "stations", []) or []):
            self.stats_station_table.insert(
                "", "end", tags=("evenrow" if i % 2 == 0 else "oddrow",),
                values=(st["station"], st.get("antennas", 1), _fmt(st["served_min_per_day"]),
                        _fmt(st["downloaded_mb_per_day"], 0),
                        _fmt(st["busy_pct"]), _fmt(st["contention_min_per_day"])),
            )
        for i, sat in enumerate(getattr(result, "satellites", []) or []):
            latency = f"{_fmt(sat['mean_latency_min'])} / {_fmt(sat['max_latency_min'])}"
            self.stats_sat_table.insert(
                "", "end", tags=("evenrow" if i % 2 == 0 else "oddrow",),
                values=(sat["satellite"], _fmt(sat["served_min_per_day"]), _fmt(sat["conflict_min_per_day"]),
                        _fmt(sat["downloaded_mb_per_day"], 0), _fmt(sat["max_on_board_mb"], 0), latency,
                        _fmt(sat.get("latency_within_pct"))),
            )
        for table in (self.stats_day_table, self.stats_pass_table):
            table.delete(*table.get_children())
        for i, day in enumerate(result.days):
            tags = ["evenrow" if i % 2 == 0 else "oddrow"]
            self.stats_day_table.insert(
                "", "end", tags=tags,
                values=(day.date, day.contacts, _fmt(day.contact_min), _fmt(day.usable_min),
                        _fmt(day.capacity_mb, 0), _fmt(day.downloaded_mb, 0), _fmt(day.max_gap_min),
                        _fmt(day.on_board_mb, 0)),
            )
        for i, record in enumerate(result.passes):
            tags = ["evenrow" if i % 2 == 0 else "oddrow"]
            if record.usable_min is not None and record.usable_min == 0:
                tags.append("warn")
            self.stats_pass_table.insert(
                "", "end", tags=tags,
                values=(record.start.strftime("%Y-%m-%d %H:%M"), record.end.strftime("%H:%M"), record.stations,
                        _fmt(record.max_elevation_deg), _fmt(record.contact_min), _fmt(record.usable_min),
                        _fmt(record.capacity_mb, 0), _fmt(record.downloaded_mb, 0),
                        _fmt(record.min_margin_db, 2)),
            )

    # Categorical slots (validated: adjacent CVD ΔE >= 9, normal-vision >= 19.6) and inks.
    _STATS_SERIES = ("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948")
    _STATS_INK = {"primary": "#0b0b0b", "secondary": "#52514e", "muted": "#8a8984", "grid": "#e6e5e1"}

    _STATS_ALL_DAYS = "All days"
    # Product latency reference (pass_statistics) -> text of the selector.
    _PRODUCT_REFERENCES = {
        "data": "each datum's sensing",
        "start": "product sensing start",
        "end": "product sensing end",
    }

    def _redraw_statistics_plot(self) -> None:
        """Draw the plots of the last statistics again (e.g. for another day of the timeline)."""

        args = getattr(self, "_stats_plot_args", None)
        if args is not None and getattr(self, "stats_result", None) is not None:
            self._draw_statistics_plot(*args, keep_day=True)

    def _draw_statistics_plot(self, result, budget, keep_day: bool = False) -> None:
        """Contact timeline on top; data on board and latency (or gaps / per satellite) below."""

        from matplotlib.patches import Patch

        self._stats_plot_args = (result, budget)
        constellation = bool(getattr(result, "satellites", None))
        # The day selector: the whole period or one day (one row per satellite).
        days = [f"{d.date:%Y-%m-%d}" for d in result.days]
        if len(days) > 1:
            self.stats_day_combo.configure(values=[self._STATS_ALL_DAYS] + days, state="readonly")
            if not keep_day or self.stats_day_var.get() not in days:
                self.stats_day_var.set(self._STATS_ALL_DAYS)
            self.stats_day_hint_var.set("(the whole period, or one day in detail)")
        else:
            self.stats_day_combo.configure(values=[self._STATS_ALL_DAYS], state="disabled")
            self.stats_day_var.set(self._STATS_ALL_DAYS)
            self.stats_day_hint_var.set("(one day computed: nothing to choose)")
        chosen_day = self.stats_day_var.get()
        day_index = days.index(chosen_day) if chosen_day in days else None
        whole_period = constellation and len(days) > 1 and day_index is None

        for widget in self.stats_plot_frame.winfo_children():
            widget.destroy()
        ink = self._STATS_INK
        series = self._STATS_SERIES
        # Color follows the station (catalogue order), whatever the selection.
        station_color = {
            name: series[k % len(series)] for k, name in enumerate(calculations.GROUND_STATIONS)
        }

        fig = plt.figure(figsize=(12, 7.4), layout="constrained")
        grid = fig.add_gridspec(2, 2, height_ratios=(1.15, 1.0))
        ax_time = fig.add_subplot(grid[0, :])
        ax_left = fig.add_subplot(grid[1, 0])
        ax_right = fig.add_subplot(grid[1, 1])

        def _style(ax, title, ylabel=None, xlabel=None):
            ax.set_title(title, fontsize=9, loc="left", fontweight="bold", color=ink["primary"])
            if ylabel:
                ax.set_ylabel(ylabel, fontsize=8, color=ink["secondary"])
            if xlabel:
                ax.set_xlabel(xlabel, fontsize=8, color=ink["secondary"])
            ax.tick_params(axis="both", labelsize=7, colors=ink["secondary"], length=0)
            ax.grid(True, color=ink["grid"], linewidth=0.8)
            ax.set_axisbelow(True)
            for side in ("top", "right", "left"):
                ax.spines[side].set_visible(False)
            ax.spines["bottom"].set_color(ink["muted"])

        # 1. Contact timeline: one row per day (one satellite) or per satellite
        # (whole period, or the chosen day).
        passes = result.passes
        period_start = datetime.combine(result.days[0].date, datetime.min.time()) if result.days else None
        span_h = 24.0 * max(1, len(result.days)) if whole_period else 24.0
        if constellation:
            first_day = result.days[day_index or 0].date if result.days else None
            rows = [r["satellite"] for r in result.satellites]
            if whole_period:
                title = (f"Contacts from {result.days[0].date:%d %b} to {result.days[-1].date:%d %b %Y} (UTC), "
                         "one row per satellite")
            else:
                title = f"Contacts on {first_day:%d %b %Y} (UTC), one row per satellite"
        else:
            if day_index is not None:
                rows = [f"{result.days[day_index].date:%d %b}"]
                title = f"Contacts on {result.days[day_index].date:%d %b %Y} (UTC)"
            else:
                rows = [f"{d.date:%d %b}" for d in result.days][:31]
                title = "Contacts per day (UTC)" + (" — first 31 days" if len(result.days) > 31 else "")
        used = []
        for p in passes:
            label, stations = p.stations, p.stations
            if constellation:
                label, _, stations = p.stations.partition(": ")
                if first_day is None or (not whole_period and p.start.date() != first_day):
                    continue
            station = stations.split(" + ")[0] if stations else ""
            usable = p.usable_min is None or p.usable_min > 0
            color = station_color.get(station, series[0]) if usable else ink["muted"]
            if station and usable and station not in used:
                used.append(station)
            row = rows.index(label) if constellation else rows.index(f"{p.start:%d %b}") if f"{p.start:%d %b}" in rows else None
            if row is None:
                continue
            length_h = (p.end - p.start).total_seconds() / 3600
            if whole_period:
                start_h = (p.start.replace(tzinfo=None) - period_start).total_seconds() / 3600
                pieces = [(row, start_h, length_h)]
            else:
                start_h = p.start.hour + p.start.minute / 60 + p.start.second / 3600
                # A pass over midnight continues at the start of the next row.
                pieces = [(row, start_h, min(length_h, 24 - start_h))]
                if start_h + length_h > 24 and not constellation and row + 1 < len(rows):
                    pieces.append((row + 1, 0.0, start_h + length_h - 24))
            for r_, x0, w in pieces:
                # Over several days a pass is a thin bar: no white edge, which would hide it.
                ax_time.broken_barh([(x0, max(w, span_h / 1500))], (r_ - 0.36, 0.72), facecolors=color,
                                    edgecolor="white", linewidth=0 if whole_period else 0.5)
        pad = 0.5 if len(rows) > 2 else 1.5  # a single row keeps a normal bar height
        ax_time.set_ylim(len(rows) - 1 + pad, -pad)
        ax_time.set_yticks(range(len(rows)))
        ax_time.set_yticklabels(rows)
        ax_time.set_xlim(0, span_h)
        if whole_period:
            n = len(result.days)
            step = 1 if n <= 10 else 2 if n <= 20 else 7
            ax_time.set_xticks([24.0 * k for k in range(0, n + 1, step)])
            ax_time.set_xticklabels([f"{(period_start + timedelta(days=k)):%d %b}" for k in range(0, n + 1, step)])
            if n <= 10:
                ax_time.set_xticks([6.0 * k for k in range(4 * n + 1) if k % 4], minor=True)
                ax_time.tick_params(axis="x", which="minor", length=3, colors=ink["muted"])
        else:
            ax_time.set_xticks(range(0, 25, 2))
            ax_time.set_xticklabels([f"{h:02d}:00" for h in range(0, 25, 2)])
        _style(ax_time, title)
        ax_time.grid(False, axis="y")
        used.sort(key=lambda st: list(station_color).index(st) if st in station_color else len(station_color))
        handles = [Patch(color=station_color.get(st, series[0]), label=st) for st in used]
        if budget and any(p.usable_min == 0 for p in passes):
            handles.append(Patch(color=ink["muted"], label="No usable minute"))
        if handles:
            ax_time.legend(handles=handles, fontsize=7, loc="lower right", bbox_to_anchor=(1.0, 1.0),
                           ncol=len(handles), frameon=False, borderaxespad=0.2, labelcolor=ink["secondary"])

        n_days = max(1, len(result.days))

        def _sat_and_station(p):
            """(satellite, first station) of a pass."""
            if constellation:
                sat, _, stations = p.stations.partition(": ")
            else:
                sat, stations = "SAT", p.stations
            return sat, (stations.split(" + ")[0] if stations else "")

        def _gaps_panel(ax):
            # Time between two contacts of the same satellite (its revisit).
            by_sat: dict = {}
            for p in passes:
                by_sat.setdefault(_sat_and_station(p)[0], []).append(p)
            gaps = []
            for sat_passes in by_sat.values():
                sat_passes.sort(key=lambda p: p.start)
                gaps += [(b.start - a.end).total_seconds() / 60.0 for a, b in zip(sat_passes, sat_passes[1:])]
            if gaps:
                ax.hist(gaps, bins=min(30, max(5, len(gaps) // 4)), color=series[0], edgecolor="white")
                worst = max(gaps)
                ax.axvline(worst, color=ink["muted"], linestyle="--", linewidth=1)
                ax.annotate(f"longest {worst:.0f} min", (worst, 1), xycoords=("data", "axes fraction"),
                            xytext=(-4, -12), textcoords="offset points", ha="right", fontsize=7,
                            color=ink["primary"])
                ax.set_xlim(left=0)
            else:
                ax.text(0.5, 0.5, "Fewer than two contacts", ha="center", va="center",
                        transform=ax.transAxes, fontsize=8, color=ink["secondary"])
            _style(ax, "Gaps between contacts" + (" of each satellite" if constellation else ""),
                   "count", "gap [min]")
            ax.grid(False, axis="x")

        def _station_split_panel(ax):
            # Contact minutes per satellite (constellation) or per day, split by station.
            if constellation:
                rows_ = [r["satellite"] for r in result.satellites]
                key = lambda p: _sat_and_station(p)[0]  # noqa: E731
                scale = 1.0 / n_days
                unit, title_ = "min/day", "Contact time by station"
            else:
                rows_ = [f"{d.date:%d %b}" for d in result.days]
                key = lambda p: f"{p.start:%d %b}"  # noqa: E731
                scale = 1.0
                unit, title_ = "min", "Contact time by station"
            minutes = {(row, st): 0.0 for row in rows_ for st in station_color}
            for p in passes:
                row, st = key(p), _sat_and_station(p)[1]
                if (row, st) in minutes:
                    minutes[(row, st)] += p.contact_min * scale
            y = np.arange(len(rows_))
            left = np.zeros(len(rows_))
            for st in [st for st in station_color if any(minutes[(r, st)] for r in rows_)]:
                values = np.array([minutes[(r, st)] for r in rows_])
                ax.barh(y, values, 0.6, left=left, color=station_color[st], label=st,
                        edgecolor="white", linewidth=1)
                left += values
            if constellation:
                waiting = np.array([r["conflict_min_per_day"] for r in result.satellites])
                if waiting.any():
                    ax.barh(y, waiting, 0.6, left=left, color=ink["muted"], label="Waiting (stations busy)",
                            edgecolor="white", linewidth=1)
            ax.set_yticks(y)
            ax.set_yticklabels(rows_)
            ax.invert_yaxis()
            ax.legend(fontsize=7, loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=3, frameon=False,
                      labelcolor=ink["secondary"])
            _style(ax, title_, xlabel=unit)
            ax.grid(False, axis="y")

        # 2-3. With the memory model: data on board and latency; without it: gaps and station split.
        if result.on_board_series is not None:
            times, on_board = result.on_board_series
            ax_left.plot(times, on_board, color=series[0], linewidth=1.2)
            ax_left.fill_between(times, on_board, color=series[0], alpha=0.12, linewidth=0)
            peak = int(np.argmax(on_board))
            ax_left.plot([times[peak]], [on_board[peak]], "o", color=series[0], markersize=5,
                         markeredgecolor="white", markeredgewidth=1.5)
            ax_left.annotate(f"max {on_board[peak]:.0f} MB", (times[peak], on_board[peak]), xytext=(6, 4),
                             textcoords="offset points", fontsize=7, color=ink["secondary"])
            ax_left.set_ylim(bottom=0)
            ax_left.set_xlim(times[0], times[-1])
            locator = mdates.AutoDateLocator(maxticks=8)
            ax_left.xaxis.set_major_locator(locator)
            ax_left.xaxis.set_major_formatter(mdates.ConciseDateFormatter(locator))
            _style(ax_left, "Data on board" + (" (all satellites)" if constellation else ""), "MB")
        else:
            _gaps_panel(ax_left)

        if result.latency_chunks:
            top = max(hi for _bits, _lo, hi in result.latency_chunks) / 60.0
            grid_min = np.linspace(0.0, top, 200)
            share = [100.0 * (result.latency_fraction(m) or 0.0) for m in grid_min]
            ax_right.plot(grid_min, share, color=series[0], linewidth=2)
            required = result.summary.get("latency_requirement_min")
            if required is not None:
                percent = result.summary["latency_requirement_pct"]
                within = result.summary["latency_within_pct"]
                ok = result.summary.get("latency_requirement_met")
                ax_right.axvline(required, color=ink["muted"], linestyle="--", linewidth=1)
                ax_right.axhline(percent, color=ink["muted"], linestyle=":", linewidth=1)
                ax_right.plot([required], [within], "o", color=series[1], markersize=7,
                              markeredgecolor="white", markeredgewidth=1.5)
                ax_right.annotate(
                    f"{within:.0f}% within {required:g} min  ({'✓ met' if ok else f'✗ {percent:g}% required'})",
                    (required, within), xytext=(8, -14), textcoords="offset points", fontsize=7,
                    color=ink["primary"],
                )
            ax_right.set_ylim(0, 102)
            ax_right.set_xlim(0, top)
            _style(ax_right, "Data latency (share of the data on ground)", "% of data", "latency [min]")
        else:
            _station_split_panel(ax_right)

        canvas = FigureCanvasTkAgg(fig, master=self.stats_plot_frame)
        canvas.draw()
        canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        self.stats_figure = fig  # kept for the PDF report
        plt.close(fig)

    def _statistics_settings(self, inputs: dict) -> list:
        """The inputs of the last statistics, as (label, value) rows for the report."""

        rows = [
            ("Satellite", self.current_sat.name if self.current_sat else "TLE of the Orbit & Passes tab"),
            ("Satellites", f"{len(inputs['constellation'])} (whole constellation)" if inputs["constellation"] else "1"),
            ("Analysis period", f"{inputs['start']:%Y-%m-%d} 00:00 to "
                                f"{inputs['start'] + timedelta(days=inputs['days']):%Y-%m-%d} 00:00 UTC "
                                f"({inputs['days']} day(s), {float(inputs.get('step_s') or link_core.STEP_S):g} s step)"),
            ("Orbit epoch", self._orbit_epoch_text(inputs["tle"][0]) or "–"),
            ("Ground stations", ", ".join(
                st.name + (
                    f" ({calculations.GROUND_STATION_ANTENNAS[st.name]} antennas"
                    + ("" if inputs.get("use_backups") else ", 1 used") + ")"
                    if calculations.GROUND_STATION_ANTENNAS.get(st.name, 1) > 1 else ""
                )
                for st in inputs["stations"])),
            ("Antennas used", "all, backups included" if inputs.get("use_backups") else "one per site"),
            ("Minimum elevation", f"{inputs['min_el']:g}° (from {inputs.get('min_el_source', 'Orbit & Passes')}; "
                                  "and the horizon masks)"),
        ]
        budget = inputs["budget"]
        if budget:
            rows += [
                ("Required Eb/No / margin", f"{budget['required_ebno']:g} dB / {budget['required_margin']:g} dB"),
                ("Information bit rate", f"{budget['info_bitrate_bps'] / 1e6:.3f} Mbps"),
            ]
            if budget["flows_kbps"]:
                rows.append(("On-board data", " + ".join(f"{k} {v:g} kbps" for k, v in budget["flows_kbps"].items())))
            if budget.get("realtime_kbps"):
                rows.append(("Real-time TM", f"{budget['realtime_kbps']:g} kbps during the passes"))
            if budget["latency_requirement"]:
                minutes, percent = budget["latency_requirement"]
                rows.append(("Latency requirement", f"{percent:g} % of the data within {minutes:g} min"))
            if budget.get("memory_bits"):
                rows.append(("On-board memory", f"{budget['memory_bits'] / 8e9:g} GB per satellite"))
            rows.append(("Minimum pass duration", f"{budget['min_pass_s'] / 60:g} min"))
            rows.append(("Latency counted", "at the end of each pass (dump complete)"
                         if inputs.get("latency_at_pass_end") else "when each bit comes down"))
            if budget.get("product_s"):
                rows.append(("Ground products", f"{budget['product_s'] / 60:g} min of on-board data, latency "
                             f"from {self._PRODUCT_REFERENCES[budget['product_reference']]}"))
            if inputs["constellation"]:
                rows.append(("Antenna setup", f"{budget['setup_s'] / 60:g} min"))
        else:
            rows.append(("Link budget", "none: contact analysis only"))
        return rows

    def _statistics_parameters(self) -> dict:
        """The Statistics inputs as parameters.json keys (those given)."""

        values: dict = {}
        flows = {}
        for key, var in (
            ("instruments", self.stats_instrument_var),
            ("hktm", self.stats_hktm_var),
            ("other", self.stats_other_var),
            ("realtime", self.stats_realtime_var),
        ):
            try:
                flows[key] = float(var.get()) if var.get().strip() else None
            except ValueError:
                flows[key] = None
        if any(value is not None for value in flows.values()):
            values["downlink_data_kbps"] = flows
        for key, var in (("antenna_setup_min", self.stats_setup_var), ("min_pass_min", self.stats_min_pass_var),
                         ("memory_gb", self.stats_memory_var), ("product_length_min", self.stats_product_var)):
            try:
                if var.get().strip():
                    values[key] = float(var.get())
            except ValueError:
                pass
        values["latency_at_pass_end"] = bool(self.stats_pass_end_var.get())
        values["product_latency_reference"] = {text: key for key, text in self._PRODUCT_REFERENCES.items()}.get(
            self.stats_product_ref_var.get(), "data")
        network = [self.stats_station_list.get(i) for i in self.stats_station_list.curselection()]
        if network:
            values["statistics_stations"] = network
        try:
            values["statistics_days"] = int(self.stats_days_var.get().strip())
        except ValueError:
            pass
        try:
            if self.stats_min_el_var.get().strip():
                values["statistics_min_elevation_deg"] = float(self.stats_min_el_var.get().strip().replace(",", "."))
        except ValueError:
            pass
        try:
            latency = {
                "minutes": float(self.stats_latency_var.get()) if self.stats_latency_var.get().strip() else None,
                "percent": float(self.stats_latency_pct_var.get())
                if self.stats_latency_pct_var.get().strip() else None,
            }
        except ValueError:
            latency = {"minutes": None}
        if latency.get("minutes") is not None:
            values["latency_requirement"] = latency
        return values

    def _statistics_source_text(self) -> str:
        path = self.current_param_file
        return f"Mission values: {path}" if path else "Mission values: none (no parameters file loaded)"

    def save_statistics_to_mission(self) -> None:
        """Write the Statistics inputs into the parameters file of the selected mission."""

        path = self.current_param_file
        if not path:
            path = filedialog.asksaveasfilename(
                title="Save Statistics Values", defaultextension=".json",
                filetypes=[("JSON Files", "*.json"), ("All Files", "*.*")],
            )
            if not path:
                return
        try:
            payload = {}
            if os.path.exists(path):
                with open(path, encoding="utf-8") as f:
                    payload = json.load(f)
            for key in ("downlink_data_kbps", "latency_requirement", "antenna_setup_min", "min_pass_min",
                        "memory_gb", "statistics_stations", "product_length_min", "statistics_days",
                        "statistics_min_elevation_deg"):
                payload.pop(key, None)  # cleared fields are removed from the file
            payload.update(self._statistics_parameters())
            self._write_parameters(path, payload)
        except Exception as exc:
            messagebox.showerror("Save Statistics Values", f"Could not save: {exc}")
            return
        self.current_param_file = os.path.abspath(path)
        self.stats_source_var.set(f"Mission values saved to {self.current_param_file}")

    def reload_statistics_from_mission(self) -> None:
        if self.current_param_file and os.path.exists(self.current_param_file):
            self._apply_parameters_file(self.current_param_file)
            self.stats_source_var.set(self._statistics_source_text())

    def _choose_report_sections(self, fmt: str):
        """Ask which sections of the statistics report to export; the set of keys, or None when cancelled."""
        chosen = getattr(self, "_export_sections", None) or set(statistics_report.ALL_SECTIONS)
        dialog = tk.Toplevel(self.root)
        dialog.title(f"Export {fmt}")
        dialog.transient(self.root)
        dialog.resizable(False, False)
        ttk.Label(dialog, text="Sections to export:").pack(anchor="w", padx=14, pady=(12, 4))
        has_interference = bool((getattr(self, "stats_inputs", None) or {}).get("interference"))
        variables = {}
        for key, title in statistics_report.SECTIONS:
            label = title
            if key == "interference":
                label += " (with the 3D view of each pass)" if fmt == "HTML" else ""
                if not has_interference:
                    label += " – no interferer"
            if key == "passes" and fmt == "PDF":
                label += " (first 400; all in HTML and CSV)"
            variables[key] = tk.BooleanVar(value=key in chosen)
            ttk.Checkbutton(dialog, text=label, variable=variables[key]).pack(anchor="w", padx=22)
        answer = {"sections": None}

        def _all(value: bool) -> None:
            for var in variables.values():
                var.set(value)

        def _ok() -> None:
            picked = {key for key, var in variables.items() if var.get()}
            if not picked:
                messagebox.showwarning(f"Export {fmt}", "Choose at least one section.", parent=dialog)
                return
            answer["sections"] = picked
            dialog.destroy()

        links = ttk.Frame(dialog)
        links.pack(anchor="w", padx=14, pady=(6, 0))
        ttk.Button(links, text="All", width=6, command=lambda: _all(True)).pack(side=tk.LEFT)
        ttk.Button(links, text="None", width=6, command=lambda: _all(False)).pack(side=tk.LEFT, padx=(4, 0))
        row = ttk.Frame(dialog)
        row.pack(fill=tk.X, padx=14, pady=12)
        ttk.Button(row, text="Cancel", command=dialog.destroy).pack(side=tk.RIGHT)
        ttk.Button(row, text="Export...", style="Accent.TButton", command=_ok).pack(side=tk.RIGHT, padx=(0, 6))
        dialog.bind("<Return>", lambda _e: _ok())
        dialog.bind("<Escape>", lambda _e: dialog.destroy())
        dialog.grab_set()
        self.root.wait_window(dialog)
        if answer["sections"] is not None:
            self._export_sections = answer["sections"]
        return answer["sections"]

    def _interference_views(self, inputs) -> list:
        """The 3D view of each pass listed in the Interference section of the report (same order), as plain data."""
        records = getattr(self, "_interference_records", {})
        iids = getattr(self, "_interference_report_iids", [])
        if not inputs.get("interference") or not records:
            return []
        try:
            i_az, i_el, half_width = self._interferer_position()
            model, taper, floor = self._ground_pattern()
        except ValueError:
            return []
        station = inputs["interference"][0]
        diameter, freq, peak, _source = self._ground_antenna(station)
        step_s = float(inputs.get("step_s") or link_core.STEP_S)
        edge = float(calculations.ground_pattern_main_lobe_edge_deg(peak, diameter, freq, model, taper))
        angles = np.unique(np.concatenate([np.linspace(0.0, 10.0, 201), np.geomspace(10.0, 180.0, 200)]))
        gains = np.asarray(calculations.ground_pattern_gain_dbi(angles, peak, diameter, freq, model, taper, floor),
                           dtype=float)
        curve = {"angles": [round(float(a), 3) for a in angles], "gains": [round(float(g), 2) for g in gains]}
        views = []
        for iid in iids:
            record = records.get(iid)
            if record is None or record.azimuth_deg is None or len(record.azimuth_deg) == 0:
                views.append(None)
                continue
            az = np.asarray(record.azimuth_deg, dtype=float)
            el = np.asarray(record.elevation_deg, dtype=float)
            moments = [record.start + timedelta(seconds=k * step_s) for k in range(len(az))]
            track = None
            if self._interferer_kind() == "leo":
                try:
                    p_az, p_el = self._interferer_track([_utc(t) for t in moments])
                except ValueError:
                    views.append(None)
                    continue
                sep = np.where(p_el > 0.0, calculations.angular_separation_deg(el, az, p_el, p_az), np.nan)
                track = {"iaz": [round(float(v), 2) for v in p_az], "iel": [round(float(v), 2) for v in p_el]}
            else:
                sep = np.asarray(calculations.angular_separation_deg(el, az, i_el, i_az), dtype=float)
            gain = np.asarray(calculations.ground_pattern_gain_dbi(np.nan_to_num(sep, nan=180.0), peak, diameter,
                                                                   freq, model, taper, floor), dtype=float)
            times = [f"{t:%Y-%m-%d %H:%M:%S}" for t in moments]
            below = np.isnan(sep)
            views.append({
                "label": f"{record.satellite} over {record.station}, {record.start:%Y-%m-%d %H:%M}–{record.end:%H:%M} UTC"
                         f" · max degradation {record.max_degradation_db:.1f} dB, {record.lost_min:.1f} min lost",
                "station": record.station, "times": times,
                "az": [round(float(v), 2) for v in az], "el": [round(float(v), 2) for v in el],
                "sep": [None if b else round(float(v), 2) for v, b in zip(sep, below)],
                "gain": [None if b else round(float(v), 2) for v, b in zip(gain, below)],
                "interferer": None if track else {"az": round(i_az, 2), "el": round(i_el, 2)},
                "half_width": half_width, "main_edge": edge, "peak": peak,
                "model": calculations.ground_pattern_name(model).removeprefix("ITU-R "),
                "curve": curve, **(track or {}),
            })
        return views

    def _statistics_report_context(self, inputs, figure_png):
        name = self.current_sat.name if self.current_sat else "Satellite"
        return statistics_report.StatisticsReportContext(
            title=f"{name} – Contact and Data Statistics",
            period=self.stats_status_var.get().split("  ·  exported")[0],
            settings=self._statistics_settings(inputs),
            summary_lines=[line for line in self.stats_summary_var.get().splitlines() if line.strip()],
            figure_png=figure_png,
            logo_path=_asset_path(LOGO_FILE),
            project=self.project_var.get().strip(),
            app_version=APP_VERSION,
            **self._interference_report(inputs),
        )

    def export_statistics_pdf(self) -> None:
        self._export_statistics_report("PDF")

    def export_statistics_html(self) -> None:
        self._export_statistics_report("HTML")

    def _export_statistics_report(self, fmt: str) -> None:
        result = getattr(self, "stats_result", None)
        inputs = getattr(self, "stats_inputs", None)
        if result is None or inputs is None:
            return
        sections = self._choose_report_sections(fmt)
        if not sections:
            return
        ext = fmt.lower()
        project = _project_slug(self.project_var.get()) if self.project_var.get().strip() else "statistics"
        path = filedialog.asksaveasfilename(
            title="Export Statistics Report",
            defaultextension=f".{ext}",
            initialfile=f"{project}_statistics.{ext}",
            filetypes=[(f"{fmt} Files", f"*.{ext}"), ("All Files", "*.*")],
        )
        if not path:
            return
        import tempfile

        figure_png = None
        try:
            if "plots" in sections and getattr(self, "stats_figure", None) is not None:
                handle, figure_png = tempfile.mkstemp(suffix=".png")
                os.close(handle)
                self.stats_figure.savefig(figure_png, dpi=150)
            context = self._statistics_report_context(inputs, figure_png)
            if fmt == "HTML":
                html_report.build_statistics_report_html(
                    path, result, context, sections=sections,
                    passes3d=self._interference_views(inputs) if "interference" in sections else None)
            else:
                statistics_report.build_statistics_report_pdf(path, result, context, sections=sections)
        except Exception as exc:
            messagebox.showerror("Export Statistics Report", f"Could not write the report: {exc}")
            return
        finally:
            if figure_png and os.path.exists(figure_png):
                os.remove(figure_png)
        self.stats_status_var.set(self.stats_status_var.get().split("  ·  exported")[0] + f"  ·  exported to {path}")

    def export_statistics_csv(self) -> None:
        result = getattr(self, "stats_result", None)
        if result is None:
            return
        project = _project_slug(self.project_var.get()) if self.project_var.get().strip() else "statistics"
        path = filedialog.asksaveasfilename(
            title="Export Statistics",
            defaultextension=".csv",
            initialfile=f"{project}_statistics.csv",
            filetypes=[("CSV Files", "*.csv"), ("All Files", "*.*")],
        )
        if not path:
            return
        try:
            with open(path, "w", newline="", encoding="utf-8") as f:
                writer = csv.writer(f)
                writer.writerow(["Project", self.project_var.get().strip()])
                writer.writerow(["Period", self.stats_status_var.get()])
                writer.writerow(["Summary"])
                for key, value in result.summary.items():
                    writer.writerow([key, value])
                writer.writerow([])
                writer.writerow(["Date", "Contacts", "Contact [min]", "Usable [min]", "Capacity [MB]",
                                 "Downloaded [MB]", "Max Gap [min]", "On Board [MB]"])
                for d in result.days:
                    writer.writerow([d.date, d.contacts, d.contact_min, d.usable_min, d.capacity_mb,
                                     d.downloaded_mb, d.max_gap_min, d.on_board_mb])
                writer.writerow([])
                writer.writerow(["Start (UTC)", "End (UTC)", "Stations", "Max El [deg]", "Contact [min]",
                                 "Usable [min]", "Capacity [MB]", "Downloaded [MB]", "Min Margin [dB]"])
                for p in result.passes:
                    writer.writerow([p.start.isoformat(), p.end.isoformat(), p.stations, p.max_elevation_deg,
                                     p.contact_min, p.usable_min, p.capacity_mb, p.downloaded_mb, p.min_margin_db])
                inputs = getattr(self, "stats_inputs", None) or {}
                if inputs.get("interference"):
                    writer.writerow([])
                    writer.writerow(self._interference_summary(inputs))
                    writer.writerow(["Satellite", "Station", "Start (UTC)", "End (UTC)", "Max El [deg]",
                                     "Min Separation [deg]", "Max Degradation [dB]", "Usable without [min]",
                                     "Usable with [min]", "Lost [min]", "Min Margin without [dB]",
                                     "Min Margin with [dB]"])
                    for p in sorted(inputs.get("interference_log") or [], key=lambda p: p.start):
                        writer.writerow([p.satellite, p.station, p.start.isoformat(), p.end.isoformat(),
                                         round(p.max_elevation_deg, 2), round(p.min_separation_deg, 2),
                                         round(p.max_degradation_db, 2), p.usable_without_min, p.usable_with_min,
                                         p.lost_min, round(p.min_margin_without_db, 2),
                                         round(p.min_margin_with_db, 2)])
        except OSError as exc:
            messagebox.showerror("Export Statistics", f"Could not write the file: {exc}")
            return
        self.stats_status_var.set(self.stats_status_var.get() + f"  ·  exported to {path}")

    # ------------------------------------------------------------------
    # Main Analysis Function
    # ------------------------------------------------------------------

    def run_analysis(self, keep_selection: bool = False):
        """Run the pass analysis of the date with the inputs of the window.

        Propagates the orbit over the day (30 s step), finds the contacts
        (above the minimum elevation and the station's horizon mask) and,
        for a satellite with link budget parameters, computes the link
        budget along the passes (:mod:`link_core`). The results go to
        :attr:`df_all` and :attr:`contact_windows` and are shown.
        """

        # Taken first: regenerating a synthetic TLE below clears the contact table.
        previous = self.contact_listbox.curselection() if keep_selection else ()
        if self.current_sat is not None and self.current_sat.custom_orbit:
            # The synthetic TLE has its epoch at the analysed day.
            if not self.generate_custom_tle():
                return
        tle1 = self.tle1_entry.get().strip()
        tle2 = self.tle2_entry.get().strip()
        gs_name = self.gs_var.get()
        date_str = self.date_entry.get().strip()
        if not all([tle1, tle2, gs_name, date_str]):
            messagebox.showerror("Error", "All TLE, Ground Station, and Date fields must be filled.")
            return
        try:
            obs_date = datetime.strptime(date_str, "%Y-%m-%d").replace(tzinfo=timezone.utc)
        except ValueError:
            messagebox.showerror("Error", "Invalid date format. Please use YYYY-MM-DD.")
            return
        try:
            station = self._station(gs_name)
            link = self._link_inputs() if self.link_budget_enabled else None
            interference = self._interference() if link is not None else None
            analysis = link_core.PassAnalysis((tle1, tle2), station, link, self._min_elevation(),
                                              interference=interference)
        except ValueError as exc:
            messagebox.showerror("Input Error", str(exc))
            return
        except Exception as exc:
            messagebox.showerror("TLE Error", f"Invalid TLE data: {exc}.")
            return

        self._sim_inputs = ((tle1, tle2), obs_date)
        self._step_s = analysis.step_s
        try:
            self.df_all = analysis.day(obs_date)
            self._analysis = analysis
            self._compute_simultaneous()
            self.contact_windows = self._contact_windows()
            self.atm_label_var.set(analysis.atmosphere_summary() if link else "")
        except ValueError as exc:
            messagebox.showerror("Input Error", str(exc))
            return
        self.display_contacts(self.contact_windows)
        owner = self.tle_owner_var.get().split(" – ")[0].split(" (NORAD")[0]
        self._analysed_owner = owner
        self.contact_title_var.set(f"Contact Windows (UTC Time) – {owner} over {self.gs_var.get()}, "
                                   f"{obs_date:%Y-%m-%d}")
        if not self.link_budget_enabled:
            self.selected_pass_var.set(
                f"{len(self.contact_windows)} passes above the minimum elevation and the horizon mask "
                "(contact analysis only)"
                if self.contact_windows
                else "no pass above the minimum elevation on this date"
            )
        elif self.contact_windows:
            index = previous[0] if previous and previous[0] < len(self.contact_windows) else 0
            self.contact_listbox.selection_set(index)
            self.on_contact_select(None)
        else:
            self.clear_plot_and_table()
            self.selected_pass_var.set("no pass above the minimum elevation on this date")

        self.analysis_needs_refresh = False
        self.start_refresh_button.config(style="TButton")
        if self.link_budget_enabled:
            self.recalc_button.config(state="!disabled")

    def _compute_simultaneous(self) -> None:
        """Visibility of the satellite from the station of 'Simultaneous with station' (None without one)."""
        self.sim_visible = None
        name = self.sim_station_var.get()
        if name == SIM_NONE or self._sim_inputs is None:
            self.contact_listbox.show_column("sim", False)
            return
        tle, obs_date = self._sim_inputs
        text = self._sim_el_entry.get().strip()
        try:
            min_el = float(text) if text else self._min_elevation()
        except ValueError:
            raise ValueError(f"Elevation of the simultaneous station: '{text}' is not a number.") from None
        other = link_core.PassAnalysis(tle, self._station(name), None, min_el, self._step_s)
        frame = other.day(obs_date)
        self.sim_visible = pd.Series(frame["Visible"].to_numpy(dtype=bool), index=frame["Time (UTC)"])
        self.contact_listbox.show_column("sim", True, f"With {name} [min]")

    def _simultaneous_changed(self, _event=None) -> None:
        """New station for 'Simultaneous with station': recompute the common minutes, keep the selection."""
        if self.df_all.empty or self._sim_inputs is None:
            return
        try:
            self._compute_simultaneous()
        except ValueError as exc:
            messagebox.showerror("Simultaneous with station", str(exc))
            return
        selected = self.contact_listbox.curselection()
        before = list(self.contact_windows)
        self.contact_windows = self._contact_windows()
        self.display_contacts(self.contact_windows)
        if not self.contact_windows:
            self.clear_plot_and_table()
            self.clear_uplink_table()
            self.selected_pass_var.set("no pass in common with " + self.sim_station_var.get()
                                       if self.sim_common_var.get() else NO_PASS_SELECTED)
            return
        index = selected[0] if selected and selected[0] < len(self.contact_windows) else 0
        self.contact_listbox.selection_set(index)
        if self.link_budget_enabled and (self.contact_windows != before or not selected):
            self.on_contact_select(None)  # the passes changed: show the one selected now

    def _contact_windows(self) -> list:
        """Contact windows of the day; with 'Analyse the common minutes only', only the minutes in which the
        satellite also sees the station of 'Simultaneous with station'."""
        if not self.sim_common_var.get() or self.sim_visible is None:
            return self._analysis.contacts(self.df_all)
        frame = self.df_all[["Time (UTC)"]].copy()
        common = self.df_all["Time (UTC)"].map(self.sim_visible).fillna(False).astype(bool)
        frame["Visible"] = self.df_all["Visible"].astype(bool) & common
        return self._analysis.contacts(frame)

    def _station(self, gs_name: str) -> "link_core.Station":
        """The ground station of the analysis: catalogue position, diameter and horizon mask."""

        if gs_name not in calculations.GROUND_STATIONS:
            raise ValueError("Select a valid ground station.")
        lat, lon, alt_m = calculations.GROUND_STATIONS[gs_name]
        d_text = self.d_gs_entry.get().strip()
        d_gs = calculations.GROUND_STATION_DIAMETERS.get(gs_name) or (float(d_text) if d_text else 3.0)
        _path, mask = self._station_mask(gs_name)
        return link_core.Station(gs_name, lat, lon, alt_m, d_gs=d_gs, mask=mask, **link_core.station_gt_fields(gs_name))

    def _link_inputs(self) -> "link_core.LinkInputs":
        """The link budget inputs of the Downlink and Uplink tabs (and of the static tabs they use).

        Raises ValueError naming the field that is not valid.
        """

        def _required(entry, label):
            text = entry.get().strip()
            try:
                return float(text)
            except ValueError:
                raise ValueError(f"'{label}' is {'empty' if not text else 'not a number'}.") from None

        def _optional(entry, label):
            return _required(entry, label) if entry is not None and entry.get().strip() else None

        bitrate = _required(self.bitrate_entry, "Coded Bit Rate [Mbps]") * 1e6
        uplink = None
        ul_freq = _optional(self.uplink_freq_entry, "Uplink Frequency [GHz]")
        eirp_gs = _optional(self.eirp_gs_entry, "EIRP GS [dBW]")
        gt_sat = _optional(self.gt_sat_entry, "G/T SAT [dB/K]")
        if ul_freq is not None and eirp_gs is not None and gt_sat is not None:
            ul_bitrate = _optional(self.uplink_bitrate_entry, "Uplink Bit Rate [Mbps]")
            uplink = link_core.UplinkInputs(
                freq_ghz=ul_freq,
                eirp_gs=eirp_gs,
                gt_sat=gt_sat,
                demod_loss=_optional(self.demod_loss_ul_entry, "Demodulator Loss SAT [dB]"),
                other_att=_optional(self.other_att_ul_entry, "Uplink Other Attenuations [dB]"),
                bitrate_bps=ul_bitrate * 1e6 if ul_bitrate is not None else None,
                overhead=_optional(self.uplink_overhead_entry, "Uplink Overhead"),
            )
        pfd_low = pfd_high = bandwidth = None
        self.pfd_note = ""
        provider = self._static_lb_loss_providers.get(calculations.FIXED_LINK_BUDGET_SECTIONS["downlink"])
        try:
            static_values = provider() if provider else None
        except ValueError:
            static_values = None
        rolloff = _optional(self.rolloff_entry, "Roll-off Factor")
        spectral_eff = _optional(self.spectral_eff_entry, "Spectral Efficiency [bps/Hz]")
        if static_values and static_values.get("pfd_limit") is not None:
            if rolloff is not None and spectral_eff:
                pfd_low, pfd_high = static_values["pfd_limit"], static_values.get("pfd_limit_high")
                bandwidth = bitrate * (1 + rolloff) / spectral_eff
            else:
                self.pfd_note = "PFD not checked: set Roll-off and Spectral Efficiency."
        else:
            self.pfd_note = "PFD not checked: no PFD limit in the Static LB · Downlink tab."
        ref_diameter = self.gt_ref_diameter_entry.get().strip()
        return link_core.LinkInputs(
            freq_ghz=_required(self.freq_entry, "Frequency [GHz]"),
            link_availability_pct=_required(self.LA_entry, "Link Availability [%]"),
            eirp_sat=_required(self.eirp_sat_entry, "EIRP SAT [dBW]"),
            gt_gs=_required(self.gt_gs_entry, "G/T GS [dB/K]"),
            demod_loss=_required(self.demod_loss_entry, "Demodulator Loss [dB]"),
            bitrate_bps=bitrate,
            overhead=_required(self.overhead_entry, "Overhead (coded / info)"),
            other_att=_optional(self.other_att_entry, "Other Attenuations [dB]") or 0.0,
            cio_db=_optional(self.CIo_entry, "C/Io [dBHz]"),
            scintillation=self.scint_var.get(),
            gt_ref_diameter_m=float(ref_diameter) if ref_diameter else None,
            gt_model=self._gt_model(),
            loss_kwargs=self._pass_loss_settings(),
            uplink=uplink,
            pfd_limit_low=pfd_low,
            pfd_limit_high=pfd_high,
            occupied_bandwidth_hz=bandwidth,
            sun_noise=self.sun_noise_var.get(),
            solar_flux_sfu=_optional(self.solar_flux_entry, "Solar Flux [sfu]"),
        )

    # ------------------------------------------------------------------
    # Recalculate Link Budget Function
    # ------------------------------------------------------------------

    def recalculate_link_budget(self):
        """Recompute the link budget of the day with the current parameters, keeping the selected pass."""

        if not self.link_budget_enabled:
            return
        if self.df_all.empty:
            messagebox.showwarning("Warning", "Please generate passes first.")
            return
        if self.analysis_needs_refresh:
            messagebox.showwarning("Warning", "Please refresh the analysis first.")
            return
        self.run_analysis(keep_selection=True)

    # ------------------------------------------------------------------
    # Plot / table rendering
    # ------------------------------------------------------------------

    def clear_plot_and_table(self):
        for widget in self.plot_frame.winfo_children():
            widget.destroy()
        for widget in self.table_frame.winfo_children():
            widget.destroy()

    def display_contacts(self, contacts):
        self.contact_listbox.delete(0, tk.END)
        filtered_contacts = []
        for contact in contacts:
            if len(contact) == 3:
                start, end, pass_direction = contact
            else:
                start, end = contact
                pass_direction = "A"
            if not self.df_all.empty:
                mask = (self.df_all["Time (UTC)"] >= start) & (self.df_all["Time (UTC)"] <= end)
                df_segment = self.df_all[mask]
                if (
                    not df_segment.empty
                    and (
                        "Min Elevation (°)" not in df_segment
                        or (df_segment["Elevation (°)"] >= df_segment["Min Elevation (°)"]).any()
                    )
                ):
                    filtered_contacts.append((start, end, pass_direction))
        self.contact_windows = filtered_contacts
        df = self.df_all
        for i, (start, end, pass_direction) in enumerate(self.contact_windows):
            mask = (df["Time (UTC)"] >= start) & (df["Time (UTC)"] <= end)
            in_contact = mask & df["Visible"] if "Visible" in df else mask
            if not in_contact.any():
                in_contact = mask
            max_elevation = df.loc[mask, "Elevation (°)"].max()
            minutes = (end - start).total_seconds() / 60.0
            text = (
                f"Contact {i+1}: {start.strftime('%H:%M:%S')} - {end.strftime('%H:%M:%S')} ({pass_direction})"
                f"  ·  {minutes:.1f} min  ·  max El {max_elevation:.1f}°"
            )
            azimuth = "–"
            if "Azimuth (°)" in df.columns:
                seen = df.loc[in_contact]
                az_start = seen["Azimuth (°)"].iloc[0]
                az_top = seen.loc[seen["Elevation (°)"].idxmax(), "Azimuth (°)"]
                az_end = seen["Azimuth (°)"].iloc[-1]
                azimuth = "  →  ".join(f"{az:.0f}° {_compass(az)}" for az in (az_start, az_top, az_end))
                text += f"  ·  Az {az_start:.0f}° → {az_end:.0f}°"
            notes, tag = [], ""
            if "PFD Margin (dB)" in df.columns:
                pfd_margin = df.loc[mask, "PFD Margin (dB)"].min()
                if pfd_margin < 0:
                    notes.append(f"✗ PFD limit exceeded by {-pfd_margin:.1f} dB")
                    tag = "bad"
            if "Sun Noise (dB)" in df.columns and df.loc[in_contact, "Sun Noise (dB)"].max() >= 0.5:
                worst = df.loc[in_contact, "Sun Noise (dB)"].idxmax()
                notes.append(f"☀ Sun noise up to {df.at[worst, 'Sun Noise (dB)']:.1f} dB at "
                             f"{df.at[worst, 'Time (UTC)']:%H:%M:%S}")
                tag = tag or "warn"
            elif "Sun Noise (dB)" not in df.columns and "Sun Separation (°)" in df.columns:
                closest = df.loc[in_contact, "Sun Separation (°)"].min()
                if closest < 5.0:
                    notes.append(f"☀ Sun {closest:.1f}° from the satellite")
                    tag = tag or "warn"
            if "Interference (dB)" in df.columns and df.loc[in_contact, "Interference (dB)"].max() >= 0.5:
                worst = df.loc[in_contact, "Interference (dB)"].idxmax()
                notes.append(f"⚡ Interference up to {df.at[worst, 'Interference (dB)']:.1f} dB at "
                             f"{df.at[worst, 'Time (UTC)']:%H:%M:%S}")
                tag = tag or "warn"
            doppler = "–"
            if "Doppler Rate (Hz/s)" in df.columns:
                shift = df.loc[in_contact, "Doppler Shift (kHz)"].abs().max()
                rate = df.loc[in_contact, "Doppler Rate (Hz/s)"].abs().max()
                doppler = f"±{shift:.1f} / {rate:.0f}"
            simultaneous = "–"
            if self.sim_visible is not None:
                common = df.loc[in_contact & df["Time (UTC)"].map(self.sim_visible).fillna(False).astype(bool),
                                "Time (UTC)"]
                if common.empty:
                    simultaneous = "0"
                else:
                    shared = len(common) * self._step_s / 60.0
                    simultaneous = f"{shared:.1f}  ({common.iloc[0]:%H:%M}–{common.iloc[-1]:%H:%M})"
                    text += f"  ·  {shared:.1f} min with {self.sim_station_var.get()}"
            values = (i + 1, start.strftime("%H:%M:%S"), end.strftime("%H:%M:%S"),
                      {"A": "Asc.", "D": "Desc."}.get(pass_direction, pass_direction), f"{minutes:.1f}",
                      f"{max_elevation:.1f}", azimuth, doppler, simultaneous)
            self.contact_listbox.insert(tk.END, values, text, tag, "\n".join(notes))
        self._draw_skyplot()

    # ------------------------------------------------------------------
    # Sky plot (polar azimuth / elevation) next to the contact table
    # ------------------------------------------------------------------

    def _build_skyplot(self, master) -> None:
        """Small polar plot of the passes of the day, with the buttons to save it and to see it in 3D."""

        box = ttk.Frame(master)
        box.grid(row=0, column=1, rowspan=2, sticky="n", padx=(12, 0))
        self.skyplot_fig = Figure(figsize=(2.9, 3.1), dpi=90)
        self.skyplot_canvas = FigureCanvasTkAgg(self.skyplot_fig, master=box)
        widget = self.skyplot_canvas.get_tk_widget()
        widget.pack()
        _add_tooltip(
            widget,
            "Sky plot of the station: azimuth around (North up, clockwise), elevation from the edge (0°) to the "
            "centre (90°). Grey: the other passes of the day; blue: the selected pass (o start, ▲ end). Shaded: "
            "below the minimum elevation or the horizon mask. Interferer: red ×, its zone dashed; passes entering "
            "the zone in red, the closest point of the selected pass marked with its azimuth and elevation.",
        )
        buttons = ttk.Frame(box)
        buttons.pack(pady=(4, 0))
        ttk.Button(buttons, text="Save Sky Plot...", command=self.save_skyplot).pack(side=tk.LEFT)
        beam_button = ttk.Button(buttons, text="3D Beam View", command=self.show_beam_3d)
        beam_button.pack(side=tk.LEFT, padx=(6, 0))
        _add_tooltip(beam_button, "The selected pass in 3D around the station: the ground antenna beam following "
                                  "the satellite (time slider) and, when enabled, the interferer and its zone.")

    def _build_interferer(self, master) -> None:
        """Interferer panel under the contact table: one switch, its station, where it is, how strong it is."""

        frame = ttk.LabelFrame(master, text="Interferer", padding=8)
        frame.grid(row=1, column=0, sticky="new", pady=(10, 0))
        self.interferer_frame = frame
        inputs = ttk.Frame(frame)
        inputs.pack(fill=tk.X)
        self.interferer_var = tk.BooleanVar(value=False)
        check = ttk.Checkbutton(inputs, text="Active", variable=self.interferer_var,
                                command=self._interferer_changed)
        check.pack(side=tk.LEFT, padx=(0, 14))
        _add_tooltip(check, "The one switch of the interferer: shown in the sky plot and the 3D Beam View, and, with "
                            "I0, added to the downlink budget (Downlink tab) and to the statistics of its station. "
                            "Also in the Downlink tab and shown in the header.")
        ttk.Label(inputs, text="Station").pack(side=tk.LEFT, padx=(0, 4))
        self.interferer_station_var = tk.StringVar(value="")
        self.interferer_station_combo = ttk.Combobox(inputs, textvariable=self.interferer_station_var,
                                                     state="readonly", width=16,
                                                     values=list(calculations.GROUND_STATIONS))
        self.interferer_station_combo.pack(side=tk.LEFT, padx=(0, 14))
        self.interferer_station_combo.bind("<<ComboboxSelected>>", lambda _e: self._interferer_station_changed())
        _add_tooltip(self.interferer_station_combo,
                     "Ground station that sees the interferer. The pass analysis includes it when this station is "
                     "the one analysed; the statistics at this station.")
        ttk.Label(inputs, text="Type").pack(side=tk.LEFT, padx=(0, 4))
        self.interferer_kind_var = tk.StringVar(value=INTERFERER_KINDS[0][0])
        kind_combo = ttk.Combobox(inputs, textvariable=self.interferer_kind_var, state="readonly", width=22,
                                  values=[label for label, _k, _p in INTERFERER_KINDS])
        kind_combo.pack(side=tk.LEFT, padx=(0, 14))
        kind_combo.bind("<<ComboboxSelected>>", lambda _e: self._interferer_kind_changed())
        _add_tooltip(kind_combo, "Terrestrial: a fixed emitter on the ground (e.g. an LTE base station, a radar, a "
                                 "radio link), at the azimuth and elevation typed. GSO satellite: fixed in the sky, "
                                 "its direction from its orbital longitude. LEO satellite: moving, its direction "
                                 "from its TLE at each sample; I0 counts only while it is above the horizon (the "
                                 "same I0 all along: the level is typed, not computed). Each kind proposes its "
                                 "ITU-R pattern of the ground antenna (S.465 for a fixed source, S.1428 for a "
                                 "moving one).")
        where_row = ttk.Frame(frame)  # second row: where the interferer is (fields of its kind) and its zone
        where_row.pack(fill=tk.X, pady=(6, 0))
        where = ttk.Frame(where_row)
        where.pack(side=tk.LEFT)
        self._interferer_kind_frames = {key: ttk.Frame(where) for _l, key, _p in INTERFERER_KINDS}
        self.interferer_entries = {}
        fields = (
            ("terrestrial", "az", "Az [°]", "e.g. 180",
             "Azimuth of the interferer from the station, degrees from North clockwise."),
            ("terrestrial", "el", "El [°]", "e.g. 10", "Elevation of the interferer from the station, 0–90°."),
            ("gso", "lon", "Longitude [°E]", "e.g. -75",
             "Orbital longitude of the geostationary satellite, degrees East (West negative). Its azimuth and "
             "elevation from the interferer's station are computed."),
            (None, "radius", "Within [°]", "HPBW/2",
             "Angular distance from the interferer within which the antenna counts as pointing at it (sky plot). "
             "Empty: half the 3 dB beamwidth of the ground antenna (70 λ/D)."),
        )
        for kind, key, label, placeholder, tip in fields:
            parent = self._interferer_kind_frames[kind] if kind else where_row
            ttk.Label(parent, text=label).pack(side=tk.LEFT, padx=(0, 4))
            entry = _PlaceholderEntry(parent, placeholder, width=8)
            entry.pack(side=tk.LEFT, padx=(0, 14))
            entry.bind("<Return>", lambda _e: self._interferer_changed(), add="+")
            entry.bind("<FocusOut>", lambda _e: self._draw_skyplot(), add="+")
            _add_tooltip(entry, tip)
            self.interferer_entries[key] = entry
        self.interferer_gso_var = tk.StringVar(value="")
        ttk.Label(self._interferer_kind_frames["gso"], textvariable=self.interferer_gso_var,
                  foreground=PALETTE["text_muted"]).pack(side=tk.LEFT, padx=(0, 14))
        self._interferer_tle = None  # (name, line 1, line 2) of a LEO interferer
        leo = self._interferer_kind_frames["leo"]
        leo_button = ttk.Button(leo, text="TLE...", command=self._choose_interferer_tle)
        leo_button.pack(side=tk.LEFT, padx=(0, 6))
        _add_tooltip(leo_button, "The TLE of the LEO interferer: paste it (name line optional) or load it from a "
                                 "file, e.g. from CelesTrak or Space-Track.")
        self.interferer_leo_var = tk.StringVar(value="no TLE")
        ttk.Label(leo, textvariable=self.interferer_leo_var, foreground=PALETTE["text_muted"]).pack(
            side=tk.LEFT, padx=(0, 14))
        self._show_interferer_kind()
        save = ttk.Button(inputs, text="Save to Mission", command=self.save_interferer_to_mission)
        save.pack(side=tk.RIGHT)
        _add_tooltip(save, "Keep this interferer in the parameters file of the mission (section 'interferer'), "
                           "loaded with the mission.")
        level = ttk.Frame(frame)
        level.pack(fill=tk.X, pady=(6, 0))
        self.interference_entries = {}
        for key, label, placeholder, width, tip in (
            ("i0", "I0 at the antenna [dBm/Hz]", "none", 8,
             "Expected interference density at the antenna (isotropic, 0 dBi), e.g. as measured. The ground "
             "antenna gain towards the interferer is added sample by sample. Empty: the interferer is only shown, "
             "not added to the budget."),
            ("rejection", "Rejection [dB]", "0", 6,
             "Attenuation of the interference before the receiver, e.g. a filter against an out-of-band emitter "
             "(22 dB for an LTE filter)."),
            ("n0", "N0 [dBm/Hz]", "k·Tsys", 7,
             "Noise density at the same point of the chain as the interference. Empty: k·Tsys with Tsys = Gmax - "
             "G/T of the station at each elevation, at the antenna output like I0."),
        ):
            ttk.Label(level, text=label).pack(side=tk.LEFT, padx=(0, 4))
            entry = _PlaceholderEntry(level, placeholder, width=width)
            entry.pack(side=tk.LEFT, padx=(0, 12))
            entry.bind("<Return>", lambda _e: self._interferer_changed(), add="+")
            _add_tooltip(entry, tip)
            self.interference_entries[key] = entry
        pattern = ttk.Frame(frame)
        pattern.pack(fill=tk.X, pady=(4, 0))
        ttk.Label(pattern, text="Ground antenna: Gmax [dBi]").pack(side=tk.LEFT, padx=(0, 4))
        self.interferer_gmax_entry = _PlaceholderEntry(pattern, "", width=6)
        self.interferer_gmax_entry.pack(side=tk.LEFT, padx=(0, 12))
        self.interferer_gmax_entry.bind("<Return>", lambda _e: self._interferer_gmax_changed(), add="+")
        _add_tooltip(self.interferer_gmax_entry,
                     "Peak gain of the station's antenna. Empty: the value of the station catalogue (grey); "
                     "also set in the 3D Beam View.")
        ttk.Label(pattern, text="Pattern").pack(side=tk.LEFT, padx=(0, 4))
        self.ground_pattern_var = tk.StringVar(value=GROUND_PATTERN_CHOICES[0][0])
        pattern_combo = ttk.Combobox(pattern, textvariable=self.ground_pattern_var, state="readonly", width=40,
                                     values=[label for label, _model in GROUND_PATTERN_CHOICES])
        pattern_combo.pack(side=tk.LEFT, padx=(0, 10))
        pattern_combo.bind("<<ComboboxSelected>>", lambda _e: self._pattern_changed())
        _add_tooltip(pattern_combo, "Ground antenna gain towards the interferer. ITU-R S.465-6: the envelope of "
                                    "the side-lobe peaks for coordination and interference from a fixed source "
                                    "(terrestrial or GSO), with φmin 2.5° for a receiving antenna with D/λ < 33.3 "
                                    "(Note 5). ITU-R SA.509-3: space research earth stations, single entry "
                                    "(specified for D/λ ≥ 100). ITU-R S.1428-1: interference from moving (non-GSO) "
                                    "sources, which sweep the troughs as well as the peaks of the side lobes "
                                    "(specified for D/λ ≥ 20, 10.7–30 GHz). Outside their range they are an "
                                    "approximation (said in the 3D Beam View). Circular aperture: the "
                                    "theoretical pattern of a dish with a tapered illumination, with its main lobe, "
                                    "nulls and side lobes; the far lobes of a real dish (spillover, blockage, "
                                    "struts) are left out, hence the floor. Reflector simulation: physical optics of "
                                    "a prime-focus dish (edge taper, f/D, feed blockage), with the real side lobes, "
                                    "the spillover past the rim and the back lobe; struts, radome and the ground left "
                                    "out. Measured pattern: a file of angle and gain. Used by the DL budget, the "
                                    "statistics and the 3D Beam View.")
        options = ttk.Frame(frame)  # the inputs of the chosen pattern
        options.pack(fill=tk.X, pady=(4, 0))
        self._pattern_option_frames = {key: ttk.Frame(options) for key in ("taper", "floor", "reflector", "file")}
        self.pattern_entries = {}
        for key, label, default, tip in (
            ("taper", "Edge taper [dB]", "10",
             "Circular aperture and reflector simulation: illumination at the rim of the dish, below the centre "
             "(typically 10–12 dB): more taper, lower side lobes, a wider main lobe and less spillover."),
            ("floor", "Floor [dBi]", "-10",
             "Circular aperture: gain not taken below (the far side lobes and spillover of a real dish)."),
            ("f_over_d", "f/D", "0.4",
             "Reflector simulation: focal length over diameter of the prime-focus dish (typically 0.3–0.45); it "
             "sets the rim angle, hence where the spillover lobe falls."),
            ("blockage", "Blockage Ø [m]", "0",
             "Reflector simulation: diameter of the feed (or its support) shadowing the centre of the dish, e.g. "
             "about one wavelength for a horn (0.18 m at 1.7 GHz); 0: none. It raises the near side lobes."),
        ):
            parent = self._pattern_option_frames["reflector" if key in ("f_over_d", "blockage") else key]
            ttk.Label(parent, text=label).pack(side=tk.LEFT, padx=(0, 4))
            entry = ttk.Entry(parent, width=6)
            entry.insert(0, default)
            entry.pack(side=tk.LEFT, padx=(0, 12))
            entry.bind("<Return>", lambda _e: self._pattern_changed(), add="+")
            _add_tooltip(entry, tip)
            self.pattern_entries[key] = entry
        self.ground_pattern_file = ""
        load = ttk.Button(self._pattern_option_frames["file"], text="Load Pattern...",
                          command=self._load_ground_pattern_file)
        load.pack(side=tk.LEFT, padx=(0, 6))
        _add_tooltip(load, "A measured or manufacturer's pattern of the ground antenna: a text file with the "
                           "off-axis angle [°] and the gain [dBi or dB] on each line (headers skipped; signed angles "
                           "allowed, the higher side kept). Its shape is scaled to the station Gmax.")
        self.ground_pattern_file_var = tk.StringVar(value="no file")
        ttk.Label(self._pattern_option_frames["file"], textvariable=self.ground_pattern_file_var,
                  foreground=PALETTE["text_muted"]).pack(side=tk.LEFT)
        self._show_pattern_options()
        polarisation = ttk.Frame(frame)
        polarisation.pack(fill=tk.X, pady=(4, 0))
        ttk.Label(polarisation, text="Polarisation").pack(side=tk.LEFT, padx=(0, 6))
        self.interference_pol_var = tk.StringVar(value=INTERFERER_POLARISATIONS[0][0])
        pol_combo = ttk.Combobox(polarisation, textvariable=self.interference_pol_var, state="readonly", width=34,
                                 values=[name for name, _loss in INTERFERER_POLARISATIONS])
        pol_combo.pack(side=tk.LEFT, padx=(0, 10))
        ttk.Label(polarisation, text="Pol. loss [dB]").pack(side=tk.LEFT, padx=(0, 4))
        self.interference_pol_loss = ttk.Entry(polarisation, width=6)
        self.interference_pol_loss.insert(0, f"{INTERFERER_POLARISATIONS[0][1]:g}")
        self.interference_pol_loss.pack(side=tk.LEFT, padx=(0, 12))
        self.interference_pol_loss.bind("<Return>", lambda _e: self._interferer_changed(), add="+")

        def _pol_chosen(_event=None):
            loss = dict(INTERFERER_POLARISATIONS)[self.interference_pol_var.get()]
            if loss is not None:
                self.interference_pol_loss.delete(0, tk.END)
                self.interference_pol_loss.insert(0, f"{loss:g}")
            self._interferer_changed()

        pol_combo.bind("<<ComboboxSelected>>", _pol_chosen)
        self.interference_pol_main_var = tk.BooleanVar(value=False)
        main_only = ttk.Checkbutton(polarisation, text="only in the main lobe", variable=self.interference_pol_main_var,
                                    command=self._interferer_changed)
        main_only.pack(side=tk.LEFT)
        _add_tooltip(pol_combo, "Polarisation of the interferer against the station's (e.g. RHCP downlink). Default "
                                "0 dB: worst case when the source is unknown, and the right value for a level read "
                                "with a linear probe from a dual-polarised or depolarised source. A single-polarised "
                                "linear emitter into a circular antenna loses 3 dB (about 2 to 3 dB with an axial "
                                "ratio of 1–2 dB, depending on the orientation); the same circular sense 0 dB; the "
                                "opposite sense the cross-polar discrimination of the antenna. 'Other': type the loss.")
        _add_tooltip(main_only, "Apply the polarisation loss only within the main lobe of the ground antenna: in the "
                                "side lobes the polarisation of a dish is not controlled, so the conservative choice is "
                                "no polarisation loss there.")
        self.interference_level_var = tk.StringVar(value="")
        self.interference_level_label = ttk.Label(frame, textvariable=self.interference_level_var,
                                                  foreground=PALETTE["text_muted"], wraplength=760, justify="left")
        self.interference_level_label.pack(anchor="w", pady=(6, 0))
        self.interferer_result_var = tk.StringVar(value="")
        self.interferer_result_label = ttk.Label(frame, textvariable=self.interferer_result_var, justify="left",
                                                 wraplength=760)
        self.interferer_result_label.pack(anchor="w", pady=(4, 0))
        self.gs_var.trace_add("write", lambda *_a: self._interferer_status())
        self._interferer_status()

    # --- Interferer state -------------------------------------------------

    def _interferer_station(self) -> str:
        """The station of the interferer (the analysed one until chosen)."""
        return self.interferer_station_var.get() or self.gs_var.get()

    def _interferer_here(self) -> bool:
        """The interferer is active and seen from the station analysed in Orbit & Passes."""
        return bool(self.interferer_var.get()) and self._interferer_station() == self.gs_var.get()

    def _interferer(self):
        """(azimuth, elevation, radius) of the interferer in degrees when active at the analysed station, else None.

        ValueError when its inputs are invalid.
        """

        if not self._interferer_here():
            return None
        return self._interferer_position()

    def _interferer_kind(self) -> str:
        """'terrestrial', 'gso' or 'leo'."""
        return next((key for label, key, _p in INTERFERER_KINDS if label == self.interferer_kind_var.get()),
                    "terrestrial")

    def _show_interferer_kind(self) -> None:
        """Show the fields of the chosen kind of interferer."""
        kind = self._interferer_kind()
        for key, frame in self._interferer_kind_frames.items():
            if key == kind:
                frame.pack(side=tk.LEFT)
            else:
                frame.pack_forget()

    def _interferer_kind_changed(self) -> None:
        """Another kind of interferer: its fields, and the ITU-R pattern proposed for it (it can be changed)."""
        self._show_interferer_kind()
        default = next(p for _l, key, p in INTERFERER_KINDS if key == self._interferer_kind())
        self.ground_pattern_var.set(next(label for label, m in GROUND_PATTERN_CHOICES if m == default))
        self._pattern_changed()

    def _set_interferer_tle(self, tle) -> None:
        """Keep the TLE (name, line 1, line 2) of the LEO interferer, or None."""
        self._interferer_tle = tle
        if tle is None:
            self.interferer_leo_var.set("no TLE")
            return
        try:
            when = f", epoch {tle_source.epoch(tle[1]):%Y-%m-%d}"
        except Exception:
            when = ""
        self.interferer_leo_var.set(f"{tle[0] or 'NORAD ' + tle[1][2:7].strip()}{when}")

    def _choose_interferer_tle(self) -> None:
        """A dialog to paste (or load from a file) the TLE of the LEO interferer."""
        dialog = tk.Toplevel(self.root)
        dialog.title("LEO interferer TLE")
        dialog.transient(self.root)
        ttk.Label(dialog, text="Paste the TLE (an optional name line, then lines 1 and 2):").pack(
            anchor="w", padx=10, pady=(10, 4))
        text = tk.Text(dialog, width=72, height=4, font=("Courier", 9))
        text.pack(padx=10)
        if self._interferer_tle:
            text.insert("1.0", "\n".join(line for line in self._interferer_tle if line))
        status = tk.StringVar(value="")
        ttk.Label(dialog, textvariable=status, foreground=PALETTE["danger"]).pack(anchor="w", padx=10)
        buttons = ttk.Frame(dialog)
        buttons.pack(fill=tk.X, padx=10, pady=(4, 10))

        def _load():
            path = filedialog.askopenfilename(parent=dialog, title="TLE of the LEO interferer",
                                              filetypes=[("TLE", "*.txt *.tle"), ("All files", "*.*")])
            if path:
                with open(path, encoding="utf-8") as f:
                    text.delete("1.0", tk.END)
                    text.insert("1.0", f.read())

        def _ok():
            try:
                tle = _parse_tle_text(text.get("1.0", tk.END))
            except ValueError as exc:
                status.set(str(exc))
                return
            self._set_interferer_tle(tle)
            dialog.destroy()
            self._interferer_changed()

        ttk.Button(buttons, text="Load File...", command=_load).pack(side=tk.LEFT)
        ttk.Button(buttons, text="Cancel", command=dialog.destroy).pack(side=tk.RIGHT)
        ttk.Button(buttons, text="OK", command=_ok).pack(side=tk.RIGHT, padx=(0, 6))
        dialog.bind("<Escape>", lambda _e: dialog.destroy())

    def _interferer_track(self, times):
        """(azimuth, elevation) arrays (deg) of the interferer at ``times`` (UTC) from its station."""
        kind = self._interferer_kind()
        n = len(times)
        if kind == "leo":
            if not self._interferer_tle:
                raise ValueError("Interferer: give the TLE of the LEO satellite.")
            lat, lon, alt_m = calculations.GROUND_STATIONS[self._interferer_station()]
            return calculations.satellite_azel_deg(self._interferer_tle[1:], lat, lon, alt_m,
                                                   [_utc(t) for t in calculations.pd_to_datetimes(times)])
        az, el, _radius = self._interferer_position()
        return np.full(n, az), np.full(n, el)

    def _interferer_approach(self, seen, interferer, step_s: Optional[float] = None):
        """calculations.interferer_approach of a pass (rows of df_all) to the interferer, fixed or moving."""
        az = seen["Azimuth (°)"].to_numpy(dtype=float)
        el = seen["Elevation (°)"].to_numpy(dtype=float)
        if self._interferer_kind() != "leo":
            return calculations.interferer_approach(az, el, *interferer)
        first = _utc(pd.Timestamp(seen["Time (UTC)"].iloc[0]).to_pydatetime())
        step = float(step_s or self._step_s)

        def _track(position):
            return self._interferer_track([first + timedelta(seconds=float(p) * step) for p in position])

        return calculations.interferer_approach(az, el, *interferer, track=_track)

    def _interferer_where(self) -> str:
        """Where the interferer is, in words (panel, badge, reports)."""
        kind = self._interferer_kind()
        station = self._interferer_station()
        if kind == "leo":
            return f"{station}, LEO {self.interferer_leo_var.get()}"
        if kind == "gso":
            lon = self.interferer_entries["lon"].get().strip()
            return f"{station}, GSO {lon or '?'}°E" + (f" ({self.interferer_gso_var.get()})"
                                                       if self.interferer_gso_var.get() else "")
        az = self.interferer_entries["az"].get().strip()
        el = self.interferer_entries["el"].get().strip()
        return f"{station}, Az {az or '?'}° El {el or '?'}°"

    def _interferer_position(self):
        """(azimuth, elevation, radius) in degrees of a fixed interferer; for a LEO one azimuth and elevation are
        NaN (see _interferer_track). ValueError when its inputs are invalid."""
        texts = {key: entry.get().strip() for key, entry in self.interferer_entries.items()}
        try:
            radius = float(texts["radius"]) if texts["radius"] else None
        except ValueError:
            raise ValueError("Interferer: the distance must be a number.") from None
        kind = self._interferer_kind()
        if kind == "leo":
            if not self._interferer_tle:
                raise ValueError("Interferer: give the TLE of the LEO satellite (TLE...).")
            az = el = float("nan")
        elif kind == "gso":
            if not texts["lon"]:
                raise ValueError("Interferer: enter the longitude of the GSO satellite.")
            try:
                lon = float(texts["lon"])
            except ValueError:
                raise ValueError("Interferer: the longitude must be a number.") from None
            if not -180.0 <= lon <= 360.0:
                raise ValueError("Interferer: the longitude must be between -180° and 360°.")
            lat_s, lon_s, alt_m = calculations.GROUND_STATIONS[self._interferer_station()]
            az, el = calculations.gso_azel_deg(lat_s, lon_s, alt_m, lon)
            self.interferer_gso_var.set(f"Az {az:.1f}°, El {el:.1f}°" if el >= 0 else "below the horizon")
            if el < 0.0:
                raise ValueError(f"Interferer: the GSO satellite at {lon:g}°E is below the horizon of "
                                 f"{self._interferer_station()}.")
        else:
            if not texts["az"] or not texts["el"]:
                raise ValueError("Interferer: enter its azimuth and elevation.")
            try:
                az, el = float(texts["az"]) % 360.0, float(texts["el"])
            except ValueError:
                raise ValueError("Interferer: azimuth and elevation must be numbers.") from None
        if not (np.isnan(el) or 0.0 <= el <= 90.0):
            raise ValueError("Interferer: the elevation must be between 0° and 90°.")
        if radius is None:
            radius = self._beam_half_width_deg()
        if not 0.0 < radius < 90.0:
            raise ValueError("Interferer: the distance must be between 0° and 90°.")
        return az, el, radius

    def _interference(self, station: Optional[str] = None):
        """The interferer as a link_core.Interference for the downlink budget of ``station`` (default: the
        analysed one); None when it is off, at another station or without I0. ValueError when invalid."""

        station = station or self.gs_var.get()
        if not self.interferer_var.get() or self._interferer_station() != station:
            return None
        az, el, _radius = self._interferer_position()
        texts = {key: entry.get().strip() for key, entry in self.interference_entries.items()}
        if not texts["i0"]:
            return None  # shown only
        try:
            i0 = float(texts["i0"])
            rejection = float(texts["rejection"] or 0.0)
            n0 = float(texts["n0"]) if texts["n0"] else None
            pol = float(self.interference_pol_loss.get().strip() or 0.0)
        except ValueError:
            raise ValueError("Interferer: I0, rejection, N0 and polarisation loss must be numbers.") from None
        model, taper, floor = self._ground_pattern()
        _diameter, _freq, peak, _source = self._ground_antenna(station)
        kind = self._interferer_kind()
        tle = tuple(self._interferer_tle[1:]) if kind == "leo" else None
        label = (self.interferer_leo_var.get() if kind == "leo"
                 else f"{self.interferer_entries['lon'].get().strip()}°E" if kind == "gso" else "")
        return link_core.Interference(0.0 if kind == "leo" else az, 0.0 if kind == "leo" else el, i0, peak,
                                      rejection, n0, pol, self.interference_pol_main_var.get(), model, taper, floor,
                                      kind=kind, tle=tle, label=label)

    def _interferer_status(self) -> None:
        """The status line of the panel, the Downlink tab and the header badge."""

        if not hasattr(self, "interferer_var"):
            return
        station = self._interferer_station()
        texts = {key: entry.get().strip() for key, entry in self.interference_entries.items()}
        error = ""
        try:
            if self.interferer_var.get():
                self._interferer_position()
                self._interference(station)
        except ValueError as exc:
            error = str(exc)
        where = self._interferer_where()
        if not self.interferer_var.get():
            badge, panel, colour = "Interferer: off", "Off: tick Active to use it.", "muted"
        elif error:
            badge, panel, colour = f"⚠ Interferer: {error}", error, "error"
        elif not texts["i0"]:
            badge = f"⚡ Interferer: {where} · shown only (no I0)"
            panel = "Active, shown only: enter I0 to add it to the downlink budget and the statistics."
            colour = "on"
        else:
            model, _taper, _floor = self._ground_pattern()
            _d, _f, peak, source = self._ground_antenna(station)
            pol = self.interference_pol_loss.get().strip() or "0"
            badge = f"⚡ Interferer: {where} · I0 {texts['i0']} dBm/Hz"
            panel = (f"Active at {station}: I0 at the receiver = {texts['i0']} dBm/Hz + ground antenna gain towards it "
                     f"({calculations.ground_pattern_name(model)}, Gmax {peak:.1f} dBi, {source}) "
                     f"- {texts['rejection'] or '0'} dB rejection"
                     + (f" - {pol} dB polarisation" + (" (main lobe only)" if self.interference_pol_main_var.get()
                                                        else "") if pol not in ("0", "0.0") else "")
                     + ", against " + (f"N0 {texts['n0']} dBm/Hz." if texts["n0"] else "N0 = k·Tsys.")
                     + " In the Downlink budget"
                     + (" (this station)." if station == self.gs_var.get()
                        else f" when {station} is analysed (now {self.gs_var.get()}).")
                     + " In the statistics when it is among their stations.")
            colour = "on"
        self.interference_level_var.set(panel)
        self.interference_level_label.configure(
            foreground=PALETTE["danger"] if colour == "error" else PALETTE["text"] if colour == "on"
            else PALETTE["text_muted"])
        try:
            _d, _f, default_peak, _s = self._ground_antenna(station, override=False)
            self.interferer_gmax_entry._placeholder = f"{default_peak:.1f}"
            if not self.interferer_gmax_entry.get():
                self.interferer_gmax_entry.set_text("")
        except Exception:
            pass
        if getattr(self, "interferer_badge", None) is not None:
            self.interferer_badge.configure(
                text=badge, fg=PALETTE["warning_on_dark"] if colour != "muted" else "#9aa4b2")
        if getattr(self, "downlink_interferer_note", None) is not None:
            self.downlink_interferer_note.set(
                "" if not self.interferer_var.get() else error or (
                    f"at {station}, not this station" if station != self.gs_var.get()
                    else "shown only: no I0" if not texts["i0"] else f"in the budget, I0 {texts['i0']} dBm/Hz"))
        self._check_statistics_current()

    def _interferer_changed(self) -> None:
        """Anything of the interferer changed: redraw, re-run the pass analysis, refresh the status."""

        if self.interferer_var.get() and not self.interferer_station_var.get():
            self.interferer_station_var.set(self.gs_var.get())
        error = None
        try:
            if self.interferer_var.get():
                self._interferer_position()
                self._interference(self._interferer_station())
        except ValueError as exc:
            error = str(exc)
        self._interferer_status()
        self._draw_skyplot()
        if error:
            return
        if self.link_budget_enabled and getattr(self, "contact_windows", None):
            self.run_analysis(keep_selection=True)

    def _interferer_station_changed(self) -> None:
        self.interferer_gmax_entry.set_text(
            f"{self._gmax_override[self._interferer_station()]:g}"
            if self._interferer_station() in getattr(self, "_gmax_override", {}) else "")
        self._interferer_changed()

    def _interferer_gmax_changed(self) -> None:
        """Gmax typed in the panel: kept for the interferer's station (as in the 3D Beam View)."""
        text = self.interferer_gmax_entry.get().strip().replace(",", ".")
        overrides = self.__dict__.setdefault("_gmax_override", {})
        station = self._interferer_station()
        if not text:
            overrides.pop(station, None)
        else:
            try:
                value = float(text)
                if not 0.0 < value < 90.0:
                    raise ValueError
            except ValueError:
                messagebox.showerror("Interferer", "Gmax must be a number between 0 and 90 dBi.")
                return
            overrides[station] = value
        self._interferer_changed()

    def _ground_pattern_base(self) -> str:
        """The chosen pattern kind: s465, sa509, s1428, aperture, reflector or file."""
        return dict(GROUND_PATTERN_CHOICES).get(self.ground_pattern_var.get(), "s465")

    def _show_pattern_options(self) -> None:
        """Show the inputs of the chosen ground antenna pattern."""
        base = self._ground_pattern_base()
        shown = {"aperture": ("taper", "floor"), "reflector": ("taper", "reflector"), "file": ("file",)}.get(base, ())
        for key, frame in self._pattern_option_frames.items():
            frame.pack_forget()
        for key in shown:
            self._pattern_option_frames[key].pack(side=tk.LEFT, padx=(0, 6))

    def _load_ground_pattern_file(self) -> None:
        path = filedialog.askopenfilename(title="Ground antenna pattern",
                                          filetypes=[("Text", "*.txt *.csv *.dat"), ("All files", "*.*")])
        if not path:
            return
        try:
            calculations.load_ground_pattern_file(os.path.abspath(path))
        except (OSError, ValueError) as exc:
            messagebox.showerror("Ground antenna pattern", str(exc))
            return
        self._set_ground_pattern_file(os.path.abspath(path))
        self._pattern_changed()

    def _set_ground_pattern_file(self, path: str) -> None:
        self.ground_pattern_file = path or ""
        self.ground_pattern_file_var.set(os.path.basename(path) if path else "no file")

    def _ground_pattern(self) -> tuple[str, float, float]:
        """(model, edge taper dB, floor dBi) of the ground antenna pattern chosen in the Interferer panel.

        The model is a key of calculations.ground_pattern_gain_dbi: 'reflector:<f/D>:<blockage m>' and
        'file:<path>' carry their inputs."""
        model = self._ground_pattern_base()
        try:
            taper = float(self.pattern_entries["taper"].get().strip() or 10.0)
            floor = float(self.pattern_entries["floor"].get().strip() or -10.0)
        except ValueError:
            raise ValueError("Ground antenna pattern: the edge taper and the floor must be numbers.") from None
        if not 0.0 <= taper <= 40.0:
            raise ValueError("Ground antenna pattern: the edge taper must be between 0 and 40 dB.")
        if model == "reflector":
            try:
                f_over_d = float(self.pattern_entries["f_over_d"].get().strip().replace(",", ".") or 0.4)
                blockage = float(self.pattern_entries["blockage"].get().strip().replace(",", ".") or 0.0)
            except ValueError:
                raise ValueError("Reflector simulation: f/D and the blockage must be numbers.") from None
            if not 0.25 < f_over_d <= 2.0:
                raise ValueError("Reflector simulation: f/D must be above 0.25 and at most 2.")
            if blockage < 0.0:
                raise ValueError("Reflector simulation: the blockage cannot be negative.")
            model = f"reflector:{f_over_d:g}:{blockage:g}"
        elif model == "file":
            if not self.ground_pattern_file:
                raise ValueError("Measured pattern: load the pattern file (Load Pattern...).")
            model = f"file:{self.ground_pattern_file}"
        return model, taper, floor

    def _pattern_changed(self) -> None:
        """The ground antenna pattern (or Gmax) changed: same as any change of the interferer."""
        self._show_pattern_options()
        try:
            model, taper, floor = self._ground_pattern()
            if model.startswith(("reflector", "file:")):  # simulated or read once here (then cached)
                diameter, freq, peak, _source = self._ground_antenna(self._interferer_station())
                self.root.config(cursor="watch")
                self.root.update_idletasks()
                try:
                    calculations.ground_pattern_gain_dbi(0.0, peak, diameter, freq, model, taper, floor)
                finally:
                    self.root.config(cursor="")
        except (ValueError, OSError) as exc:
            if self._ground_pattern_base() == "file" and not self.ground_pattern_file:
                self._interferer_status()  # the panel says a file is needed
                return
            messagebox.showerror("Ground antenna pattern", str(exc))
            return
        if hasattr(self, "_gmax_override") and hasattr(self, "interferer_gmax_entry"):
            value = self._gmax_override.get(self._interferer_station())
            self.interferer_gmax_entry.set_text("" if value is None else f"{value:g}")
        self._interferer_changed()

    def _interferer_parameters(self) -> dict:
        """The interferer as the 'interferer' section of parameters.json."""

        def _num(text):
            text = text.strip()
            return float(text) if text else None

        entries = {key: entry.get() for key, entry in self.interferer_entries.items()}
        levels = {key: entry.get() for key, entry in self.interference_entries.items()}
        try:
            _model, taper, floor = self._ground_pattern()
        except ValueError:  # e.g. no pattern file yet: keep what is typed
            taper, floor = 10.0, -10.0
        station = self._interferer_station()
        tle = self._interferer_tle
        return {
            "active": bool(self.interferer_var.get()),
            "station": station,
            "type": self._interferer_kind(),
            "gso_longitude_deg": _num(entries["lon"]),
            "leo_tle": list(tle) if tle else None,
            "azimuth_deg": _num(entries["az"]),
            "elevation_deg": _num(entries["el"]),
            "within_deg": _num(entries["radius"]),
            "i0_dbm_hz": _num(levels["i0"]),
            "rejection_db": _num(levels["rejection"]),
            "n0_dbm_hz": _num(levels["n0"]),
            "gmax_dbi": getattr(self, "_gmax_override", {}).get(station),
            "pattern": self._ground_pattern_base(),
            "pattern_file": self.ground_pattern_file or None,
            "reflector_f_over_d": _num(self.pattern_entries["f_over_d"].get()),
            "reflector_blockage_m": _num(self.pattern_entries["blockage"].get()),
            "edge_taper_db": taper,
            "floor_dbi": floor,
            "polarisation_loss_db": _num(self.interference_pol_loss.get()) or 0.0,
            "polarisation_main_lobe_only": bool(self.interference_pol_main_var.get()),
        }

    def _apply_interferer_parameters(self, section) -> None:
        """Fill the Interferer panel from the 'interferer' section of parameters.json (reset when missing)."""

        if not hasattr(self, "interferer_var"):
            return
        section = section if isinstance(section, dict) else {}

        def _text(key):
            value = section.get(key)
            return "" if value is None else f"{value:g}"

        self.interferer_var.set(bool(section.get("active", False)))
        station = section.get("station")
        self.interferer_station_var.set(station if station in calculations.GROUND_STATIONS else "")
        for key, name in (("az", "azimuth_deg"), ("el", "elevation_deg"), ("radius", "within_deg"),
                          ("lon", "gso_longitude_deg")):
            self.interferer_entries[key].set_text(_text(name))
        kind = section.get("type", "terrestrial")
        self.interferer_kind_var.set(next((label for label, key, _p in INTERFERER_KINDS if key == kind),
                                          INTERFERER_KINDS[0][0]))
        self.interferer_gso_var.set("")
        tle = section.get("leo_tle")
        self._set_interferer_tle(tuple(tle) if isinstance(tle, list) and len(tle) == 3 else None)
        self._show_interferer_kind()
        for key, name in (("i0", "i0_dbm_hz"), ("rejection", "rejection_db"), ("n0", "n0_dbm_hz")):
            self.interference_entries[key].set_text(_text(name))
        overrides = self.__dict__.setdefault("_gmax_override", {})
        if station and section.get("gmax_dbi") is not None:
            overrides[station] = float(section["gmax_dbi"])
        model = section.get("pattern", "s465")
        self.ground_pattern_var.set(next((label for label, m in GROUND_PATTERN_CHOICES if m == model),
                                         GROUND_PATTERN_CHOICES[0][0]))
        self._set_ground_pattern_file(section.get("pattern_file") or "")
        for key, name, default in (("taper", "edge_taper_db", 10.0), ("floor", "floor_dbi", -10.0),
                                   ("f_over_d", "reflector_f_over_d", 0.4), ("blockage", "reflector_blockage_m", 0.0)):
            self.pattern_entries[key].delete(0, tk.END)
            self.pattern_entries[key].insert(0, f"{section.get(name, default):g}")
        loss = float(section.get("polarisation_loss_db") or 0.0)
        self.interference_pol_loss.delete(0, tk.END)
        self.interference_pol_loss.insert(0, f"{loss:g}")
        self.interference_pol_var.set(next(
            (label for label, value in INTERFERER_POLARISATIONS if value is not None and value == loss),
            INTERFERER_POLARISATIONS[-1][0]))
        self.interference_pol_main_var.set(bool(section.get("polarisation_main_lobe_only", False)))
        self._show_pattern_options()
        value = overrides.get(self._interferer_station())
        self.interferer_gmax_entry.set_text("" if value is None else f"{value:g}")
        self._interferer_status()

    def save_interferer_to_mission(self) -> None:
        """Write the interferer into the parameters file of the selected mission."""

        path = self.current_param_file
        if not path:
            messagebox.showinfo("Interferer", "Select a mission with a parameters file first.")
            return
        try:
            values = self._interferer_parameters()
            with open(path, encoding="utf-8") as f:
                payload = json.load(f)
            payload["interferer"] = values
            self._write_parameters(path, payload)
        except Exception as exc:
            messagebox.showerror("Interferer", f"Could not save: {exc}")
            return
        self.interference_level_var.set(f"Saved to {path}. " + self.interference_level_var.get())

    def _go_to_interferer(self) -> None:
        """Show the Interferer panel (from the header badge)."""
        self._show_in_tab("Orbit & Passes", self.interferer_frame)

    def _show_in_tab(self, text: str, widget) -> None:
        """Select the main tab named ``text`` and scroll it so that ``widget`` is at the top."""
        tabs = self.main_tabs
        for tab in tabs.tabs():
            if tabs.tab(tab, "text") == text:
                tabs.select(tab)
        self.root.update_idletasks()
        try:
            canvas = self._wheel_targets[tabs.select()]()
            top = canvas.canvasy(0) + widget.winfo_rooty() - canvas.winfo_rooty()
            canvas.yview_moveto(max(0.0, (top - 20) / canvas.bbox("all")[3]))
        except Exception:
            pass

    def _pass_summaries(self) -> list[str]:
        """The passes of the contact table, as shown in it."""
        table = self.contact_listbox
        return [table.get(k) for k in range(len(table._summaries))]

    def _select_pass(self, index: int) -> None:
        """Select pass ``index`` (from 0) as if clicked in the contact table."""
        if 0 <= index < len(self._pass_summaries()):
            self.contact_listbox.selection_set(index)
            self.on_contact_select(None)

    def _step_pass(self, step: int) -> None:
        count = len(self._pass_summaries())
        if not count:
            return
        current = self.contact_listbox.curselection()
        index = (current[0] + step) if current else (0 if step > 0 else count - 1)
        self._select_pass(max(0, min(count - 1, index)))

    def _ground_antenna(self, name: Optional[str] = None, override: bool = True) -> tuple[float, float, float, str]:
        """(diameter m, downlink frequency GHz, peak gain dBi, where the peak gain comes from) of the ground antenna.

        The peak gain is the G/T of the station plus its system noise temperature (as for the Sun noise of
        the pass analysis); without them, a dish of 60 % efficiency.
        """

        name = name or self.gs_var.get()
        d_text = self.d_gs_entry.get().strip()
        try:
            diameter = calculations.GROUND_STATION_DIAMETERS.get(name) or (float(d_text) if d_text else 3.0)
        except ValueError:
            diameter = 3.0
        try:
            freq = float(self.freq_entry.get())
        except ValueError:
            freq = 2.0
        value = getattr(self, "_gmax_override", {}).get(name) if override else None
        if value is not None:
            return diameter, freq, float(value), "set here"
        if name in calculations.GROUND_STATION_GAINS:
            return diameter, freq, float(calculations.GROUND_STATION_GAINS[name]), "station catalogue"
        try:
            link = self._link_inputs()
            station = self._station(name)
            peak = link.gt_for(station) + 10.0 * np.log10(link.gt_model_for(station)["tsys_ref_k"])
            source = "G/T + 10 log Tsys of the station"
        except Exception:
            peak = calculations.dish_peak_gain_dbi(diameter, freq)
            source = "dish, 60 % efficiency"
        return diameter, freq, float(peak), source

    def _beam_half_width_deg(self) -> float:
        """Half the 3 dB beamwidth of the ground antenna (70 λ/D at the downlink frequency); 2° when unknown."""

        name = self.gs_var.get()
        d_text = self.d_gs_entry.get().strip()
        try:
            diameter = calculations.GROUND_STATION_DIAMETERS.get(name) or (float(d_text) if d_text else 3.0)
            return calculations.antenna_beamwidth_3db_deg(float(self.freq_entry.get()), diameter) / 2.0
        except (ValueError, TypeError):
            return 2.0

    def show_beam_3d(self, seen=None, step_s=None, pass_label=None, satellite_name=None) -> None:
        """The selected pass in 3D around the station, the antenna beam following the satellite, the interferer.

        Without arguments: the pass selected in the contact table. Otherwise ``seen`` holds the samples of a
        pass ("Time (UTC)", "Azimuth (°)", "Elevation (°)") every ``step_s`` seconds, e.g. from the
        Interference table of the statistics, named ``pass_label`` and ``satellite_name``.
        """

        from matplotlib.widgets import CheckButtons, Slider

        if seen is None:
            windows = getattr(self, "contact_windows", []) or []
            selection = self.contact_listbox.curselection() if windows else ()
            df = self.df_all
            if not selection or df.empty or "Azimuth (°)" not in df.columns:
                messagebox.showinfo("3D Beam View", "Run the analysis and select a pass first.")
                return
            index = selection[0]
            start, end, _direction = windows[index]
            rows = (df["Time (UTC)"] >= start) & (df["Time (UTC)"] <= end)
            if "Visible" in df.columns and (rows & df["Visible"]).any():
                rows &= df["Visible"]
            seen = df.loc[rows]
            step_s = float(self._step_s)
            pass_label = f"pass {index + 1}"
        else:
            start, end = seen["Time (UTC)"].iloc[0], seen["Time (UTC)"].iloc[-1]
            step_s = float(step_s)
        try:
            interferer = self._interferer()
        except ValueError as exc:
            messagebox.showerror("3D Beam View", str(exc))
            return
        per_step = max(1, int(round(step_s)))  # about one point a second
        az, el, position = calculations.resample_pass(
            seen["Azimuth (°)"].to_numpy(dtype=float), seen["Elevation (°)"].to_numpy(dtype=float), per_step)
        first = pd.Timestamp(seen["Time (UTC)"].iloc[0])
        track = calculations.enu_unit_vector(az, el)
        half_width = interferer[2] if interferer is not None else self._beam_half_width_deg()
        separation = None
        moving = interferer is not None and self._interferer_kind() == "leo"
        if interferer is not None:
            if moving:  # where the LEO interferer is at each point; no separation while below the horizon
                start_dt = _utc(first.to_pydatetime())
                i_az, i_el = self._interferer_track([start_dt + timedelta(seconds=float(p) * step_s)
                                                     for p in position])
                separation = np.where(i_el > 0.0, calculations.angular_separation_deg(el, az, i_el, i_az), np.nan)
            else:
                i_az, i_el = np.full(az.shape, interferer[0]), np.full(az.shape, interferer[1])
                separation = calculations.angular_separation_deg(el, az, interferer[1], interferer[0])
        name = self.gs_var.get()
        diameter, freq, peak_gain, peak_source = self._ground_antenna()
        try:
            model, taper, floor = self._ground_pattern()
        except ValueError:
            model, taper, floor = "s465", 10.0, -10.0
        antenna = {"peak": peak_gain, "source": peak_source, "model": model}

        def _main_edge(which=None) -> float:
            return calculations.ground_pattern_main_lobe_edge_deg(antenna["peak"], diameter, freq,
                                                                  which or antenna["model"], taper)

        def _gain(angle, which=None):
            return calculations.ground_pattern_gain_dbi(angle, antenna["peak"], diameter, freq,
                                                        which or antenna["model"], taper, floor)

        def _model_name(which=None) -> str:
            name = calculations.ground_pattern_name(which or antenna["model"]).removeprefix("ITU-R ")
            return name.split(" (")[0] if name.startswith(("reflector", "measured")) else name

        def _region(angle: float) -> str:
            if angle < _main_edge():
                return "main lobe"
            if antenna["model"] == "aperture":
                return "floor" if float(_gain(angle)) <= floor + 0.01 else "side lobes"
            back = calculations.ground_pattern_back_deg(antenna["model"], diameter, freq)
            if back is None:
                return "side lobes" if angle < 90.0 else "behind the dish"
            return "side lobes" if angle < back else f"far lobes ({float(_gain(angle)):g} dBi)"

        popup = tk.Toplevel(self.root)
        satellite_name = satellite_name or getattr(self, "_analysed_owner", "") or "satellite"
        popup.title(f"3D Beam View – {satellite_name} over {name}, {pass_label}")
        popup.geometry("1150x820")

        def _header_text() -> str:
            if antenna["model"] == "aperture":
                note = (f" Pattern: circular aperture, {taper:g} dB edge taper, floor {floor:g} dBi (theoretical; "
                        "the far lobes of a real dish are higher).")
            else:
                validity = calculations.ground_pattern_validity(antenna["model"], diameter, freq)
                note = (f" Pattern {calculations.ground_pattern_name(antenna['model'])}"
                    + (f": {validity}" if validity else "."))
            text = (f"{satellite_name} over {name}, {pass_label} ({start:%H:%M}–{end:%H:%M} UTC). Cone: ground "
                    f"antenna beam (half-angle {half_width:.2f}°).")
            if interferer is None:  # the gain pattern only matters towards an interferer
                return text
            return f"{text} Gmax {antenna['peak']:.1f} dBi ({antenna['source']}).{note}"

        header = ttk.Label(popup, text=_header_text(), wraplength=1110, justify="left")
        header.pack(anchor="w", padx=10, pady=(8, 0))
        gain_row = ttk.Frame(popup)
        if interferer is not None:  # Gmax and pattern: the gain towards the interferer
            gain_row.pack(anchor="w", padx=10, pady=(4, 0))
        ttk.Label(gain_row, text="Ground antenna Gmax [dBi]").pack(side=tk.LEFT)
        gmax_var = tk.StringVar(value=f"{peak_gain:.1f}")
        gmax_entry = ttk.Entry(gain_row, textvariable=gmax_var, width=7)
        gmax_entry.pack(side=tk.LEFT, padx=(6, 4))
        ttk.Button(gain_row, text="Apply", command=lambda: _apply_gmax()).pack(side=tk.LEFT)
        ttk.Label(gain_row, foreground="gray",
                  text="  Enter to apply (kept for this station).").pack(side=tk.LEFT)
        fig = Figure(figsize=(11.5, 7.6))
        canvas = FigureCanvasTkAgg(fig, master=popup)
        canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        ax = fig.add_axes([0.0, 0.1, 0.66, 0.8] if interferer is not None else [0.12, 0.1, 0.76, 0.8],
                          projection="3d")

        # Sky dome, ground and compass points.
        u_grid, v_grid = np.mgrid[0:2 * np.pi:37j, 0:np.pi / 2:10j]
        ax.plot_wireframe(np.cos(u_grid) * np.sin(v_grid), np.sin(u_grid) * np.sin(v_grid), np.cos(v_grid),
                          color="#C3CAD2", linewidth=0.3)
        ground = np.linspace(0, 2 * np.pi, 121)
        ax.plot(np.cos(ground), np.sin(ground), 0 * ground, color="#7F8B97", linewidth=0.8)
        for label, angle in (("N", 0), ("E", 90), ("S", 180), ("W", 270)):
            x, y, _z = calculations.enu_unit_vector(angle, 0.0) * 1.12
            ax.text(x, y, 0, label, fontsize=9, ha="center", va="center", fontweight="bold")
        try:
            min_el = self._min_elevation()
            _path, mask = self._station_mask(name)
            ring_az = np.arange(0.0, 360.5, 2.0)
            ring_el = np.maximum(min_el, calculations.mask_elevation_deg(ring_az, mask))
            ax.plot(*calculations.enu_unit_vector(ring_az, ring_el), color="#9A9A9A", linewidth=0.8, linestyle=":")
        except Exception:
            pass
        # The station: a small dish on its pedestal (the dish turns with the beam, see _dish).
        mount = np.array([0.0, 0.0, 0.11])
        ax.plot([0, 0], [0, 0], [0, mount[2]], color="#4D4D4D", linewidth=3.5, solid_capstyle="butt")
        ax.plot([-0.05, 0.05], [0, 0], [0, 0], color="#4D4D4D", linewidth=3.5, solid_capstyle="butt")
        ax.text(0, 0, -0.16, name, fontsize=8, ha="center", va="top")

        # Pass and interferer.
        ax.plot(*track, color=MATLAB_COLORS["blue"], linewidth=1.6)
        red = MATLAB_COLORS["red"]
        moving_artists = {}
        if interferer is not None and moving:
            # The LEO interferer's path while above the horizon; its position is drawn in _update.
            up = i_el > 0.0
            ax.plot(*np.where(up, calculations.enu_unit_vector(i_az, i_el), np.nan), color=red, linewidth=1.0,
                    linestyle=":")
            i_radius = interferer[2]
            inside = separation <= i_radius
            if inside.any():
                ax.plot(*np.where(inside, track, np.nan), color=red, linewidth=2.6)
            moving_artists["line"] = ax.plot([], [], [], color=red, linewidth=1.0, linestyle="--")[0]
            moving_artists["mark"] = ax.plot([], [], [], "X", color=red, markersize=9)[0]
            moving_artists["ring"] = ax.plot([], [], [], color=red, linewidth=0.8)[0]
            moving_artists["text"] = ax.text(0, 0, 0, "", color=red, fontsize=7, ha="center")
        elif interferer is not None:
            fixed_az, fixed_el, i_radius = interferer
            point = calculations.enu_unit_vector(fixed_az, fixed_el)
            ax.plot([0, point[0]], [0, point[1]], [0, point[2]], color=red, linewidth=1.0, linestyle="--")
            ax.plot([point[0]], [point[1]], [point[2]], "X", color=red, markersize=9)
            ax.text(point[0], point[1], point[2] + 0.06, f"Interferer\nAz {fixed_az:.1f}°, El {fixed_el:.1f}°",
                    color=red, fontsize=7, ha="center")
            ax.plot(*calculations.enu_unit_vector(*calculations.sky_circle_deg(fixed_az, fixed_el, i_radius)),
                    color=red, linewidth=0.8)
            inside = separation <= i_radius
            if inside.any():
                ax.plot(*np.where(inside, track, np.nan), color=red, linewidth=2.6)
        for setter in (ax.set_xlim, ax.set_ylim):
            setter(-1.05, 1.05)
        ax.set_zlim(-0.1, 1.05)
        ax.set_box_aspect((2.1, 2.1, 1.15), zoom=1.45)
        ax.set_axis_off()
        ax.view_init(elev=28, azim=-60)

        satellite = ax.plot([], [], [], "o", color=MATLAB_COLORS["blue"], markersize=8)[0]
        state = {"cone": None, "wide": False}
        title = fig.suptitle("", fontsize=9, y=0.975)

        def _cone(k: int):
            axis = track[:, k]
            helper = np.array([0.0, 0.0, 1.0]) if abs(axis[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
            u = np.cross(axis, helper)
            u /= np.linalg.norm(u)
            v = np.cross(axis, u)
            angle = np.radians(min(half_width * (5.0 if state["wide"] else 1.0), 60.0))
            phi, length = np.meshgrid(np.linspace(0, 2 * np.pi, 33), np.array([0.0, 1.0]))
            ring = np.cos(angle) * axis[:, None, None] + np.sin(angle) * (
                np.cos(phi)[None] * u[:, None, None] + np.sin(phi)[None] * v[:, None, None])
            return ring * length[None] + mount[:, None, None] * (1.0 - length[None])

        def _dish(k: int):
            """A paraboloid dish (f/D 0.4) at the top of the pedestal, opening towards the beam."""
            axis = track[:, k] / np.linalg.norm(track[:, k])
            helper = np.array([0.0, 0.0, 1.0]) if abs(axis[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
            u = np.cross(axis, helper)
            u /= np.linalg.norm(u)
            v = np.cross(axis, u)
            radius, focal = 0.1, 0.4 * 0.2
            rho, phi = np.meshgrid(np.linspace(0.0, radius, 6), np.linspace(0, 2 * np.pi, 25))
            surface = (mount[:, None, None] + rho[None] * (np.cos(phi)[None] * u[:, None, None]
                                                           + np.sin(phi)[None] * v[:, None, None])
                       + (rho ** 2 / (4 * focal))[None] * axis[:, None, None])
            feed = np.stack([mount, mount + focal * axis])
            return surface, feed

        region_colors = [mcolors.to_rgba(c) for c in ("#D95319", "#EDB120", "#9AA5B1")]

        # G(φ) of the chosen pattern, with the angle of the interferer.
        inset = fig.add_axes([0.71, 0.4, 0.25, 0.38]) if interferer is not None else None
        curve_angles = np.concatenate([np.linspace(0.0, 10.0, 201), np.linspace(10.0, 180.0, 341)])
        marks = {}

        def _draw_inset() -> None:
            if inset is None:  # no interferer: no gain pattern to show
                return
            inset.clear()
            edge = _main_edge()
            other = "aperture" if antenna["model"] == "s465" else "s465"  # dotted, for comparison
            inset.plot(curve_angles, _gain(curve_angles, other), color=PALETTE["text_muted"], linewidth=0.9,
                       linestyle=":", label=_model_name(other))
            inset.plot(curve_angles, _gain(curve_angles), color=PALETTE["text"], linewidth=1.1,
                       label=_model_name())
            back = calculations.ground_pattern_back_deg(antenna["model"], diameter, freq)
            spans = ((0.0, edge), (edge, back), (back, 180.0)) if back else ((0.0, edge), (edge, 180.0))
            for (low, high), color in zip(spans, region_colors):
                inset.axvspan(low, high, color=color, alpha=0.25, linewidth=0)
            inset.legend(loc="upper right", fontsize=6.5, framealpha=0.9)
            inset.set_xscale("symlog", linthresh=10.0)
            inset.set_xlim(0.0, 180.0)
            ticks = sorted({0, 2, 5, 10, round(back or 48.0), 180} | ({20} if (back or 48.0) >= 45.0 else set()))
            inset.set_xticks(ticks)
            inset.set_xticklabels([f"{t:g}" for t in ticks])
            inset.set_ylim(min(-15.0, floor - 5.0), antenna["peak"] + 4.0)
            inset.set_xlabel("Angle from the beam axis φ [°]", fontsize=8)
            inset.set_ylabel("G [dBi]", fontsize=8)
            inset.set_title(f"Ground antenna gain ({_model_name()})\nD {diameter:g} m, {freq:g} GHz, "
                            f"Gmax {antenna['peak']:.1f} dBi", fontsize=8)
            inset.tick_params(labelsize=7)
            inset.grid(True, linewidth=0.4)
            if separation is not None:
                marks["line"] = inset.axvline(np.nan, color=red, linewidth=0.8, linestyle="--")
                marks["dot"] = inset.plot([], [], "o", color=red, markersize=8, markeredgecolor="white",
                                          zorder=5)[0]
                marks["text"] = inset.annotate("", (0, 0), xytext=(0, 12), textcoords="offset points",
                                               ha="center", fontsize=8, color=red, fontweight="bold", zorder=6,
                                               bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none",
                                                         alpha=0.85))

        def _apply_gmax(_event=None) -> None:
            try:
                value = float(gmax_var.get().replace(",", "."))
            except ValueError:
                gmax_var.set(f"{antenna['peak']:.1f}")
                return
            if not 0.0 < value < 90.0:
                gmax_var.set(f"{antenna['peak']:.1f}")
                return
            antenna["peak"], antenna["source"] = value, "set here"
            if not hasattr(self, "_gmax_override"):
                self._gmax_override = {}
            self._gmax_override[name] = value
            header.config(text=_header_text())
            _draw_inset()
            _update()
            self._pattern_changed()  # the interference in the DL budget uses the same Gmax

        gmax_entry.bind("<Return>", _apply_gmax)
        ttk.Label(gain_row, text="Pattern").pack(side=tk.LEFT, padx=(24, 6))
        pattern_choice = ttk.Combobox(gain_row, state="readonly", width=32,
                                      values=[label for label, _m in GROUND_PATTERN_CHOICES])
        pattern_choice.set(self.ground_pattern_var.get())
        pattern_choice.pack(side=tk.LEFT)

        def _pattern_chosen(_event=None) -> None:
            previous = self.ground_pattern_var.get()
            self.ground_pattern_var.set(pattern_choice.get())  # the same choice in the Interferer panel
            self._show_pattern_options()
            try:
                antenna["model"] = self._ground_pattern()[0]
            except ValueError as exc:
                messagebox.showerror("Ground antenna pattern", f"{exc}\nSet it in the Interferer panel.", parent=popup)
                self.ground_pattern_var.set(previous)
                self._show_pattern_options()
                pattern_choice.set(previous)
                return
            header.config(text=_header_text())
            _draw_inset()
            _update()
            self._pattern_changed()

        pattern_choice.bind("<<ComboboxSelected>>", _pattern_chosen)
        _draw_inset()

        def _update(_value=None):
            k = int(round(slider.val))
            hit = separation is not None and separation[k] <= half_width
            color = red if hit else MATLAB_COLORS["orange"]
            if state["cone"] is not None:
                state["cone"].remove()
            x, y, z = _cone(k)
            state["cone"] = ax.plot_surface(x, y, z, color=color, alpha=0.35, linewidth=0, shade=False)
            for artist in state.get("dish", ()):
                artist.remove()
            surface, feed = _dish(k)
            state["dish"] = (
                ax.plot_surface(*surface, color="#B8BEC6", edgecolor="#6B737C", linewidth=0.3, shade=True),
                ax.plot(feed[:, 0], feed[:, 1], feed[:, 2], color="#4D4D4D", linewidth=1.2)[0],
            )
            satellite.set_data_3d([track[0, k]], [track[1, k]], [track[2, k]])
            when = first + pd.Timedelta(seconds=float(position[k]) * step_s)
            text = f"{when:%Y-%m-%d %H:%M:%S} UTC · beam Az {az[k]:.1f}°, El {el[k]:.1f}°"
            if moving_artists:  # the LEO interferer now
                up_now = bool(i_el[k] > 0.0)
                point = calculations.enu_unit_vector(i_az[k], i_el[k])
                moving_artists["line"].set_data_3d(*([[0, v] for v in point] if up_now else ([], [], [])))
                moving_artists["mark"].set_data_3d(*([[v] for v in point] if up_now else ([], [], [])))
                ring = (calculations.enu_unit_vector(*calculations.sky_circle_deg(i_az[k], i_el[k], half_width))
                        if up_now else ([], [], []))
                moving_artists["ring"].set_data_3d(*ring)
                moving_artists["text"].set_position_3d((point[0], point[1], point[2] + 0.06))
                moving_artists["text"].set_text(f"Interferer\nAz {i_az[k]:.1f}°, El {i_el[k]:.1f}°" if up_now else "")
            if separation is not None and np.isnan(separation[k]):
                text += " · the LEO interferer is below the horizon"
                for key in ("line", "dot"):
                    marks[key].set_visible(False)
                marks["text"].set_text("")
            elif separation is not None:
                for key in ("line", "dot"):
                    marks[key].set_visible(True)
                gain = float(_gain(separation[k]))
                text += (f" · {separation[k]:.1f}° from the interferer" + ("  ✗ IN THE BEAM ZONE" if hit else "")
                         + f"\nGround antenna gain towards it ({_model_name()}): {gain:.1f} dBi ({_region(separation[k])}, "
                           f"{gain - antenna['peak']:.1f} dB from the peak)")
                marks["line"].set_xdata([separation[k], separation[k]])
                marks["dot"].set_data([separation[k]], [gain])
                marks["text"].xy = (separation[k], gain)
                marks["text"].set_text(f"towards interferer\n{gain:.1f} dBi at {separation[k]:.1f}°")
            title.set_text(text)
            title.set_color(red if hit else PALETTE["text"])
            fig.canvas.draw_idle()

        slider_ax = fig.add_axes([0.08, 0.04, 0.52, 0.03])
        slider = Slider(slider_ax, "s", 0, len(az) - 1, valinit=0, valstep=1)
        slider.valtext.set_visible(False)
        slider.on_changed(_update)
        check_ax = fig.add_axes([0.71, 0.14, 0.2, 0.06] if interferer is not None else [0.66, 0.025, 0.2, 0.06])
        check_ax.set_axis_off()
        checks = CheckButtons(check_ax, ["Beam ×5"], [False])
        for label in checks.labels:
            label.set_fontsize(9)

        def _toggle(_label):
            state["wide"] = not state["wide"]
            _update()

        checks.on_clicked(_toggle)
        if separation is not None and np.isfinite(separation).any():
            slider.set_val(int(np.nanargmin(separation)))  # start at the closest approach
        else:
            _update()
        canvas.draw()
        popup._keep = (fig, slider, checks)  # the widgets must stay referenced to keep working

    def _draw_skyplot(self) -> None:
        """Draw the passes of the day on the sky plot, the selected one highlighted."""

        fig = getattr(self, "skyplot_fig", None)
        if fig is None:
            return
        fig.clear()
        ax = fig.add_subplot(projection="polar")
        _style_skyplot_axes(ax)
        name = self.gs_var.get()
        try:
            _path, mask = self._station_mask(name)
            min_el = self._min_elevation()
        except Exception:
            mask, min_el = None, None
        if min_el is not None:
            azimuth = np.arange(0.0, 360.5, 1.0)
            required = np.clip(np.maximum(min_el, calculations.mask_elevation_deg(azimuth, mask)), 0.0, 90.0)
            ax.fill_between(np.radians(azimuth), 90.0 - required, 90.0, color="#9A9A9A", alpha=0.3, linewidth=0)

        interferer, interferer_error = None, ""
        if hasattr(self, "interferer_var"):
            try:
                interferer = self._interferer()
            except ValueError as exc:
                interferer_error = str(exc)
        interferer_color = MATLAB_COLORS["red"]
        def _zone(i_az, i_el, i_radius):
            ring_az, ring_el = calculations.sky_circle_deg(i_az, i_el, i_radius)
            ring_theta = np.unwrap(np.radians(ring_az))
            ring_r = np.clip(90.0 - ring_el, 0.0, 90.0)
            ax.fill(ring_theta, ring_r, color=interferer_color, alpha=0.15, linewidth=0)
            ax.plot(ring_theta, ring_r, color=interferer_color, linewidth=0.7, linestyle="--")
            ax.plot(np.radians(i_az), 90.0 - i_el, "x", color=interferer_color, markersize=5, markeredgewidth=1.2)

        moving = interferer is not None and self._interferer_kind() == "leo"
        if interferer is not None and not moving:
            _zone(*interferer)
        crossing_passes = []
        result_lines = []

        df = self.df_all
        windows = getattr(self, "contact_windows", []) or []
        selection = self.contact_listbox.curselection() if windows else ()
        selected = selection[0] if selection and selection[0] < len(windows) else None
        title = name
        if not df.empty and "Azimuth (°)" in df.columns:
            for k, (start, end, _direction) in enumerate(windows):
                mask_rows = (df["Time (UTC)"] >= start) & (df["Time (UTC)"] <= end)
                if "Visible" in df.columns and (mask_rows & df["Visible"]).any():
                    mask_rows &= df["Visible"]
                seen = df.loc[mask_rows]
                if seen.empty:
                    continue
                theta = np.unwrap(np.radians(seen["Azimuth (°)"].to_numpy(dtype=float)))
                radius = 90.0 - seen["Elevation (°)"].to_numpy(dtype=float)
                crosses = interferer is not None and self._interferer_approach(seen, interferer).crosses
                if crosses:
                    crossing_passes.append(k + 1)
                if k == selected:
                    continue
                ax.plot(theta, radius, color="#E3A5A5" if crosses else "#B0B0B0", linewidth=0.8)
            if selected is not None:
                start, end, _direction = windows[selected]
                mask_rows = (df["Time (UTC)"] >= start) & (df["Time (UTC)"] <= end)
                if "Visible" in df.columns and (mask_rows & df["Visible"]).any():
                    mask_rows &= df["Visible"]
                seen = df.loc[mask_rows]
                theta = np.unwrap(np.radians(seen["Azimuth (°)"].to_numpy(dtype=float)))
                elevation = seen["Elevation (°)"].to_numpy(dtype=float)
                color = MATLAB_COLORS["blue"]
                ax.plot(theta, 90.0 - elevation, color=color, linewidth=1.8)
                ax.plot(theta[0], 90.0 - elevation[0], "o", color=color, markersize=4)
                ax.plot(theta[-1], 90.0 - elevation[-1], "^", color=color, markersize=5)
                top = int(np.argmax(elevation))
                ax.plot(theta[top], 90.0 - elevation[top], ".", color=MATLAB_COLORS["orange"], markersize=6)
                title = f"{name} · pass {selected + 1} · {start:%H:%M}–{end:%H:%M}"
                if interferer is not None:
                    approach = self._interferer_approach(seen, interferer)
                    first = pd.Timestamp(seen["Time (UTC)"].iloc[0])
                    fine_theta = np.unwrap(np.radians(approach.az_deg))
                    fine_r = 90.0 - approach.el_deg
                    c = approach.closest
                    if moving:  # the LEO interferer during the pass (dotted), its zone at the closest approach
                        up = approach.interferer_el_deg > 0.0
                        track_theta = np.radians(np.where(up, approach.interferer_az_deg, np.nan))
                        ax.plot(track_theta, 90.0 - approach.interferer_el_deg, color=interferer_color,
                                linewidth=1.0, linestyle=":")
                        if np.isfinite(approach.separation_deg[c]):
                            _zone(approach.interferer_az_deg[c], approach.interferer_el_deg[c], interferer[2])

                    def _at(i):
                        when = first + pd.Timedelta(seconds=float(approach.position[i]) * self._step_s)
                        return f"Az {approach.az_deg[i]:.1f}°, El {approach.el_deg[i]:.1f}° at {when:%H:%M:%S}"

                    if approach.crosses:
                        inside = slice(approach.entry, approach.exit + 1)
                        ax.plot(fine_theta[inside], fine_r[inside], color=interferer_color, linewidth=2.2)
                        seconds = (approach.position[approach.exit] - approach.position[approach.entry]) * self._step_s
                        result_lines += [
                            f"✗ Pass {selected + 1} points within {interferer[2]:.1f}° of the interferer "
                            f"for {seconds:.0f} s:",
                            f"  in   {_at(approach.entry)}",
                            f"  out  {_at(approach.exit)}",
                        ]
                    elif not np.isfinite(approach.min_separation_deg):
                        result_lines.append(f"✓ The LEO interferer is below the horizon during pass {selected + 1}.")
                    else:
                        result_lines.append(f"✓ Pass {selected + 1} stays more than {interferer[2]:.1f}° from "
                                            "the interferer.")
                    if np.isfinite(approach.min_separation_deg):
                        result_lines.append(f"  closest {approach.min_separation_deg:.1f}°: {_at(c)}")
                        ax.plot(fine_theta[c], fine_r[c], "D", color=interferer_color, markersize=4)
                        ax.annotate(f"Az {approach.az_deg[c]:.1f}°\nEl {approach.el_deg[c]:.1f}°",
                                    (fine_theta[c], fine_r[c]), xytext=(6, -10), textcoords="offset points",
                                    fontsize=6, color=interferer_color,
                                    bbox={"boxstyle": "round,pad=0.15", "fc": "white", "ec": "none", "alpha": 0.8})
            try:
                title += f"\n{df['Time (UTC)'].iloc[0]:%Y-%m-%d}"
            except (ValueError, AttributeError):
                pass
        if interferer is not None and windows:
            result_lines.append(
                f"Passes of the day towards the interferer: {', '.join(map(str, crossing_passes))}"
                if crossing_passes else "No pass of the day points towards the interferer."
            )
        if hasattr(self, "interferer_result_var"):
            if interferer is not None:
                hint = "Select a pass to see where the antenna comes closest to the interferer."
            elif self.interferer_var.get():
                hint = (f"The interferer is at {self._interferer_station()}: analyse that station to see it here.")
            else:
                hint = "Tick Active and enter the station, the type and where the interferer is."
            self.interferer_result_var.set(interferer_error or "\n".join(result_lines) or hint)
            self.interferer_result_label.configure(
                foreground=PALETTE["danger"] if interferer_error or crossing_passes
                else PALETTE["text"] if result_lines else PALETTE["text_muted"])
        ax.set_title(title, fontsize=7, pad=12)
        fig.subplots_adjust(left=0.1, right=0.9, top=0.76, bottom=0.08)
        self.skyplot_canvas.draw_idle()

    def save_skyplot(self) -> None:
        """Save the sky plot as PNG, PDF or SVG."""

        fig = getattr(self, "skyplot_fig", None)
        if fig is None:
            return
        project = _project_slug(self.project_var.get()) if self.project_var.get().strip() else "passes"
        selection = self.contact_listbox.curselection()
        suffix = f"_pass{selection[0] + 1}" if selection else ""
        path = filedialog.asksaveasfilename(
            title="Save Sky Plot",
            defaultextension=".png",
            initialfile=f"{project}_skyplot{suffix}.png",
            filetypes=[("PNG Image", "*.png"), ("PDF File", "*.pdf"), ("SVG Image", "*.svg"), ("All Files", "*.*")],
        )
        if not path:
            return
        try:
            fig.savefig(path, dpi=200, facecolor="white")
        except Exception as exc:
            messagebox.showerror("Save Sky Plot", f"Could not save: {exc}")

    def on_contact_select(self, event):
        selection = self.contact_listbox.curselection()
        if not selection:
            self.clear_plot_and_table()
            self.clear_uplink_table()
            self.selected_pass_var.set(NO_PASS_SELECTED)
            self._draw_skyplot()
            return

        idx = selection[0]
        start, end, _ = self.contact_windows[idx]
        self.selected_pass_var.set(self.contact_listbox.get(idx))
        self._draw_skyplot()
        if not self.link_budget_enabled:
            return
        mask = (self.df_all["Time (UTC)"] >= start) & (self.df_all["Time (UTC)"] <= end)
        df_pass = self.df_all[mask].copy()
        self.current_table_df = df_pass

        self.clear_uplink_table()
        self.clear_plot_and_table()

        # Constrained layout leaves room for the twin axis of the middle plot,
        # whose right-hand label otherwise ran into the Doppler plot.
        fig, (ax1, ax2, ax3) = plt.subplots(
            1,
            3,
            figsize=(12, 4),
            gridspec_kw={"width_ratios": [1, 1, 1]},
            layout="constrained",
        )

        tk_bg_color = self.root.cget("bg")
        try:
            r, g, b = self.root.winfo_rgb(tk_bg_color)
            mpl_bg_color = f"#{r // 256:02x}{g // 256:02x}{b // 256:02x}"
        except tk.TclError:
            mpl_bg_color = "#F0F0F0"
        fig.patch.set_facecolor(mpl_bg_color)

        ax1.plot(df_pass["Time (UTC)"], df_pass["Elevation (°)"], label="Elevation (°)", color=MATLAB_COLORS["blue"])
        ax1.set_ylabel("Elevation (°)", color=MATLAB_COLORS["blue"], fontsize=8)
        ax1.tick_params(axis="both", labelcolor=MATLAB_COLORS["blue"], labelsize=8)
        ax1.set_xlabel("Time (UTC)", fontsize=8)
        ax1.xaxis.set_major_locator(MinuteLocator(interval=1))
        ax1.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
        ax1.grid(True)
        ax1.set_title("Elevation Angle")
        if "Azimuth (°)" in df_pass.columns:
            # Azimuth on a second axis; the line is broken where it wraps across North (359° → 0°).
            azimuth = df_pass["Azimuth (°)"].to_numpy(dtype=float).copy()
            wrap = np.abs(np.diff(azimuth)) > 180.0
            azimuth[1:][wrap] = np.nan
            ax1_az = ax1.twinx()
            ax1_az.plot(df_pass["Time (UTC)"], azimuth, label="Azimuth (°)", color=MATLAB_COLORS["orange"],
                        linestyle="--")
            ax1_az.set_ylim(0, 360)
            ax1_az.set_yticks(range(0, 361, 90))
            ax1_az.set_ylabel("Azimuth (° from North)", color=MATLAB_COLORS["orange"], fontsize=8)
            ax1_az.tick_params(axis="y", labelcolor=MATLAB_COLORS["orange"], labelsize=8)
            ax1.set_title("Elevation and Azimuth")

        ax2_1 = ax2
        ax2_2 = ax2.twinx()
        ax2_1.plot(df_pass["Time (UTC)"], df_pass["Eb/No (dB)"], label="Eb/No (dB)", color=MATLAB_COLORS["orange"])
        if "Interference (dB)" in df_pass.columns:
            # The interference only adds noise: without it Eb/No is higher by exactly its degradation.
            ax2_1.plot(df_pass["Time (UTC)"], df_pass["Eb/No (dB)"] + df_pass["Interference (dB)"].fillna(0.0),
                       label="Eb/No without interferer", color=PALETTE["text_muted"], linestyle=":", linewidth=1.4)
        ax2_1.set_ylabel("Eb/No (dB)", color=MATLAB_COLORS["orange"], fontsize=8)
        ax2_1.tick_params(axis="both", labelcolor=MATLAB_COLORS["orange"], labelsize=8)
        ax2_2.plot(
            df_pass["Time (UTC)"],
            df_pass["C/(No+Io) (dBHz)"],
            label="C/(No+Io) (dBHz)",
            color=MATLAB_COLORS["green"],
            linestyle="--",
        )
        ax2_2.set_ylabel("C/(No+Io) (dBHz)", color=MATLAB_COLORS["green"], fontsize=8)
        ax2_2.tick_params(axis="both", labelcolor=MATLAB_COLORS["green"], labelsize=8)
        ax2.set_xlabel("Time (UTC)", fontsize=8)
        ax2.xaxis.set_major_locator(MinuteLocator(interval=1))
        ax2.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
        ax2.grid(True)
        ax2.set_title("Link Quality (Eb/No & C/(No+Io))")
        lines, labels = ax2_1.get_legend_handles_labels()
        lines2, labels2 = ax2_2.get_legend_handles_labels()
        ax2.legend(lines + lines2, labels + labels2, loc="best", fontsize=7)

        ax3.plot(df_pass["Time (UTC)"], df_pass["Doppler Shift (kHz)"], color=MATLAB_COLORS["purple"])
        ax3.set_xlabel("Time (UTC)", fontsize=8)
        ax3.set_ylabel("Doppler (kHz)", color=MATLAB_COLORS["purple"], fontsize=8)
        ax3.tick_params(axis="both", labelcolor=MATLAB_COLORS["purple"], labelsize=8)
        ax3.xaxis.set_major_locator(MinuteLocator(interval=1))
        ax3.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
        ax3.grid(True)
        ax3.set_title("Doppler Shift")
        if "Doppler Rate (Hz/s)" in df_pass.columns:
            ax3_rate = ax3.twinx()
            ax3_rate.plot(df_pass["Time (UTC)"], df_pass["Doppler Rate (Hz/s)"], color=MATLAB_COLORS["orange"],
                          linestyle="--")
            ax3_rate.set_ylabel("Doppler rate (Hz/s)", color=MATLAB_COLORS["orange"], fontsize=8)
            ax3_rate.tick_params(axis="y", labelcolor=MATLAB_COLORS["orange"], labelsize=8)
            ax3.set_title("Doppler Shift and Rate")
        # Rotated time labels, set on the axes: fig.autofmt_xdate() would call
        # subplots_adjust, which the constrained layout does not allow.
        for ax in (ax1, ax2, ax3):
            ax.tick_params(axis="x", labelrotation=30)

        canvas_plot_widget = FigureCanvasTkAgg(fig, master=self.plot_frame)
        canvas_plot_widget.draw()
        canvas_plot_widget.get_tk_widget().pack(side=tk.LEFT, anchor="nw", fill=tk.BOTH, expand=True)
        plt.close(fig)  # embedded in Tk: no pyplot figure left behind

        # Columns of the pass table: (data column, short heading, group, description).
        column_specs = [
            ("Time (UTC)", "Time UTC", None, "Time of the sample (UTC); the date is in the pass name."),
            ("Elevation (°)", "El [°]", "Geometry", "Elevation of the satellite seen from the station."),
            ("Azimuth (°)", "Az [°]", "Geometry", "Azimuth of the satellite, from North clockwise."),
            ("Slant Range (km)", "Range [km]", "Geometry", "Distance station–satellite."),
            ("Off Boresight Angle (°)", "Nadir Ang. [°]", "Geometry",
             "Angle from the satellite antenna boresight (nadir) towards the station."),
            ("Doppler Shift (kHz)", "Doppler [kHz]", "Geometry", "Doppler shift of the downlink carrier."),
            ("Doppler Rate (Hz/s)", "Dop. Rate [Hz/s]", "Geometry",
             "Rate of change of the downlink Doppler shift (from the range acceleration)."),
            ("Sun Separation (°)", "Sun Sep. [°]", "Geometry",
             "Angle between the Sun and the satellite seen from the station (the antenna axis)."),
            ("Path Loss (dB)", "FSL [dB]", "Link Budget", "Free space loss."),
            ("Atmospheric Att (dB)", "Atm. [dB]", "Link Budget",
             "ITU-R atmospheric attenuation at this elevation."),
            ("Sun Noise (dB)", "Sun [dB]", "Link Budget",
             "G/T degradation from the Sun noise in the ground antenna beam (Sun outage)."),
            ("Interferer Separation (°)", "Interf. Sep. [°]", "Link Budget",
             "Angle between the interferer and the antenna axis (the satellite)."),
            ("GS Gain to Interferer (dBi)", "G→Interf. [dBi]", "Link Budget",
             "Ground antenna gain towards the interferer (the pattern chosen in the Interferer panel)."),
            ("Interference I0 (dBm/Hz)", "I0 [dBm/Hz]", "Link Budget",
             "Interference density at the receiver: level at 0 dBi + gain towards it - rejection."),
            ("Interference (dB)", "Interf. [dB]", "Link Budget",
             "C/N0 degradation from the interference, 10 log(1 + I0/N0)."),
            ("Interferer Az (°)", "Interf. Az [°]", "Link Budget", "Azimuth of the LEO interferer."),
            ("Interferer El (°)", "Interf. El [°]", "Link Budget",
             "Elevation of the LEO interferer (no interference while it is below the horizon)."),
            ("G/T GS (dB/K)", "G/T [dB/K]", "Link Budget",
             "Ground station G/T at this elevation, with the Sun noise and the interference."),
            ("S/C Antenna Gain (dBi)", "S/C Gain [dBi]", "Link Budget",
             "Satellite antenna gain towards the station, from the pattern."),
            ("EIRP (dBW)", "EIRP [dBW]", "Link Budget", "Satellite EIRP towards the station."),
            ("Link Losses (dB)", "Losses [dB]", "Link Budget",
             "Ionospheric, polarisation and multipath losses of the Static LB · Downlink tab."),
            ("Rx Power (dBW)", "Rx Pwr [dBW]", "Link Budget", "Received power."),
            ("C/(No+Io) (dBHz)", "C/(N0+I0) [dBHz]", "Link Budget",
             "Carrier to noise (and interference) density ratio."),
            ("Eb/No (dB)", "Eb/N0 [dB]", "Link Budget", "Energy per bit to noise density ratio."),
            ("PFD (dBW/m²/4kHz)", "PFD [dBW/m²]", "PFD", "Power flux density at the ground in 4 kHz."),
        ]
        column_specs = [c for c in column_specs if c[0] == "Time (UTC)" or c[0] in df_pass.columns]
        groups = [g for g in ("Geometry", "Link Budget", "PFD") if any(c[2] == g for c in column_specs)]
        if not hasattr(self, "_table_group_vars"):
            self._table_group_vars = {g: tk.BooleanVar(value=True) for g in ("Geometry", "Link Budget", "PFD")}

        toggles = ttk.Frame(self.table_frame)
        toggles.pack(fill=tk.X, pady=(0, 4))
        ttk.Label(toggles, text="Columns:").pack(side=tk.LEFT)
        for group in groups:
            ttk.Checkbutton(
                toggles, text=group, variable=self._table_group_vars[group], command=lambda: _show_columns()
            ).pack(side=tk.LEFT, padx=(8, 0))
        ttk.Label(
            toggles, text="(hover a heading for its full name)", foreground=PALETTE["text_muted"]
        ).pack(side=tk.LEFT, padx=(12, 0))

        columns = [c[0] for c in column_specs]
        table = ttk.Treeview(self.table_frame, columns=columns, show="headings")
        table.tag_configure("evenrow", background=PALETTE["row_even"])
        table.tag_configure("oddrow", background=PALETTE["row_odd"])
        table.tag_configure("fail", foreground=PALETTE["danger"])
        rows = []
        for _, row in df_pass.iterrows():
            values = [row["Time (UTC)"].strftime("%H:%M:%S")]
            for col in columns[1:]:
                value = row.get(col, "")
                values.append(f"{value:.2f}" if isinstance(value, (int, float)) and value == value else value)
            rows.append(values)
        heading_font = tkfont.nametofont("TkHeadingFont")
        body_font = tkfont.nametofont("TkDefaultFont")
        for k, (col, short, _group, _text) in enumerate(column_specs):
            table.heading(col, text=short)
            widest = max([heading_font.measure(short)] + [body_font.measure(str(r[k])) for r in rows])
            table.column(col, anchor="center", width=widest + 18, minwidth=40, stretch=False)
        # Samples above the PFD limit in red (the limit and the margin are not shown as columns).
        margins = df_pass["PFD Margin (dB)"].tolist() if "PFD Margin (dB)" in df_pass.columns else [None] * len(rows)
        for i, (values, margin) in enumerate(zip(rows, margins)):
            tags = ["evenrow" if i % 2 == 0 else "oddrow"]
            if margin is not None and margin == margin and margin < 0:
                tags.append("fail")
            table.insert("", "end", values=values, tags=tuple(tags))
        _TreeviewHeadingTooltip(table, {c[0]: f"{c[0]}: {c[3]}" for c in column_specs})

        def _show_columns():
            shown = [c[0] for c in column_specs if c[2] is None or self._table_group_vars[c[2]].get()]
            table.configure(displaycolumns=shown)

        _show_columns()
        table_vscroll = ttk.Scrollbar(self.table_frame, orient=tk.VERTICAL, command=table.yview)
        table_hscroll = ttk.Scrollbar(self.table_frame, orient=tk.HORIZONTAL, command=table.xview)
        table.configure(yscrollcommand=table_vscroll.set, xscrollcommand=table_hscroll.set)
        table_vscroll.pack(side=tk.RIGHT, fill=tk.Y)
        table_hscroll.pack(side=tk.BOTTOM, fill=tk.X)
        table.pack(fill=tk.BOTH, expand=True)

    # ------------------------------------------------------------------
    # Miscellaneous actions
    # ------------------------------------------------------------------

    def show_about(self):
        """Show the version, the author and the licence of the program."""
        lines = [
            f"Satellite Link Budget Tool {APP_VERSION}",
            "Orbit prediction & downlink/uplink budget analysis",
            "",
            f"Author: {APP_AUTHOR}",
        ]
        license_text = self.license_status.summary()
        if license_text:
            lines += ["", license_text]
        messagebox.showinfo("About", "\n".join(lines), parent=self.root)

    def exit_app(self):
        """Close the program: the Exit button, Ctrl+Q and the window close button."""

        plt.close("all")
        self.root.quit()
        self.root.destroy()
        sys.exit()

    def show_antenna_pattern(self):
        popup = tk.Toplevel(self.root)
        source = self.pattern_file_var.get().removeprefix("Pattern: ").split("  ·  ")[0]
        mission = f"{self.current_sat.name}: " if self.current_sat else ""
        popup.title(f"Satellite Antenna Pattern – {mission}{os.path.basename(source) or source}")
        popup.geometry("640x440")
        popup.configure(bg=PALETTE["bg"])

        from calculations import ANTENNA_PATTERN_ANGLES, ANTENNA_PATTERN_GAINS

        fig, ax = plt.subplots(figsize=(6, 4))
        ax.plot(ANTENNA_PATTERN_ANGLES, ANTENNA_PATTERN_GAINS, marker="o", linestyle="-")
        ax.set_xlabel("Angle from nadir (boresight) [deg]", fontsize=8)
        ax.set_ylabel("Gain [dBi]", fontsize=8)
        ax.set_title(f"Satellite Antenna Gain Pattern\n{source}", fontsize=8)
        ax.tick_params(axis="both", labelsize=8)
        ax.grid(True)
        canvas_popup = FigureCanvasTkAgg(fig, master=popup)
        canvas_popup.draw()
        canvas_popup.get_tk_widget().pack(side=tk.LEFT, anchor="nw", fill=tk.BOTH, expand=True)
        plt.close(fig)  # embedded in Tk: no pyplot figure left behind

    def load_antenna_pattern_file(self):
        """Load the satellite antenna pattern (angle from nadir, gain in dBi) from a CSV file."""
        file_path = filedialog.askopenfilename(
            title="Select Satellite Antenna Pattern File",
            filetypes=[("CSV files", "*.csv"), ("Text files", "*.txt"), ("All files", "*.*")],
        )
        if not file_path:
            return
        try:
            load_antenna_pattern(file_path)
            self._show_pattern_source(f"Pattern: {os.path.abspath(file_path)} (this session only)")
            messagebox.showinfo("Success", "Satellite antenna pattern loaded successfully.")
            self.set_analysis_stale()
            # The static tabs read the Tx antenna gain from the pattern.
            for refresh in self._static_lb_refreshers:
                refresh()
        except Exception as e:
            messagebox.showerror("Error", f"Failed to load antenna pattern: {e}")

    def export_table_csv(self):
        """Export the currently displayed table to a CSV file."""
        if self.current_table_df.empty:
            messagebox.showwarning("Warning", "Please select a contact window first.")
            return
        file_path = filedialog.asksaveasfilename(
            defaultextension=".csv",
            filetypes=[("CSV files", "*.csv"), ("All files", "*.*")],
        )
        if not file_path:
            return
        try:
            with open(file_path, "w", newline="", encoding="utf-8-sig") as f:
                project = self.project_var.get().strip()
                if project:
                    # Project and pass on the first lines, then the table.
                    f.write(f"Project,{project}\n")
                    f.write(f"Pass,{self.selected_pass_var.get()}\n\n")
                self.current_table_df.to_csv(f, index=False)
            messagebox.showinfo("Export Successful", f"Data exported to {file_path}")
        except Exception as e:
            messagebox.showerror("Error", f"Failed to export CSV: {e}")

    # ------------------------------------------------------------------
    # Fixed-elevation preliminary link budget (no TLE required)
    # ------------------------------------------------------------------

    def show_fixed_downlink_link_budget(self):
        """Show the static (fixed-elevation) downlink link budget tab."""

        self.main_tabs.select(self.static_dl_tab)

    def show_fixed_uplink_link_budget(self):
        """Show the static (fixed-elevation) uplink link budget tab."""

        self.main_tabs.select(self.static_ul_tab)

    def _build_static_downlink_view(self, parent):
        """The fixed-elevation preliminary downlink link budget, in ``parent``."""

        self._build_fixed_link_budget_view(
            parent,
            "Fixed-Elevation Downlink Link Budget",
            freq_entry=self.freq_entry,
            freq_label="Frequency [GHz]",
            eirp_entry=self.eirp_sat_entry,
            eirp_label="EIRP SAT [dBW]",
            gt_entry=self.gt_gs_entry,
            gt_label="G/T GS [dB/K]",
            demod_loss_entry=self.demod_loss_entry,
            demod_loss_label="Demodulator Loss [dB]",
            bitrate_entry=self.bitrate_entry,
            bitrate_label="Coded Bit Rate [Mbps]",
            overhead_entry=self.overhead_entry,
            overhead_label="Overhead (coded / info)",
            other_att_entry=self.other_att_entry,
            other_att_label="Other Attenuations [dB]",
            rolloff_entry=self.rolloff_entry,
            spectral_eff_entry=self.spectral_eff_entry,
            rx_is_ground_station=True,
        )

    def _build_static_uplink_view(self, parent):
        """The fixed-elevation preliminary uplink link budget, in ``parent``."""

        self._build_fixed_link_budget_view(
            parent,
            "Fixed-Elevation Uplink Link Budget",
            freq_entry=self.uplink_freq_entry,
            freq_label="Uplink Frequency [GHz]",
            eirp_entry=self.eirp_gs_entry,
            eirp_label="EIRP GS [dBW]",
            gt_entry=self.gt_sat_entry,
            gt_label="G/T SAT [dB/K]",
            demod_loss_entry=self.demod_loss_ul_entry,
            demod_loss_label="Sat Demod Loss [dB]",
            bitrate_entry=self.uplink_bitrate_entry,
            bitrate_label="UL Coded Bit Rate [Mbps]",
            overhead_entry=self.uplink_overhead_entry,
            overhead_label="UL Overhead (coded / info)",
            other_att_entry=self.other_att_ul_entry,
            other_att_label="Uplink Other Attenuations [dB]",
            rolloff_entry=self.uplink_rolloff_entry,
            spectral_eff_entry=self.uplink_spectral_eff_entry,
            rx_is_ground_station=False,
        )

    def _build_fixed_link_budget_view(
        self,
        parent: tk.Widget,
        title: str,
        freq_entry: ttk.Entry,
        freq_label: str,
        eirp_entry: ttk.Entry,
        eirp_label: str,
        gt_entry: ttk.Entry,
        gt_label: str,
        demod_loss_entry: ttk.Entry,
        demod_loss_label: str,
        bitrate_entry: ttk.Entry,
        bitrate_label: str,
        overhead_entry: ttk.Entry,
        overhead_label: str,
        other_att_entry: ttk.Entry,
        other_att_label: str,
        rolloff_entry: ttk.Entry,
        spectral_eff_entry: ttk.Entry,
        rx_is_ground_station: bool = True,
    ):
        """Build, in ``parent`` (a main window tab), a TLE-independent fixed-elevation link budget.

        This is the standard preliminary "worst case" check: pick a single
        (typically minimum) elevation angle and satellite altitude, derive
        the slant range purely from that geometry, and verify a link margin
        exists before running the full TLE-based pass analysis. Frequency,
        G/T, bit rate and the other panel values are shared with the pass
        analysis tab of the same direction so they don't need to be retyped.

        The view's own inputs are grouped as in a formal static link budget
        sheet (geometry, data channel and requirements, transmitter,
        propagation and PFD limit, receiver) plus favourable/adverse
        tolerances for the statistical margins. Each section, and each part
        of the results (summary, link budget, PFD check, link budget with
        tolerances), is a page picked from a sidebar; the action buttons and
        the status stay visible above the pages. The inputs can be saved
        into / loaded from a parameters JSON file (as the
        ``fixed_elevation_downlink`` / ``fixed_elevation_uplink`` section),
        and are filled from ``parameters.json`` at startup and whenever a
        parameters file is imported.
        """

        section = calculations.FIXED_LINK_BUDGET_SECTIONS["downlink" if rx_is_ground_station else "uplink"]
        tx_side, rx_side = ("S/C", "GS") if rx_is_ground_station else ("GS", "S/C")

        # The view lives in a tab of the main window for the whole session.
        win = parent

        recap_font_family = _pick_font(["Segoe UI", "Helvetica Neue", "Helvetica", "Arial"])
        direction_text = "Downlink (S/C → GS)" if rx_is_ground_station else "Uplink (GS → S/C)"

        # Layout: an action bar (buttons and status), then a sidebar listing
        # the input and result pages next to the page shown.
        action_bar = ttk.Frame(win, style="Toolbar.TFrame", padding=(16, 10))
        action_bar.pack(fill=tk.X)
        button_row = ttk.Frame(action_bar, style="Toolbar.TFrame")
        button_row.pack(side=tk.LEFT)
        status_box = ttk.Frame(action_bar, style="Toolbar.TFrame")
        status_box.pack(side=tk.LEFT, fill=tk.X, expand=True, padx=(16, 0))
        tk.Frame(win, bg=PALETTE["border"], height=1).pack(fill=tk.X)

        main_area = ttk.Frame(win)
        main_area.pack(fill=tk.BOTH, expand=True)
        sidebar = tk.Frame(main_area, bg=PALETTE["surface"], width=236)
        sidebar.pack(side=tk.LEFT, fill=tk.Y)
        sidebar.pack_propagate(False)
        tk.Frame(main_area, bg=PALETTE["border"], width=1).pack(side=tk.LEFT, fill=tk.Y)
        pages_book = ttk.Notebook(main_area, style="Pages.TNotebook")
        pages_book.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)

        # key -> {"container", "body", "canvas", "nav", "label", "badge", "enabled"}
        pages: dict[str, dict] = {}
        current_page = {"key": None}
        nav_font = (recap_font_family, 10)
        nav_font_selected = (recap_font_family, 10, "bold")

        def _paint_nav(key: str, hover: bool = False) -> None:
            page = pages[key]
            if not page["enabled"]:
                bg, fg, bar, font = PALETTE["surface"], PALETTE["nav_disabled"], PALETTE["surface"], nav_font
            elif current_page["key"] == key:
                bg, fg, bar, font = PALETTE["accent_light"], PALETTE["accent_dark"], PALETTE["accent"], nav_font_selected
            else:
                bg = PALETTE["surface_alt"] if hover else PALETTE["surface"]
                fg, bar, font = PALETTE["text"], bg, nav_font
            page["nav"].configure(bg=bg)
            page["bar"].configure(bg=bar)
            page["label"].configure(bg=bg, fg=fg, font=font)
            page["badge"].configure(bg=bg)

        def _show_page(key: str) -> None:
            if key not in pages or not pages[key]["enabled"]:
                return
            previous = current_page["key"]
            current_page["key"] = key
            pages_book.select(pages[key]["container"])
            pages[key]["canvas"].yview_moveto(0)
            for other in {previous, key} - {None}:
                _paint_nav(other)

        def _set_page_enabled(key: str, enabled: bool) -> None:
            pages[key]["enabled"] = enabled
            pages[key]["nav"].configure(cursor="hand2" if enabled else "arrow")
            _paint_nav(key)

        def _set_page_badge(key: str, text: str = "", colour: str | None = None) -> None:
            pages[key]["badge"].configure(text=text, fg=colour or PALETTE["text_muted"])

        def _nav_caption(text: str) -> None:
            tk.Label(
                sidebar,
                text=text,
                bg=PALETTE["surface"],
                fg=PALETTE["text_muted"],
                font=(recap_font_family, 8, "bold"),
                anchor="w",
            ).pack(fill=tk.X, padx=18, pady=(16, 4))

        def _add_page(key: str, nav_text: str, heading: str = "", description: str = "") -> ttk.Frame:
            """Add a page and its sidebar entry; return the frame for its content."""

            container, body, canvas = self._make_scrollable_frame(pages_book)
            pages_book.add(container)
            nav = tk.Frame(sidebar, bg=PALETTE["surface"], cursor="hand2")
            nav.pack(fill=tk.X)
            bar = tk.Frame(nav, bg=PALETTE["surface"], width=4)
            bar.pack(side=tk.LEFT, fill=tk.Y)
            label = tk.Label(nav, text=nav_text, bg=PALETTE["surface"], anchor="w", padx=14, pady=7)
            label.pack(side=tk.LEFT, fill=tk.X, expand=True)
            badge = tk.Label(nav, text="", bg=PALETTE["surface"], font=(recap_font_family, 10, "bold"), padx=12)
            badge.pack(side=tk.RIGHT)
            pages[key] = {
                "container": container, "body": body, "canvas": canvas, "nav": nav, "bar": bar,
                "label": label, "badge": badge, "enabled": True,
            }
            for widget in (nav, bar, label, badge):
                widget.bind("<Button-1>", lambda _e, k=key: _show_page(k))
                widget.bind("<Enter>", lambda _e, k=key: k != current_page["key"] and _paint_nav(k, hover=True))
                widget.bind("<Leave>", lambda _e, k=key: _paint_nav(k))
            _paint_nav(key)

            content = ttk.Frame(body, padding=(22, 18, 22, 22))
            content.pack(fill=tk.BOTH, expand=True)
            pages[key]["content"] = content
            if heading:
                ttk.Label(content, text=heading, style="PageTitle.TLabel").pack(anchor="w")
            if description:
                ttk.Label(
                    content, text=description, style="PageSub.TLabel", wraplength=760, justify="left"
                ).pack(anchor="w", pady=(2, 0))
            if heading or description:
                ttk.Frame(content, height=12).pack(fill=tk.X)
            return content

        def _page_of(widget) -> str | None:
            """The key of the page that contains ``widget``, if any."""

            containers = {str(page["container"]): key for key, page in pages.items()}
            while widget is not None:
                if str(widget) in containers:
                    return containers[str(widget)]
                widget = widget.master
            return None

        # Mouse-wheel scrolling goes to the page shown while this tab is selected.
        self._wheel_targets[str(win)] = (
            lambda: pages[current_page["key"]]["canvas"] if current_page["key"] else None
        )

        # Sections in the order of a static link budget sheet. Each item is
        # one of:
        #   ("field", key, label, default text, placeholder, tooltip) -- an
        #       input of this view. Fields with a real default ("0", the
        #       minimum elevation, ...) start filled in; fields whose empty
        #       value means "not used" (or "derive it automatically") show a
        #       greyed-out example that is never treated as real input.
        #   ("panel", label, panel entry, tooltip) -- a parameters panel
        #       field, edited through the panel's own StringVar, with the
        #       panel's handling (derived values, stale flags) on every edit.
        #   ("station",) / ("scintillation",) -- the panel's ground station
        #       selector and scintillation switch.
        def F(key, label, default, placeholder, tooltip):
            return ("field", key, label, default, placeholder, tooltip)

        def L(label, panel_entry, tooltip=""):
            return ("panel", label, panel_entry, tooltip)

        field_groups = [
            (
                "Ground Station & Geometry",
                [
                    ("station",),
                    F(
                        "elevation_deg", "Elevation Angle [deg]", f"{MIN_ELEVATION_DEG:g}", None,
                        "Required. Elevation of the satellite seen from the ground station; the "
                        "minimum operational elevation gives the worst case (longest slant range).",
                    ),
                    F(
                        "sat_altitude_km", "Satellite Altitude [km]", "", "e.g. 628",
                        "Required. Circular-orbit altitude used, with the elevation, to derive the "
                        "slant range.",
                    ),
                    L(
                        "Antenna Diameter GS [m]", self.d_gs_entry,
                        "Used for a station without diameter in ground_stations.csv (5th column): "
                        "by the ITU-R atmospheric model, for the G/T scaling"
                        + (" and for the default Rx beamwidth." if rx_is_ground_station else "."),
                    ),
                    L(
                        "Link Availability [%]", self.LA_entry,
                        "Weather availability: rain/cloud attenuation is computed for "
                        "p = 100 − availability [% of time].",
                    ),
                    ("scintillation",),
                ],
            ),
            (
                "Data Channel & Requirements",
                (
                    # CCSDS TM framing applies to the downlink (telemetry) only.
                    [
                        ("framing_mode",),
                        F(
                            "ccsds_interleaving", "RS Interleaving Depth I", "5", None,
                            "RS(255,223) interleaving depth from the mission ICD: the transfer frame is "
                            "223·I bytes (I = 5 → 1115 bytes). Used in CCSDS mode.",
                        ),
                        ("ccsds_options",),
                        F(
                            "ccsds_packet_length", "Source Packet Length [B]", "", "empty = not deducted",
                            "Total length of the Source Packets (header to error control); packets span "
                            "transfer frames. Each packet's 6-byte header, data field header and packet "
                            "error control are not user data: they lower the information bit rate, not "
                            "the margin (Eb/No is referred to the frame bit rate). Leave empty not to "
                            "deduct packet overheads.",
                        ),
                        F(
                            "ccsds_packet_sec_header", "Data Field Header (CUC) [B]", "0", None,
                            "Length of the packet data field header (e.g. a CUC time code: optional "
                            "1-byte P-field + coarse and fine time octets) when the Data Field Header "
                            "Flag is 1. Used with the packet length.",
                        ),
                        ("framing_used",),
                    ]
                    if rx_is_ground_station
                    else []
                )
                + [
                    L(
                        bitrate_label, bitrate_entry,
                        "Coded (channel) bit rate of the transmitter, channel coding included. In "
                        "CCSDS mode the transfer frame and information bit rates are derived from it.",
                    ),
                    L(
                        overhead_label, overhead_entry,
                        "Coded bit rate / information (user data) bit rate = formatting factor × "
                        "channel coding factor. Computed in CCSDS mode.",
                    ),
                    F(
                        "formatting_overhead", "Formatting Factor (frame / user data)", "", "e.g. 1.02",
                        "Transfer frame bit rate divided by the information (user data) bit rate: "
                        "frame header and trailer, and packet overheads. Eb/No is referred to the "
                        "transfer frame bit rate = information bit rate × this factor. Empty = 1. "
                        "Computed in CCSDS mode.",
                    ),
                    ("computed", "coding_factor", "Coding Factor (coded / frame)"),
                    ("computed", "frame_rate", "Transfer Frame Bit Rate [kbit/s]"),
                    ("computed", "info_rate", "Information Bit Rate [kbit/s]"),
                ]
                # Roll-off and spectral efficiency only set the occupied bandwidth
                # for the PFD check, which applies to the downlink only.
                + (
                    [
                        L(
                            "Roll-off Factor", rolloff_entry,
                            "With the spectral efficiency, gives the occupied bandwidth used "
                            "for the PFD in 4 kHz.",
                        ),
                        L(
                            "Spectral Efficiency [bps/Hz]", spectral_eff_entry,
                            "Coded bits per second per Hz of the modulation and filtering; with the "
                            "roll-off gives the occupied bandwidth used for the PFD in 4 kHz.",
                        ),
                    ]
                    if rx_is_ground_station
                    else []
                )
                + [
                    F(
                        "required_ebno_db", "Required Eb/No [dB]", "", "e.g. 2.6",
                        "Eb/No threshold of the modulation/coding for the required error rate. "
                        "When set, the Data Recovery Margin (received minus required Eb/No) is "
                        "computed.",
                    ),
                    F(
                        "required_margin_db", "Required Nominal Margin [dB]", "3", None,
                        "Requirement on the nominal Data Recovery Margin (typically ≥ 3 dB): the "
                        "margin is shown green/red against it. MEAN − 3σ and Worst Case RSS are "
                        "checked against 0 dB.",
                    ),
                ],
            ),
            (
                f"Transmitter ({tx_side})",
                [
                    ("eirp_mode",),
                    L(
                        freq_label, freq_entry,
                        "Carrier frequency: sets the free space loss and the atmospheric attenuation.",
                    ),
                    L(
                        eirp_label, eirp_entry,
                        "Used when the EIRP source is 'EIRP value'.",
                    ),
                    F(
                        "tx_power_w", "Transmitter Power [W]", "", "e.g. 3.3",
                        "Tx chain (EIRP source 'Tx chain'): EIRP = power − circuit loss − VSWR "
                        "loss + antenna gain.",
                    ),
                    F(
                        "ant_circuit_loss_db", "Antenna Circuit Loss [dB]", "0", None,
                        "Losses between transmitter and antenna (cables, filters, couplers). "
                        "Part of the Tx chain.",
                    ),
                    F(
                        "vswr", "VSWR (:1)", "", "e.g. 1.5",
                        "Overall VSWR, e.g. 1.5 for 1.5:1; gives the mismatch loss "
                        "−10·log10(1 − Γ²). Part of the Tx chain.",
                    ),
                    F(
                        "ant_gain_dbi", "Antenna Gain [dBi]", "", "e.g. 0",
                        "Tx antenna gain towards the receiver. Part of the Tx chain (required "
                        "there)."
                        + (
                            " Can be read from the satellite antenna pattern instead (option below)."
                            if rx_is_ground_station
                            else ""
                        ),
                    ),
                ]
                # The satellite antenna pattern gives the Tx gain on the downlink only.
                + ([("gain_source",)] if rx_is_ground_station else [])
                + [
                    ("eirp_used",),
                    F(
                        "ant_axial_ratio_db", "Tx Antenna Axial Ratio [dB]", "", "e.g. 3",
                        "With the Rx axial ratio, gives the polarisation mismatch loss when that "
                        "field is left empty.",
                    ),
                    F(
                        "tx_pointing_loss_db", "Tx Antenna Pointing Loss [dB]", "0", None,
                        "Transmit antenna pointing / mispointing loss, subtracted from Rx Power "
                        "(0 for an omnidirectional antenna).",
                    ),
                ],
            ),
            (
                "Propagation & PFD Limit" if rx_is_ground_station else "Propagation",
                [
                    ("iono_mode",),
                    F(
                        "ionospheric_loss_db", "Ionospheric Loss [dB]", "0", None,
                        "Manual ionospheric allowance (scintillation and absorption), subtracted "
                        "from Rx Power. Used when the ionospheric loss is 'Manual'.",
                    ),
                    F(
                        "iono_s4_ref", "Ionospheric S4 (reference)", "0.3", None,
                        "S4 scintillation index exceeded for the wanted percentage of time, at the "
                        "reference frequency (published statistics are mostly at GPS L1). 0.3 is the "
                        "99.9% value measured in Kiruna (auroral oval, active solar years) used by "
                        "ESA AWS-TN-ESA-SYS-0052; it is a conservative upper bound for Svalbard. "
                        "Used when the ionospheric loss is 'From S4'.",
                    ),
                    F(
                        "iono_s4_ref_freq_mhz", "S4 Reference Frequency [MHz]", f"{calculations.GPS_L1_MHZ:g}", None,
                        "Frequency at which the reference S4 was measured (GPS L1 = 1575.42 MHz). "
                        "S4 is scaled to the link frequency as f^-1.5 (ITU-R P.531).",
                    ),
                    ("iono_used",),
                    L(
                        other_att_label, other_att_entry,
                        "Any other static attenuation, subtracted from Rx Power. Do not put here a "
                        "total atmospheric allowance (e.g. 3 dB) if the atmospheric, ionospheric "
                        "and polarisation losses are also computed: they would be counted twice.",
                    ),
                    F(
                        "polarisation_loss_db", "Polarisation Mismatch Loss [dB]", "", "auto from axial ratios",
                        "Subtracted from Rx Power. Leave empty to compute it from the Tx and Rx "
                        "axial ratios (worst-case orientation of the polarisation ellipses, with the "
                        "antenna gains taken as co-polar/circular gains, as in the reference "
                        "sheet), or 0 when those are not both set.",
                    ),
                    F(
                        "multipath_loss_db", "Multipath Losses [dB]", "0", None,
                        "Allowance for multipath/ground reflections (terrain, snow, nearby "
                        "structures), mainly at low elevation. Subtracted from Rx Power. It is "
                        "site-specific: simulate it for the actual antenna site, with and without "
                        "snow, and confirm it by measurement (ESA AWS-TN-ESA-SYS-0052).",
                    ),
                ]
                + (
                    [
                        F(
                            "pfd_limit", "PFD Limit 0–5° El [dBW/m²/4kHz]", "", "e.g. -154",
                            "Regulatory power flux density limit in a 4 kHz reference bandwidth "
                            "(ITU Radio Regulations Art. 21, ECSS-E-ST-50-05C) for elevations up to 5°. "
                            "It depends on the frequency band. When set, the PFD Margin is computed, "
                            "here and along the passes.",
                        ),
                        F(
                            "pfd_limit_high", "PFD Limit 25–90° El [dBW/m²/4kHz]", "", "e.g. -144",
                            "Limit for elevations from 25° (ITU RR Art. 21); between 5° and 25° the "
                            "limit goes linearly from the 0–5° value to this one. Empty: the 0–5° "
                            "limit applies at every elevation.",
                        ),
                    ]
                    # PFD limits apply to space stations (downlink) only.
                    if rx_is_ground_station
                    else []
                ),
            ),
            (
                f"Receiver ({rx_side})",
                [
                    L(
                        gt_label, gt_entry,
                        "Receiving figure of merit: antenna gain over system noise temperature."
                        + (
                            " With a System Noise Temperature it is the value at the G/T reference "
                            "elevation, in clear sky."
                            if rx_is_ground_station
                            else " With the option below it is the value at the satellite antenna "
                            "boresight (pattern peak)."
                        ),
                    ),
                ]
                + (
                    [
                        L(
                            "G/T Reference Diameter [m]", self.gt_ref_diameter_entry,
                            "Antenna diameter the G/T GS refers to; another station diameter scales it by "
                            "20 log10(D/Dref). Empty: no scaling.",
                        ),
                        L(
                            "G/T Reference Elevation [deg]", self.gt_ref_el_entry,
                            "Elevation at which the G/T GS is specified (clear sky).",
                        ),
                        L(
                            "System Noise Temperature [K]", self.tsys_ref_entry,
                            "System noise temperature at the G/T reference elevation, clear sky. With it the "
                            "G/T follows the sky noise: lower at low elevation and in rain (ITU-R P.618 sky "
                            "noise, Tm = 275 K). Empty: the G/T GS is used as it is at every elevation.",
                        ),
                        L(
                            "Radome Loss [dB]", self.radome_loss_entry,
                            "G/T degradation of the radome, subtracted from the G/T (e.g. 0.25 dB).",
                        ),
                    ]
                    if rx_is_ground_station
                    else []
                )
                # The satellite antenna pattern gives the Rx gain on the uplink only.
                + ([] if rx_is_ground_station else [("gain_source",)])
                + [
                    L(
                        demod_loss_label, demod_loss_entry,
                        "Receiver (demodulator) implementation loss. Lowers Eb/No.",
                    ),
                    F(
                        "modulation_degradation_db", "Modulation Degradation [dB]", "0", None,
                        "Modulator/filter implementation loss, added to the demodulator loss. "
                        "Lowers Eb/No.",
                    ),
                    F(
                        "rx_axial_ratio_db", "Rx Antenna Axial Ratio [dB]", "", "e.g. 1",
                        "With the Tx axial ratio, gives the polarisation mismatch loss when that "
                        "field is left empty.",
                    ),
                    F(
                        "rx_depointing_deg", "Rx Antenna Depointing Angle [deg]", "", "e.g. 0.1",
                        "Tracking/pointing error of the receive antenna; gives the pointing loss "
                        "12·(angle / beamwidth)², subtracted from Rx Power.",
                    ),
                    F(
                        "rx_beamwidth_deg", "Rx Antenna 3dB Beamwidth [deg]", "",
                        "auto from GS diameter" if rx_is_ground_station else "e.g. 10",
                        "Used together with the depointing angle. "
                        + (
                            "Leave empty to use 70·λ/D from the GS antenna diameter."
                            if rx_is_ground_station
                            else "Required when the depointing angle is set."
                        ),
                    ),
                ],
            ),
        ]

        # (page key, sidebar name, description) of each section, in the order of field_groups.
        input_pages = [
            (
                "geometry",
                "Station & Geometry",
                "Where the link is evaluated: the ground station, the fixed elevation and the satellite "
                "altitude (together they give the slant range), and the weather availability used for "
                "rain and cloud attenuation.",
            ),
            (
                "data",
                "Data Channel",
                "Bit rate, framing and overheads of the data channel, and the Eb/No and margin the link "
                "has to achieve.",
            ),
            (
                "transmitter",
                f"Transmitter ({tx_side})",
                "EIRP, entered directly or computed from the transmitter chain (power, losses, antenna gain).",
            ),
            (
                "propagation",
                "Propagation & PFD" if rx_is_ground_station else "Propagation",
                "Losses between the two antennas besides free space: atmosphere (ITU-R), ionosphere, "
                "polarisation, multipath and other attenuations"
                + (", and the regulatory PFD limit." if rx_is_ground_station else "."),
            ),
            (
                "receiver",
                f"Receiver ({rx_side})",
                "Figure of merit of the receiving side and the losses of the receiver and demodulator.",
            ),
        ]
        entries: dict[str, ttk.Entry] = {}
        entry_labels: dict[str, str] = {}
        entry_defaults: dict[str, str] = {}
        panel_specs: list[tuple[str, ttk.Entry]] = []
        # key -> (label widget, entry widget, label colour), to grey out the
        # fields the calculation currently ignores. Panel fields use the key
        # "panel:<label>".
        field_widgets: dict[str, tuple[ttk.Label, ttk.Entry, str]] = {}
        # key -> (info icon, its default text), for fields whose icon can show
        # a live breakdown of the computed value.
        info_icons: dict[str, tuple[ttk.Label, str]] = {}
        # Read-only boxes with values derived from the bit rate and overheads.
        computed_boxes: dict[str, tuple[tk.StringVar, ttk.Label]] = {}
        eirp_mode_var = tk.StringVar(value="eirp")
        gain_pattern_var = tk.BooleanVar(value=False)
        gain_pattern_text_var = tk.StringVar(value="")
        # The station of this view is its own (saved with its inputs), so
        # changing it here never touches the pass analysis.
        station_var = tk.StringVar(value=self.gs_var.get())
        iono_mode_var = tk.StringVar(value="manual")
        framing_mode_var = tk.StringVar(value="manual")
        ccsds_ocf_var = tk.BooleanVar(value=True)
        ccsds_fecf_var = tk.BooleanVar(value=False)
        ccsds_pec_var = tk.BooleanVar(value=True)
        framing_used_var = tk.StringVar(value="")
        ccsds_option_buttons: list = []
        iono_rows: dict[str, tuple[list, tk.StringVar]] = {}
        # Tropospheric scintillation is also this view's own choice: the
        # ITU-R P.618 model does not apply to every link (see the results notes).
        scint_var = tk.BooleanVar(value=self.scint_var.get())
        eirp_used_var = tk.StringVar(value="")
        passes_tab = "Downlink" if rx_is_ground_station else "Uplink"
        shared_note = "Shared with the pass analysis tabs."
        _nav_caption("INPUTS")
        for group_index, (group_title, items) in enumerate(field_groups):
            page_key, nav_text, page_description = input_pages[group_index]
            page_content = _add_page(page_key, nav_text, group_title, page_description)
            group_frame = ttk.Frame(page_content)
            group_frame.pack(fill=tk.X)
            group_frame.grid_columnconfigure(1, weight=1)
            group_frame.grid_columnconfigure(3, weight=1)
            r, c = 0, 0
            for item in items:
                kind = item[0]
                if kind in (
                    "eirp_mode", "eirp_used", "iono_mode", "iono_used", "framing_mode", "ccsds_options",
                    "framing_used", "gain_source",
                ):
                    # Full-width rows.
                    if c:
                        r, c = r + 1, 0
                    if kind == "framing_mode":
                        framing_row = ttk.Frame(group_frame)
                        framing_row.grid(row=r, column=0, columnspan=4, sticky="w", pady=(0, 6))
                        ttk.Label(
                            framing_row, text="Data framing:", font=(recap_font_family, 9, "bold")
                        ).pack(side=tk.LEFT, padx=(0, 8))
                        for value, text in (
                            ("manual", "Manual (bit rate and overheads below)"),
                            ("ccsds", "CCSDS TM: RS(255,223) + convolutional 1/2"),
                        ):
                            ttk.Radiobutton(
                                framing_row,
                                text=text,
                                value=value,
                                variable=framing_mode_var,
                                command=lambda: _refresh_states(),
                            ).pack(side=tk.LEFT, padx=(0, 12))
                        _info_icon(
                            framing_row,
                            "CCSDS TM: from the coded (transmitter) bit rate and the RS interleaving "
                            "depth I, the transfer frame structure (223·I bytes: 6-byte primary "
                            "header, optional OCF 4 bytes and FECF 2 bytes, data field) and the "
                            "channel coding (32-bit ASM per RS(255,223) codeblock of 255·I bytes, "
                            "convolutional rate 1/2) give the formatting overhead and the total "
                            f"overhead, filled in below (the overhead also in the {passes_tab} tab), and "
                            "the transfer frame (Eb/No reference) and information bit rates.",
                        ).pack(side=tk.LEFT)
                    elif kind == "ccsds_options":
                        options_row = ttk.Frame(group_frame)
                        options_row.grid(row=r, column=0, columnspan=4, sticky="w", pady=2)
                        for text, var in (
                            ("Frame OCF (4 B)", ccsds_ocf_var),
                            ("Frame FECF (2 B)", ccsds_fecf_var),
                            ("Packet Error Control (2 B)", ccsds_pec_var),
                        ):
                            button = ttk.Checkbutton(
                                options_row, text=text, variable=var, command=lambda: _refresh_states()
                            )
                            button.pack(side=tk.LEFT, padx=(0, 16))
                            ccsds_option_buttons.append(button)
                        _info_icon(
                            options_row,
                            "As in the mission ICD. Frame OCF and FECF: the optional transfer frame "
                            "trailer (the OCF carries the CLCW; the FECF is often omitted with RS "
                            "coding). Packet Error Control: the 16-bit CRC at the end of each Source "
                            "Packet, deducted when the packet length is given.",
                        ).pack(side=tk.LEFT)
                    elif kind == "framing_used":
                        ttk.Label(
                            group_frame,
                            textvariable=framing_used_var,
                            font=(recap_font_family, 9, "bold"),
                            foreground=PALETTE["accent_dark"],
                            wraplength=760,
                            justify="left",
                        ).grid(row=r, column=0, columnspan=4, sticky="w", pady=(4, 4))
                    elif kind == "iono_mode":
                        iono_row = ttk.Frame(group_frame)
                        iono_row.grid(row=r, column=0, columnspan=4, sticky="w", pady=(0, 6))
                        ttk.Label(
                            iono_row, text="Ionospheric loss:", font=(recap_font_family, 9, "bold")
                        ).pack(side=tk.LEFT, padx=(0, 8))
                        for value, text in (
                            ("manual", "Manual"),
                            ("s4", "From S4 scintillation index (ITU-R P.531)"),
                        ):
                            ttk.Radiobutton(
                                iono_row,
                                text=text,
                                value=value,
                                variable=iono_mode_var,
                                command=lambda: _refresh_states(),
                            ).pack(side=tk.LEFT, padx=(0, 12))
                        _info_icon(
                            iono_row,
                            "Manual: the Ionospheric Loss value below. From S4: the ionospheric "
                            "scintillation fade derived from an S4 index as in ESA "
                            "AWS-TN-ESA-SYS-0052: S4 scaled to the link frequency as f^-1.5, "
                            "peak-to-peak fluctuation 27.5·S4^1.26 dB, fade = half of it. The "
                            "station's geomagnetic zone is shown below as guidance for S4.",
                        ).pack(side=tk.LEFT)
                    elif kind == "iono_used":
                        # Small summary table: one row per piece of information.
                        iono_box = ttk.Frame(group_frame)
                        iono_box.grid(row=r, column=0, columnspan=4, sticky="w", pady=(4, 6))
                        for i, (row_key, row_label) in enumerate(
                            (
                                ("zone", "Station zone"),
                                ("guidance", "S4 guidance"),
                                ("s4", "S4 at link frequency"),
                                ("fluctuation", "Peak-to-peak fluctuation"),
                                ("loss", "Ionospheric loss used"),
                            )
                        ):
                            emphasis = row_key == "loss"
                            name_label = ttk.Label(
                                iono_box,
                                text=f"{row_label}:",
                                foreground=PALETTE["text"] if emphasis else PALETTE["text_muted"],
                                font=(recap_font_family, 9, "bold") if emphasis else (recap_font_family, 9),
                            )
                            name_label.grid(row=i, column=0, sticky="nw", padx=(0, 10), pady=1)
                            row_var = tk.StringVar(value="")
                            value_label = ttk.Label(
                                iono_box,
                                textvariable=row_var,
                                foreground=PALETTE["accent_dark"] if emphasis else PALETTE["text"],
                                font=(recap_font_family, 9, "bold") if emphasis else (recap_font_family, 9),
                                wraplength=620,
                                justify="left",
                            )
                            value_label.grid(row=i, column=1, sticky="w", pady=1)
                            widgets = [name_label, value_label]
                            if row_key == "guidance":
                                icon = _info_icon(iono_box, calculations.IONOSPHERIC_ZONES_SOURCE)
                                icon.grid(row=i, column=2, sticky="w", padx=(4, 0))
                                widgets.append(icon)
                            iono_rows[row_key] = (widgets, row_var)
                    elif kind == "eirp_mode":
                        mode_row = ttk.Frame(group_frame)
                        mode_row.grid(row=r, column=0, columnspan=4, sticky="w", pady=(0, 6))
                        ttk.Label(mode_row, text="EIRP source:", font=(recap_font_family, 9, "bold")).pack(
                            side=tk.LEFT, padx=(0, 8)
                        )
                        for value, text in (
                            ("eirp", f"EIRP value ({eirp_label.split(' [')[0]})"),
                            ("tx_chain", "Tx chain (power − losses + antenna gain)"),
                        ):
                            ttk.Radiobutton(
                                mode_row,
                                text=text,
                                value=value,
                                variable=eirp_mode_var,
                                command=lambda: _refresh_states(),
                            ).pack(side=tk.LEFT, padx=(0, 12))
                        _info_icon(
                            mode_row,
                            "Choose where the EIRP comes from: the EIRP value (shared with the main "
                            "window), or the Tx chain below (transmitter power − circuit loss − VSWR "
                            "loss + antenna gain). The fields of the other option are greyed out "
                            "and ignored; the EIRP actually used is shown under the Tx chain.",
                        ).pack(side=tk.LEFT)
                    elif kind == "gain_source":
                        gain_box = ttk.Frame(group_frame)
                        gain_box.grid(row=r, column=0, columnspan=4, sticky="w", pady=(2, 2))
                        gain_row = ttk.Frame(gain_box)
                        gain_row.pack(anchor="w")
                        ttk.Checkbutton(
                            gain_row,
                            text=(
                                "Antenna gain from the satellite antenna pattern at this elevation"
                                if rx_is_ground_station
                                else "G/T SAT at the antenna boresight: subtract the pattern roll-off "
                                "at this elevation"
                            ),
                            variable=gain_pattern_var,
                            command=lambda: _refresh_states(),
                        ).pack(side=tk.LEFT)
                        _info_icon(
                            gain_row,
                            (
                                "The satellite antenna pattern (gain versus angle from nadir, loaded "
                                "in the Orbit & Passes tab) gives the Tx antenna gain towards the "
                                "ground station: the angle from nadir follows from the elevation and "
                                "the satellite altitude. The pass analysis uses the same pattern at "
                                "every time step. The pattern already includes the off-pointing, so "
                                "the Tx Antenna Pointing Loss is not used."
                            )
                            if rx_is_ground_station
                            else (
                                "G/T SAT is usually specified at the antenna boresight (nadir), "
                                "where the satellite antenna gain is highest. Towards a station at "
                                "low elevation the antenna sees it far from nadir and its gain is "
                                "lower by the pattern roll-off (peak gain − gain at that angle), and "
                                "so is the G/T. With this option the G/T used is G/T SAT minus that "
                                "roll-off; the angle from nadir follows from the elevation and the "
                                "satellite altitude. The pass analysis does the same at every time "
                                "step. The pattern already includes the off-pointing, so the Rx "
                                "Antenna Depointing Angle is not used."
                            ),
                        ).pack(side=tk.LEFT, padx=(4, 8))
                        # Angle, gain and value used, on its own line under the option.
                        ttk.Label(
                            gain_box, textvariable=gain_pattern_text_var, foreground=PALETTE["accent_dark"]
                        ).pack(anchor="w", padx=(22, 0))
                    else:  # eirp_used
                        ttk.Label(
                            group_frame,
                            textvariable=eirp_used_var,
                            font=(recap_font_family, 9, "bold"),
                            foreground=PALETTE["accent_dark"],
                        ).grid(row=r, column=0, columnspan=4, sticky="w", pady=(4, 4))
                    r, c = r + 1, 0
                    continue
                padx = (0 if c == 0 else 18, 4)
                if kind == "scintillation":
                    scint_cell = ttk.Frame(group_frame)
                    scint_cell.grid(row=r, column=c * 2, columnspan=2, sticky="w", padx=padx, pady=2)
                    ttk.Checkbutton(
                        scint_cell,
                        text="Tropospheric scintillation",
                        variable=scint_var,
                    ).pack(side=tk.LEFT)
                    _info_icon(
                        scint_cell,
                        "Tropospheric scintillation fade (ITU-R P.618), added to the Rain Faded "
                        "column. The P.618 method is given for elevations of at least 5° and about "
                        "4–20 GHz: below that (e.g. L/S band at low elevation) it is an "
                        "extrapolation, and ionospheric scintillation dominates instead. Saved with "
                        "the inputs of this tab, independent of the switch of the pass analysis.",
                    ).pack(side=tk.LEFT, padx=(4, 0))
                    r, c = (r, 1) if c == 0 else (r + 1, 0)
                    continue
                if kind == "station":
                    ttk.Label(group_frame, text="Ground Station:").grid(
                        row=r, column=c * 2, sticky="w", padx=padx, pady=2
                    )
                    gs_cell = ttk.Frame(group_frame)
                    gs_cell.grid(row=r, column=c * 2 + 1, sticky="w", pady=2)
                    gs_box = ttk.Combobox(
                        gs_cell,
                        textvariable=station_var,
                        values=list(self.gs_menu["values"]) if self.gs_menu is not None else [],
                        state="readonly",
                        width=15,
                    )
                    gs_box.configure(
                        postcommand=lambda box=gs_box: box.configure(
                            values=list(self.gs_menu["values"]) if self.gs_menu is not None else []
                        )
                    )
                    gs_box.pack(side=tk.LEFT)
                    _info_icon(
                        gs_cell,
                        "Its location (latitude, longitude, altitude) sets the ITU-R atmospheric "
                        "attenuation; the geometry only uses elevation and altitude. Saved with "
                        "the inputs of this tab and independent of the station selected in the "
                        "Orbit & Passes tab (used as the default).",
                    ).pack(side=tk.LEFT, padx=(4, 0))
                    r, c = (r, 1) if c == 0 else (r + 1, 0)
                    continue
                if kind == "computed":
                    _kind, box_key, label_text = item
                    ttk.Label(group_frame, text=f"{label_text}:").grid(
                        row=r, column=c * 2, sticky="w", padx=padx, pady=2
                    )
                    cell = ttk.Frame(group_frame)
                    cell.grid(row=r, column=c * 2 + 1, sticky="w", pady=2)
                    box_var = tk.StringVar(value="")
                    ttk.Entry(cell, textvariable=box_var, width=15, state="readonly").pack(side=tk.LEFT)
                    box_icon = _info_icon(cell, "Computed from the coded bit rate and the overheads.")
                    box_icon.pack(side=tk.LEFT, padx=(4, 0))
                    computed_boxes[box_key] = (box_var, box_icon)
                    r, c = (r, 1) if c == 0 else (r + 1, 0)
                    continue
                if kind == "panel":
                    _kind, label_text, panel_entry, tooltip = item
                    label_widget = ttk.Label(group_frame, text=f"{label_text}:", foreground=PALETTE["accent"])
                    label_widget.grid(row=r, column=c * 2, sticky="w", padx=padx, pady=2)
                    cell = ttk.Frame(group_frame)
                    cell.grid(row=r, column=c * 2 + 1, sticky="w", pady=2)
                    linked = ttk.Entry(cell, textvariable=self._linked_var(panel_entry), width=15)
                    linked.pack(side=tk.LEFT)
                    linked.bind(
                        "<KeyRelease>", lambda event, edited=panel_entry: self.on_panel_entry_edited(edited)
                    )
                    panel_info = f"{tooltip} {shared_note}".strip()
                    panel_icon = _info_icon(cell, panel_info)
                    panel_icon.pack(side=tk.LEFT, padx=(4, 0))
                    info_icons[f"panel:{label_text}"] = (panel_icon, panel_info)
                    panel_specs.append((label_text, panel_entry))
                    field_widgets[f"panel:{label_text}"] = (label_widget, linked, PALETTE["accent"])
                    r, c = (r, 1) if c == 0 else (r + 1, 0)
                    continue
                _kind, key, label_text, default, placeholder, tooltip = item
                label_widget = ttk.Label(group_frame, text=f"{label_text}:")
                label_widget.grid(row=r, column=c * 2, sticky="w", padx=padx, pady=2)
                cell = ttk.Frame(group_frame)
                cell.grid(row=r, column=c * 2 + 1, sticky="w", pady=2)
                if placeholder:
                    entry = _PlaceholderEntry(cell, placeholder, width=15)
                else:
                    entry = ttk.Entry(cell, width=15)
                entry.pack(side=tk.LEFT)
                field_icon = _info_icon(cell, tooltip)
                field_icon.pack(side=tk.LEFT, padx=(4, 0))
                info_icons[key] = (field_icon, tooltip)
                entries[key] = entry
                entry_labels[key] = label_text
                entry_defaults[key] = default
                field_widgets[key] = (label_widget, entry, PALETTE["text"])
                r, c = (r, 1) if c == 0 else (r + 1, 0)

        tx_chain_keys = ("tx_power_w", "ant_circuit_loss_db", "vswr", "ant_gain_dbi")

        def _set_field_enabled(key: str, enabled: bool) -> None:
            label_widget, entry_widget, colour = field_widgets[key]
            entry_widget.state(["!disabled"] if enabled else ["disabled"])
            label_widget.configure(foreground=colour if enabled else PALETTE["text_muted"])
            # Placeholder entries set their own text colour: keep it in step.
            if isinstance(entry_widget, _PlaceholderEntry) and not entry_widget._showing_placeholder:
                entry_widget.configure(foreground=PALETTE["text"] if enabled else PALETTE["text_muted"])

        def _field_text(key: str) -> str:
            return field_widgets[key][1].get().strip()

        def _refresh_ionosphere() -> None:
            from_s4 = iono_mode_var.get() == "s4"
            _set_field_enabled("ionospheric_loss_db", not from_s4)
            _set_field_enabled("iono_s4_ref", from_s4)
            _set_field_enabled("iono_s4_ref_freq_mhz", from_s4)
            if not iono_rows:
                return
            values = {key: "" for key in iono_rows}
            station = station_var.get()
            if station in calculations.GROUND_STATIONS:
                lat, lon, _alt = calculations.GROUND_STATIONS[station]
                geomag = calculations.geomagnetic_latitude_deg(lat, lon)
                zone = calculations.ionospheric_zone(geomag)
                values["zone"] = f"{station} — geomagnetic latitude {geomag:.1f}° → {zone['zone']} (approx.)"
                values["guidance"] = zone["guidance"]
            if not from_s4:
                text = _field_text("ionospheric_loss_db") or "0"
                values["loss"] = f"{text} dB (manual value)"
            else:
                try:
                    s4_ref = float(_field_text("iono_s4_ref"))
                    ref_freq = float(_field_text("iono_s4_ref_freq_mhz"))
                    freq_mhz = float(_field_text(f"panel:{freq_label}")) * 1000.0
                    scint = calculations.ionospheric_scintillation_fade_db(s4_ref, freq_mhz, ref_freq)
                except ValueError:
                    values["loss"] = "enter S4, its reference frequency and the link frequency"
                else:
                    values["s4"] = (
                        f"{scint['s4']:.3f} at {freq_mhz:g} MHz "
                        f"(from {s4_ref:g} at {ref_freq:g} MHz, scaled as f^-1.5)"
                        + ("" if scint["valid"] else " — S4 ≥ 0.4: scaling not valid, indicative only")
                    )
                    values["fluctuation"] = f"{scint['peak_to_peak_db']:.2f} dB (27.5 · S4^1.26)"
                    values["loss"] = f"{scint['fade_db']:.2f} dB (half of the peak-to-peak fluctuation)"
            for key, (widgets, row_var) in iono_rows.items():
                row_var.set(values[key])
                # S4 rows only make sense when the loss is derived from S4.
                visible = from_s4 or key not in ("s4", "fluctuation")
                for widget in widgets:
                    if visible:
                        widget.grid()
                    else:
                        widget.grid_remove()

        def _ccsds_framing() -> tuple[float, dict]:
            """(coded bit rate [kbit/s], CCSDS overheads); raises ValueError."""

            try:
                coded_kbps = float(_field_text(f"panel:{bitrate_label}")) * 1000.0
                depth = float(_field_text("ccsds_interleaving"))
            except ValueError:
                raise ValueError(f"enter the {bitrate_label.split(' [')[0]} and the RS interleaving depth")
            if coded_kbps <= 0:
                raise ValueError("the coded bit rate must be greater than 0")
            packet_text = _field_text("ccsds_packet_length")
            try:
                packet_length = float(packet_text) if packet_text else None
                packet_sec_header = float(_field_text("ccsds_packet_sec_header") or 0)
            except ValueError:
                raise ValueError("the packet length and secondary header must be numbers")
            framing = calculations.ccsds_tm_overheads(
                depth,
                ccsds_ocf_var.get(),
                ccsds_fecf_var.get(),
                packet_length_bytes=packet_length,
                packet_secondary_header_bytes=packet_sec_header,
                packet_error_control_bytes=2 if ccsds_pec_var.get() else 0,
            )
            return coded_kbps, framing

        def _write_computed(key: str, text: str) -> None:
            """Fill a computed field, keeping it greyed out."""

            label_widget, entry_widget, _colour = field_widgets[key]
            if entry_widget.get().strip() == text:
                return
            entry_widget.state(["!disabled"])
            _set_entry_text(entry_widget, text)
            entry_widget.state(["disabled"])

        def _explain_framing(coded_kbps: float, framing: dict) -> None:
            """Put the breakdown of the CCSDS-derived values in their info icons."""

            depth = framing["interleaving_depth"]
            frame = framing["frame_bytes"]
            trailer = []
            trailer.append("OCF 4 B" if ccsds_ocf_var.get() else "no OCF")
            trailer.append("FECF 2 B" if ccsds_fecf_var.get() else "no FECF")
            packet_text = _field_text("ccsds_packet_length")
            if packet_text:
                packet_length = float(packet_text)
                cuc = float(_field_text("ccsds_packet_sec_header") or 0)
                pec = 2 if ccsds_pec_var.get() else 0
                per_packet = 6 + cuc + pec
                packet_line = (
                    f"  − packet overhead: header 6 + data field header (CUC) {cuc:g} + error "
                    f"control {pec} = {per_packet:g} B in every {packet_length:g}-B packet "
                    f"({framing['data_field_bytes'] - framing['user_data_bytes']:.1f} B per frame)\n"
                )
            else:
                packet_line = "  (packet overheads not deducted: no packet length given)\n"
            formatting_text = (
                f"Formatting factor = frame / user data = {frame} / {framing['user_data_bytes']:.1f} = "
                f"{framing['formatting']:.5f}\n"
                f"  Frame {frame} B (= 223 × I, I = {depth})\n"
                f"  − primary header 6 B (includes the First Header Pointer)\n"
                f"  − trailer: {', '.join(trailer)}\n"
                f"  = data field {framing['data_field_bytes']} B\n"
                f"{packet_line}"
                f"  = user data {framing['user_data_bytes']:.1f} B\n"
                "Computed from the CCSDS framing (Data framing above)."
            )
            coding_text = (
                f"Overhead = formatting × coding = {framing['formatting']:.5f} × {framing['coding']:.5f} "
                f"= {framing['total']:.5f}\n"
                f"  Coding = (RS codeblock {framing['codeblock_bytes']} B + ASM 4 B) / frame {frame} B × 2\n"
                f"  RS codeblock = frame {frame} B + {framing['codeblock_bytes'] - frame} B check symbols "
                f"(32 × I); CADU = {framing['codeblock_bytes'] + 4} B; × 2 = convolutional rate 1/2\n"
                f"Computed from the CCSDS framing; also used by the {passes_tab} tab."
            )
            bitrate_text = (
                f"Coded (channel) bit rate of the transmitter: {coded_kbps:.1f} kbit/s.\n"
                f"  Transfer frames = coded / coding = {coded_kbps:.1f} / {framing['coding']:.5f} = "
                f"{coded_kbps / framing['coding']:.1f} kbit/s (Eb/No reference: ASM, RS check "
                "symbols and convolutional coding removed)\n"
                f"  Information (user data) = coded / overhead = {coded_kbps:.1f} / {framing['total']:.5f} = "
                f"{coded_kbps / framing['total']:.1f} kbit/s\n"
                f"{shared_note}"
            )
            for key, text in (
                ("formatting_overhead", formatting_text),
                (f"panel:{overhead_label}", coding_text),
                (f"panel:{bitrate_label}", bitrate_text),
            ):
                info_icons[key][0].tooltip.text = text

        def _refresh_framing() -> None:
            if "ccsds_interleaving" not in field_widgets:
                return  # uplink: no CCSDS TM framing
            ccsds = framing_mode_var.get() == "ccsds"
            for key in ("ccsds_interleaving", "ccsds_packet_length", "ccsds_packet_sec_header"):
                _set_field_enabled(key, ccsds)
            for button in ccsds_option_buttons:
                button.state(["!disabled"] if ccsds else ["disabled"])
            for key in (f"panel:{overhead_label}", "formatting_overhead"):
                _set_field_enabled(key, not ccsds)
            explained = (f"panel:{bitrate_label}", f"panel:{overhead_label}", "formatting_overhead")

            def _restore_info() -> None:
                for key in explained:
                    icon, default_text = info_icons[key]
                    icon.tooltip.text = default_text

            if not ccsds:
                framing_used_var.set("")
                _restore_info()
                return
            try:
                coded_kbps, framing = _ccsds_framing()
            except ValueError as exc:
                framing_used_var.set(f"CCSDS framing: {exc}")
                _restore_info()
                return
            _explain_framing(coded_kbps, framing)
            _write_computed(f"panel:{overhead_label}", f"{framing['total']:.6g}")
            _write_computed("formatting_overhead", f"{framing['formatting']:.6g}")
            self.on_panel_entry_edited(overhead_entry)
            framing_used_var.set(
                f"Frame {framing['frame_bytes']} B (data field {framing['data_field_bytes']} B, user data "
                f"{framing['user_data_bytes']:.1f} B): "
                f"coding {framing['coding']:.5f} (ASM + RS(255,223) I={framing['interleaving_depth']} "
                f"+ conv 1/2), formatting {framing['formatting']:.5f}, total {framing['total']:.5f}"
            )

        def _refresh_rates() -> None:
            """Fill the computed rate boxes from the coded bit rate and overheads."""

            if not computed_boxes:
                return
            try:
                coded_kbps = float(_field_text(f"panel:{bitrate_label}")) * 1000.0
                overhead = float(_field_text(f"panel:{overhead_label}"))
                formatting = float(_field_text("formatting_overhead") or 1.0)
                if coded_kbps <= 0 or overhead <= 0 or formatting <= 0:
                    raise ValueError
            except ValueError:
                for box_var, box_icon in computed_boxes.values():
                    box_var.set("")
                    box_icon.tooltip.text = "Enter the coded bit rate, the overhead and the formatting factor."
                return
            coding = overhead / formatting
            frame_kbps = coded_kbps / coding
            info_kbps = coded_kbps / overhead
            values = {
                "coding_factor": (
                    f"{coding:.5f}",
                    f"Coding factor = overhead / formatting factor = {overhead:g} / {formatting:g} = "
                    f"{coding:.5f}: channel bits per transfer frame bit"
                    + (" (ASM + RS check symbols + convolutional 1/2)." if framing_mode_var.get() == "ccsds" else "."),
                ),
                "frame_rate": (
                    f"{frame_kbps:.1f}",
                    f"Transfer frame bit rate = coded / coding factor = {coded_kbps:.1f} / {coding:.5f} = "
                    f"{frame_kbps:.1f} kbit/s.\nThis is the bit rate Eb/No is referred to: the coded bit "
                    "rate with the channel coding (ASM, RS check symbols, convolutional code) removed.",
                ),
                "info_rate": (
                    f"{info_kbps:.1f}",
                    f"Information (user data) bit rate = coded / overhead = {coded_kbps:.1f} / {overhead:g} = "
                    f"{info_kbps:.1f} kbit/s\n= transfer frame bit rate / formatting factor: frame header and "
                    "trailer and packet overheads removed. It does not affect the margin.",
                ),
            }
            for key, (text, explanation) in values.items():
                box_var, box_icon = computed_boxes[key]
                box_var.set(text)
                box_icon.tooltip.text = explanation

        def _pattern_gain():
            """(angle from nadir, satellite antenna gain) at this view's geometry, or None."""

            try:
                elevation = float(_field_text("elevation_deg"))
                altitude = float(_field_text("sat_altitude_km"))
            except ValueError:
                return None
            station = calculations.GROUND_STATIONS.get(station_var.get())
            gs_alt_km = station[2] / 1000.0 if station else 0.0
            angle = calculations.off_nadir_angle_deg(elevation, altitude, gs_alt_km)
            return angle, calculations.satellite_antenna_gain_dbi(angle)

        def _pattern_rolloff():
            """(angle from nadir, pattern gain, peak gain − gain) at this view's geometry, or None."""

            angle_gain = _pattern_gain()
            if angle_gain is None:
                return None
            angle, gain = angle_gain
            return angle, gain, calculations.antenna_pattern(angle)

        def _refresh_states(_event=None) -> None:
            """Grey out the fields the calculation currently ignores."""

            _refresh_ionosphere()
            _refresh_framing()
            _refresh_rates()

            chain = eirp_mode_var.get() == "tx_chain"
            _set_field_enabled(f"panel:{eirp_label}", not chain)
            for key in tx_chain_keys:
                _set_field_enabled(key, chain)
            if rx_is_ground_station:
                # Tx antenna gain read from the satellite antenna pattern.
                use_pattern = bool(gain_pattern_var.get())
                gain_pattern_text_var.set("")
                if use_pattern:
                    _set_field_enabled("ant_gain_dbi", False)
                    angle_gain = _pattern_gain()
                    if angle_gain is None:
                        gain_pattern_text_var.set("enter Elevation Angle and Satellite Altitude")
                    else:
                        angle, gain = angle_gain
                        _write_computed("ant_gain_dbi", f"{gain:.2f}")
                        gain_pattern_text_var.set(f"{angle:.1f}° from nadir → {gain:.2f} dBi")
                _set_field_enabled("tx_pointing_loss_db", not use_pattern)
            else:
                # G/T SAT reduced by the satellite antenna pattern roll-off.
                gain_pattern_text_var.set("")
                use_pattern = bool(gain_pattern_var.get())
                if use_pattern:
                    rolloff = _pattern_rolloff()
                    if rolloff is None:
                        gain_pattern_text_var.set("enter Elevation Angle and Satellite Altitude")
                    else:
                        angle, gain, loss = rolloff
                        try:
                            gt_used = f"{float(_field_text(f'panel:{gt_label}')) - loss:.2f} dB/K"
                        except ValueError:
                            gt_used = "enter G/T SAT"
                        gain_pattern_text_var.set(
                            f"{angle:.1f}° from nadir → {gain:.2f} dBi, roll-off {loss:.2f} dB "
                            f"→ G/T used {gt_used}"
                        )
                _set_field_enabled("rx_depointing_deg", not use_pattern)
            # Axial ratios only matter when the polarisation loss is derived from them.
            derive_polarisation = not _field_text("polarisation_loss_db")
            _set_field_enabled("ant_axial_ratio_db", derive_polarisation)
            _set_field_enabled("rx_axial_ratio_db", derive_polarisation)
            _set_field_enabled("rx_beamwidth_deg", bool(_field_text("rx_depointing_deg")))

            if not chain:
                text = _field_text(f"panel:{eirp_label}")
                eirp_used_var.set(
                    f"EIRP used in the calculation: {text} dBW (EIRP value)"
                    if text
                    else f"EIRP used in the calculation: enter the {eirp_label.split(' [')[0]} value"
                )
                return
            try:
                power_w = float(_field_text("tx_power_w"))
                gain = float(_field_text("ant_gain_dbi"))
                circuit = float(_field_text("ant_circuit_loss_db") or 0.0)
                vswr_text = _field_text("vswr")
                vswr_loss = calculations.vswr_mismatch_loss_db(float(vswr_text)) if vswr_text else 0.0
                if power_w <= 0:
                    raise ValueError
            except ValueError:
                eirp_used_var.set(
                    "EIRP used in the calculation: enter Transmitter Power and Antenna Gain (Tx chain)"
                )
                return
            power_dbw = 10 * math.log10(power_w)
            eirp_used_var.set(
                f"EIRP used in the calculation: {power_dbw - circuit - vswr_loss + gain:.2f} dBW "
                f"(Tx chain: {power_dbw:.2f} dBW − {circuit:g} dB − {vswr_loss:.2f} dB VSWR "
                f"+ {gain:g} dBi)"
            )

        for key in tx_chain_keys + (
            "elevation_deg",
            "sat_altitude_km",
            "polarisation_loss_db",
            "rx_depointing_deg",
            f"panel:{eirp_label}",
            "ionospheric_loss_db",
            "iono_s4_ref",
            "iono_s4_ref_freq_mhz",
            f"panel:{freq_label}",
            f"panel:{bitrate_label}",
            f"panel:{overhead_label}",
            "formatting_overhead",
        ) + (
            ("ccsds_interleaving", "ccsds_packet_length", "ccsds_packet_sec_header")
            if rx_is_ground_station
            else ()
        ):
            field_widgets[key][1].bind("<KeyRelease>", _refresh_states, add="+")

        parameter_keys = {id(entry): key for key, entry in self._parameter_entries().items()}
        panel_keys = [
            (parameter_keys[id(panel_entry)], panel_entry)
            for _label, panel_entry in panel_specs
            if id(panel_entry) in parameter_keys
        ]

        tol_page = _add_page(
            "tolerances",
            "Tolerances",
            "Tolerances",
            "Optional favourable / adverse deviations from nominal, as positive dB values of effect on "
            "the margin. They are propagated through the link budget (Results › With Tolerances) and give "
            "the MEAN − 3σ and Worst Case RSS margins (requires a Required Eb/No).",
        )
        tol_frame = ttk.Frame(tol_page)
        tol_frame.pack(fill=tk.X)
        tolerance_help = {
            "Favourable [dB]": (
                "How much the margin can improve over nominal because of this contributor, as a "
                "positive dB value (e.g. +1.5 for an antenna gain of 0 ± 1.5 dBi)."
            ),
            "Adverse [dB]": (
                "How much the margin can get worse than nominal because of this contributor, as a "
                "positive dB value (e.g. 1.5 for an antenna gain of 0 ± 1.5 dBi)."
            ),
            "PDF": (
                "Probability distribution of the contributor between its adverse and favourable "
                "limits. UNI: any value equally likely (only the limits are known; most "
                "conservative). TRI: nominal most likely, limits rare (hardware with a measured "
                "nominal and specified limits). GAU: Gaussian with the limits at ±3σ (many small "
                "independent effects, e.g. propagation). It sets the mean and variance used for "
                "MEAN − 3σ; it does not affect Worst Case RSS."
            ),
        }
        for col, heading in enumerate(("Parameter", "Favourable [dB]", "Adverse [dB]", "PDF")):
            heading_cell = ttk.Frame(tol_frame)
            heading_cell.grid(row=1, column=col, sticky="w", padx=(0, 10), pady=1)
            ttk.Label(heading_cell, text=heading, font=(recap_font_family, 9, "bold")).pack(side=tk.LEFT)
            if heading in tolerance_help:
                _info_icon(heading_cell, tolerance_help[heading]).pack(side=tk.LEFT, padx=(4, 0))
        # (key, label, default distribution) -- defaults follow the reference
        # static link budget sheet (TRI for hardware, GAU for propagation).
        tolerance_specs = [
            ("tx_power", "Transmitter Power", "TRI"),
            ("tx_gain", "Tx Antenna Gain", "TRI"),
            ("propagation", "Atmospheric / Propagation Loss", "GAU"),
            ("rx_gt", "Rx G/T", "TRI"),
            ("rx_degradation", "Receiver Degradation", "TRI"),
        ]
        tolerance_widgets: dict[str, tuple[ttk.Entry, ttk.Entry, ttk.Combobox, str, str]] = {}
        for i, (key, label_text, default_pdf) in enumerate(tolerance_specs, start=2):
            ttk.Label(tol_frame, text=f"{label_text}:").grid(row=i, column=0, sticky="w", padx=(0, 10), pady=1)
            fav_entry = ttk.Entry(tol_frame, width=10)
            fav_entry.grid(row=i, column=1, sticky="w", padx=(0, 10), pady=1)
            adv_entry = ttk.Entry(tol_frame, width=10)
            adv_entry.grid(row=i, column=2, sticky="w", padx=(0, 10), pady=1)
            pdf_box = ttk.Combobox(
                tol_frame, values=list(calculations.TOLERANCE_DISTRIBUTIONS), width=6, state="readonly"
            )
            pdf_box.grid(row=i, column=3, sticky="w", pady=1)
            _add_tooltip(
                pdf_box,
                "TRI = triangular peaked at nominal, UNI = uniform between the limits, "
                "GAU = Gaussian with the limits taken as ±3σ.",
            )
            tolerance_widgets[key] = (fav_entry, adv_entry, pdf_box, label_text, default_pdf)

        def _format_value(value) -> str:
            if isinstance(value, bool) or value is None:
                return ""
            if isinstance(value, (int, float)):
                return format(float(value), ".10g")
            return str(value).strip()

        def _collect_values() -> dict:
            """Current inputs as a JSON-friendly dict (empty fields omitted)."""

            values: dict = {}
            for key, entry in entries.items():
                text = entry.get().strip()
                if not text:
                    continue
                try:
                    values[key] = float(text)
                except ValueError:
                    values[key] = text
            tolerances_out: dict = {}
            for key, (fav_entry, adv_entry, pdf_box, _label, default_pdf) in tolerance_widgets.items():
                item: dict = {}
                for name, entry in (("favourable_db", fav_entry), ("adverse_db", adv_entry)):
                    text = entry.get().strip()
                    if text:
                        try:
                            item[name] = float(text)
                        except ValueError:
                            item[name] = text
                if item or pdf_box.get() != default_pdf:
                    item["distribution"] = pdf_box.get()
                    tolerances_out[key] = item
            if tolerances_out:
                values["tolerances"] = tolerances_out
            values["eirp_mode"] = eirp_mode_var.get()
            values["ant_gain_from_pattern" if rx_is_ground_station else "gt_from_pattern"] = bool(
                gain_pattern_var.get()
            )
            values["station"] = station_var.get()
            values["ionospheric_mode"] = iono_mode_var.get()
            if rx_is_ground_station:
                values["framing_mode"] = framing_mode_var.get()
                values["ccsds_ocf"] = bool(ccsds_ocf_var.get())
                values["ccsds_fecf"] = bool(ccsds_fecf_var.get())
                values["ccsds_packet_error_control"] = bool(ccsds_pec_var.get())
            values["scintillation"] = bool(scint_var.get())
            return values

        def _apply_values(values: dict) -> None:
            """Fill the inputs from ``values``; anything missing goes back to its default."""

            for key in field_widgets:
                _set_field_enabled(key, True)  # disabled entries ignore edits
            for key, entry in entries.items():
                text = _format_value(values[key]) if key in values else entry_defaults[key]
                _set_entry_text(entry, text)
            mode = values.get("eirp_mode")
            if mode not in ("eirp", "tx_chain"):
                # Files saved before the explicit choice: the Tx chain was used
                # whenever a transmitter power was given.
                mode = "tx_chain" if _format_value(values.get("tx_power_w")) else "eirp"
            eirp_mode_var.set(mode)
            gain_pattern_var.set(
                bool(values.get("ant_gain_from_pattern" if rx_is_ground_station else "gt_from_pattern", False))
            )
            station = values.get("station")
            station_var.set(station if station in calculations.GROUND_STATIONS else self.gs_var.get())
            framing_mode = values.get("framing_mode")
            framing_mode_var.set(framing_mode if framing_mode in ("manual", "ccsds") else "manual")
            ccsds_ocf_var.set(bool(values.get("ccsds_ocf", True)))
            ccsds_fecf_var.set(bool(values.get("ccsds_fecf", False)))
            ccsds_pec_var.set(bool(values.get("ccsds_packet_error_control", True)))
            iono_mode = values.get("ionospheric_mode")
            iono_mode_var.set(iono_mode if iono_mode in ("manual", "s4") else "manual")
            scintillation = values.get("scintillation")
            scint_var.set(bool(scintillation) if isinstance(scintillation, bool) else self.scint_var.get())
            _refresh_states()
            _refresh_states()
            saved_tolerances = values.get("tolerances")
            if not isinstance(saved_tolerances, dict):
                saved_tolerances = {}
            for key, (fav_entry, adv_entry, pdf_box, _label, default_pdf) in tolerance_widgets.items():
                item = saved_tolerances.get(key)
                if not isinstance(item, dict):
                    item = {}
                _set_entry_text(fav_entry, _format_value(item.get("favourable_db")))
                _set_entry_text(adv_entry, _format_value(item.get("adverse_db")))
                distribution = str(item.get("distribution", default_pdf)).upper()
                pdf_box.set(distribution if distribution in calculations.TOLERANCE_DISTRIBUTIONS else default_pdf)
            _mark_stale()

        def _remember_values() -> None:
            self.static_lb_values[section] = _collect_values()

        # Results shown are "fresh" until any input they depend on changes.
        results_state = {"fresh": False}

        def _mark_stale(*_args) -> None:
            if not results_state["fresh"] or not win.winfo_exists():
                return
            results_state["fresh"] = False
            calc_button.configure(style="Tool.Accent.TButton")
            export_button.state(["disabled"])
            pdf_button.state(["disabled"])
            html_button.state(["disabled"])
            stale_label.pack(anchor="w", before=status_label)
            verdict_title.configure(text="⚠ OUTDATED", fg=PALETTE["warning"])
            for key in result_pages:
                if pages[key]["enabled"]:
                    _set_page_badge(key, "!", PALETTE["warning"])

        _apply_values(self.static_lb_values.get(section, {}))

        # Any edit of an input marks the results as out of date: the view's
        # own fields, the shared panel fields (also when edited in the main
        # window), the station, the EIRP source and the tolerances.
        for _label, entry_widget, _colour in field_widgets.values():
            entry_widget.bind("<KeyRelease>", _mark_stale, add="+")
        for fav_entry, adv_entry, pdf_box, _label, _default in tolerance_widgets.values():
            fav_entry.bind("<KeyRelease>", _mark_stale, add="+")
            adv_entry.bind("<KeyRelease>", _mark_stale, add="+")
            pdf_box.bind("<<ComboboxSelected>>", _mark_stale, add="+")
        station_var.trace_add("write", lambda *_args: _refresh_states())
        watched_vars = [
            station_var, eirp_mode_var, iono_mode_var, scint_var, framing_mode_var, ccsds_ocf_var, ccsds_fecf_var,
            ccsds_pec_var, gain_pattern_var,
        ] + [
            self._linked_var(panel_entry) for _label, panel_entry in panel_specs
        ]
        for var in watched_vars:
            var.trace_add("write", _mark_stale)

        # A parameters file loaded from the Orbit & Passes tab (or at
        # startup) refills this view.
        def _apply_loaded_values(values: dict) -> None:
            _apply_values(values)
            _mark_stale()

        self._static_lb_appliers[section] = _apply_loaded_values

        _nav_caption("RESULTS")
        result_pages = {
            "summary": "Summary",
            "link_budget": "Link Budget",
            "pfd": "PFD Check",
            "tolerance_results": "With Tolerances",
        }
        if not rx_is_ground_station:
            del result_pages["pfd"]  # the PFD limits apply to space-to-Earth links only
        for key, nav_text in result_pages.items():
            _add_page(key, nav_text)
            _set_page_enabled(key, False)
        _show_page("geometry")

        # Bottom of the sidebar: the key result of the last calculation, and
        # what the blue labels mean.
        sidebar_footer = tk.Frame(sidebar, bg=PALETTE["surface"])
        sidebar_footer.pack(side=tk.BOTTOM, fill=tk.X, padx=14, pady=14)
        verdict_card = tk.Frame(
            sidebar_footer, bg=PALETTE["surface_alt"], highlightthickness=1,
            highlightbackground=PALETTE["border"], padx=12, pady=10,
        )
        verdict_title = tk.Label(
            verdict_card, text="No results yet", bg=PALETTE["surface_alt"], fg=PALETTE["text_muted"],
            font=(recap_font_family, 9, "bold"), anchor="w", justify="left",
        )
        verdict_title.pack(fill=tk.X)
        verdict_value = tk.Label(
            verdict_card, text="Press Calculate", bg=PALETTE["surface_alt"], fg=PALETTE["text_muted"],
            font=(recap_font_family, 10), anchor="w", justify="left", wraplength=190,
        )
        verdict_value.pack(fill=tk.X, pady=(2, 0))
        verdict_card.pack(fill=tk.X)
        tk.Label(
            sidebar_footer,
            text=(
                "Blue labels: fields shared with the pass analysis tabs (editing them here "
                "changes them there too)."
            ),
            bg=PALETTE["surface"], fg=PALETTE["accent"], font=(recap_font_family, 8),
            anchor="w", justify="left", wraplength=200,
        ).pack(fill=tk.X, pady=(10, 0))
        license_text = self.license_status.summary()
        if license_text:
            tk.Label(
                sidebar_footer, text=license_text, bg=PALETTE["surface"],
                fg=PALETTE["warning"] if self.license_status.expiring_soon else PALETTE["text_muted"],
                font=(recap_font_family, 8), anchor="w", justify="left", wraplength=200,
            ).pack(fill=tk.X, pady=(8, 0))

        status_var = tk.StringVar(value="")
        stale_label = ttk.Label(
            status_box,
            text="⚠ Inputs changed: press Calculate to update the results",
            style="Toolbar.TLabel",
            foreground=PALETTE["danger"],
            font=(recap_font_family, 9, "bold"),
        )
        status_label = ttk.Label(
            status_box, textvariable=status_var, style="Toolbar.TLabel", foreground=PALETTE["text_muted"]
        )
        status_label.pack(anchor="w")
        status_box.bind(
            "<Configure>",
            lambda e: [label.configure(wraplength=max(e.width - 8, 120)) for label in (stale_label, status_label)],
        )

        def _set_verdict(checks) -> None:
            """Show the overall result in the sidebar card and the Summary entry."""

            if checks is None:
                verdict_title.configure(text="No results yet", fg=PALETTE["text_muted"])
                verdict_value.configure(text="Press Calculate", fg=PALETTE["text_muted"])
                return
            overall, text = static_report.summary_verdict(checks)
            margin = next((c for c in checks if c.label == "Data Recovery Margin [dB]"), None)
            colour = {"pass": PALETTE["success"], "fail": PALETTE["danger"]}.get(overall, PALETTE["text"])
            verdict_title.configure(
                text={"pass": "✓ PASS", "fail": "✗ FAIL"}.get(overall, "Not checked"), fg=colour
            )
            verdict_value.configure(
                text=(
                    f"Margin {margin.clear:.2f} dB clear / {margin.rain:.2f} dB rain"
                    if margin is not None
                    else text
                ),
                fg=PALETTE["text"],
            )
            if overall:
                _set_page_badge("summary", "✓" if overall == "pass" else "✗", colour)

        export_rows: list[tuple[str, str, str, str]] = []
        # Inputs and results of the last successful calculation, for the PDF report.
        last_report: dict = {}

        def _parse_required(entry: ttk.Entry, label: str) -> float:
            text = entry.get().strip()
            if not text:
                raise ValueError(f"'{label}' is empty. Please enter a value.")
            try:
                return float(text)
            except ValueError:
                raise ValueError(f"'{label}' must be a number (got '{text}').")

        def _parse_optional(entry: ttk.Entry, label: str, default: float = 0.0) -> float:
            text = entry.get().strip()
            if not text:
                return default
            try:
                return float(text)
            except ValueError:
                raise ValueError(f"'{label}' must be a number (got '{text}').")

        def _parse_optional_or_none(entry: ttk.Entry, label: str) -> float | None:
            text = entry.get().strip()
            if not text:
                return None
            try:
                return float(text)
            except ValueError:
                raise ValueError(f"'{label}' must be a number (got '{text}').")

        def _field(key: str, parser, **kwargs):
            return parser(entries[key], entry_labels[key], **kwargs)

        def _input_error(exc: Exception) -> None:
            """Show an input error on the page of the field it names, if any."""

            match = re.search(r"'([^']+)'", str(exc))
            widget = None
            if match:
                name = match.group(1)
                key = next((k for k, text in entry_labels.items() if text == name), f"panel:{name}")
                if key in field_widgets:
                    widget = field_widgets[key][1]
            page_key = _page_of(widget) if widget is not None else None
            if page_key:
                _show_page(page_key)
            messagebox.showerror("Input Error", str(exc), parent=win)
            if widget is not None and widget.winfo_exists():
                widget.focus_set()

        def _calculate():
            _remember_values()
            for key in result_pages:
                for widget in pages[key]["content"].winfo_children():
                    widget.destroy()
                _set_page_enabled(key, False)
                _set_page_badge(key)
            stale_label.pack_forget()
            _set_verdict(None)
            export_rows.clear()
            last_report.clear()
            export_button.state(["disabled"])
            pdf_button.state(["disabled"])
            html_button.state(["disabled"])
            try:
                elevation_deg = _field("elevation_deg", _parse_required)
                sat_altitude_km = _field("sat_altitude_km", _parse_required)
                pointing_loss_db = _field("tx_pointing_loss_db", _parse_optional)
                required_ebno = _field("required_ebno_db", _parse_optional_or_none)
                required_margin = _field("required_margin_db", _parse_optional_or_none)

                freq = _parse_required(freq_entry, freq_label) * u.GHz
                eirp = _parse_optional_or_none(eirp_entry, eirp_label)
                gt = _parse_required(gt_entry, gt_label)
                gt_pattern_rolloff_db = None
                if not rx_is_ground_station and gain_pattern_var.get():
                    rolloff = _pattern_rolloff()
                    if rolloff is None:
                        raise ValueError(
                            "'Elevation Angle [deg]' and 'Satellite Altitude [km]' are needed for "
                            "the G/T from the antenna pattern."
                        )
                    gt_pattern_rolloff_db = rolloff[2]
                    gt -= gt_pattern_rolloff_db
                demod_loss = _parse_required(demod_loss_entry, demod_loss_label)
                bitrate_mbps = _parse_required(bitrate_entry, bitrate_label)
                bitrate = bitrate_mbps * 1e6
                overhead = _parse_required(overhead_entry, overhead_label)
                other_att = _parse_optional(other_att_entry, other_att_label)
                link_availability = _parse_required(self.LA_entry, "Link Availability [%]")
                d_gs = _parse_required(self.d_gs_entry, "Antenna Diameter GS [m]")
                d_gs = calculations.GROUND_STATION_DIAMETERS.get(station_var.get(), d_gs)

                if eirp_mode_var.get() == "tx_chain":
                    tx_power_w = _field("tx_power_w", _parse_optional_or_none)
                    ant_circuit_loss_db = _field("ant_circuit_loss_db", _parse_optional)
                    vswr = _field("vswr", _parse_optional_or_none)
                    ant_gain_dbi = _field("ant_gain_dbi", _parse_optional_or_none)
                    if rx_is_ground_station and gain_pattern_var.get():
                        angle_gain = _pattern_gain()
                        if angle_gain is None:
                            raise ValueError(
                                "'Elevation Angle [deg]' and 'Satellite Altitude [km]' are needed for "
                                "the antenna gain from the pattern."
                            )
                        ant_gain_dbi = angle_gain[1]
                        pointing_loss_db = 0.0  # included in the pattern gain
                    if tx_power_w is None or ant_gain_dbi is None:
                        raise ValueError(
                            "The EIRP source is 'Tx chain': enter Transmitter Power [W] and "
                            "Antenna Gain [dBi], or choose 'EIRP value'."
                        )
                    if tx_power_w <= 0:
                        raise ValueError("'Transmitter Power [W]' must be greater than 0.")
                else:
                    # EIRP value: the Tx chain fields are ignored.
                    tx_power_w, ant_circuit_loss_db, vswr, ant_gain_dbi = None, 0.0, None, None
                    if eirp is None:
                        raise ValueError(
                            f"The EIRP source is 'EIRP value' but '{eirp_label}' is empty: enter it, "
                            "or choose 'Tx chain'."
                        )
                ant_axial_ratio_db = _field("ant_axial_ratio_db", _parse_optional_or_none)
                if iono_mode_var.get() == "s4":
                    ionospheric_loss_db = 0.0
                    iono_s4_ref = _field("iono_s4_ref", _parse_required)
                    iono_s4_ref_freq = _field("iono_s4_ref_freq_mhz", _parse_required)
                    if iono_s4_ref < 0 or iono_s4_ref_freq <= 0:
                        raise ValueError("S4 must be ≥ 0 and its reference frequency > 0.")
                else:
                    ionospheric_loss_db = _field("ionospheric_loss_db", _parse_optional)
                    iono_s4_ref, iono_s4_ref_freq = None, calculations.GPS_L1_MHZ
                polarisation_loss_db = _field("polarisation_loss_db", _parse_optional_or_none)
                rx_axial_ratio_db = _field("rx_axial_ratio_db", _parse_optional_or_none)
                multipath_loss_db = _field("multipath_loss_db", _parse_optional)
                modulation_degradation_db = _field("modulation_degradation_db", _parse_optional)
                pfd_limit = _field("pfd_limit", _parse_optional_or_none) if "pfd_limit" in entries else None
                pfd_limit_high = (
                    _field("pfd_limit_high", _parse_optional_or_none) if "pfd_limit_high" in entries else None
                )
                ccsds_framing = None
                if rx_is_ground_station and framing_mode_var.get() == "ccsds":
                    # Validates the CCSDS inputs; the fields below were filled from them.
                    _coded_kbps, ccsds_framing = _ccsds_framing()
                formatting_overhead = _field("formatting_overhead", _parse_optional, default=1.0)
                if formatting_overhead <= 0:
                    raise ValueError("'Formatting Factor (frame / user data)' must be greater than 0.")
                rx_depointing_deg = _field("rx_depointing_deg", _parse_optional_or_none)
                if gt_pattern_rolloff_db is not None:
                    rx_depointing_deg = None  # included in the pattern roll-off
                rx_beamwidth_deg = _field("rx_beamwidth_deg", _parse_optional_or_none)
                if rx_beamwidth_deg is not None and rx_beamwidth_deg <= 0:
                    raise ValueError("'Rx Antenna 3dB Beamwidth [deg]' must be greater than 0.")
                if rx_depointing_deg is not None and rx_beamwidth_deg is None and not rx_is_ground_station:
                    raise ValueError(
                        "'Rx Antenna 3dB Beamwidth [deg]' is required when the Rx Antenna "
                        "Depointing Angle is set (it can only be derived from the GS antenna "
                        "diameter for the downlink)."
                    )

                tolerances = []
                for tol_key, (fav_entry, adv_entry, pdf_box, tol_label, _default_pdf) in tolerance_widgets.items():
                    fav = _parse_optional(fav_entry, f"{tol_label} favourable tolerance")
                    adv = _parse_optional(adv_entry, f"{tol_label} adverse tolerance")
                    if fav < 0 or adv < 0:
                        raise ValueError(
                            f"'{tol_label}' tolerances must be entered as positive dB values."
                        )
                    if fav or adv:
                        tolerances.append(
                            {
                                "name": tol_label,
                                "key": tol_key,
                                "favourable_db": fav,
                                "adverse_db": adv,
                                "distribution": pdf_box.get(),
                            }
                        )

                rolloff = _parse_optional_or_none(rolloff_entry, "Roll-off Factor")
                spectral_eff = _parse_optional_or_none(spectral_eff_entry, "Spectral Efficiency [bps/Hz]")
            except ValueError as exc:
                _input_error(exc)
                return

            gs_name = station_var.get()
            if not gs_name or gs_name not in calculations.GROUND_STATIONS:
                messagebox.showerror("Error", "Please select a valid Ground Station first.", parent=win)
                return
            lat_gs, lon_gs, alt_gs_m = calculations.GROUND_STATIONS[gs_name]

            occupied_bandwidth_hz = None
            if rolloff is not None and spectral_eff:
                occupied_bandwidth_hz = bitrate_mbps * (1 + rolloff) / spectral_eff * 1e6

            info_bitrate_kbps = bitrate_mbps * 1000.0 / overhead if overhead else None

            station_gt_model, station_gt_scaling = None, 0.0
            if rx_is_ground_station:
                # The station's own G/T (catalogue) or the G/T GS scaled with the diameter.
                try:
                    station = link_core.Station(gs_name, lat_gs, lon_gs, alt_gs_m, d_gs=d_gs,
                                                **link_core.station_gt_fields(gs_name))
                    station_gt_model = self._gt_model()
                    if station.gt_dbk is not None:
                        gt, station_gt_model = link_core.station_gt(station, gt, None, station_gt_model)
                    else:
                        station_gt_scaling = self._gt_scaling_db(d_gs)
                except ValueError as exc:
                    _input_error(exc)
                    return

            try:
                budget = calculate_fixed_elevation_link_budget(
                    freq=freq,
                    elevation_deg=elevation_deg,
                    sat_altitude_km=sat_altitude_km,
                    lat_gs=lat_gs,
                    lon_gs=lon_gs,
                    alt_gs_km=alt_gs_m / 1000.0,
                    d_gs=d_gs,
                    eirp=eirp,
                    gt=gt,
                    demod_loss=demod_loss,
                    bitrate=bitrate,
                    overhead=overhead,
                    other_att=other_att,
                    pointing_loss_db=pointing_loss_db,
                    link_availability_pct=link_availability,
                    include_scintillation=scint_var.get(),
                    required_ebno=required_ebno,
                    ionospheric_s4_ref=iono_s4_ref,
                    ionospheric_s4_ref_freq_mhz=iono_s4_ref_freq,
                    gt_model=station_gt_model if rx_is_ground_station else None,
                    gt_diameter_scaling_db=station_gt_scaling if rx_is_ground_station else 0.0,
                    tx_power_w=tx_power_w,
                    antenna_circuit_loss_db=ant_circuit_loss_db,
                    vswr=vswr,
                    antenna_gain_dbi=ant_gain_dbi,
                    ionospheric_loss_db=ionospheric_loss_db,
                    polarisation_loss_db=polarisation_loss_db,
                    multipath_loss_db=multipath_loss_db,
                    modulation_degradation_db=modulation_degradation_db,
                    occupied_bandwidth_hz=occupied_bandwidth_hz,
                    pfd_limit_dbw_m2_4khz=pfd_limit,
                    pfd_limit_high_dbw_m2_4khz=pfd_limit_high,
                    tx_axial_ratio_db=ant_axial_ratio_db,
                    rx_axial_ratio_db=rx_axial_ratio_db,
                    rx_depointing_deg=rx_depointing_deg,
                    rx_beamwidth_3db_deg=rx_beamwidth_deg,
                    formatting_overhead=formatting_overhead,
                    tolerances=tolerances or None,
                )
            except ValueError as exc:
                _input_error(exc)
                return
            extra_info = {
                "station": f"{gs_name} ({lat_gs:.4f}°, {lon_gs:.4f}°, {alt_gs_m:g} m)",
                "link_availability_pct": link_availability,
                "formatting_overhead": formatting_overhead,
                "info_bitrate_kbps": info_bitrate_kbps,
                "bitrate_kbps": bitrate_mbps * 1000.0,
                "code_rate": (1.0 / overhead) if overhead else None,
                "occupied_bandwidth_khz": occupied_bandwidth_hz / 1000.0 if occupied_bandwidth_hz else None,
                "ant_axial_ratio_db": ant_axial_ratio_db,
                "rx_axial_ratio_db": rx_axial_ratio_db,
                "pointing_loss_db": pointing_loss_db,
                "required_margin_db": required_margin,
                "bandwidth_missing": occupied_bandwidth_hz is None,
                "pfd_applicable": rx_is_ground_station,
                "elevation_deg": elevation_deg,
                "tolerances_ignored": bool(tolerances) and required_ebno is None,
                "ccsds_framing": ccsds_framing,
            }
            # Inputs actually used, in the same sections as this view (CSV and PDF).
            input_groups = []
            for group_title, items in field_groups:
                group_items = []
                for item in items:
                    if item[0] == "station":
                        group_items.append(("Ground Station", gs_name))
                    elif item[0] == "scintillation":
                        group_items.append(
                            ("Tropospheric Scintillation", "Included" if scint_var.get() else "Excluded")
                        )
                    elif item[0] == "iono_mode":
                        group_items.append(
                            (
                                "Ionospheric Loss",
                                "From S4 (ITU-R P.531)" if iono_mode_var.get() == "s4" else "Manual",
                            )
                        )
                    elif item[0] == "framing_mode":
                        group_items.append(
                            (
                                "Data Framing",
                                "CCSDS TM (RS(255,223) + conv 1/2)" if framing_mode_var.get() == "ccsds" else "Manual",
                            )
                        )
                    elif item[0] == "ccsds_options":
                        if framing_mode_var.get() == "ccsds":
                            group_items.append(
                                (
                                    "Frame OCF / FECF, Packet Error Control",
                                    f"{'yes' if ccsds_ocf_var.get() else 'no'} / "
                                    f"{'yes' if ccsds_fecf_var.get() else 'no'}, "
                                    f"{'yes' if ccsds_pec_var.get() else 'no'}",
                                )
                            )
                    elif item[0] == "gain_source" and not rx_is_ground_station:
                        if gt_pattern_rolloff_db is not None:
                            angle_gain = _pattern_gain()
                            group_items.append(
                                (
                                    "G/T SAT Pattern Roll-off [dB]",
                                    f"{gt_pattern_rolloff_db:.2f} ({angle_gain[0]:.1f}° from nadir; "
                                    f"G/T used {gt:.2f} dB/K)",
                                )
                            )
                    elif item[0] == "gain_source":
                        if eirp_mode_var.get() == "tx_chain" and gain_pattern_var.get():
                            angle_gain = _pattern_gain()
                            group_items.append(
                                (
                                    "Antenna Gain Source",
                                    f"Satellite antenna pattern ({angle_gain[0]:.1f}° from nadir)"
                                    if angle_gain
                                    else "Satellite antenna pattern",
                                )
                            )
                    elif item[0] in ("iono_used", "eirp_used", "framing_used", "computed"):
                        continue
                    elif item[0] == "eirp_mode":
                        group_items.append(
                            (
                                "EIRP Source",
                                "Tx chain" if eirp_mode_var.get() == "tx_chain" else "EIRP value",
                            )
                        )
                    elif item[0] in ("panel", "field"):
                        key = f"panel:{item[1]}" if item[0] == "panel" else item[1]
                        label_widget, entry_widget, _colour = field_widgets[key]
                        text = entry_widget.get().strip()
                        # Fields greyed out (ignored by the calculation) are left out.
                        if text and not entry_widget.instate(["disabled"]):
                            label_text = item[1] if item[0] == "panel" else entry_labels[key]
                            group_items.append((label_text, text))
                input_groups.append((group_title, group_items))
            project = self.project_var.get().strip()
            if project:
                export_rows.append(("Project", project, "", ""))
            for group_title, group_items in input_groups:
                for label_text, text in group_items:
                    export_rows.append((f"Input: {group_title}", label_text, text, ""))
            export_rows.extend(
                self._render_fixed_link_budget_results(
                    {key: pages[key]["content"] for key in result_pages},
                    budget,
                    link_availability,
                    extra_info,
                )
            )
            for key in result_pages:
                _set_page_enabled(key, bool(pages[key]["content"].winfo_children()))
            _set_verdict(static_report.summary_checks(budget, extra_info))
            export_button.state(["!disabled"])

            last_report.update(
                budget=budget,
                extra_info=extra_info,
                context=static_report.ReportContext(
                    title=title,
                    direction=direction_text,
                    station=gs_name,
                    elevation_deg=elevation_deg,
                    link_availability_pct=link_availability,
                    input_groups=input_groups,
                    logo_path=_asset_path(LOGO_FILE),
                    project=self.project_var.get().strip(),
                    app_version=APP_VERSION,
                    orbit_epoch=self._orbit_epoch_text(),
                ),
            )
            pdf_button.state(["!disabled"])
            html_button.state(["!disabled"])
            results_state["fresh"] = True
            calc_button.configure(style="Tool.TButton")
            if current_page["key"] not in result_pages:
                _show_page("summary")

        def _default_parameters_path() -> str:
            return (
                self.current_param_file
                or calculations.resolve_optional_data_file("parameters.json", env_var="PARAMETERS_FILE")
                or os.path.join(os.getcwd(), "parameters.json")
            )

        def _save():
            default_path = _default_parameters_path()
            file_path = filedialog.asksaveasfilename(
                parent=win,
                title="Save Fixed-Elevation Parameters",
                initialdir=os.path.dirname(os.path.abspath(default_path)),
                initialfile=os.path.basename(default_path),
                defaultextension=".json",
                filetypes=[("JSON Files", "*.json"), ("All Files", "*.*")],
            )
            if not file_path:
                return
            _remember_values()
            panel_values = {}
            for key, panel_entry in panel_keys:
                text = panel_entry.get().strip()
                if text:
                    try:
                        panel_values[key] = float(text)
                    except ValueError:
                        panel_values[key] = text
            project = self.project_var.get().strip()
            if project:
                panel_values["project_name"] = project
            norad = self.norad_var.get().strip()
            if norad.isdigit():
                panel_values["norad_id"] = int(norad)
            orbit = self._custom_orbit_for_file()
            if orbit is not None:
                panel_values["orbit"] = orbit
            panel_values.update(self._statistics_parameters())
            try:
                calculations.save_json_section(
                    file_path, section, self.static_lb_values[section], top_level=panel_values
                )
                with open(file_path, encoding="utf-8") as f:
                    self._write_parameters(file_path, json.load(f))
            except Exception as exc:
                messagebox.showerror("Save Error", f"Unable to save the parameters: {exc}", parent=win)
                return
            status_var.set(
                f"Saved to {os.path.abspath(file_path)} (section '{section}', the shared values and the "
                "project name)"
            )

        def _load():
            file_path = filedialog.askopenfilename(
                parent=win,
                title="Load Fixed-Elevation Parameters",
                initialdir=os.path.dirname(os.path.abspath(_default_parameters_path())),
                filetypes=[("JSON Files", "*.json"), ("All Files", "*.*")],
            )
            if not file_path:
                return
            try:
                with open(file_path, "r", encoding="utf-8") as f:
                    payload = json.load(f)
                values = calculations.extract_json_section(payload, section)
            except Exception as exc:
                messagebox.showerror("Load Error", f"Unable to load the parameters: {exc}", parent=win)
                return
            for key, panel_entry in panel_keys:
                if key in payload:
                    panel_entry.delete(0, tk.END)
                    panel_entry.insert(0, _format_value(payload[key]))
                    self.on_panel_entry_edited(panel_entry)
            _apply_values(values)
            _remember_values()
            status_var.set(f"Loaded from {os.path.abspath(file_path)} (section '{section}')")

        def _reset():
            _apply_values({})
            _remember_values()
            status_var.set("Inputs reset to their defaults.")

        def _export_csv():
            if not export_rows:
                return
            file_path = filedialog.asksaveasfilename(
                parent=win,
                title="Export Fixed-Elevation Link Budget",
                defaultextension=".csv",
                filetypes=[("CSV Files", "*.csv"), ("All Files", "*.*")],
            )
            if not file_path:
                return
            try:
                with open(file_path, "w", newline="", encoding="utf-8-sig") as f:
                    writer = csv.writer(f)
                    writer.writerow(["Section", "Parameter", "Clear Sky / Value", "Rain Faded"])
                    writer.writerows(export_rows)
            except Exception as exc:
                messagebox.showerror("Export Error", f"Failed to export CSV: {exc}", parent=win)
                return
            status_var.set(f"Results exported to {os.path.abspath(file_path)}")

        def _export_pdf():
            if not last_report:
                return
            direction_slug = "downlink" if rx_is_ground_station else "uplink"
            file_path = filedialog.asksaveasfilename(
                parent=win,
                title="Export Fixed-Elevation Link Budget Report",
                initialfile=(
                    _project_slug(self.project_var.get())
                    + f"static_link_budget_{direction_slug}_{datetime.now():%Y%m%d}.pdf"
                ),
                defaultextension=".pdf",
                filetypes=[("PDF Files", "*.pdf"), ("All Files", "*.*")],
            )
            if not file_path:
                return
            try:
                static_report.build_static_report_pdf(
                    file_path, last_report["budget"], last_report["extra_info"], last_report["context"]
                )
            except ImportError:
                messagebox.showerror(
                    "Export Error",
                    "The PDF report needs the 'reportlab' package (pip install reportlab).",
                    parent=win,
                )
                return
            except Exception as exc:
                messagebox.showerror("Export Error", f"Failed to create the PDF report: {exc}", parent=win)
                return
            status_var.set(f"PDF report saved to {os.path.abspath(file_path)}")

        def _export_html():
            if not last_report:
                return
            direction_slug = "downlink" if rx_is_ground_station else "uplink"
            file_path = filedialog.asksaveasfilename(
                parent=win,
                title="Export Fixed-Elevation Link Budget Report",
                initialfile=(
                    _project_slug(self.project_var.get())
                    + f"static_link_budget_{direction_slug}_{datetime.now():%Y%m%d}.html"
                ),
                defaultextension=".html",
                filetypes=[("HTML Files", "*.html"), ("All Files", "*.*")],
            )
            if not file_path:
                return
            try:
                html_report.build_static_report_html(
                    file_path, last_report["budget"], last_report["extra_info"], last_report["context"]
                )
            except Exception as exc:
                messagebox.showerror("Export Error", f"Failed to create the HTML report: {exc}", parent=win)
                return
            status_var.set(f"HTML report saved to {os.path.abspath(file_path)}")

        # Toolstrip: groups of large buttons, each with its caption below, as
        # in the MATLAB toolstrip.
        def _tool_group(caption: str, first: bool = False) -> ttk.Frame:
            if not first:
                ttk.Separator(button_row, orient="vertical").pack(side=tk.LEFT, fill=tk.Y, padx=10)
            group = ttk.Frame(button_row, style="Toolbar.TFrame")
            group.pack(side=tk.LEFT, fill=tk.Y)
            buttons = ttk.Frame(group, style="Toolbar.TFrame")
            buttons.pack(side=tk.TOP)
            ttk.Label(
                group, text=caption, style="ToolCaption.TLabel"
            ).pack(side=tk.BOTTOM, pady=(4, 0))
            return buttons

        run_group = _tool_group("RUN", first=True)
        file_group = _tool_group("FILE")
        export_group = _tool_group("EXPORT")

        calc_button = ttk.Button(run_group, text="Calculate", command=_calculate, style="Tool.Accent.TButton")
        calc_button.pack(side=tk.LEFT)
        _add_tooltip(calc_button, "Blue when there are no results yet or the inputs changed since the last calculation.")
        load_button = ttk.Button(file_group, text="Load...", command=_load, style="Tool.TButton")
        load_button.pack(side=tk.LEFT, padx=(0, 6))
        _add_tooltip(
            load_button,
            f"Load this tab's inputs from the '{section}' section of a parameters JSON file, "
            "and the shared values (blue labels) when the file has them.",
        )
        save_button = ttk.Button(file_group, text="Save...", command=_save, style="Tool.TButton")
        save_button.pack(side=tk.LEFT, padx=(0, 6))
        _add_tooltip(
            save_button,
            f"Save this tab's inputs as the '{section}' section of a JSON file, together "
            "with the shared values (blue labels); the other keys already in "
            "the file are kept. Saving into parameters.json makes them load automatically at "
            "startup.",
        )
        ttk.Button(file_group, text="Reset", command=_reset, style="Tool.TButton").pack(side=tk.LEFT)
        export_button = ttk.Button(export_group, text="Export CSV...", command=_export_csv, style="Tool.TButton")
        export_button.pack(side=tk.LEFT, padx=(0, 6))
        export_button.state(["disabled"])
        pdf_button = ttk.Button(export_group, text="Export PDF...", command=_export_pdf, style="Tool.TButton")
        pdf_button.pack(side=tk.LEFT, padx=(0, 6))
        pdf_button.state(["disabled"])
        html_button = ttk.Button(export_group, text="Export HTML...", command=_export_html, style="Tool.TButton")
        html_button.pack(side=tk.LEFT)
        html_button.state(["disabled"])
        _add_tooltip(html_button, "The same report as one HTML file (opens in any browser).")
        _add_tooltip(
            pdf_button,
            "Create a PDF report (A4) of the last calculation: summary with pass/fail checks, "
            "inputs, link budget table, PFD check, tolerances and method.",
        )

        def _pass_link_losses() -> dict:
            """This tab's elevation-independent losses, for the pass analysis.

            Raises ValueError (naming the field) when an input is invalid.
            """

            def opt(key, parser, **kwargs):
                # Fields that only one direction has count as empty in the other.
                return _field(key, parser, **kwargs) if key in entries else kwargs.get("default")

            freq_ghz = _parse_required(freq_entry, freq_label)
            d_gs = _parse_required(self.d_gs_entry, "Antenna Diameter GS [m]")
            d_gs = calculations.GROUND_STATION_DIAMETERS.get(station_var.get(), d_gs)
            # The fields, parsed here (errors name the field), in the parameters.json form.
            values = {
                "ionospheric_mode": iono_mode_var.get(),
                "eirp_mode": eirp_mode_var.get(),
                "formatting_overhead": opt("formatting_overhead", _parse_optional, default=1.0),
            }
            if iono_mode_var.get() == "s4":
                values["iono_s4_ref"] = _field("iono_s4_ref", _parse_required)
                values["iono_s4_ref_freq_mhz"] = _field("iono_s4_ref_freq_mhz", _parse_required)
            else:
                values["ionospheric_loss_db"] = opt("ionospheric_loss_db", _parse_optional, default=0.0)
            for key in (
                "polarisation_loss_db", "ant_axial_ratio_db", "rx_axial_ratio_db", "rx_depointing_deg",
                "rx_beamwidth_deg", "pfd_limit", "pfd_limit_high", "required_ebno_db", "required_margin_db",
            ):
                values[key] = opt(key, _parse_optional_or_none)
            for key in ("multipath_loss_db", "tx_pointing_loss_db", "modulation_degradation_db"):
                values[key] = opt(key, _parse_optional, default=0.0)
            if eirp_mode_var.get() == "tx_chain":
                values["tx_power_w"] = _field("tx_power_w", _parse_required)
                values["ant_circuit_loss_db"] = _field("ant_circuit_loss_db", _parse_optional)
                values["vswr"] = _field("vswr", _parse_optional_or_none)
            return link_core.static_link_values(values, freq_ghz, d_gs)

        self._static_lb_loss_providers[section] = _pass_link_losses
        self._static_lb_refreshers.append(_refresh_states)


    def _render_fixed_link_budget_results(self, pages, budget, link_availability_pct, extra_info=None):
        """Render the fixed-elevation results and return them as CSV export rows.

        ``pages`` maps the result pages of the static view ("summary",
        "link_budget", optionally "pfd", "tolerance_results") to the frames
        to fill: the summary (overall verdict, key results checked against
        their requirements, notes and the static-budget info), the
        two-condition (clear/rain) link table, the power flux density check
        with an explanation of how it is computed, and the link budget with
        tolerances. Pages with nothing to show are left empty. The rows come
        from :mod:`static_report`, shared with the PDF report. Every table
        row has a hover tooltip with its definition, and margins are marked
        pass/fail against their requirements. Returns
        ``[(section, parameter, clear_or_value, rain), ...]``.
        """

        extra_info = extra_info or {}
        export_rows: list[tuple[str, str, str, str]] = []
        rain_p = static_report.rain_percentage(link_availability_pct)
        font_family = _pick_font(["Segoe UI", "Helvetica Neue", "Helvetica", "Arial"])

        def page_heading(parent, heading: str, description: str = "") -> None:
            ttk.Label(parent, text=heading, style="PageTitle.TLabel").pack(anchor="w")
            if description:
                ttk.Label(
                    parent, text=description, style="PageSub.TLabel", wraplength=760, justify="left"
                ).pack(anchor="w", pady=(2, 0))
            ttk.Frame(parent, height=12).pack(fill=tk.X)

        # ---- Summary ----------------------------------------------------
        summary = pages["summary"]
        page_heading(
            summary,
            "Summary",
            f"Slant range {budget['slant_range_km']:.1f} km  ·  free space loss {budget['path_loss_db']:.2f} dB  ·  "
            f"rain faded at p = {rain_p:g}% of the time",
        )
        export_rows.append(("Geometry", "Slant Range [km]", f"{budget['slant_range_km']:.2f}", ""))

        checks = static_report.summary_checks(budget, extra_info)
        overall, verdict_text = static_report.summary_verdict(checks)
        banner_bg, banner_fg = {
            "pass": (PALETTE["success_light"], PALETTE["success"]),
            "fail": (PALETTE["danger_light"], PALETTE["danger"]),
        }.get(overall, (PALETTE["surface_alt"], PALETTE["text_muted"]))
        banner = tk.Frame(summary, bg=banner_bg, highlightthickness=1, highlightbackground=banner_fg)
        banner.pack(fill=tk.X)
        tk.Label(
            banner,
            text={"pass": "✓  PASS", "fail": "✗  FAIL"}.get(overall, "NOT CHECKED"),
            bg=banner_bg, fg=banner_fg, font=(font_family, 14, "bold"), padx=16, pady=10,
        ).pack(side=tk.LEFT)
        tk.Label(
            banner, text=verdict_text, bg=banner_bg, fg=PALETTE["text"], font=(font_family, 10),
            wraplength=560, justify="left", anchor="w",
        ).pack(side=tk.LEFT, fill=tk.X, expand=True, padx=(0, 16))
        export_rows.append(("Summary", verdict_text, "", ""))

        if checks:
            tiles = ttk.Frame(summary)
            tiles.pack(fill=tk.X, pady=(14, 0))
            per_row = 3
            for col in range(per_row):
                tiles.grid_columnconfigure(col, weight=1, uniform="tile")
            for i, check in enumerate(checks):
                r, c = divmod(i, per_row)
                tile = tk.Frame(
                    tiles, bg=PALETTE["surface"], highlightthickness=1, highlightbackground=PALETTE["border"],
                    padx=14, pady=10,
                )
                tile.grid(row=r, column=c, sticky="nsew", padx=(0 if c == 0 else 10, 0), pady=(0, 10))
                status_colour = {"pass": PALETTE["success"], "fail": PALETTE["danger"]}.get(
                    check.status, PALETTE["text_muted"]
                )
                top = tk.Frame(tile, bg=PALETTE["surface"])
                top.pack(fill=tk.X)
                tk.Label(
                    top, text={"pass": "PASS", "fail": "FAIL"}.get(check.status, "–"), bg=status_colour
                    if check.status else PALETTE["surface"], fg="white" if check.status else PALETTE["text_muted"],
                    font=(font_family, 8, "bold"), padx=6,
                ).pack(side=tk.RIGHT, anchor="n")
                tk.Label(
                    top, text=check.label.replace("MARGIN – ", "Margin – "), bg=PALETTE["surface"],
                    fg=PALETTE["text_muted"], font=(font_family, 9, "bold"), anchor="w", justify="left",
                    wraplength=170,
                ).pack(side=tk.LEFT)
                same = check.clear == check.rain
                value_text = f"{check.clear:.2f}" if same else f"{check.clear:.2f}  /  {check.rain:.2f}"
                tk.Label(
                    tile, text=value_text, bg=PALETTE["surface"], fg=status_colour if check.status else PALETTE["text"],
                    font=(font_family, 17, "bold"), anchor="w",
                ).pack(fill=tk.X, pady=(4, 0))
                tk.Label(
                    tile,
                    text=("" if same else "clear sky / rain faded  ·  ") + f"required {check.requirement}",
                    bg=PALETTE["surface"], fg=PALETTE["text_muted"], font=(font_family, 8), anchor="w",
                ).pack(fill=tk.X)

        def section_heading(parent, text: str) -> None:
            ttk.Label(parent, text=text, style="Section.TLabel").pack(anchor="w", pady=(14, 6))

        notes = static_report.analysis_notes(extra_info, budget)
        if notes:
            section_heading(summary, "Notes")
            notes_card = tk.Frame(
                summary, bg=PALETTE["danger_light"], highlightthickness=1,
                highlightbackground=PALETTE["danger_border"], padx=14, pady=8,
            )
            notes_card.pack(fill=tk.X)
            for note in notes:
                tk.Label(
                    notes_card, text=f"•  {note}", bg=PALETTE["danger_light"], fg=PALETTE["danger_dark"],
                    font=(font_family, 9), wraplength=740, justify="left", anchor="w",
                ).pack(fill=tk.X, pady=2)
                export_rows.append(("Note", note, "", ""))

        info_rows = static_report.info_rows(budget, extra_info)
        if info_rows:
            section_heading(summary, "Static Link Budget Info")
            info_table = ttk.Treeview(
                summary, columns=("param", "value"), show="headings", height=len(info_rows), selectmode="none"
            )
            info_table.heading("param", text="Parameter")
            info_table.heading("value", text="Value")
            info_table.column("param", anchor="w", width=380)
            info_table.column("value", anchor="w", width=420)
            _configure_result_tags(info_table)
            for i, (label_text, value_text) in enumerate(info_rows):
                info_table.insert(
                    "", "end", values=(label_text, value_text), tags=("evenrow" if i % 2 == 0 else "oddrow",)
                )
                export_rows.append(("Info", label_text, value_text, ""))
            info_table.pack(fill=tk.X)

        # ---- Link budget ------------------------------------------------
        parent = pages["link_budget"]
        page_heading(
            parent,
            "Link Budget",
            "Clear sky and rain faded conditions. Hover over a row for its definition. Margins are "
            "marked ✓ / ✗ against their requirement (nominal margin ≥ Required Nominal Margin, "
            "MEAN − 3σ and Worst Case RSS ≥ 0 dB).",
        )

        required_margin = extra_info.get("required_margin_db")
        rows = static_report.link_budget_rows(budget, required_margin)

        table_frame = ttk.Frame(parent)
        table_frame.pack(fill=tk.BOTH, expand=True)
        groups = list(dict.fromkeys(row.group for row in rows))
        table = ttk.Treeview(
            table_frame, columns=("param", "clear", "rain"), show="headings", height=len(rows) + len(groups)
        )
        table.heading("param", text="Parameter")
        table.heading("clear", text="Clear Sky")
        table.heading("rain", text=f"Rain Faded (p={rain_p:g}%)")
        table.column("param", anchor="w", width=360)
        table.column("clear", anchor="center", width=150)
        table.column("rain", anchor="center", width=190)
        _configure_result_tags(table)

        row_help: dict[str, str] = {}
        current_group = None
        i = 0
        for row in rows:
            if row.group != current_group:
                current_group = row.group
                table.insert("", "end", values=(row.group.upper(), "", ""), tags=("group",))
                i = 0
            clear_status = row.status(row.clear)
            rain_status = row.status(row.rain)
            clear_text = _format_checked(row.clear, clear_status)
            rain_text = _format_checked(row.rain, rain_status)
            tags = ["evenrow" if i % 2 == 0 else "oddrow"]
            i += 1
            if row.emphasis:
                tags.append("emphasis")
            if "fail" in (clear_status, rain_status):
                tags.append("fail")
            elif "pass" in (clear_status, rain_status):
                tags.append("pass")
            iid = table.insert("", "end", values=(row.label, clear_text, rain_text), tags=tuple(tags))
            help_text = _FIXED_LB_ROW_HELP.get(row.label)
            if row.label == "Data Recovery Margin [dB]" and required_margin is not None:
                help_text = f"{help_text} Requirement: ≥ {required_margin:g} dB."
            if help_text:
                row_help[iid] = help_text
            export_rows.append(("Link Budget", row.label, clear_text, rain_text))
        _TreeviewRowTooltip(table, row_help)
        table.pack(fill=tk.BOTH, expand=True)

        if "pfd" in pages and static_report.pfd_applicable(extra_info):
            page_heading(pages["pfd"], "Power Flux Density", static_report.PFD_EXPLANATION)
            self._render_pfd_section(pages["pfd"], budget, extra_info, export_rows)

        # Tolerances propagated through the link budget (worst case: rain faded).
        tol_rows = static_report.tolerance_rows(budget, "rain_faded")
        if tol_rows and "tolerance_results" in pages:
            tol_frame = pages["tolerance_results"]
            page_heading(
                tol_frame,
                "Link Budget with Tolerances",
                f"Rain faded condition (p = {rain_p:g}%), the worst case. "
                + static_report.TOLERANCE_TABLE_EXPLANATION,
            )
            columns = ("param", "nominal", "fav", "adv", "mean", "var", "pdf")
            tol_table = ttk.Treeview(tol_frame, columns=columns, show="headings", height=len(tol_rows))
            for col, heading, width, anchor in (
                ("param", "Parameter", 270, "w"),
                ("nominal", "Nominal", 90, "center"),
                ("fav", "Favourable", 105, "center"),
                ("adv", "Adverse", 95, "center"),
                ("mean", "Mean", 85, "center"),
                ("var", "Variance [dB²]", 125, "center"),
                ("pdf", "PDF", 90, "center"),
            ):
                tol_table.heading(col, text=heading)
                tol_table.column(col, anchor=anchor, width=width)
            _configure_result_tags(tol_table)
            for i, row in enumerate(tol_rows):
                tags = ("evenrow" if i % 2 == 0 else "oddrow",) + (("emphasis",) if row.emphasis else ())
                values = (
                    row.label,
                    f"{row.nominal:.2f}",
                    f"{row.favourable:.2f}",
                    f"{row.adverse:.2f}",
                    f"{row.mean:.2f}",
                    f"{row.variance:.3f}",
                    row.distribution,
                )
                tol_table.insert("", "end", values=values, tags=tags)
                export_rows.append(
                    (
                        "Tolerances (rain faded)",
                        row.label,
                        f"nominal {values[1]} / fav {values[2]} / adv {values[3]}",
                        f"mean {values[4]} / var {values[5]} / {values[6]}",
                    )
                )
            tol_table.pack(fill=tk.X)

        return export_rows

    def _render_pfd_section(self, parent, budget, extra_info, export_rows) -> None:
        """Power flux density check table, with notes on what is missing."""

        pfd_frame = ttk.Frame(parent)
        pfd_frame.pack(fill=tk.X)

        pfd_rows = static_report.pfd_rows(budget, extra_info)
        pfd_table = ttk.Treeview(pfd_frame, columns=("param", "value"), show="headings", height=len(pfd_rows))
        pfd_table.heading("param", text="Parameter")
        pfd_table.heading("value", text="Value")
        pfd_table.column("param", anchor="w", width=340)
        pfd_table.column("value", anchor="center", width=140)
        _configure_result_tags(pfd_table)
        row_help: dict[str, str] = {}
        for i, row in enumerate(pfd_rows):
            status = row.status()
            text = _format_checked(row.value, status, digits=row.digits)
            tags = ["evenrow" if i % 2 == 0 else "oddrow"] + ([status] if status else [])
            iid = pfd_table.insert("", "end", values=(row.label, text), tags=tuple(tags))
            if row.label in _FIXED_LB_ROW_HELP:
                row_help[iid] = _FIXED_LB_ROW_HELP[row.label]
            export_rows.append(("Power Flux Density", row.label, text, ""))
        _TreeviewRowTooltip(pfd_table, row_help)
        pfd_table.pack(anchor="w")

        for note in static_report.pfd_notes(budget, extra_info):
            ttk.Label(pfd_frame, text=note, foreground=PALETTE["danger"], wraplength=720, justify="left").pack(
                anchor="w", pady=(6, 0)
            )

    def calculate_ul_link_budget(self):
        """Render an uplink-only link budget table for the selected contact window."""

        if self.analysis_needs_refresh:
            messagebox.showwarning("Warning", "Please refresh the analysis first.")
            return

        if self.uplink_needs_refresh:
            self.recalculate_link_budget()

        if self.current_table_df.empty:
            messagebox.showwarning("Warning", "Please select a contact window first.")
            return

        required_columns = {
            "Time (UTC)",
            "Elevation (°)",
            "Slant Range (km)",
            "UL Path Loss (dB)",
            "UL Atmospheric Att (dB)",
            "UL Rx Power (dBW)",
            "UL C/No (dBHz)",
            "UL Eb/No (dB)",
        }
        missing_columns = required_columns - set(self.current_table_df.columns)
        if missing_columns:
            messagebox.showerror(
                "Data Error",
                "Uplink link budget values are not available. Please run the analysis again.",
            )
            return

        if self.uplink_table_frame is None:
            messagebox.showerror("UI Error", "Uplink results area is not initialised.")
            return

        self.clear_uplink_table()

        display_columns = [
            "Time (UTC)",
            "Elevation (°)",
            "Slant Range (km)",
            "UL Path Loss (dB)",
            "UL Atmospheric Att (dB)",
            "UL Rx Power (dBW)",
            "UL C/No (dBHz)",
            "UL Eb/No (dB)",
        ]

        def _format_cell(value):
            return "" if pd.isna(value) else value

        table = ttk.Treeview(self.uplink_table_frame, columns=display_columns, show="headings")
        table.tag_configure("evenrow", background=PALETTE["row_even"])
        table.tag_configure("oddrow", background=PALETTE["row_odd"])
        for col in display_columns:
            table.heading(col, text=col)
            if col == "Time (UTC)":
                table.column(col, anchor="center", width=150)
            else:
                table.column(col, anchor="center", width=130)

        for i, (_, row) in enumerate(self.current_table_df.iterrows()):
            formatted_time = row["Time (UTC)"].strftime("%Y-%m-%d %H:%M:%S")
            values = [formatted_time] + [_format_cell(row.get(col, "")) for col in display_columns[1:]]
            table.insert("", "end", values=values, tags=("evenrow" if i % 2 == 0 else "oddrow",))

        table_vscroll = ttk.Scrollbar(self.uplink_table_frame, orient=tk.VERTICAL, command=table.yview)
        table_hscroll = ttk.Scrollbar(self.uplink_table_frame, orient=tk.HORIZONTAL, command=table.xview)
        table.configure(yscrollcommand=table_vscroll.set, xscrollcommand=table_hscroll.set)
        table_vscroll.pack(side=tk.RIGHT, fill=tk.Y)
        table_hscroll.pack(side=tk.BOTTOM, fill=tk.X)
        table.pack(fill=tk.BOTH, expand=True)
        self.set_uplink_budget_fresh()

    # ------------------------------------------------------------------
    # Baseband helpers
    # ------------------------------------------------------------------

    def _update_baseband_info(
        self,
        bit_rate_entry: ttk.Entry,
        roll_off_entry: ttk.Entry,
        overhead_entry: ttk.Entry,
        spectral_eff_entry: ttk.Entry,
        info_var: tk.StringVar,
        channel_bw_display: tk.StringVar,
        label_prefix: str,
    ):
        """Compute and display baseband derived metrics for a given entry set."""

        prefix = f"{label_prefix} " if label_prefix else ""

        try:
            bit_rate_mbps = float(bit_rate_entry.get())
            roll_off = float(roll_off_entry.get())
            overhead = float(overhead_entry.get())
            spectral_eff = float(spectral_eff_entry.get())
            info_bit_rate_mbps = bit_rate_mbps / overhead if overhead != 0 else 0
            spectral_eff = spectral_eff if spectral_eff != 0 else 1
            channel_bw_mhz = bit_rate_mbps * (1 + roll_off) / spectral_eff
            info_var.set(f"{prefix}Info Bit Rate [Mbps]: {info_bit_rate_mbps:.3f}")
            channel_bw_display.set(f"{prefix}Channel BW [MHz]: {channel_bw_mhz:.3f}")
        except ValueError:
            info_var.set(f"{prefix}Info Bit Rate [Mbps]: N/A")
            channel_bw_display.set(f"{prefix}Channel BW [MHz]: N/A")

    def update_link_budget_derived(self, *args):
        self._update_baseband_info(
            self.bitrate_entry,
            self.rolloff_entry,
            self.overhead_entry,
            self.spectral_eff_entry,
            self.info_bitrate_var,
            self.channel_bw_var,
            "",
        )

        if self.info_bitrate_ul_var is not None and self.channel_bw_ul_var is not None and all(
            entry is not None
            for entry in (
                self.uplink_bitrate_entry,
                self.uplink_rolloff_entry,
                self.uplink_overhead_entry,
                self.uplink_spectral_eff_entry,
            )
        ):
            self._update_baseband_info(
                self.uplink_bitrate_entry,
                self.uplink_rolloff_entry,
                self.uplink_overhead_entry,
                self.uplink_spectral_eff_entry,
                self.info_bitrate_ul_var,
                self.channel_bw_ul_var,
                "UL",
            )

    def on_panel_entry_edited(self, entry: ttk.Entry) -> None:
        """React to an edit of a parameters panel field, wherever it was typed.

        Shared by the pass analysis tabs and the static link budget tabs
        (which edit the same fields), so both refresh the derived baseband values and
        flag the uplink budget for recalculation in the same way.
        """

        uplink_baseband = (
            self.uplink_bitrate_entry,
            self.uplink_rolloff_entry,
            self.uplink_overhead_entry,
            self.uplink_spectral_eff_entry,
        )
        uplink_rf = (
            self.eirp_gs_entry,
            self.uplink_freq_entry,
            self.gt_sat_entry,
            self.demod_loss_ul_entry,
            self.other_att_ul_entry,
        )
        downlink_baseband = (self.bitrate_entry, self.rolloff_entry, self.overhead_entry, self.spectral_eff_entry)
        if any(entry is e for e in uplink_baseband):
            self.on_uplink_baseband_change()
        elif any(entry is e for e in uplink_rf):
            self.set_uplink_budget_stale()
        elif any(entry is e for e in downlink_baseband):
            self.update_link_budget_derived()

    def on_uplink_baseband_change(self, event=None):
        """Refresh derived UL metrics and mark uplink budget for recalculation."""

        self.update_link_budget_derived()
        self.set_uplink_budget_stale()

    # ------------------------------------------------------------------
    # GUI Setup
    # ------------------------------------------------------------------

    def _build_ui(self):
        """Initialise the Tkinter widget tree."""
        global _SPLASH_ROOT, _SPLASH_PROGRESS
        if _SPLASH_ROOT is not None:
            # Reuse the splash's root window instead of opening a second one.
            self.root = _SPLASH_ROOT
            _SPLASH_PROGRESS.stop()
            for widget in self.root.winfo_children():
                widget.destroy()
            self.root.overrideredirect(False)
            self.root.attributes("-topmost", False)
            _SPLASH_ROOT = None
            _SPLASH_PROGRESS = None
        else:
            self.root = tk.Tk()
        self.root.title(f"Satellite Link Budget Tool {APP_VERSION}")
        self.root.geometry("1200x950")
        self.root.minsize(1000, 700)
        self.root.configure(bg=PALETTE["bg"])

        base_font_family = _pick_font(["Segoe UI", "Helvetica Neue", "Helvetica", "Arial"])
        default_font = (base_font_family, 10)
        bold_font = (base_font_family, 10, "bold")
        header_font = (base_font_family, 15, "bold")
        subheader_font = (base_font_family, 10)

        style = ttk.Style()
        style.theme_use("clam")

        style.configure(".", background=PALETTE["bg"], foreground=PALETTE["text"], font=default_font)
        style.configure("TFrame", background=PALETTE["bg"])
        style.configure("Header.TFrame", background=PALETTE["header_bg"])
        style.configure("TLabel", background=PALETTE["bg"], foreground=PALETTE["text"])
        style.configure(
            "Header.TLabel", background=PALETTE["header_bg"], foreground=PALETTE["header_fg"], font=header_font
        )
        style.configure(
            "HeaderSub.TLabel",
            background=PALETTE["header_bg"],
            foreground=PALETTE["header_fg_muted"],
            font=subheader_font,
        )

        # Panels as MATLAB uipanels: grey like the window, a thin border and a
        # dark bold title.
        style.configure(
            "TLabelframe",
            background=PALETTE["bg"],
            bordercolor=PALETTE["border"],
            relief="solid",
            borderwidth=1,
        )
        style.configure(
            "TLabelframe.Label",
            background=PALETTE["bg"],
            foreground=PALETTE["text"],
            font=bold_font,
        )

        style.configure(
            "TButton",
            background="#fafafa",
            foreground=PALETTE["text"],
            padding=(10, 5),
            relief="solid",
            borderwidth=1,
            bordercolor="#b4b4b4",
            lightcolor="#fafafa",
            darkcolor="#fafafa",
            font=default_font,
        )
        style.map(
            "TButton",
            background=[("active", PALETTE["accent_light"]), ("disabled", PALETTE["bg"])],
            foreground=[("disabled", PALETTE["text_muted"])],
            bordercolor=[("active", PALETTE["accent"]), ("!active", "#b4b4b4")],
            lightcolor=[("active", PALETTE["accent_light"])],
            darkcolor=[("active", PALETTE["accent_light"])],
        )

        # Button on the dark header (Exit).
        style.configure(
            "Header.TButton",
            background=PALETTE["header_hover"],
            foreground=PALETTE["header_fg"],
            bordercolor=PALETTE["header_fg_muted"],
            lightcolor=PALETTE["header_hover"],
            darkcolor=PALETTE["header_hover"],
            padding=(14, 5),
            font=bold_font,
        )
        style.map(
            "Header.TButton",
            background=[("active", PALETTE["danger"])],
            bordercolor=[("active", PALETTE["danger"])],
            lightcolor=[("active", PALETTE["danger"])],
            darkcolor=[("active", PALETTE["danger"])],
        )

        # The action that needs running (no results yet, or inputs changed).
        style.configure(
            "Accent.TButton",
            background=PALETTE["accent"],
            foreground="white",
            font=bold_font,
            padding=(10, 5),
            relief="flat",
            borderwidth=1,
            bordercolor=PALETTE["accent_dark"],
            lightcolor=PALETTE["accent"],
            darkcolor=PALETTE["accent"],
        )
        style.map(
            "Accent.TButton",
            background=[("active", PALETTE["accent_dark"]), ("disabled", PALETTE["bg"])],
            foreground=[("disabled", PALETTE["text_muted"])],
            lightcolor=[("active", PALETTE["accent_dark"])],
            darkcolor=[("active", PALETTE["accent_dark"])],
        )
        # Large toolstrip buttons (static link budget actions); the
        # "Tool.Accent" style inherits the Accent colours.
        style.configure("Tool.TButton", padding=(14, 8))
        style.configure("Tool.Accent.TButton", padding=(14, 8))

        style.configure("TNotebook", background=PALETTE["bg"], borderwidth=0)
        # Main window tabs, as the MATLAB toolstrip tabs: a light grey strip,
        # the selected tab opening onto the page below with blue text.
        style.configure(
            "Main.TNotebook",
            background=PALETTE["toolstrip"],
            borderwidth=0,
            tabmargins=(8, 5, 8, 0),
            bordercolor=PALETTE["border"],
            lightcolor=PALETTE["toolstrip"],
            darkcolor=PALETTE["toolstrip"],
        )
        style.configure(
            "Main.TNotebook.Tab",
            background=PALETTE["toolstrip"],
            foreground="#3c3c3c",
            padding=(18, 7),
            font=bold_font,
            borderwidth=1,
            bordercolor=PALETTE["toolstrip"],
            lightcolor=PALETTE["toolstrip"],
        )
        style.map(
            "Main.TNotebook.Tab",
            background=[("selected", PALETTE["bg"]), ("active", PALETTE["toolstrip_hover"])],
            foreground=[("selected", PALETTE["accent"]), ("active", PALETTE["text"])],
            lightcolor=[("selected", PALETTE["bg"])],
            bordercolor=[("selected", PALETTE["border"])],
        )
        # Notebook without tabs, for windows that switch pages from a sidebar.
        style.layout("Pages.TNotebook.Tab", [])
        style.configure(
            "Pages.TNotebook",
            background=PALETTE["bg"],
            borderwidth=0,
            tabmargins=0,
            padding=0,
            bordercolor=PALETTE["bg"],
            lightcolor=PALETTE["bg"],
            darkcolor=PALETTE["bg"],
        )
        style.configure("Toolbar.TFrame", background=PALETTE["surface"])
        style.configure("Toolbar.TLabel", background=PALETTE["surface"])
        style.configure("Card.TLabel", background=PALETTE["surface"])
        style.configure(
            "ToolCaption.TLabel",
            background=PALETTE["surface"],
            foreground=PALETTE["text_muted"],
            font=(base_font_family, 8),
        )
        style.configure(
            "PageTitle.TLabel", foreground=PALETTE["accent_dark"], font=(base_font_family, 15, "bold")
        )
        style.configure("PageSub.TLabel", foreground=PALETTE["text_muted"], font=(base_font_family, 10))
        style.configure("Section.TLabel", foreground=PALETTE["accent_dark"], font=(base_font_family, 11, "bold"))
        style.configure(
            "TNotebook.Tab",
            background=PALETTE["surface_alt"],
            foreground=PALETTE["text_muted"],
            padding=(18, 9),
            font=bold_font,
            borderwidth=0,
        )
        style.map(
            "TNotebook.Tab",
            background=[("selected", PALETTE["surface"])],
            foreground=[("selected", PALETTE["accent_dark"])],
        )

        style.configure(
            "TEntry", fieldbackground=PALETTE["surface"], bordercolor=PALETTE["border"], padding=4
        )
        style.map("TEntry", bordercolor=[("focus", PALETTE["accent"]), ("!focus", PALETTE["border"])])

        style.configure(
            "TCombobox", fieldbackground=PALETTE["surface"], bordercolor=PALETTE["border"], padding=4
        )
        style.map(
            "TCombobox",
            bordercolor=[("focus", PALETTE["accent"]), ("!focus", PALETTE["border"])],
            fieldbackground=[("readonly", PALETTE["surface"])],
        )

        style.configure(
            "Treeview",
            background=PALETTE["surface"],
            fieldbackground=PALETTE["surface"],
            foreground=PALETTE["text"],
            rowheight=24,
            bordercolor=PALETTE["border"],
            borderwidth=1,
            font=default_font,
        )
        # Light column headings, as in MATLAB tables.
        style.configure(
            "Treeview.Heading",
            background=PALETTE["toolstrip"],
            foreground=PALETTE["text"],
            font=bold_font,
            relief="flat",
            bordercolor=PALETTE["border"],
            lightcolor=PALETTE["toolstrip"],
            darkcolor=PALETTE["border"],
            padding=(6, 5),
        )
        style.map("Treeview.Heading", background=[("active", PALETTE["toolstrip_hover"])])
        style.map(
            "Treeview",
            background=[("selected", PALETTE["selection"])],
            foreground=[("selected", PALETTE["text"])],
        )

        style.configure(
            "TScrollbar",
            background=PALETTE["surface_alt"],
            troughcolor=PALETTE["bg"],
            bordercolor=PALETTE["bg"],
            arrowsize=12,
        )

        # --- Header bar ---
        header = ttk.Frame(self.root, style="Header.TFrame", padding=(20, 14))
        header.grid(row=0, column=0, sticky="ew")
        _header_logo(header, base_font_family).pack(side=tk.LEFT)
        title_box = ttk.Frame(header, style="Header.TFrame")
        title_box.pack(side=tk.LEFT, padx=(16, 0))
        ttk.Label(title_box, text="Satellite Link Budget Tool", style="Header.TLabel").pack(anchor="w")
        ttk.Label(
            title_box,
            text=f"Version {APP_VERSION}  ·  Orbit prediction & downlink/uplink budget analysis",
            style="HeaderSub.TLabel",
        ).pack(anchor="w")
        # Far right of the header: Exit (also Ctrl+Q and the window close button).
        exit_button = ttk.Button(header, text="Exit", command=self.exit_app, style="Header.TButton")
        exit_button.pack(side=tk.RIGHT, padx=(18, 0))
        _add_tooltip(exit_button, "Close the program (Ctrl+Q).")
        about_button = ttk.Button(header, text="About", command=self.show_about, style="Header.TButton")
        about_button.pack(side=tk.RIGHT, padx=(18, 0))
        _add_tooltip(about_button, "Version, author and licence of the program (F1).")
        self.root.bind_all("<F1>", lambda _e: self.show_about())
        self.root.protocol("WM_DELETE_WINDOW", self.exit_app)
        self.root.bind_all("<Control-q>", lambda _e: self.exit_app())
        # Right of the header: the licence. The project name is in the window title.
        header_right = ttk.Frame(header, style="Header.TFrame")
        header_right.pack(side=tk.RIGHT, fill=tk.Y)
        # The interferer, whatever the tab: on or off, where, how strong; a click opens its panel.
        self.interferer_badge = tk.Label(header, text="Interferer: off", cursor="hand2",
                                         bg=style.lookup("Header.TFrame", "background") or "#1f2a37",
                                         fg="#9aa4b2", font=(base_font_family, 10))
        self.interferer_badge.pack(side=tk.RIGHT, padx=(0, 24))
        self.interferer_badge.bind("<Button-1>", lambda _e: self._go_to_interferer())
        _add_tooltip(self.interferer_badge, "The interferer (Orbit & Passes → Interferer): click to open it.")
        self.project_var = tk.StringVar(value="")
        self.norad_var = tk.StringVar(value="")

        def _show_project(*_args):
            project = self.project_var.get().strip()
            title = f"Satellite Link Budget Tool {APP_VERSION}"
            self.root.title(f"{title} – {project}" if project else title)

        self.project_var.trace_add("write", _show_project)
        license_text = self.license_status.summary()
        if license_text:
            ttk.Label(
                header_right,
                text=license_text,
                style="HeaderSub.TLabel",
                foreground=PALETTE["warning_on_dark"] if self.license_status.expiring_soon else None,
            ).pack(side=tk.TOP, anchor="e", expand=True)

        self.root.grid_rowconfigure(0, weight=0)
        self.root.grid_rowconfigure(1, weight=1)
        self.root.grid_columnconfigure(0, weight=1)

        # Main tabs: the orbit and station set-up, the TLE-based pass analyses
        # and the static (fixed-elevation) link budgets.
        self.main_tabs = ttk.Notebook(self.root, style="Main.TNotebook")
        self.main_tabs.grid(row=1, column=0, sticky="nsew")

        def _scroll_tab(text: str) -> ttk.Frame:
            """Add a vertically scrollable tab; return the frame for its content."""

            container, body, tab_canvas = self._make_scrollable_frame(self.main_tabs)
            self.main_tabs.add(container, text=text)
            self._wheel_targets[str(container)] = lambda: tab_canvas
            content = ttk.Frame(body, padding=15)
            content.pack(fill=tk.BOTH, expand=True)
            return content

        def _wheel_target():
            selected = self.main_tabs.select()
            target = self._wheel_targets.get(selected)
            return target() if target else None

        # Base of the mouse-wheel stack: never popped, so any scrollable
        # popup's wheel binding reverts to this one when the popup closes.
        self._bind_scroll_wheel(self.main_tabs, target=_wheel_target)

        # The pass selected in the Orbit & Passes tab, shown above the results
        # of the Downlink and Uplink tabs.
        self.selected_pass_var = tk.StringVar(value=NO_PASS_SELECTED)

        def _static_losses_frame(parent, direction, include_var, text_var):
            frame = ttk.LabelFrame(parent, text="Link Losses from the Static Link Budget", padding=10)
            frame.pack(fill=tk.X, pady=(0, 10), padx=5)
            check = ttk.Checkbutton(
                frame,
                text=f"Include the losses entered in the Static LB · {direction} tab",
                variable=include_var,
                command=self._on_pass_losses_changed,
            )
            check.pack(anchor="w")
            _add_tooltip(
                check,
                "The pass analysis then subtracts the same elevation-independent losses as the "
                "static link budget: ionospheric, polarisation mismatch, multipath and antenna "
                "pointing, adds the modulation degradation to the demodulator loss, and refers "
                "Eb/No to the transfer frame bit rate (formatting factor). Atmospheric "
                "attenuation, EIRP, G/T and the other values of this tab are its own.",
            )
            ttk.Label(
                frame, textvariable=text_var, foreground=PALETTE["text_muted"], wraplength=1000, justify="left"
            ).pack(anchor="w", pady=(4, 0))

        def _selected_pass_label(parent, padx=0, interference=False):
            row = ttk.Frame(parent)
            row.pack(fill=tk.X, padx=padx, pady=(0, 8))
            ttk.Label(row, text="Pass:", font=bold_font).pack(side=tk.LEFT)
            combo = ttk.Combobox(row, textvariable=self.selected_pass_var, state="readonly", width=72,
                                 postcommand=lambda: combo.configure(values=self._pass_summaries()))
            combo.pack(side=tk.LEFT, padx=(6, 4))
            combo.bind("<<ComboboxSelected>>", lambda _e: self._select_pass(combo.current()))
            _add_tooltip(combo, "The pass shown; choose another one here or in the Orbit & Passes tab.")
            for text, step in (("◀", -1), ("▶", 1)):
                ttk.Button(row, text=text, width=3, command=lambda step=step: self._step_pass(step)).pack(
                    side=tk.LEFT, padx=(0, 2))
            if interference:
                self.downlink_pass_row = row
                check = ttk.Checkbutton(row, text="Interferer", variable=self.interferer_var,
                                        command=self._interferer_changed)
                self.downlink_interferer_note = tk.StringVar(value="")
                ttk.Label(row, textvariable=self.downlink_interferer_note,
                          foreground=PALETTE["text_muted"]).pack(side=tk.RIGHT)
                check.pack(side=tk.LEFT, padx=(16, 0))
                _add_tooltip(check, "The interferer of the Orbit & Passes tab (Interferer panel): the same switch, "
                                    "here to compare the pass with and without it.")

        setup_tab = _scroll_tab("Orbit & Passes")
        downlink_tab = _scroll_tab("Downlink")
        uplink_tab = _scroll_tab("Uplink")
        main_frame = setup_tab

        # --- Project ---
        project_frame = ttk.LabelFrame(main_frame, text="1 · Satellite & Mission", padding=10)
        project_frame.pack(fill=tk.X, pady=5)
        project_frame.grid_columnconfigure(0, weight=1)
        self.satellite_frame_rows = {}

        # Satellite list (satellites.json); hidden when there is none.
        select_row = ttk.Frame(project_frame)
        select_row.grid(row=0, column=0, sticky="ew", pady=(0, 6))
        combo_line = ttk.Frame(select_row)
        combo_line.pack(side=tk.TOP, fill=tk.X)
        ttk.Label(combo_line, text="Satellite", width=FORM_LABEL_WIDTH, anchor="w").pack(side=tk.LEFT, padx=(5, 6))
        self.satellite_combo = ttk.Combobox(combo_line, state="readonly", width=60)
        self.satellite_combo.pack(side=tk.LEFT, padx=(0, 12))
        mission_btn = ttk.Button(combo_line, text="Mission Parameters...", command=self.edit_mission_parameters)
        mission_btn.pack(side=tk.LEFT)
        _add_tooltip(mission_btn, "Show and edit all the parameters of the selected mission "
                                  "(missions/<satellite>/parameters.json) as a table, with units and descriptions.")
        self.satellite_combo.bind("<<ComboboxSelected>>", self._on_satellite_chosen)
        _add_tooltip(
            self.satellite_combo,
            "The satellites of satellites.json. With missions/<satellite>/parameters.json the link budget "
            "is available; without it, the contact analysis only.",
        )
        self.mission_status_var = tk.StringVar(value="")
        _form_note(select_row, self.mission_status_var, pady=(4, 0))
        select_row.grid_remove()
        self.satellite_frame_rows["select"] = select_row

        # Custom orbit of a mission not launched yet.
        self.orbit_alt_var = tk.StringVar(value="628")
        self.orbit_ecc_var = tk.StringVar(value="0")
        self.orbit_argp_var = tk.StringVar(value="0")
        self.orbit_ltan_var = tk.StringVar(value="22:20")
        self.orbit_inc_var = tk.StringVar(value="")
        self.orbit_epoch_var = tk.StringVar(value="")
        self.orbit_spp_var = tk.StringVar(value="1")
        self.orbit_phasing_var = tk.StringVar(value="0")
        self.orbit_planes_var = tk.StringVar(value="22:20")
        self.orbit_satnum_var = tk.StringVar(value="1")
        self.orbit_extra_var = tk.StringVar(value="")
        orbit_row = ttk.Frame(project_frame)
        orbit_row.grid(row=1, column=0, sticky="ew", pady=(0, 6))

        def _orbit_field(row, label, var, width, tip):
            ttk.Label(row, text=label).pack(side=tk.LEFT, padx=(0, 4))
            entry = ttk.Entry(row, textvariable=var, width=width)
            entry.pack(side=tk.LEFT, padx=(0, 14))
            entry.bind("<KeyRelease>", lambda _e: self.set_analysis_stale())
            _add_tooltip(entry, tip)
            return entry

        line1 = ttk.Frame(orbit_row)
        line1.pack(fill=tk.X)
        ttk.Label(line1, text="Custom orbit", width=FORM_LABEL_WIDTH, anchor="w").pack(side=tk.LEFT, padx=(5, 6))
        _orbit_field(line1, "Altitude (km)", self.orbit_alt_var, 7,
                     "Mean semi-major axis minus the equatorial radius (6378.137 km).")
        _orbit_field(line1, "Ecc.", self.orbit_ecc_var, 9, "Mean eccentricity (0 for a circular orbit).")
        _orbit_field(line1, "ω (°)", self.orbit_argp_var, 5, "Mean argument of perigee (90° for a frozen orbit).")
        _orbit_field(line1, "Inclination (°)", self.orbit_inc_var, 7,
                     "Empty: sun-synchronous orbit, inclination computed from the altitude.")
        epoch_entry = _orbit_field(
            line1, "Epoch", self.orbit_epoch_var, 11,
            "Date (YYYY-MM-DD, 00:00 UTC) at which the satellites are at their planes' positions; every day "
            "analysed, the statistics and Show Constellation propagate the orbit from it, so the passes agree "
            "everywhere and move from day to day. Empty: the start date of the Statistics tab.")
        epoch_entry.bind("<FocusOut>", lambda _e: self.generate_custom_tle(show_errors=False), add="+")
        ttk.Button(line1, text="Generate TLE", command=self.generate_custom_tle).pack(side=tk.LEFT, padx=(4, 0))
        ttk.Button(line1, text="Show Constellation", command=self.show_constellation).pack(side=tk.LEFT, padx=(6, 0))

        line2 = ttk.Frame(orbit_row)
        line2.pack(fill=tk.X, pady=(6, 0))
        ttk.Label(line2, text="Constellation", width=FORM_LABEL_WIDTH, anchor="w").pack(side=tk.LEFT, padx=(5, 6))
        planes_entry = _orbit_field(
            line2, "Planes, LTAN (hh:mm, …)", self.orbit_planes_var, 22,
            "Local time of the ascending node of each orbital plane, separated by commas, e.g. "
            "15:30, 19:30, 23:30. One value: a single plane.",
        )
        planes_entry.bind("<FocusOut>", lambda _e: self._refresh_orbit_choices(), add="+")
        planes_entry.bind("<Return>", lambda _e: self._refresh_orbit_choices(), add="+")
        spp_entry = _orbit_field(line2, "Sats/plane", self.orbit_spp_var, 3,
                                 "Satellites per orbital plane, evenly spaced in the plane.")
        spp_entry.bind("<FocusOut>", lambda _e: self._refresh_orbit_choices(), add="+")
        _orbit_field(line2, "Phasing (°)", self.orbit_phasing_var, 5,
                     "Shift of the argument of latitude from one plane to the next.")
        extra_entry = _orbit_field(
            line2, "Extra sats", self.orbit_extra_var, 14,
            "Single satellites added to the regular ones, written LTAN@argument of latitude and separated by "
            "commas, e.g. 19:30@120 (a satellite in the 19:30 plane, 120° from the ascending node at epoch). "
            "A new LTAN makes a plane of its own.",
        )
        extra_entry.bind("<FocusOut>", lambda _e: self._refresh_orbit_choices(), add="+")
        extra_entry.bind("<Return>", lambda _e: self._refresh_orbit_choices(), add="+")
        ttk.Separator(line2, orient="vertical").pack(side=tk.LEFT, fill=tk.Y, padx=(0, 14))
        ttk.Label(line2, text="Analyse: plane").pack(side=tk.LEFT, padx=(0, 4))
        self.orbit_ltan_combo = ttk.Combobox(line2, textvariable=self.orbit_ltan_var, width=6, state="readonly")
        self.orbit_ltan_combo.pack(side=tk.LEFT)
        ttk.Label(line2, text="sat #").pack(side=tk.LEFT, padx=(6, 4))
        self.orbit_satnum_combo = ttk.Combobox(line2, textvariable=self.orbit_satnum_var, width=3, state="readonly")
        self.orbit_satnum_combo.pack(side=tk.LEFT)
        for combo in (self.orbit_ltan_combo, self.orbit_satnum_combo):
            combo.bind("<<ComboboxSelected>>", lambda _e: self._on_analysed_satellite_changed())
            _add_tooltip(combo, "The satellite of the constellation used by the pass analysis (Orbit & Passes, "
                                "Downlink, Uplink). The Statistics tab can use all of them.")
        orbit_row.grid_remove()
        self.satellite_frame_rows["orbit"] = orbit_row

        name_row = ttk.Frame(project_frame)
        name_row.grid(row=2, column=0, sticky="ew")
        ttk.Label(name_row, text="Project name", width=FORM_LABEL_WIDTH, anchor="w").pack(side=tk.LEFT, padx=(5, 6))
        project_entry = ttk.Entry(name_row, textvariable=self.project_var, width=40)
        project_entry.pack(side=tk.LEFT, padx=(0, 12))
        ttk.Label(
            name_row,
            text="Shown in the window title and in the reports; saved in the parameters file.",
            foreground=PALETTE["text_muted"],
        ).pack(side=tk.LEFT)

        # Link budget parameters and satellite antenna pattern of the mission.
        files_row = ttk.Frame(project_frame)
        files_row.grid(row=3, column=0, sticky="ew", pady=(6, 0))
        ttk.Label(files_row, text="Mission files", width=FORM_LABEL_WIDTH, anchor="w").pack(side=tk.LEFT, padx=(5, 6))
        load_params_btn = ttk.Button(
            files_row,
            text="Import Link Budget Parameters (.json)...",
            command=self.load_parameters_from_file,
        )
        load_params_btn.pack(side=tk.LEFT)
        _add_tooltip(
            load_params_btn,
            "Fills EIRP, G/T, bit rate, roll-off and the other downlink/uplink fields from a saved JSON file, "
            "instead of typing them in one by one. See the README for the expected file format.",
        )
        ttk.Separator(files_row, orient="vertical").pack(side=tk.LEFT, fill=tk.Y, padx=14)
        ttk.Label(files_row, text="Satellite antenna pattern").pack(side=tk.LEFT)
        _info_icon(
            files_row,
            "Satellite antenna gain versus the angle from nadir (boresight), applied at every time "
            "step in both directions. Downlink: EIRP = Tx chain of the Static LB · Downlink tab + "
            "the pattern gain towards the station (or EIRP SAT at the pattern peak when that tab "
            "uses an EIRP value). Uplink: G/T SAT at the pattern peak minus the roll-off. The "
            "ground station antenna tracks the satellite: no pointing loss. The pattern is read from "
            "the mission folder (antenna_pattern.txt, or a .txt/.csv file with 'pattern' in its name); a "
            "mission without one gets an isotropic 0 dBi antenna. Show Antenna Gain plots the pattern in use.",
        ).pack(side=tk.LEFT, padx=(4, 0))
        load_antenna_btn = ttk.Button(
            files_row, text="Load Antenna Pattern...", command=self.load_antenna_pattern_file
        )
        load_antenna_btn.pack(side=tk.LEFT, padx=(12, 6))
        _add_tooltip(
            load_antenna_btn,
            "Load a satellite antenna gain pattern from a .csv/.txt file for this session: two columns, "
            "angle from the antenna boresight (nadir) in degrees and gain in dBi, separated by commas, "
            "semicolons, tabs or spaces. To keep it for a mission, save it as antenna_pattern.txt in the "
            "mission folder.",
        )
        ttk.Button(files_row, text="Show Antenna Gain", command=self.show_antenna_pattern).pack(side=tk.LEFT)
        self.pattern_file_var = tk.StringVar(value="Pattern: built-in example (no file loaded)")
        pattern_note = ttk.Frame(project_frame)
        pattern_note.grid(row=4, column=0, sticky="ew", pady=(4, 0))
        self.pattern_info_label = _form_note(pattern_note, self.pattern_file_var, pady=0)
        # Kept for the code that sets it; the path is shown in the line under the satellite.
        self.param_file_var = tk.StringVar(value="Parameters: none loaded")



        # --- TLE Section ---
        tle_frame = ttk.LabelFrame(main_frame, text="2 · Orbit (TLE)", padding=10)
        tle_frame.pack(fill=tk.X, pady=5)
        owner_row = _form_row(tle_frame, "TLE of")
        self.tle_owner_var = tk.StringVar(value="no TLE")
        self.tle_owner_label = ttk.Label(owner_row, textvariable=self.tle_owner_var, font=bold_font,
                                         foreground=PALETTE["text_muted"])
        self.tle_owner_label.pack(side=tk.LEFT)
        _add_tooltip(self.tle_owner_label, "The satellite these two lines describe: the pass analysis, the Downlink "
                                           "and Uplink tabs use it. For a constellation, change it with Analyse: "
                                           "plane / sat # above.")
        line_row = _form_row(tle_frame, "Line 1", pady=(0, 4))
        self.tle1_entry = ttk.Entry(line_row, width=80)
        self.tle1_entry.pack(side=tk.LEFT, fill=tk.X, expand=True, padx=(0, 5))
        self.tle1_entry.bind("<KeyRelease>", lambda event: self.set_analysis_stale())
        line_row = _form_row(tle_frame, "Line 2")
        self.tle2_entry = ttk.Entry(line_row, width=80)
        self.tle2_entry.pack(side=tk.LEFT, fill=tk.X, expand=True, padx=(0, 5))
        self.tle2_entry.bind("<KeyRelease>", lambda event: self.set_analysis_stale())
        tle_buttons = _form_row(tle_frame, "Source")
        ttk.Button(tle_buttons, text="Load TLE from file", command=self.load_tle_from_file).pack(side=tk.LEFT)
        ttk.Separator(tle_buttons, orient="vertical").pack(side=tk.LEFT, fill=tk.Y, padx=14)
        ttk.Label(tle_buttons, text="NORAD ID").pack(side=tk.LEFT, padx=(0, 4))
        norad_entry = ttk.Entry(tle_buttons, textvariable=self.norad_var, width=8)
        norad_entry.pack(side=tk.LEFT)
        self.tle_download_button = ttk.Button(tle_buttons, text="Download TLE", command=self.download_tle)
        self.tle_download_button.pack(side=tk.LEFT, padx=(6, 0))
        _add_tooltip(
            self.tle_download_button,
            "Download the latest TLE of this NORAD ID (from SatNOGS, or N2YO when SatNOGS does not have it) and save it in the tle.txt of the mission.",
        )
        self.tle_file_var = tk.StringVar(value="TLE: none loaded")
        self.tle_info_label = _form_note(tle_frame, self.tle_file_var, pady=0)

        # --- Ground station and date ---
        obs_frame = ttk.LabelFrame(main_frame, text="3 · Ground Station & Date", padding=10)
        obs_frame.pack(fill=tk.X, pady=5)
        date_row = _form_row(obs_frame, "Date (UTC)")
        self.date_entry = ttk.Entry(date_row, width=15)
        self.date_entry.pack(side=tk.LEFT)
        self.date_entry.insert(0, datetime.now(timezone.utc).strftime("%Y-%m-%d"))
        self.date_entry.bind("<KeyRelease>", lambda event: self.set_analysis_stale())
        ttk.Label(date_row, text="YYYY-MM-DD, the day analysed from 00:00 UTC",
                  foreground=PALETTE["text_muted"]).pack(side=tk.LEFT, padx=(10, 0))

        station_row = _form_row(obs_frame, "Ground station")
        initial_stations = list(calculations.GROUND_STATIONS.keys())
        self.gs_var = tk.StringVar(value=initial_stations[0] if initial_stations else "")
        self.gs_menu = ttk.Combobox(
            station_row, textvariable=self.gs_var, values=initial_stations, state="readonly", width=22
        )
        self.gs_menu.pack(side=tk.LEFT, padx=(0, 14))
        self.gs_menu.bind(
            "<<ComboboxSelected>>", lambda event: (self.set_analysis_stale(), self._update_mask_label())
        )
        load_gs_btn = ttk.Button(
            station_row, text="Load Ground Stations...", command=self.load_ground_stations_from_file
        )
        load_gs_btn.pack(side=tk.LEFT)
        stations_btn = ttk.Button(station_row, text="Edit Stations...", command=self.edit_ground_stations)
        stations_btn.pack(side=tk.LEFT, padx=(6, 0))
        self.gs_file_var = tk.StringVar(value="Ground stations: none loaded")
        _form_note(obs_frame, self.gs_file_var)

        elevation_row = _form_row(obs_frame, "Min elevation [°]")
        self.min_el_entry = ttk.Entry(elevation_row, width=8)
        self.min_el_entry.insert(0, f"{MIN_ELEVATION_DEG:g}")
        self.min_el_entry.pack(side=tk.LEFT, padx=(0, 14))
        self.min_el_entry.bind("<KeyRelease>", lambda event: self.set_analysis_stale())
        _add_tooltip(
            self.min_el_entry,
            "A pass counts as a contact above this elevation and above the station's horizon mask.",
        )
        mask_btn = ttk.Button(elevation_row, text="Horizon Mask", command=self.show_horizon_mask)
        mask_btn.pack(side=tk.LEFT)
        _add_tooltip(stations_btn, "Show and edit the ground station catalogue (ground_stations.csv) as a "
                                   "table: position, antenna diameter, own G/T and Tsys, number of antennas.")
        _add_tooltip(
            mask_btn,
            "Plot the horizon mask of the station: horizon_masks\\<station>.txt next to the program, two "
            "columns, azimuth [deg from North] and minimum elevation [deg]. No contact below it.",
        )
        _add_tooltip(
            load_gs_btn,
            "Load another ground station catalogue (CSV with the header name, latitude_deg, longitude_deg, "
            "altitude_m and the optional columns; the old .txt without header is read too). Replaces the "
            "choices in the Ground Station dropdown above. Edit Stations... edits the catalogue as a table.",
        )

        self.mask_var = tk.StringVar(value="")
        _form_note(obs_frame, self.mask_var)

        ttk.Separator(obs_frame, orient="horizontal").pack(fill=tk.X, padx=5, pady=(2, 8))
        sim_row = _form_row(obs_frame, "Simultaneous", pady=0)
        self.sim_station_var = tk.StringVar(value=SIM_NONE)
        sim_box = ttk.Combobox(
            sim_row, textvariable=self.sim_station_var, state="readonly", width=22,
            postcommand=lambda: sim_box.configure(values=[SIM_NONE] + sorted(calculations.GROUND_STATIONS)),
        )
        sim_box.pack(side=tk.LEFT, padx=(0, 8))
        sim_box.bind("<<ComboboxSelected>>", self._simultaneous_changed)
        ttk.Label(sim_row, text="above").pack(side=tk.LEFT)
        sim_el = _PlaceholderEntry(sim_row, "e.g. 3", width=7)
        sim_el.pack(side=tk.LEFT, padx=4)
        self._sim_el_used = ""

        def _sim_el_changed(_event=None):
            if sim_el.get().strip() != self._sim_el_used:  # not on every focus change
                self._sim_el_used = sim_el.get().strip()
                self._simultaneous_changed()

        sim_el.bind("<Return>", _sim_el_changed)
        sim_el.bind("<FocusOut>", _sim_el_changed, add="+")
        self._sim_el_entry = sim_el
        ttk.Label(sim_row, text="° there").pack(side=tk.LEFT, padx=(0, 12))
        _add_tooltip(sim_el, "Elevation above which the satellite counts as seen by that station, e.g. the "
                             "elevation above which it transmits to it (3°). Empty: the Min Elevation above.")
        self.sim_common_var = tk.BooleanVar(value=False)
        sim_common = ttk.Checkbutton(sim_row, text="Analyse the common minutes only", variable=self.sim_common_var,
                                     command=self._simultaneous_changed)
        sim_common.pack(side=tk.LEFT, padx=(0, 6))
        _add_tooltip(sim_common, "Contacts, plots, tables and link budgets only over the minutes in which the "
                                 "satellite also sees the station chosen (e.g. while it dumps to it).")
        _add_tooltip(sim_box, "Simultaneous with station: a second station, e.g. the one the satellite dumps to. "
                              "The contact table gives the minutes of each contact during which the satellite "
                              "sees both stations.")
        self.sim_visible = None
        self._sim_inputs = None
        self._analysis = None
        self._step_s = link_core.STEP_S

        # --- Pass analysis (shared by the Downlink and Uplink tabs) ---
        passes_frame = ttk.LabelFrame(main_frame, text="4 · Pass Analysis", padding=10)
        passes_frame.pack(fill=tk.X, pady=5)
        passes_row = _form_row(passes_frame, "Analysis", pady=0)
        self.start_refresh_button = ttk.Button(
            passes_row,
            text="Start/Refresh Analysis",
            command=self.run_analysis,
            style="Accent.TButton",
        )
        self.start_refresh_button.pack(side=tk.LEFT)
        _add_tooltip(
            self.start_refresh_button,
            "Re-propagates the orbit for the full day (TLE, date, ground station) and finds all "
            "contact windows. Turns blue whenever those inputs change and a fresh run is needed.",
        )
        ttk.Label(
            passes_row,
            text=(
                "Finds the passes over the ground station on the chosen date, with the downlink and "
                "uplink link budgets along each pass. Select a pass below: the Downlink and Uplink "
                "tabs show its results."
            ),
            foreground=PALETTE["text_muted"],
            wraplength=760,
            justify="left",
        ).pack(side=tk.LEFT, padx=(14, 0))

        # Shown only in contact-analysis mode (no link budget parameters).
        self.contact_mode_var = tk.StringVar(value="")
        mode_label = _form_note(passes_frame, self.contact_mode_var, foreground=PALETTE["warning"], pady=(6, 0))
        mode_row = mode_label.master
        mode_row.pack_forget()
        self.contact_mode_var.trace_add(
            "write", lambda *_a: mode_row.pack(fill=tk.X, pady=(6, 0), after=passes_row)
            if self.contact_mode_var.get() else mode_row.pack_forget())
        # Contact table (left) with the interferer check under it, sky plot (right).
        results = ttk.Frame(passes_frame)
        results.pack(fill=tk.X, padx=5, pady=(12, 0))
        results.grid_columnconfigure(0, weight=1)
        contact_frame = ttk.Frame(results)
        contact_frame.grid(row=0, column=0, sticky="new")
        self.contact_title_var = tk.StringVar(value="Contact Windows (UTC Time)")
        ttk.Label(contact_frame, textvariable=self.contact_title_var, font=bold_font).pack(anchor="w", pady=(0, 4))
        # One row per contact; hover a heading for its meaning.
        self.contact_listbox = _ContactTable(contact_frame, height=8)
        self.contact_listbox.pack(fill=tk.BOTH, expand=True)
        self.contact_listbox.bind("<<ListboxSelect>>", self.on_contact_select)
        self._build_interferer(results)
        self._build_skyplot(results)


        param_container = ttk.Frame(downlink_tab)
        param_container.pack(fill=tk.X, expand=False, padx=5, pady=5)
        param_container.grid_columnconfigure(0, weight=1)
        param_container.grid_columnconfigure(1, weight=1)
        param_container.grid_columnconfigure(2, weight=1)
        param_container.grid_rowconfigure(0, weight=1)
        param_container.grid_rowconfigure(1, weight=1)

        # Satellite Parameters frame
        sat_frame = ttk.LabelFrame(param_container, text="Satellite Parameters", padding=10)
        sat_frame.grid(row=0, column=0, sticky="nsew", padx=(0, 10), pady=5)
        ttk.Label(sat_frame, text="EIRP SAT [dBW]").grid(row=0, column=0, sticky="w", padx=5, pady=2)
        self.eirp_sat_entry = ttk.Entry(sat_frame, width=15)
        self.eirp_sat_entry.grid(row=0, column=1, sticky="ew", padx=5, pady=2)
        ttk.Label(sat_frame, text="Frequency [GHz]").grid(row=1, column=0, sticky="w", padx=5, pady=2)
        self.freq_entry = ttk.Entry(sat_frame, width=15)
        self.freq_entry.grid(row=1, column=1, sticky="ew", padx=5, pady=2)
        ttk.Label(sat_frame, text="C/Io [dBHz]").grid(row=2, column=0, sticky="w", padx=5, pady=2)
        self.CIo_entry = ttk.Entry(sat_frame, width=15)
        self.CIo_entry.grid(row=2, column=1, sticky="ew", padx=5, pady=2)
        _add_tooltip(
            self.CIo_entry,
            "Carrier to interference density ratio C/Io, combined with C/No into C/(No+Io). "
            "Leave empty when there is no interferer: the link budget then uses C/No alone.",
        )
        sat_frame.grid_columnconfigure(1, weight=1)

        # Ground Station Parameters frame
        gs_frame = ttk.LabelFrame(param_container, text="Ground Station Parameters", padding=10)
        gs_frame.grid(row=0, column=1, sticky="nsew", padx=(0, 10), pady=5)
        ttk.Label(gs_frame, text="G/T GS [dB/K]").grid(row=0, column=0, sticky="w", padx=5, pady=2)
        self.gt_gs_entry = ttk.Entry(gs_frame, width=15)
        self.gt_gs_entry.grid(row=0, column=1, sticky="ew", padx=5, pady=2)
        ttk.Label(gs_frame, text="Antenna Diameter GS [m]").grid(row=1, column=0, sticky="w", padx=5, pady=2)
        self.d_gs_entry = ttk.Entry(gs_frame, width=15)
        self.d_gs_entry.grid(row=1, column=1, sticky="ew", padx=5, pady=2)
        for row, (label, attr, tip) in enumerate(
            (
                (
                    "G/T Reference Diameter [m]",
                    "gt_ref_diameter_entry",
                    "Antenna diameter the G/T GS refers to. For a station with another diameter (5th column "
                    "of ground_stations.csv, or Antenna Diameter GS) the G/T is scaled by 20 log10(D/Dref): "
                    "same feed and receiver. Empty: no scaling.",
                ),
                ("G/T Reference Elevation [deg]", "gt_ref_el_entry", "Elevation at which the G/T GS is specified."),
                (
                    "System Noise Temperature [K]",
                    "tsys_ref_entry",
                    "At the G/T reference elevation, clear sky. With it the G/T GS follows the sky noise "
                    "along the pass (lower at low elevation and in rain). Empty: constant G/T GS.",
                ),
                ("Radome Loss [dB]", "radome_loss_entry", "G/T degradation of the radome."),
                (
                    "Solar Flux [sfu]",
                    "solar_flux_entry",
                    "Solar flux density at the downlink frequency (1 sfu = 1e-22 W/m²/Hz), for the Sun noise "
                    "when the Sun is near the antenna beam (Sun outage). Typically 100–250 sfu at L/S band at "
                    "solar maximum. Empty: quiet Sun (about 50 sfu at 1.7 GHz).",
                ),
            ),
            start=2,
        ):
            ttk.Label(gs_frame, text=label).grid(row=row, column=0, sticky="w", padx=5, pady=2)
            entry = ttk.Entry(gs_frame, width=15)
            entry.grid(row=row, column=1, sticky="ew", padx=5, pady=2)
            entry.bind("<KeyRelease>", lambda _e: self.set_analysis_stale())
            _add_tooltip(entry, tip)
            setattr(self, attr, entry)
        gs_frame.grid_columnconfigure(1, weight=1)

        # Atmospheric Attenuations frame
        atm_frame = ttk.LabelFrame(param_container, text="Atmospheric Attenuations", padding=10)
        atm_frame.grid(row=0, column=2, sticky="nsew", pady=5)
        ttk.Label(atm_frame, text="Link Availability [%]").grid(row=0, column=0, sticky="w", padx=5, pady=2)
        self.LA_entry = ttk.Entry(atm_frame, width=15)
        self.LA_entry.grid(row=0, column=1, sticky="ew", padx=5, pady=2)
        ttk.Label(atm_frame, text="Other Attenuations [dB]").grid(row=1, column=0, sticky="w", padx=5, pady=2)
        self.other_att_entry = ttk.Entry(atm_frame, width=15)
        self.other_att_entry.grid(row=1, column=1, sticky="ew", padx=5, pady=2)
        # Off by default, as in the static link budget: the ITU-R P.618 model
        # is given for elevations of at least 5° and about 4-20 GHz.
        self.scint_var = tk.BooleanVar(value=False)
        scint_check = ttk.Checkbutton(
            atm_frame,
            text="Tropospheric scintillation",
            variable=self.scint_var,
            command=self.set_analysis_stale,
        )
        scint_check.grid(row=2, column=0, columnspan=2, sticky="w", padx=5, pady=(8, 0))
        _add_tooltip(
            scint_check,
            "ITU-R P.618 tropospheric scintillation fading, applied to both downlink and uplink. "
            "Off by default: the model is given for elevations of at least 5° and about 4–20 GHz "
            "and matters mainly in Ku/Ka-band; below that (e.g. L/S band at low elevation) it is "
            "an extrapolation. Ionospheric scintillation (the relevant one at L/S band) comes from "
            "the Static LB tabs (S4 index), with the other link losses.",
        )
        self.sun_noise_var = tk.BooleanVar(value=True)
        sun_check = ttk.Checkbutton(
            atm_frame, text="Sun noise (Sun outage)", variable=self.sun_noise_var, command=self.set_analysis_stale
        )
        sun_check.grid(row=3, column=0, columnspan=2, sticky="w", padx=5, pady=(2, 0))
        _add_tooltip(
            sun_check,
            "Noise of the Sun when it is near the ground antenna beam: the antenna temperature rises by "
            "T_sun·Ω_sun·G(θ)/4π (Gaussian main beam of 70 λ/D, ITU-R S.465 side lobes), lowering G/T and "
            "Eb/No. Needs the System Noise Temperature. Sun position from the Astronomical Almanac "
            "low-precision formulae (about 0.01°).",
        )
        self.atm_label_var = tk.StringVar(
            value=f"Atmospheric Att (dB) @ {MIN_ELEVATION_DEG:g}° El: N/A"
        )
        ttk.Label(atm_frame, textvariable=self.atm_label_var).grid(row=4, column=0, columnspan=2, sticky="w", pady=(10, 0), padx=5)
        atm_frame.grid_columnconfigure(1, weight=1)

        # Baseband Parameters frame
        baseband_frame = ttk.LabelFrame(param_container, text="Baseband Parameters", padding=10)
        baseband_frame.grid(row=1, column=0, columnspan=3, sticky="nsew", pady=(0, 5))
        ttk.Label(baseband_frame, text="Coded Bit Rate [Mbps]").grid(row=0, column=0, sticky="w", padx=5, pady=2)
        self.bitrate_entry = ttk.Entry(baseband_frame, width=15)
        self.bitrate_entry.grid(row=0, column=1, sticky="ew", padx=5, pady=2)
        ttk.Label(baseband_frame, text="Roll-off Factor").grid(row=0, column=2, sticky="w", padx=5, pady=2)
        self.rolloff_entry = ttk.Entry(baseband_frame, width=15)
        self.rolloff_entry.grid(row=0, column=3, sticky="ew", padx=5, pady=2)
        ttk.Label(baseband_frame, text="Demodulator Loss [dB]").grid(row=1, column=0, sticky="w", padx=5, pady=2)
        self.demod_loss_entry = ttk.Entry(baseband_frame, width=15)
        self.demod_loss_entry.grid(row=1, column=1, sticky="ew", padx=5, pady=2)
        ttk.Label(baseband_frame, text="Overhead (coded / info)").grid(row=1, column=2, sticky="w", padx=5, pady=2)
        self.overhead_entry = ttk.Entry(baseband_frame, width=15)
        self.overhead_entry.grid(row=1, column=3, sticky="ew", padx=5, pady=2)
        ttk.Label(baseband_frame, text="Spectral Efficiency [b/s/Hz]").grid(row=2, column=0, sticky="w", padx=5, pady=2)
        self.spectral_eff_entry = ttk.Entry(baseband_frame, width=15)
        self.spectral_eff_entry.grid(row=2, column=1, sticky="ew", padx=5, pady=2)
        self.info_bitrate_var = tk.StringVar(value="Info Bit Rate [Mbps]: N/A")
        self.channel_bw_var = tk.StringVar(value="Channel BW [MHz]: N/A")
        ttk.Label(baseband_frame, textvariable=self.info_bitrate_var).grid(row=3, column=0, columnspan=2, sticky="w", pady=(5, 0), padx=5)
        ttk.Label(baseband_frame, textvariable=self.channel_bw_var).grid(row=3, column=2, columnspan=2, sticky="w", padx=5)
        baseband_frame.grid_columnconfigure(1, weight=1)
        baseband_frame.grid_columnconfigure(3, weight=1)
        for entry in (self.bitrate_entry, self.rolloff_entry, self.overhead_entry, self.spectral_eff_entry):
            entry.bind("<KeyRelease>", lambda event, edited=entry: self.on_panel_entry_edited(edited))
        self.update_link_budget_derived()

        self.dl_losses_var = tk.StringVar(value="")
        self.include_static_dl_var = tk.BooleanVar(value=True)
        _static_losses_frame(downlink_tab, "Downlink", self.include_static_dl_var, self.dl_losses_var)

        downlink_btn_frame = ttk.LabelFrame(
            downlink_tab, text="Downlink Actions", padding=10
        )
        downlink_btn_frame.pack(fill=tk.X, pady=(0, 10), padx=5)
        self.recalc_button = ttk.Button(
            downlink_btn_frame,
            text="Calculate DL Link Budget",
            command=self.recalculate_link_budget,
            state="disabled",
        )
        self.recalc_button.pack(side=tk.LEFT, padx=5)
        _add_tooltip(
            self.recalc_button,
            "Re-computes only the downlink link budget (EIRP, G/T, attenuations, bit rate, ...) for "
            "the passes already found in the Orbit & Passes tab, without re-running the orbit "
            "propagation.",
        )

        downlink_results_container = ttk.Frame(downlink_tab)
        downlink_results_container.pack(fill=tk.BOTH, expand=True, padx=5, pady=(0, 5))

        ttk.Button(downlink_btn_frame, text="Export Table CSV", command=self.export_table_csv).pack(
            side=tk.RIGHT, padx=5
        )

        _selected_pass_label(downlink_results_container, interference=True)

        # Fixed height: the plots are often drawn while this tab is hidden
        # (a pass selected in the Orbit & Passes tab), and a canvas sized
        # by its content would collapse there.
        self.plot_frame = ttk.Frame(downlink_results_container, height=400)
        self.plot_frame.pack(fill=tk.X, pady=(0, 5))
        self.plot_frame.pack_propagate(False)

        downlink_results_frame = ttk.LabelFrame(
            downlink_results_container, text="Downlink Results", padding=10
        )
        downlink_results_frame.pack(fill=tk.BOTH, expand=True, pady=(0, 5))
        self.table_frame = ttk.Frame(downlink_results_frame)
        self.table_frame.pack(fill=tk.BOTH, expand=True)

        # Uplink Parameters frame
        uplink_container = ttk.Frame(uplink_tab)
        uplink_container.pack(fill=tk.BOTH, expand=True, padx=5, pady=5)
        uplink_container.grid_columnconfigure(0, weight=1)
        uplink_container.grid_columnconfigure(1, weight=1)
        uplink_container.grid_columnconfigure(2, weight=1)
        uplink_container.grid_rowconfigure(0, weight=1)
        uplink_container.grid_rowconfigure(1, weight=1)

        uplink_gs_frame = ttk.LabelFrame(uplink_container, text="Ground Station Parameters", padding=10)
        uplink_gs_frame.grid(row=0, column=0, sticky="nsew", padx=(0, 10), pady=5)
        ttk.Label(uplink_gs_frame, text="EIRP GS [dBW]").grid(row=0, column=0, sticky="w", padx=5, pady=2)
        self.eirp_gs_entry = ttk.Entry(uplink_gs_frame, width=15)
        self.eirp_gs_entry.grid(row=0, column=1, sticky="ew", padx=5, pady=2)
        ttk.Label(uplink_gs_frame, text="Uplink Frequency [GHz]").grid(row=1, column=0, sticky="w", padx=5, pady=2)
        self.uplink_freq_entry = ttk.Entry(uplink_gs_frame, width=15)
        self.uplink_freq_entry.grid(row=1, column=1, sticky="ew", padx=5, pady=2)
        uplink_gs_frame.grid_columnconfigure(1, weight=1)

        uplink_sat_frame = ttk.LabelFrame(uplink_container, text="Satellite Parameters", padding=10)
        uplink_sat_frame.grid(row=0, column=1, sticky="nsew", padx=(0, 10), pady=5)
        ttk.Label(uplink_sat_frame, text="G/T SAT [dB/K]").grid(row=0, column=0, sticky="w", padx=5, pady=2)
        self.gt_sat_entry = ttk.Entry(uplink_sat_frame, width=15)
        self.gt_sat_entry.grid(row=0, column=1, sticky="ew", padx=5, pady=2)
        ttk.Label(uplink_sat_frame, text="Sat Demod Loss [dB]").grid(row=1, column=0, sticky="w", padx=5, pady=2)
        self.demod_loss_ul_entry = ttk.Entry(uplink_sat_frame, width=15)
        self.demod_loss_ul_entry.grid(row=1, column=1, sticky="ew", padx=5, pady=2)
        uplink_sat_frame.grid_columnconfigure(1, weight=1)

        uplink_atm_frame = ttk.LabelFrame(uplink_container, text="Uplink Attenuations", padding=10)
        uplink_atm_frame.grid(row=0, column=2, sticky="nsew", pady=5)
        ttk.Label(uplink_atm_frame, text="Uplink Other Attenuations [dB]").grid(row=0, column=0, sticky="w", padx=5, pady=2)
        self.other_att_ul_entry = ttk.Entry(uplink_atm_frame, width=15)
        self.other_att_ul_entry.grid(row=0, column=1, sticky="ew", padx=5, pady=2)
        uplink_atm_frame.grid_columnconfigure(1, weight=1)

        uplink_baseband_frame = ttk.LabelFrame(
            uplink_container, text="Uplink Baseband Parameters", padding=10
        )
        uplink_baseband_frame.grid(row=1, column=0, columnspan=3, sticky="nsew", pady=(0, 5))
        ttk.Label(uplink_baseband_frame, text="UL Coded Bit Rate [Mbps]").grid(
            row=0, column=0, sticky="w", padx=5, pady=2
        )
        self.uplink_bitrate_entry = ttk.Entry(uplink_baseband_frame, width=15)
        self.uplink_bitrate_entry.grid(row=0, column=1, sticky="ew", padx=5, pady=2)
        ttk.Label(uplink_baseband_frame, text="UL Roll-off Factor").grid(
            row=0, column=2, sticky="w", padx=5, pady=2
        )
        self.uplink_rolloff_entry = ttk.Entry(uplink_baseband_frame, width=15)
        self.uplink_rolloff_entry.grid(row=0, column=3, sticky="ew", padx=5, pady=2)
        ttk.Label(uplink_baseband_frame, text="UL Overhead (coded / info)").grid(
            row=1, column=0, sticky="w", padx=5, pady=2
        )
        self.uplink_overhead_entry = ttk.Entry(uplink_baseband_frame, width=15)
        self.uplink_overhead_entry.grid(row=1, column=1, sticky="ew", padx=5, pady=2)
        ttk.Label(uplink_baseband_frame, text="UL Spectral Efficiency [b/s/Hz]").grid(
            row=1, column=2, sticky="w", padx=5, pady=2
        )
        self.uplink_spectral_eff_entry = ttk.Entry(uplink_baseband_frame, width=15)
        self.uplink_spectral_eff_entry.grid(row=1, column=3, sticky="ew", padx=5, pady=2)
        self.info_bitrate_ul_var = tk.StringVar(value="UL Info Bit Rate [Mbps]: N/A")
        self.channel_bw_ul_var = tk.StringVar(value="UL Channel BW [MHz]: N/A")
        ttk.Label(uplink_baseband_frame, textvariable=self.info_bitrate_ul_var).grid(
            row=2, column=0, columnspan=2, sticky="w", pady=(5, 0), padx=5
        )
        ttk.Label(uplink_baseband_frame, textvariable=self.channel_bw_ul_var).grid(
            row=2, column=2, columnspan=2, sticky="w", padx=5
        )

        uplink_baseband_frame.grid_columnconfigure(1, weight=1)
        uplink_baseband_frame.grid_columnconfigure(3, weight=1)

        for entry in [
            self.eirp_gs_entry,
            self.uplink_freq_entry,
            self.gt_sat_entry,
            self.demod_loss_ul_entry,
            self.other_att_ul_entry,
        ]:
            entry.bind("<KeyRelease>", lambda event, edited=entry: self.on_panel_entry_edited(edited))

        for entry in [
            self.uplink_bitrate_entry,
            self.uplink_rolloff_entry,
            self.uplink_overhead_entry,
            self.uplink_spectral_eff_entry,
        ]:
            entry.bind("<KeyRelease>", lambda event, edited=entry: self.on_panel_entry_edited(edited))

        self.ul_losses_var = tk.StringVar(value="")
        self.include_static_ul_var = tk.BooleanVar(value=True)
        _static_losses_frame(uplink_tab, "Uplink", self.include_static_ul_var, self.ul_losses_var)

        uplink_actions_frame = ttk.LabelFrame(
            uplink_tab, text="Uplink Actions", padding=10
        )
        uplink_actions_frame.pack(fill=tk.X, pady=10, padx=5)
        self.uplink_recalc_button = ttk.Button(
            uplink_actions_frame,
            text="Calculate UL Link Budget",
            command=self.calculate_ul_link_budget,
        )
        self.uplink_recalc_button.pack(side=tk.LEFT, padx=5)

        _selected_pass_label(uplink_tab, padx=5)

        uplink_results_frame = ttk.LabelFrame(uplink_tab, text="Uplink Results", padding=10)
        uplink_results_frame.pack(fill=tk.BOTH, expand=True, padx=5, pady=(0, 5))
        self.uplink_table_frame = ttk.Frame(uplink_results_frame)
        self.uplink_table_frame.pack(fill=tk.BOTH, expand=True)

        # Static (fixed-elevation) link budgets, after the panels whose
        # fields they share.
        self.static_dl_tab = ttk.Frame(self.main_tabs)
        self.main_tabs.add(self.static_dl_tab, text="Static LB · Downlink")
        self._build_static_downlink_view(self.static_dl_tab)
        self.static_ul_tab = ttk.Frame(self.main_tabs)
        self.main_tabs.add(self.static_ul_tab, text="Static LB · Uplink")
        self._build_static_uplink_view(self.static_ul_tab)
        self.statistics_tab = _scroll_tab("Statistics")
        self._build_statistics_tab(self.statistics_tab)

        # Window icon, also inherited by every popup window.
        icon_path = _asset_path(ICON_FILE)
        if icon_path and sys.platform == "win32":
            try:
                self.root.iconbitmap(default=icon_path)
            except tk.TclError:
                pass
        icon_image = _load_image(ICON_PNG_FILE, master=self.root)
        if icon_image is not None:
            self._icon_image = icon_image
            self.root.iconphoto(True, icon_image)

        self._load_startup_defaults()
        # Show the losses the pass analysis takes from the static tabs, kept
        # up to date whenever a tab is opened.
        self._pass_loss_settings()
        self.main_tabs.bind("<<NotebookTabChanged>>", lambda _e: self._pass_loss_settings(), add="+")
        self.main_tabs.bind("<<NotebookTabChanged>>", lambda _e: self._check_statistics_current(), add="+")


def setup_gui():
    """Initialise and launch the Tkinter graphical interface.

    Kept as a module-level, zero-argument entry point for backward
    compatibility with ``__main__.py`` and ``__init__.py``.
    """
    app = LinkBudgetApp()
    app.run()
    return app


if __name__ == "__main__":
    setup_gui()
