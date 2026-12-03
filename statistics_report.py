"""PDF report of the statistics over several days (contacts, data volume, latency).

Built with ReportLab like the static link budget report, with the same page
header and footer (:func:`static_report.numbered_canvas`).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import List, Optional, Tuple

import static_report
from static_report import _ACCENT, _BORDER, _FAIL, _HEAD_BG, _MUTED, _PASS, _ROW_ALT, _TEXT, _TITLE, _rich


@dataclass
class StatisticsReportContext:
    """Everything the report shows besides the computed result."""

    title: str  # e.g. "EPS-Sterna – Statistics"
    period: str  # e.g. "EPS-Sterna over Svalbard + Punta Arenas, 2026-10-14 to 2026-10-20, min elevation 5°"
    # [(label, value text), ...]: the inputs used.
    settings: List[Tuple[str, str]] = field(default_factory=list)
    # Summary lines as shown in the window.
    summary_lines: List[str] = field(default_factory=list)
    figure_png: Optional[str] = None
    generated_at: Optional[datetime] = None
    logo_path: Optional[str] = None
    project: str = ""
    app_version: str = ""
    # Interference at the interferer's station: a note (what is listed) and the rows of its table.
    interference_note: str = ""
    interference_rows: List[List[str]] = field(default_factory=list)
    # (name, value) of what the Interference table was computed with (interferer, antenna, thresholds, filter).
    interference_constraints: List[Tuple[str, str]] = field(default_factory=list)


INTERFERENCE_HEAD = ["Satellite", "Start (UTC)", "End", "Max El [°]", "Min sep. [°]", "Max degr. [dB]",
                     "Usable w/o [min]", "Usable with [min]", "Lost [min]", "Min margin w/o / with [dB]"]

# What each column means: the legend of the reports and the tooltips of the tables in the window (keyed by
# the headings of the window; the report finds them by heading too, see column_legend).
COLUMN_NOTES = {
    "stations": {
        "Station": "ground station of the network.",
        "Antennas": "antennas of the site (ground_stations.csv); one used unless 'Use backup antennas' is ticked.",
        "Served [min/day]": "minutes per day in which the station's antennas download a satellite.",
        "Volume [MB/day]": "data downloaded through this station per day.",
        "Busy [%]": "share of the antenna time in use.",
        "Contention [min/day]": "minutes per day with more satellites usable at the station than antennas.",
    },
    "satellites": {
        "Satellite": "satellite of the constellation.",
        "Served [min/day]": "minutes per day in which a station downloads this satellite.",
        "Conflicts [min/day]": "minutes per day in which the satellite is usable but every station is busy with others.",
        "Volume [MB/day]": "data downloaded from this satellite per day.",
        "Max On Board [MB]": "highest occupation of its on-board memory.",
        "Latency mean/max [min]": "time from the sensing of the data to their arrival on ground: mean and maximum.",
        "Within Req. [%]": "share of the data on ground within the latency requirement.",
    },
    "days": {
        "Date": "day (UTC).",
        "Contacts": "passes of the day.",
        "Contact [min]": "minutes of contact of the day.",
        "Usable [min]": "minutes with the margin at least the required margin.",
        "Capacity [MB]": "data that the usable minutes can carry (information bit rate × usable time).",
        "Downloaded [MB]": "data actually downloaded (at most the data on board).",
        "Max Gap [min]": "longest time without contact in the day.",
        "On Board [MB]": "data on board at the end of the day.",
    },
    "passes": {
        "Start (UTC)": "start of the contact.",
        "End": "end of the contact.",
        "Stations": "station(s) used during the contact.",
        "Max El [deg]": "highest elevation of the satellite seen from the station.",
        "Contact [min]": "duration of the contact.",
        "Usable [min]": "minutes with the margin at least the required margin.",
        "Capacity [MB]": "data that the usable minutes can carry.",
        "Downloaded [MB]": "data actually downloaded in the contact.",
        "Min Margin [dB]": "lowest margin of the contact: Eb/No minus the required Eb/No.",
    },
    "interference": {
        "Satellite": "satellite of the pass.",
        "Start (UTC)": "start of the pass over the interferer's station (above the minimum elevation).",
        "End": "end of the pass.",
        "Max El [deg]": "highest elevation of the pass.",
        "Min Sep. [deg]": "smallest angle, during the pass, between the antenna axis (tracking the satellite) and the "
                          "direction of the interferer: the angle at which the pattern gives the gain towards it.",
        "Max Degr. [dB]": "largest loss of C/N0 due to the interference, 10 log(1 + I0/N0), at the worst sample "
                          "(usually where the antenna points closest to the interferer).",
        "Usable w/o [min]": "minutes with the margin at least the required margin, without the interferer.",
        "Usable with [min]": "the same minutes with the interferer.",
        "Lost [min]": "usable minutes lost to the interference (without minus with).",
        "Min Margin w/o / with [dB]": "lowest margin of the pass (Eb/No minus the required Eb/No), without and with "
                                      "the interferer; below the required margin the minutes are not usable.",
    },
}
COLUMN_NOTES["passes"]["Volume [MB]"] = COLUMN_NOTES["passes"]["Downloaded [MB]"]


def _heading_key(heading: str) -> str:
    return heading.lower().replace("[deg]", "[°]").strip()


def column_legend(key: str, head) -> list:
    """(heading, meaning) of each column of the ``key`` table that has a note, in the order of ``head``."""
    notes = {_heading_key(h): text for h, text in COLUMN_NOTES.get(key, {}).items()}
    return [(h, notes[_heading_key(h)]) for h in head if _heading_key(h) in notes]


# The parts of the report that can be chosen (key, title), in their order in the report.
SECTIONS = (
    ("summary", "Summary"),
    ("inputs", "Inputs"),
    ("plots", "Plots"),
    ("interference", "Interference"),
    ("stations", "Per Station"),
    ("satellites", "Per Satellite"),
    ("days", "Per Day"),
    ("passes", "Per Pass"),
)
ALL_SECTIONS = frozenset(key for key, _title in SECTIONS)


def report_tables(result, context: "StatisticsReportContext") -> list:
    """The tables of the report, in order: dicts with key, title, note, head, rows, widths (fractions of the
    page width, for the PDF), left_cols (left-aligned columns), legend ((heading, meaning) of the columns) and
    constraints ((name, value) of what the table was computed with; may be empty).
    Shared by the PDF and the HTML reports."""

    tables = []
    if context.interference_note or context.interference_rows:
        tables.append(dict(key="interference", title="Interference", note=context.interference_note,
                           head=INTERFERENCE_HEAD, rows=context.interference_rows,
                           constraints=list(context.interference_constraints),
                           widths=[0.09, 0.19, 0.09, 0.07, 0.07, 0.08, 0.09, 0.09, 0.07, 0.16], left_cols=3))
    if getattr(result, "stations", None):
        tables.append(dict(
            key="stations", title="Per Station", note="",
            head=["Station", "Antennas", "Served [min/day]", "Volume [MB/day]", "Busy [%]", "Contention [min/day]"],
            rows=[[s["station"], str(s.get("antennas", 1)), _num(s["served_min_per_day"]),
                   _num(s["downloaded_mb_per_day"], 0), _num(s["busy_pct"]), _num(s["contention_min_per_day"])]
                  for s in result.stations],
            widths=[0.22, 0.12, 0.17, 0.17, 0.12, 0.2], left_cols=1))
    if getattr(result, "satellites", None):
        tables.append(dict(
            key="satellites", title="Per Satellite", note="",
            head=["Satellite", "Served [min/day]", "Conflicts [min/day]", "Volume [MB/day]", "Max on board [MB]",
                  "Latency mean/max [min]", "Within req. [%]"],
            rows=[[s["satellite"], _num(s["served_min_per_day"]), _num(s["conflict_min_per_day"]),
                   _num(s["downloaded_mb_per_day"], 0), _num(s.get("max_on_board_mb"), 0),
                   f"{_num(s.get('mean_latency_min'))} / {_num(s.get('max_latency_min'))}",
                   _num(s.get("latency_within_pct"))] for s in result.satellites],
            widths=[0.22, 0.12, 0.13, 0.12, 0.13, 0.16, 0.12], left_cols=1))
    tables.append(dict(
        key="days", title="Per Day", note="",
        head=["Date", "Contacts", "Contact [min]", "Usable [min]", "Capacity [MB]", "Downloaded [MB]",
              "Max gap [min]", "On board [MB]"],
        rows=[[str(d.date), str(d.contacts), _num(d.contact_min), _num(d.usable_min), _num(d.capacity_mb, 0),
               _num(d.downloaded_mb, 0), _num(d.max_gap_min), _num(d.on_board_mb, 0)] for d in result.days],
        widths=[0.14, 0.1, 0.12, 0.12, 0.12, 0.14, 0.13, 0.13], left_cols=1))
    tables.append(dict(
        key="passes", title="Per Pass", note="",
        head=["Start (UTC)", "End", "Stations", "Max El [°]", "Contact [min]", "Usable [min]", "Volume [MB]",
              "Min margin [dB]"],
        rows=[[f"{p.start:%Y-%m-%d %H:%M:%S}", f"{p.end:%H:%M:%S}", p.stations, _num(p.max_elevation_deg),
               _num(p.contact_min), _num(p.usable_min), _num(p.downloaded_mb, 1), _num(p.min_margin_db, 2)]
              for p in result.passes],
        widths=[0.17, 0.09, 0.27, 0.08, 0.09, 0.09, 0.11, 0.1], left_cols=3))
    for spec in tables:
        spec["legend"] = column_legend(spec["key"], spec["head"])
        spec.setdefault("constraints", [])
    return tables


def _num(value, digits: int = 1) -> str:
    return "–" if value is None else f"{value:.{digits}f}"


def build_statistics_report_pdf(file_path: str, result, context: StatisticsReportContext,
                                max_pass_rows: int = 400, sections=None) -> None:
    """Write an A4 PDF: verdict, settings, summary, plots and the tables of ``result``; only ``sections``
    (keys of :data:`SECTIONS`; None: all)."""

    from reportlab.lib import colors
    from reportlab.lib.enums import TA_RIGHT
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.lib.units import mm
    from reportlab.platypus import (
        CondPageBreak, Image, KeepTogether, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle,
    )

    sections = ALL_SECTIONS if sections is None else frozenset(sections)
    generated_at = context.generated_at or datetime.now(timezone.utc)
    page_w, _page_h = A4
    margin_x = 18 * mm
    content_w = page_w - 2 * margin_x

    def color(hex_code: str):
        return colors.HexColor(hex_code)

    base = ParagraphStyle("base", fontName="Helvetica", fontSize=9, leading=12, textColor=color(_TEXT))
    styles = {
        "title": ParagraphStyle("title", parent=base, fontName="Helvetica-Bold", fontSize=18, leading=22,
                                textColor=color(_TITLE)),
        "subtitle": ParagraphStyle("subtitle", parent=base, fontSize=10, leading=14, textColor=color(_MUTED)),
        "project": ParagraphStyle("project", parent=base, fontName="Helvetica-Bold", fontSize=9, leading=12,
                                  textColor=color(_ACCENT), spaceAfter=2),
        "h1": ParagraphStyle("h1", parent=base, fontName="Helvetica-Bold", fontSize=12, leading=15,
                             textColor=color(_TITLE), spaceBefore=10, spaceAfter=5),
        "body": base,
        "h2": ParagraphStyle("h2", parent=base, fontName="Helvetica-Bold", fontSize=9, leading=12,
                             textColor=color(_TITLE), spaceBefore=2, spaceAfter=3),
        "small": ParagraphStyle("small", parent=base, fontSize=8, leading=10.5, textColor=color(_MUTED)),
        "legend": ParagraphStyle("legend", parent=base, fontSize=7.5, leading=9.5, textColor=color(_MUTED),
                                 leftIndent=8, firstLineIndent=-8),
        "cell": ParagraphStyle("cell", parent=base, fontSize=8, leading=10),
        "cell_right": ParagraphStyle("cell_right", parent=base, fontSize=8, leading=10, alignment=TA_RIGHT),
        "head": ParagraphStyle("head", parent=base, fontName="Helvetica-Bold", fontSize=8, leading=10),
        "head_right": ParagraphStyle("head_right", parent=base, fontName="Helvetica-Bold", fontSize=8,
                                     leading=10, alignment=TA_RIGHT),
        "verdict": ParagraphStyle("verdict", parent=base, fontName="Helvetica-Bold", fontSize=10, leading=13),
    }

    def heading(text: str) -> list:
        return [CondPageBreak(35 * mm), Paragraph(_rich(text), styles["h1"])]

    def section(text: str, *flowables) -> list:
        """Title and table(s) on one page when they fit; split (column titles repeated) only when longer."""
        return [CondPageBreak(35 * mm), KeepTogether([Paragraph(_rich(text), styles["h1"]), *flowables])]

    def table(head: List[str], rows: List[List[str]], widths: List[float], left_cols: int = 1,
              header: bool = True) -> Table:
        data = [[Paragraph(_rich(h), styles["head"] if k < left_cols else styles["head_right"])
                 for k, h in enumerate(head)]] if header else []
        for row in rows:
            data.append([Paragraph(_rich(v) if header or k else f"<b>{_rich(v)}</b>",
                                   styles["cell"] if k < left_cols else styles["cell_right"])
                         for k, v in enumerate(row)])
        t = Table(data, colWidths=[content_w * w for w in widths], repeatRows=1 if header else 0)
        style = [
            ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
            ("TOPPADDING", (0, 0), (-1, -1), 2.5),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5),
            ("LEFTPADDING", (0, 0), (-1, -1), 4),
            ("RIGHTPADDING", (0, 0), (-1, -1), 4),
            ("LINEBELOW", (0, 0), (-1, -1), 0.4, color(_BORDER)),
            ("BOX", (0, 0), (-1, -1), 0.6, color(_BORDER)),
        ]
        if header:
            style += [("BACKGROUND", (0, 0), (-1, 0), color(_HEAD_BG)),
                      ("LINEBELOW", (0, 0), (-1, 0), 0.8, color(_MUTED))]
        else:  # name/value rows: the names (in bold) on the header colour
            style.append(("BACKGROUND", (0, 0), (0, -1), color(_HEAD_BG)))
        for i in range(2, len(data), 2) if header else ():
            style.append(("BACKGROUND", (0, i), (-1, i), color(_ROW_ALT)))
        t.setStyle(TableStyle(style))
        return t

    summary = result.summary
    story: list = []
    if context.project:
        story.append(Paragraph(f"PROJECT: {_rich(context.project.upper())}", styles["project"]))
    story.append(Paragraph(_rich(context.title), styles["title"]))
    story.append(Paragraph(_rich(context.period), styles["subtitle"]))
    story.append(Spacer(1, 3 * mm))

    # ---- Verdict on the latency requirement --------------------------------
    if "summary" in sections:
        story.append(Paragraph("Summary", styles["h1"]))
        if "latency_requirement_min" in summary:
            ok = summary.get("latency_requirement_met")
            text = (
                f"{summary['latency_within_pct']:.1f} % of the data on ground within "
                f"{summary['latency_requirement_min']:g} min (required: {summary['latency_requirement_pct']:g} %); "
                f"{summary['latency_requirement_pct']:g} % of the data within "
                f"{summary['latency_at_required_pct_min']:.1f} min."
            )
            verdict = (f'<font color="{_PASS}">Latency requirement met:</font> ' if ok
                       else f'<font color="{_FAIL}">Latency requirement not met:</font> ') + _rich(text)
            story.append(Paragraph(verdict, styles["verdict"]))
            story.append(Spacer(1, 2 * mm))
        # The window separates the figures of a line with wide spaces: one item per line here.
        for line in context.summary_lines:
            for item in (part.strip() for part in line.split("    ")):
                if item:
                    story.append(Paragraph("• " + _rich(item), styles["body"]))

    # ---- Settings ----------------------------------------------------------
    if context.settings and "inputs" in sections:
        story += section("Inputs", table(["Input", "Value"], [[k, v] for k, v in context.settings], [0.4, 0.6],
                                         left_cols=2))

    # ---- Plots -------------------------------------------------------------
    if context.figure_png and "plots" in sections:
        from reportlab.lib.utils import ImageReader

        width, height = ImageReader(context.figure_png).getSize()
        story.append(KeepTogether([
            Paragraph("Plots", styles["h1"]),
            Image(context.figure_png, width=content_w, height=content_w * height / width),
        ]))

    # ---- Tables ------------------------------------------------------------
    for spec in report_tables(result, context):
        if spec["key"] not in sections:
            continue
        rows = spec["rows"]
        flowables = []
        note = spec["note"]
        if spec["key"] == "passes" and len(rows) > max_pass_rows:
            note = f"First {max_pass_rows} of {len(rows)} passes; all of them are in the CSV and HTML exports."
            rows = rows[:max_pass_rows]
        if spec["constraints"]:
            flowables += [Paragraph("Constraints", styles["h2"]),
                          table(["", ""], spec["constraints"], [0.18, 0.82], left_cols=2, header=False),
                          Spacer(1, 2.5 * mm)]
        if note:
            flowables += [Paragraph(_rich(note), styles["small"]), Spacer(1, 1.5 * mm)]
        if rows:
            flowables.append(table(spec["head"], rows, spec["widths"], left_cols=spec["left_cols"]))
            if spec["legend"]:
                flowables += [Spacer(1, 1.5 * mm), Paragraph("Legend", styles["h2"])]
                flowables += [Paragraph(f"<b>{_rich(h)}</b>: {_rich(text)}", styles["legend"])
                              for h, text in spec["legend"]]
        story += section(spec["title"], *flowables)

    header_text = "Link Budget Tool  ·  Statistics Report" + (f"  ·  {context.project}" if context.project else "")
    canvas_class = static_report.numbered_canvas(
        header_text, "Statistics", generated_at.strftime("%Y-%m-%d %H:%M UTC"), context.app_version,
        static_report._load_logo(context.logo_path), margin_x,
    )
    doc = SimpleDocTemplate(
        file_path, pagesize=A4, leftMargin=margin_x, rightMargin=margin_x, topMargin=18 * mm,
        bottomMargin=18 * mm, title=f"{context.project} – {context.title}" if context.project else context.title,
        author="Exostaff", creator=f"Link Budget Tool {context.app_version}".strip(), subject="Statistics",
    )
    doc.build(story, canvasmaker=canvas_class)
