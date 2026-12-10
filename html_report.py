"""HTML report of the statistics: one self-contained file (no external files or scripts).

The same sections as the PDF report (:mod:`statistics_report`), plus a 3D view of each pass of the
Interference table: a click on "3D" opens the pass around the station, the antenna beam following the
satellite, the interferer and the gain of the ground antenna towards it (a canvas drawn by a small script
in the page; drag to turn the view, the slider moves along the pass).
"""
from __future__ import annotations

import base64
import html
import json
from datetime import datetime, timezone
from typing import Optional

from statistics_report import ALL_SECTIONS, SECTIONS, StatisticsReportContext, report_tables

_STYLE = """
body { font-family: "Segoe UI", Helvetica, Arial, sans-serif; color: #1f2933; margin: 0; background: #f4f5f7; }
header { background: #1f2a37; color: #fff; padding: 14px 28px; }
header .sub { color: #aab4c0; font-size: 13px; }
main { max-width: 1180px; margin: 0 auto; padding: 18px 28px 40px; }
h1 { font-size: 24px; margin: 6px 0 2px; color: #12355b; }
h2 { font-size: 17px; color: #12355b; margin: 26px 0 8px; }
.period { color: #5f6b7a; font-size: 13px; }
.project { color: #0b6bcb; font-weight: bold; font-size: 12px; letter-spacing: .04em; }
.note { color: #5f6b7a; font-size: 12px; margin: 0 0 6px; }
ul.summary { margin: 4px 0; padding-left: 20px; font-size: 14px; }
table { border-collapse: collapse; width: 100%; background: #fff; font-size: 12.5px; }
th { background: #e8edf3; text-align: right; padding: 5px 7px; border-bottom: 1.5px solid #8a96a3;
     position: sticky; top: 0; }
td { text-align: right; padding: 4px 7px; border-bottom: 1px solid #e3e7ec; white-space: nowrap; }
th.l, td.l { text-align: left; }
tr:nth-child(even) td { background: #f8fafc; }
a.btn3d { display: inline-block; background: #0b6bcb; color: #fff; font-weight: bold; font-size: 11.5px;
          padding: 2px 9px 2px 8px; border-radius: 11px; text-decoration: none; cursor: pointer;
          box-shadow: 0 1px 2px rgba(0,0,0,.2); }
a.btn3d:hover { background: #084f96; }
a.btn3d:focus-visible { outline: 2px solid #f0a020; outline-offset: 1px; }
tr.has3d { cursor: pointer; }
tr.has3d:hover td { background: #e8f1fb !important; }
h3 { font-size: 13px; color: #12355b; margin: 12px 0 5px; }
table.kv { width: auto; min-width: 60%; margin-bottom: 14px; }
table.kv th { position: static; border-bottom: 1px solid #e3e7ec; white-space: nowrap; }
table.kv td { white-space: normal; }
dl.legend { font-size: 12px; color: #4a5562; margin: 0; display: grid;
            grid-template-columns: max-content 1fr; gap: 2px 12px; }
dl.legend dt { font-weight: bold; color: #1f2933; }
dl.legend dd { margin: 0; }
th[title] { cursor: help; }
.scroll { max-height: 560px; overflow: auto; border: 1px solid #d5dbe2; }
img.plot { width: 100%; background: #fff; border: 1px solid #d5dbe2; }
footer { color: #8a96a3; font-size: 11px; text-align: center; margin-top: 30px; }
#viewer { display: none; position: fixed; inset: 0; background: rgba(20, 28, 38, .55); z-index: 10; overflow: auto; }
#viewer .box { background: #fff; margin: 2vh auto; width: min(1120px, 96vw); border-radius: 6px; box-sizing: border-box;
               padding: 12px 16px 16px; box-shadow: 0 8px 30px rgba(0,0,0,.35); }
#viewer .top { display: flex; justify-content: space-between; align-items: baseline; }
#viewer .title { font-weight: bold; color: #12355b; }
#viewer button { border: 1px solid #c4ccd6; background: #f4f5f7; border-radius: 4px; padding: 3px 10px;
                 cursor: pointer; }
#v-info { font-size: 13px; margin: 6px 0; min-height: 36px; }
#v-info.hit { color: #a2142f; }
.panes { display: flex; gap: 12px; align-items: flex-start; flex-wrap: wrap; }
.panes canvas { background: #fff; height: auto; max-width: 100%; }
#v-sky { flex: 3 1 360px; width: 0; }
#v-gain { flex: 2 1 280px; width: 0; }
#viewer .tools { white-space: nowrap; margin-left: 10px; }
#viewer .tools button { margin-left: 6px; }
#v-sky { cursor: grab; border: 1px solid #e3e7ec; }
#v-gain { border: 1px solid #e3e7ec; }
#v-slider { width: 100%; margin-top: 8px; }
.hint { color: #8a96a3; font-size: 11px; }
"""

_SCRIPT = r"""
const PASSES = __PASSES__, CURVES = __CURVES__;
let cur = null, yaw = -0.6, pitch = 0.42, drag = null;
const RED = "#a2142f", BLUE = "#0072bd", ORANGE = "#d95319";

function enu(az, el) {
  const a = az * Math.PI / 180, e = el * Math.PI / 180;
  return [Math.cos(e) * Math.sin(a), Math.cos(e) * Math.cos(a), Math.sin(e)];
}
function proj(p, w, h) {
  const c = Math.cos(yaw), s = Math.sin(yaw);
  const x = p[0] * c - p[1] * s, y = p[0] * s + p[1] * c;
  const z2 = y * Math.sin(pitch) + p[2] * Math.cos(pitch);
  // The dome spans z2 from -sin(pitch) to 1: keep it in the middle of the canvas at any tilt.
  const sp = Math.sin(pitch), r = Math.min(w * 0.40, h * 0.80 / (1 + sp));
  return [w / 2 + r * x, h / 2 - r * (z2 - (1 - sp) / 2)];
}
function line(ctx, pts, w, h, color, width, dash) {
  ctx.beginPath(); ctx.strokeStyle = color; ctx.lineWidth = width || 1; ctx.setLineDash(dash || []);
  pts.forEach((p, i) => { const q = proj(p, w, h); i ? ctx.lineTo(q[0], q[1]) : ctx.moveTo(q[0], q[1]); });
  ctx.stroke(); ctx.setLineDash([]);
}
function drawSky() {
  const cv = document.getElementById("v-sky"), ctx = cv.getContext("2d"), w = cv.width, h = cv.height;
  const p = PASSES[cur], k = +document.getElementById("v-slider").value;
  ctx.clearRect(0, 0, w, h);
  for (let az = 0; az < 360; az += 30) {
    const pts = []; for (let el = 0; el <= 90; el += 5) pts.push(enu(az, el));
    line(ctx, pts, w, h, "#d3d9e0", 0.7);
  }
  for (const el of [0, 30, 60]) {
    const pts = []; for (let az = 0; az <= 360; az += 5) pts.push(enu(az, el));
    line(ctx, pts, w, h, el ? "#d3d9e0" : "#7f8b97", el ? 0.7 : 1.4);
  }
  ctx.font = "bold 13px sans-serif"; ctx.fillStyle = "#222"; ctx.textAlign = "center";
  for (const [t, az] of [["N", 0], ["E", 90], ["S", 180], ["W", 270]]) {
    const q = proj(enu(az, 0).map(v => v * 1.12), w, h); ctx.fillText(t, q[0], q[1] + 4);
  }
  line(ctx, p.az.map((a, i) => enu(a, p.el[i])), w, h, BLUE, 2.2);
  let where = p.interferer;
  if (p.iaz) {  // a moving (LEO) interferer: its path while above the horizon, and where it is now
    const pts = []; p.iaz.forEach((a, i) => { if (p.iel[i] > 0) pts.push(enu(a, p.iel[i])); });
    if (pts.length > 1) line(ctx, pts, w, h, RED, 1, [2, 3]);
    where = p.iel[k] > 0 ? {az: p.iaz[k].toFixed(1), el: p.iel[k].toFixed(1)} : null;
  }
  if (where) {
    const ip = enu(+where.az, +where.el);
    line(ctx, [[0, 0, 0], ip], w, h, RED, 1.2, [5, 4]);
    const q = proj(ip, w, h);
    ctx.strokeStyle = RED; ctx.lineWidth = 3;
    ctx.beginPath(); ctx.moveTo(q[0] - 6, q[1] - 6); ctx.lineTo(q[0] + 6, q[1] + 6);
    ctx.moveTo(q[0] + 6, q[1] - 6); ctx.lineTo(q[0] - 6, q[1] + 6); ctx.stroke();
    ctx.fillStyle = RED; ctx.font = "11px sans-serif";
    ctx.fillText(`Interferer Az ${where.az}°, El ${where.el}°`, q[0], q[1] - 12);
  }
  const s = enu(p.az[k], p.el[k]), hit = p.sep && p.sep[k] !== null && p.sep[k] <= p.half_width;
  line(ctx, [[0, 0, 0.06], s], w, h, hit ? "rgba(162,20,47,.55)" : "rgba(217,83,25,.55)", 9);
  const o = proj([0, 0, 0], w, h), d = proj([0, 0, 0.06], w, h), q = proj(s, w, h);
  ctx.strokeStyle = "#4d4d4d"; ctx.lineWidth = 4; ctx.beginPath(); ctx.moveTo(o[0], o[1]); ctx.lineTo(d[0], d[1]);
  ctx.stroke();
  const dx = q[0] - d[0], dy = q[1] - d[1], n = Math.hypot(dx, dy) || 1;
  ctx.strokeStyle = "#6b737c"; ctx.lineWidth = 3; ctx.beginPath();
  ctx.moveTo(d[0] - 11 * dy / n, d[1] + 11 * dx / n); ctx.quadraticCurveTo(d[0] - 7 * dx / n, d[1] - 7 * dy / n,
    d[0] + 11 * dy / n, d[1] - 11 * dx / n); ctx.stroke();
  ctx.fillStyle = BLUE; ctx.beginPath(); ctx.arc(q[0], q[1], 6, 0, 2 * Math.PI); ctx.fill();
  ctx.fillStyle = "#222"; ctx.font = "12px sans-serif"; ctx.fillText(p.station, o[0], o[1] + 22);
}
function xg(phi, x0, x1) {  // linear to 10°, then logarithmic to 180°
  const split = x0 + 0.45 * (x1 - x0);
  return phi <= 10 ? x0 + (split - x0) * phi / 10
                   : split + (x1 - split) * Math.log(phi / 10) / Math.log(18);
}
function drawGain() {
  const cv = document.getElementById("v-gain"), ctx = cv.getContext("2d"), w = cv.width, h = cv.height;
  const p = PASSES[cur], k = +document.getElementById("v-slider").value;
  ctx.clearRect(0, 0, w, h);
  const x0 = 46, x1 = w - 12, y0 = h - 34, y1 = 34, gmin = -15, gmax = Math.ceil(p.peak / 5) * 5 + 3;
  const yg = g => y0 - (y0 - y1) * (g - gmin) / (gmax - gmin);
  ctx.fillStyle = "rgba(217,83,25,.12)"; ctx.fillRect(x0, y1, xg(p.main_edge, x0, x1) - x0, y0 - y1);
  ctx.strokeStyle = "#e3e7ec"; ctx.fillStyle = "#555"; ctx.font = "11px sans-serif"; ctx.textAlign = "center";
  for (const a of [0, 2, 5, 10, 20, 48, 180]) {
    const x = xg(a, x0, x1); ctx.beginPath(); ctx.moveTo(x, y0); ctx.lineTo(x, y1); ctx.stroke();
    ctx.fillText(a, x, y0 + 14);
  }
  ctx.textAlign = "right";
  for (let g = -10; g <= gmax; g += 10) {
    const y = yg(g); ctx.beginPath(); ctx.moveTo(x0, y); ctx.lineTo(x1, y); ctx.stroke(); ctx.fillText(g, x0 - 5, y + 4);
  }
  ctx.textAlign = "center"; ctx.fillText("Angle from the beam axis φ [°]", (x0 + x1) / 2, h - 4);
  ctx.save(); ctx.translate(12, (y0 + y1) / 2); ctx.rotate(-Math.PI / 2); ctx.fillText("G [dBi]", 0, 0); ctx.restore();
  ctx.font = "bold 12px sans-serif"; ctx.fillStyle = "#222";
  ctx.fillText(`Ground antenna gain (${p.model}), Gmax ${p.peak.toFixed(1)} dBi`, (x0 + x1) / 2, 18);
  ctx.beginPath(); ctx.strokeStyle = "#222"; ctx.lineWidth = 1.6;
  const curve = CURVES[p.curve];
  curve.angles.forEach((a, i) => { const x = xg(a, x0, x1), y = yg(curve.gains[i]);
                                     i ? ctx.lineTo(x, y) : ctx.moveTo(x, y); });
  ctx.stroke();
  if (p.sep && p.sep[k] !== null) {
    const x = xg(p.sep[k], x0, x1), y = yg(p.gain[k]);
    ctx.strokeStyle = RED; ctx.setLineDash([4, 3]); ctx.beginPath(); ctx.moveTo(x, y0); ctx.lineTo(x, y1); ctx.stroke();
    ctx.setLineDash([]); ctx.fillStyle = RED; ctx.beginPath(); ctx.arc(x, y, 6, 0, 2 * Math.PI); ctx.fill();
    ctx.font = "bold 12px sans-serif"; ctx.textAlign = x > (x0 + x1) / 2 ? "right" : "left";
    ctx.fillText(`${p.gain[k].toFixed(1)} dBi at ${p.sep[k].toFixed(1)}°`, x + (x > (x0 + x1) / 2 ? -8 : 8), y - 10);
  }
}
function update() {
  const p = PASSES[cur], k = +document.getElementById("v-slider").value;
  const info = document.getElementById("v-info");
  let text = `${p.times[k]} UTC · beam Az ${p.az[k].toFixed(1)}°, El ${p.el[k].toFixed(1)}°`;
  if (p.sep && p.sep[k] === null) {
    text += " · the LEO interferer is below the horizon";
  } else if (p.sep) {
    text += ` · ${p.sep[k].toFixed(1)}° from the interferer<br>Ground antenna gain towards it: ` +
            `${p.gain[k].toFixed(1)} dBi (${(p.gain[k] - p.peak).toFixed(1)} dB from the peak)`;
  }
  info.innerHTML = text; info.className = p.sep && p.sep[k] !== null && p.sep[k] <= p.half_width ? "hit" : "";
  drawSky(); drawGain();
}
function show3d(i) {
  cur = i; const p = PASSES[i], s = document.getElementById("v-slider");
  document.getElementById("v-title").textContent = p.label;
  s.max = p.az.length - 1;
  const seps = p.sep ? p.sep.filter(v => v !== null) : [];
  s.value = seps.length ? p.sep.indexOf(Math.min(...seps)) : 0;  // the closest approach
  const viewer = document.getElementById("viewer");
  viewer.style.display = "block"; viewer.scrollTop = 0; update();
}
function resetView() { yaw = -0.6; pitch = 0.42; drawSky(); }
function close3d() { document.getElementById("viewer").style.display = "none"; }
document.addEventListener("DOMContentLoaded", () => {
  const sky = document.getElementById("v-sky");
  if (!sky) return;
  sky.addEventListener("mousedown", e => { drag = [e.clientX, e.clientY, yaw, pitch]; });
  window.addEventListener("mouseup", () => { drag = null; });
  window.addEventListener("mousemove", e => {
    if (!drag) return;
    yaw = drag[2] + (e.clientX - drag[0]) * 0.01;
    pitch = Math.max(0, Math.min(1.5, drag[3] + (e.clientY - drag[1]) * 0.01));
    drawSky();
  });
  document.getElementById("v-slider").addEventListener("input", update);
  const viewer = document.getElementById("viewer");
  let downOnBackdrop = false;
  viewer.addEventListener("mousedown", e => { downOnBackdrop = e.target === viewer; });
  viewer.addEventListener("click", e => { if (e.target === viewer && downOnBackdrop && !drag) close3d(); });
  sky.addEventListener("dblclick", resetView);
  document.addEventListener("keydown", e => { if (e.key === "Escape") close3d(); });
});
"""

_VIEWER = """
<div id="viewer"><div class="box">
  <div class="top"><span class="title" id="v-title"></span><span class="tools"><button onclick="resetView()">Reset view</button><button onclick="close3d()">Close ✕</button></span></div>
  <div id="v-info"></div>
  <div class="panes"><canvas id="v-sky" width="660" height="470"></canvas>
  <canvas id="v-gain" width="420" height="330"></canvas></div>
  <input type="range" id="v-slider" min="0" max="1" value="0">
  <div class="hint">Drag the 3D view to turn it (double-click or Reset view to centre it again); the slider moves along the pass (it opens at the closest approach
  to the interferer). Esc closes.</div>
</div></div>
"""


def _e(text) -> str:
    return html.escape(str(text))


def build_statistics_report_html(file_path: str, result, context: StatisticsReportContext, sections=None,
                                 passes3d: Optional[list] = None) -> None:
    """Write the statistics as one HTML file; only ``sections`` (keys of statistics_report.SECTIONS; None: all).

    ``passes3d``: one dict per row of ``context.interference_rows`` (same order), for its 3D view: label, station,
    times (text), az, el, sep and gain (per sample; null while a LEO interferer is below the horizon), interferer
    {az, el} (fixed) or iaz, iel (a LEO one, per sample), half_width, main_edge, peak, model and
    curve {angles, gains}; None for a row without one.
    """
    sections = ALL_SECTIONS if sections is None else frozenset(sections)
    generated_at = context.generated_at or datetime.now(timezone.utc)
    titles = dict(SECTIONS)
    parts = [f"<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><title>{_e(context.title)}</title>",
             f"<style>{_STYLE}</style>"]
    views = [p for p in (passes3d or []) if p]
    if views and "interference" in sections:
        curves = []  # the antenna pattern once, not for each pass
        data = []
        for view in views:
            if view["curve"] not in curves:
                curves.append(view["curve"])
            data.append({**view, "curve": curves.index(view["curve"])})
        parts.append("<script>" + _SCRIPT.replace("__PASSES__", json.dumps(data))
                     .replace("__CURVES__", json.dumps(curves)) + "</script>")
    parts.append("</head><body><header><b>Link Budget Tool · Statistics Report</b>"
                 + (f" · {_e(context.project)}" if context.project else "")
                 + f"<div class='sub'>Generated {generated_at:%Y-%m-%d %H:%M UTC}"
                 + (f" · Link Budget Tool {_e(context.app_version)}" if context.app_version else "")
                 + "</div></header><main>")
    if context.project:
        parts.append(f"<div class='project'>PROJECT: {_e(context.project.upper())}</div>")
    parts.append(f"<h1>{_e(context.title)}</h1><div class='period'>{_e(context.period)}</div>")
    if "summary" in sections and context.summary_lines:
        items = [item.strip() for line in context.summary_lines for item in line.split("    ") if item.strip()]
        parts.append("<h2>Summary</h2><ul class='summary'>" + "".join(f"<li>{_e(i)}</li>" for i in items) + "</ul>")
    if "inputs" in sections and context.settings:
        parts.append("<h2>Inputs</h2><table><tr><th class='l'>Input</th><th class='l'>Value</th></tr>"
                     + "".join(f"<tr><td class='l'>{_e(k)}</td><td class='l'>{_e(v)}</td></tr>"
                               for k, v in context.settings) + "</table>")
    if "plots" in sections and context.figure_png:
        with open(context.figure_png, "rb") as f:
            data = base64.b64encode(f.read()).decode("ascii")
        parts.append(f"<h2>{titles['plots']}</h2><img class='plot' alt='plots' src='data:image/png;base64,{data}'>")
    index = {id(p): k for k, p in enumerate(views)}
    for spec in report_tables(result, context):
        if spec["key"] not in sections:
            continue
        links = spec["key"] == "interference" and views
        parts.append(f"<h2>{_e(spec['title'])}</h2>")
        if spec.get("constraints"):
            parts.append("<h3>Constraints</h3><table class='kv'>" + "".join(
                f"<tr><th class='l'>{_e(k)}</th><td class='l'>{_e(v)}</td></tr>" for k, v in spec["constraints"])
                + "</table>")
        if spec["note"]:
            parts.append(f"<p class='note'>{_e(spec['note'])}</p>")
        if not spec["rows"]:
            continue
        left = spec["left_cols"]
        meaning = dict(spec.get("legend") or [])
        head = "".join(f"<th class='{'l' if k < left else ''}'"
                       + (f" title='{_e(h)}: {_e(meaning[h])}'" if h in meaning else "") + f">{_e(h)}</th>"
                       for k, h in enumerate(spec["head"]))
        body = []
        for r, row in enumerate(spec["rows"]):
            cells = "".join(f"<td class='{'l' if k < left else ''}'>{_e(v)}</td>" for k, v in enumerate(row))
            if links:
                view = passes3d[r] if r < len(passes3d) else None
                cells = (f"<td class='l'><a class='btn3d' href='#' role='button' title='Open this pass in 3D' "
                         f"onclick='event.stopPropagation(); show3d({index[id(view)]}); return false;'>&#9654; 3D</a></td>" if view
                         else "<td></td>") + cells
                if view:  # the whole row opens it too
                    body.append(f"<tr class='has3d' title='Click to open this pass in 3D' "
                                f"onclick='show3d({index[id(view)]})'>{cells}</tr>")
                    continue
            body.append(f"<tr>{cells}</tr>")
        head = ("<th class='l' title='Open the pass in 3D'>View</th>" if links else "") + head
        wrap = len(spec["rows"]) > 25
        parts.append(("<div class='scroll'>" if wrap else "") + f"<table><thead><tr>{head}</tr></thead><tbody>"
                     + "".join(body) + "</tbody></table>" + ("</div>" if wrap else ""))
        legend = list(spec.get("legend") or [])
        if links:
            legend.insert(0, ("View (▶ 3D)", "a click on it, or anywhere on the row, opens the pass in 3D around the station, with the gain of the ground antenna "
                                    "towards the interferer along the pass."))
        if legend:
            parts.append("<h3>Legend</h3><dl class='legend'>" + "".join(f"<dt>{_e(h)}</dt><dd>{_e(text)}</dd>"
                                                         for h, text in legend) + "</dl>")
    parts.append("<footer>Exostaff · Link Budget Tool</footer></main>")
    if views and "interference" in sections:
        parts.append(_VIEWER)
    parts.append("</body></html>")
    with open(file_path, "w", encoding="utf-8") as f:
        f.write("\n".join(parts))


# ---- Static (fixed-elevation) link budget -------------------------------------------------------------------

_STATIC_STYLE = """
.pass { color: #2e7d32; font-weight: bold; }
.fail { color: #d64545; font-weight: bold; }
.verdict { font-weight: bold; font-size: 14px; margin: 4px 0 8px; }
tr.group td { background: #e3f0fa !important; font-weight: bold; color: #12355b; }
tr.emph td { font-weight: bold; }
table.inputs td.v { font-weight: bold; }
ul.method li { margin-bottom: 4px; font-size: 13px; }
p.body { font-size: 13px; }
"""


def _table(head, rows, left: int = 1, classes=None) -> str:
    """An HTML table: ``head`` (None: no header row), rows of cell texts (already escaped HTML)."""
    out = ["<table>"]
    if head:
        out.append("<thead><tr>" + "".join(f"<th class='{'l' if k < left else ''}'>{h}</th>"
                                           for k, h in enumerate(head)) + "</tr></thead>")
    out.append("<tbody>")
    for i, row in enumerate(rows):
        cls = (classes or {}).get(i, "")
        out.append(f"<tr class='{cls}'>" + "".join(f"<td class='{'l' if k < left else ''}'>{c}</td>"
                                                   for k, c in enumerate(row)) + "</tr>")
    out.append("</tbody></table>")
    return "".join(out)


def _badge(status) -> str:
    return {"pass": "<span class='pass'>PASS</span>", "fail": "<span class='fail'>FAIL</span>"}.get(status, "–")


def build_static_report_html(file_path: str, budget: dict, extra_info: dict, context) -> None:
    """Write the fixed-elevation link budget report (the content of the static PDF) as one HTML file."""
    import static_report as sr

    generated_at = context.generated_at or datetime.now(timezone.utc)
    rain_p = sr.rain_percentage(context.link_availability_pct)
    rain_head = f"Rain Faded (p = {rain_p:g}%)"
    parts = [f"<!DOCTYPE html><html lang='en'><head><meta charset='utf-8'><title>{_e(context.title)}</title>",
             f"<style>{_STYLE}{_STATIC_STYLE}</style></head><body>",
             "<header><b>Link Budget Tool · Static Link Budget Report</b>"
             + (f" · {_e(context.project)}" if context.project else "")
             + f"<div class='sub'>{_e(context.direction)} · Generated {generated_at:%Y-%m-%d %H:%M UTC}"
             + (f" · Link Budget Tool {_e(context.app_version)}" if context.app_version else "")
             + "</div></header><main>"]
    if context.project:
        parts.append(f"<div class='project'>PROJECT: {_e(context.project.upper())}</div>")
    subtitle = f"{context.direction} · {context.station} · elevation {context.elevation_deg:g}°"
    if "frequency_mhz" in budget:
        subtitle = (f"{context.direction} · {context.station} · {budget['frequency_mhz']:.1f} MHz · "
                    f"elevation {context.elevation_deg:g}°")
    if "slant_range_km" in budget:
        subtitle += f" · slant range {budget['slant_range_km']:.1f} km"
    parts.append(f"<h1>{_e(context.title)}</h1><div class='period'>{_e(subtitle)}</div>")

    # Constraints
    parts.append("<h2>Constraints</h2><table class='kv'>" + "".join(
        f"<tr><th class='l'>{_e(k)}</th><td class='l'>{_e(v)}</td></tr>"
        for k, v in sr.constraint_rows(budget, extra_info, context)) + "</table>")

    # Summary
    checks = sr.summary_checks(budget, extra_info)
    overall, verdict_text = sr.summary_verdict(checks)
    if overall == "fail":
        verdict = "<span class='fail'>Requirement not met:</span> " + _e(verdict_text.split(": ", 1)[-1])
    elif overall == "pass":
        verdict = "<span class='pass'>All checked requirements are met</span> in both conditions."
    else:
        verdict = _e(verdict_text)
    parts.append(f"<h2>Summary</h2><div class='verdict'>{verdict}</div>")
    if checks:
        parts.append(_table(["Key result", "Clear Sky", _e(rain_head), "Requirement", "Status"],
                            [[f"<b>{_e(c.label)}</b>", sr._fmt(c.clear), sr._fmt(c.rain), _e(c.requirement),
                              _badge(c.status)] for c in checks]))
    for note in sr.analysis_notes(extra_info, budget):
        parts.append(f"<p class='note'><span class='fail'>Note:</span> {_e(note)}</p>")

    # Inputs and derived parameters
    groups = [(title, items) for title, items in context.input_groups if items]
    entered = {label for _t, items in groups for label, _v in items}
    info = [(label, value) for label, value in sr.info_rows(budget, extra_info)
            if label not in entered and label != "Weather Availability [%]"]
    if info:
        groups.append(("Derived Parameters", info))
    if groups:
        rows, classes = [], {}
        for title, items in groups:
            classes[len(rows)] = "group"
            rows.append([_e(title), "", "", ""])
            for k in range(0, len(items), 2):
                pair = list(items[k:k + 2]) + [("", "")] * (2 - len(items[k:k + 2]))
                rows.append([_e(pair[0][0]), f"<b>{_e(pair[0][1])}</b>", _e(pair[1][0]), f"<b>{_e(pair[1][1])}</b>"])
        parts.append("<h2>Input and Derived Parameters</h2>" + _table(None, rows, left=4, classes=classes))

    # Link budget
    rows, classes, group = [], {}, None
    for row in sr.link_budget_rows(budget, extra_info.get("required_margin_db")):
        if row.group != group:
            group = row.group
            classes[len(rows)] = "group"
            rows.append([_e(group), "", ""])
        cells = [_e(row.label)]
        for value in (row.clear, row.rain):
            status = row.status(value)
            cells.append(sr._fmt(value) + (f" {_badge(status)}" if status else ""))
        if row.emphasis:
            classes[len(rows)] = "emph"
        rows.append(cells)
    parts.append("<h2>Link Budget</h2>" + _table(["Parameter", "Clear Sky", _e(rain_head)], rows, classes=classes))

    # PFD
    pfd = sr.pfd_rows(budget, extra_info) if sr.pfd_applicable(extra_info) else []
    if pfd:
        parts.append(f"<h2>Power Flux Density (regulatory check)</h2><p class='body'>{_e(sr.PFD_EXPLANATION)}</p>")
        parts.append(_table(["Parameter", "Value", "Status"],
                            [[_e(r.label), sr._fmt(r.value, r.digits), _badge(r.status())] for r in pfd]))
        for note in sr.pfd_notes(budget, extra_info):
            parts.append(f"<p class='note fail'>{_e(note)}</p>")

    # Tolerances
    tol = sr.tolerance_rows(budget, "rain_faded")
    if tol:
        parts.append(f"<h2>Link Budget with Tolerances (Rain Faded, p = {rain_p:g}%)</h2>"
                     f"<p class='body'>{_e(sr.TOLERANCE_TABLE_EXPLANATION)}</p>")
        parts.append(_table(
            ["Parameter", "Nominal", "Favourable", "Adverse", "Mean", "Variance [dB²]", "PDF"],
            [[_e(r.label)] + [f"{v:.2f}" for v in (r.nominal, r.favourable, r.adverse, r.mean)]
             + [f"{r.variance:.3f}", _e(r.distribution)] for r in tol],
            classes={i: "emph" for i, r in enumerate(tol) if r.emphasis}))

    # Legend and method
    legend = sr.legend_rows(rain_p, bool(tol), bool(pfd))
    parts.append("<h2>Legend</h2><dl class='legend'>"
                 + "".join(f"<dt>{_e(t)}</dt><dd>{_e(text)}</dd>" for t, text in legend) + "</dl>")
    parts.append("<h2>Method and Assumptions</h2><ul class='method'>"
                 + "".join(f"<li>{_e(item)}</li>" for item in sr.method_items(budget)) + "</ul>")
    parts.append("<footer>Exostaff · Link Budget Tool</footer></main></body></html>")
    with open(file_path, "w", encoding="utf-8") as f:
        f.write("\n".join(parts))
