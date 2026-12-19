"""Run outputs: CSV, JSON, BED and a self-contained HTML report."""
from __future__ import annotations

import csv
import html
import json
from pathlib import Path

from .. import clock

CONFIRM_FIELDS = [
    "verdict",
    "checks_passed",
    "support_in",
    "support_out",
    "au_p_in",
    "au_p_out",
    "nrf",
    "nrf_p",
    "quartet_in",
    "quartet_out",
    "patristic_in",
    "patristic_out",
    "outgroup",
    "tree_backend",
    "tree_model",
    "verdict_reason",
]

EVENT_FIELDS = [
    "query",
    "parent_major",
    "parent_minor",
    "start",
    "end",
    "length",
    "start_ci",
    "end_ci",
    "best_p",
    "n_methods",
    "methods",
    "alt_major_parents",
    "alt_minor_parents",
    "alt_major_examples",
    "alt_minor_examples",
    "alt_recombinants",
    "alt_recombinant_examples",
]


def _key(ev) -> str:
    return f"{ev.query}|{ev.parent_major}|{ev.parent_minor}"


def write_events_csv(path, reported, confirmations: dict | None = None) -> None:
    confirmations = confirmations or {}
    fields = EVENT_FIELDS + (CONFIRM_FIELDS if confirmations else [])
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for ev in reported:
            row = ev.as_row()
            if confirmations:
                conf = confirmations.get(_key(ev))
                row.update(
                    conf.as_row() if conf else {f: "" for f in CONFIRM_FIELDS}
                )
            w.writerow(row)


def write_trees(outdir, confirmations: dict) -> list:
    """Newick files per event, openable in FigTree or iTOL."""
    from pathlib import Path as _P

    written = []
    treedir = _P(outdir) / "trees"
    treedir.mkdir(parents=True, exist_ok=True)
    for key, conf in confirmations.items():
        slug = key.replace("|", "__").replace("/", "_")
        for which, nwk in (("outside", conf.tree_out), ("inside", conf.tree_in)):
            if not nwk:
                continue
            path = treedir / f"{slug}.{which}.treefile"
            path.write_text(nwk.rstrip() + "\n")
            written.append(path)
    return written


def write_method_hits_csv(path, per_method) -> None:
    rows = [e.as_row() for res in per_method.values() for e in res.events]
    fields = [
        "method",
        "query",
        "parent_major",
        "parent_minor",
        "start",
        "end",
        "length",
        "p_value",
        "statistic",
        "n_informative",
    ]
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for row in sorted(rows, key=lambda r: r["p_value"]):
            w.writerow(row)


def write_bed(path, reported) -> None:
    with open(path, "w") as fh:
        fh.write('track name="RecombiScan events"\n')
        for ev in reported:
            fh.write(
                f"alignment\t{ev.start - 1}\t{ev.end}\t"
                f"{ev.query}_from_{ev.parent_minor}\t"
                f"{min(int(-10 * _log10(ev.best_p)), 1000)}\t.\n"
            )


def _log10(x: float) -> float:
    import math

    return math.log10(max(x, 1e-300))


def write_run_json(path, result) -> None:
    payload = {
        "generated": clock.isoformat(),
        "timezone": clock.describe(),
        "params": result.params.as_dict(),
        "n_sequences": result.alignment.n,
        "alignment_length": result.alignment.length,
        "excluded": [
            {"name": f.name, "reason": f.reason, "detail": f.detail}
            for f in result.qc.excluded
        ],
        "phi_test": result.phi,
        "total_tests": result.n_tests,
        "timings_seconds": {k: round(v, 2) for k, v in result.timings.items()},
        "events": [ev.as_row() for ev in result.reported],
        "method_counts": {
            m: len(res.events) for m, res in result.per_method.items()
        },
        "tree_backend": result.tree_backend,
        "confirmations": {
            key: {
                **conf.as_row(),
                "region": list(conf.region),
                "taxa": conf.taxa,
                "region_sites": conf.region_sites,
                "null_mean": conf.null_mean,
                "null_draws": conf.null_draws,
                "tree_inside": conf.tree_in,
                "tree_outside": conf.tree_out,
                "checks": [
                    {"name": c.name, "status": c.status, "detail": c.detail}
                    for c in conf.checks
                ],
            }
            for key, conf in result.confirmations.items()
        },
        "similarity_profiles": result.profiles,
    }
    Path(path).write_text(json.dumps(payload, indent=2))


def _svg_profile(prof: dict, width: int = 760, height: int = 226) -> str:
    pos = prof["position"]
    if not pos:
        return ""
    series = prof["series"]
    vals = [v for s in series.values() for v in s if v is not None]
    if not vals:
        return ""
    lo, hi = min(vals), max(vals)
    pad = max((hi - lo) * 0.12, 0.005)
    lo, hi = max(lo - pad, 0.0), min(hi + pad, 1.0)
    x0, x1, y0, y1 = 44, width - 12, 14, height - 44
    xmax = max(pos)

    def sx(p):
        return x0 + (p / xmax) * (x1 - x0)

    def sy(v):
        return y1 - ((v - lo) / max(hi - lo, 1e-9)) * (y1 - y0)

    colours = ["#0E7490", "#C2410C", "#6D28D9", "#15803D"]
    out = [f'<svg viewBox="0 0 {width} {height}" class="plot" role="img" '
           f'aria-label="Similarity of {html.escape(prof["query"])} to its parents">']
    ev = prof.get("event")
    if ev:
        out.append(
            f'<rect x="{sx(ev["start"]):.1f}" y="{y0}" '
            f'width="{max(sx(ev["end"]) - sx(ev["start"]), 1):.1f}" '
            f'height="{y1 - y0}" fill="#FFF7ED"/>'
        )
        for b in (ev["start"], ev["end"]):
            out.append(
                f'<line x1="{sx(b):.1f}" y1="{y0}" x2="{sx(b):.1f}" y2="{y1}" '
                f'stroke="#C2410C" stroke-width="1.2" stroke-dasharray="4 3"/>'
            )
    out.append(f'<line x1="{x0}" y1="{y1}" x2="{x1}" y2="{y1}" stroke="#D6D3D1"/>')
    out.append(f'<line x1="{x0}" y1="{y0}" x2="{x0}" y2="{y1}" stroke="#D6D3D1"/>')
    for frac in (0.0, 0.5, 1.0):
        v = lo + frac * (hi - lo)
        y = sy(v)
        out.append(
            f'<line x1="{x0}" y1="{y:.1f}" x2="{x1}" y2="{y:.1f}" stroke="#F5F5F4"/>'
            f'<text x="{x0 - 6}" y="{y + 3:.1f}" font-size="9.5" fill="#78716C" '
            f'text-anchor="end">{v * 100:.1f}%</text>'
        )
    for i, (name, ys) in enumerate(series.items()):
        pts = " ".join(
            f"{sx(p):.1f},{sy(v):.1f}" for p, v in zip(pos, ys) if v is not None
        )
        out.append(
            f'<polyline fill="none" stroke="{colours[i % len(colours)]}" '
            f'stroke-width="2" stroke-linejoin="round" points="{pts}"/>'
        )
    for p in (pos[0], pos[len(pos) // 2], pos[-1]):
        out.append(
            f'<text x="{sx(p):.1f}" y="{height - 26}" font-size="9.5" '
            f'fill="#78716C" text-anchor="middle">{p}</text>'
        )
    # the legend is drawn inside the figure so a downloaded file is readable
    lx, ly = x0, height - 2
    for i, name in enumerate(series):
        out.append(
            f'<rect x="{lx}" y="{ly - 7:.1f}" width="14" height="3" rx="1.5" '
            f'fill="{colours[i % len(colours)]}"/>'
            f'<text x="{lx + 18}" y="{ly - 2:.1f}" font-size="9.5" fill="#44403C">'
            f"{html.escape(name)}</text>"
        )
        lx += 24 + 6.0 * len(name)
    out.append("</svg>")
    return "".join(out)


FIG_JS = r"""
<script>
/* Each figure can be saved on its own. The SVG written here is the same
   markup shown on screen, so a downloaded file is exactly what was read. */
(function () {
  function serialise(svg) {
    var clone = svg.cloneNode(true);
    clone.setAttribute("xmlns", "http://www.w3.org/2000/svg");
    if (!clone.getAttribute("width")) {
      var box = (clone.getAttribute("viewBox") || "").split(/\s+/);
      if (box.length === 4) {
        clone.setAttribute("width", box[2]);
        clone.setAttribute("height", box[3]);
      }
    }
    return '<?xml version="1.0" encoding="UTF-8"?>\n' +
      new XMLSerializer().serializeToString(clone);
  }
  function save(name, blob) {
    var url = URL.createObjectURL(blob);
    var a = document.createElement("a");
    a.href = url; a.download = name;
    document.body.appendChild(a); a.click(); document.body.removeChild(a);
    setTimeout(function () { URL.revokeObjectURL(url); }, 2000);
  }
  function saveSvg(fig, name) {
    var svg = fig.querySelector("svg");
    if (!svg) return;
    save(name + ".svg", new Blob([serialise(svg)], {type: "image/svg+xml"}));
  }
  function savePng(fig, name, button) {
    var svg = fig.querySelector("svg");
    if (!svg) return;
    var box = (svg.getAttribute("viewBox") || "0 0 760 400").split(/\s+/);
    var w = parseFloat(box[2]) || 760, h = parseFloat(box[3]) || 400, scale = 2;
    var text = serialise(svg);
    var url = URL.createObjectURL(new Blob([text], {type: "image/svg+xml"}));
    var original = button.textContent;
    var img = new Image();
    button.textContent = "...";
    img.onload = function () {
      var canvas = document.createElement("canvas");
      canvas.width = Math.round(w * scale);
      canvas.height = Math.round(h * scale);
      var ctx = canvas.getContext("2d");
      ctx.fillStyle = "#ffffff";
      ctx.fillRect(0, 0, canvas.width, canvas.height);
      ctx.setTransform(scale, 0, 0, scale, 0, 0);
      ctx.drawImage(img, 0, 0);
      URL.revokeObjectURL(url);
      canvas.toBlob(function (blob) {
        button.textContent = original;
        if (blob) save(name + ".png", blob);
      }, "image/png");
    };
    img.onerror = function () {
      URL.revokeObjectURL(url);
      button.textContent = "SVG only";
    };
    img.src = url;
  }
  var figures = document.querySelectorAll("figure.fig");
  for (var i = 0; i < figures.length; i++) {
    (function (fig) {
      var name = fig.getAttribute("data-figname") || "figure";
      var bar = fig.querySelector(".figdl");
      if (!bar) return;
      var svgBtn = document.createElement("button");
      svgBtn.textContent = "SVG";
      svgBtn.title = "Download this figure as SVG";
      svgBtn.onclick = function () { saveSvg(fig, name); };
      var pngBtn = document.createElement("button");
      pngBtn.textContent = "PNG";
      pngBtn.title = "Download this figure as PNG at 2x";
      pngBtn.onclick = function () { savePng(fig, name, pngBtn); };
      bar.appendChild(svgBtn);
      bar.appendChild(pngBtn);
    })(figures[i]);
  }
})();
</script>
"""


def _figure(svg: str, name: str, caption: str, width: str = "") -> str:
    """One figure with its own download controls."""
    if not svg.strip():
        return ""
    style = f"max-width:{width};" if width else ""
    return (
        f'<figure class="fig" data-figname="{html.escape(name)}" '
        f'style="margin:10px 0 0;{style}">'
        f'<div class="figbar"><span>{html.escape(caption)}</span>'
        f'<span class="figdl"></span></div>'
        f'<div style="overflow-x:auto">{svg}</div></figure>'
    )


VERDICT_STYLE = {
    "confirmed": ("#F0FDF4", "#86EFAC", "#14532D", "Confirmed"),
    "inconclusive": ("#FFFBEB", "#FDE68A", "#78350F", "Inconclusive"),
    "not_confirmed": ("#FEF2F2", "#FECACA", "#7F1D1D", "Not confirmed"),
}


def _null_histogram(draws, observed, p_value, width=420, height=150) -> str:
    """The spread of nRF over random regions, with the observed value marked."""
    if not draws:
        return ""
    bins = 12
    hi = max(max(draws), observed, 0.05) * 1.08
    counts = [0] * bins
    for d in draws:
        idx = min(int(d / hi * bins), bins - 1)
        counts[idx] += 1
    top = max(counts) or 1
    x0, x1, y0, y1 = 30, width - 10, 12, height - 26
    bw = (x1 - x0) / bins
    out = [
        f'<svg viewBox="0 0 {width} {height}" style="width:100%;height:auto" '
        f'role="img" aria-label="Distribution of tree distance for '
        f'{len(draws)} random regions; the observed value {observed} is marked.">'
    ]
    out.append(f'<line x1="{x0}" y1="{y1}" x2="{x1}" y2="{y1}" stroke="#D6D3D1"/>')
    for i, c in enumerate(counts):
        h = (c / top) * (y1 - y0)
        out.append(
            f'<rect x="{x0 + i * bw + 1:.1f}" y="{y1 - h:.1f}" '
            f'width="{bw - 2:.1f}" height="{h:.1f}" fill="#A8A29E" rx="2"/>'
        )
    ox = x0 + min(observed / hi, 1.0) * (x1 - x0)
    out.append(
        f'<line x1="{ox:.1f}" y1="{y0}" x2="{ox:.1f}" y2="{y1}" '
        f'stroke="#C2410C" stroke-width="2"/>'
    )
    anchor = "end" if ox > x1 - 110 else "start"
    dx = -5 if anchor == "end" else 5
    out.append(
        f'<text x="{ox + dx:.1f}" y="{y0 + 9}" font-size="10" font-weight="700" '
        f'fill="#C2410C" text-anchor="{anchor}">observed {observed}</text>'
    )
    out.append(
        f'<text x="{ox + dx:.1f}" y="{y0 + 21}" font-size="9.5" fill="#9A3412" '
        f'text-anchor="{anchor}">p = {p_value}</text>'
    )
    out.append(
        f'<text x="{x0}" y="{height - 12}" font-size="9.5" fill="#78716C">0</text>'
        f'<text x="{x1}" y="{height - 12}" font-size="9.5" fill="#78716C" '
        f'text-anchor="end">{hi:.2f}</text>'
        f'<text x="{(x0 + x1) / 2:.0f}" y="{height - 3}" font-size="9.5" '
        f'fill="#57534E" text-anchor="middle">normalised RF vs backbone — '
        f'{len(draws)} random regions</text>'
    )
    out.append("</svg>")
    return "".join(out)


def _tanglegram_svg(conf, full_tip_labels: bool = False) -> str:
    from ..phylo.tanglegram import render

    if not (conf.tree_in and conf.tree_out):
        return ""
    try:
        return render(
            conf.tree_out,
            conf.tree_in,
            conf.query,
            conf.major,
            conf.minor,
            label_left=f"region A · outside {conf.region[0]}–{conf.region[1]}",
            label_right=f"region B · inside {conf.region[0]}–{conf.region[1]}",
            full_tip_labels=full_tip_labels,
        )
    except Exception:
        return ""


def _confirmation_block(conf, full_tip_labels: bool = False) -> str:
    bg, border, fg, title = VERDICT_STYLE.get(
        conf.verdict, ("#FAFAF9", "#E7E5E4", "#1C1917", conf.verdict)
    )
    rows = "".join(
        f'<tr><td style="padding:5px 0;color:#57534E;white-space:nowrap">'
        f'{html.escape(c.name)}</td>'
        f'<td style="padding:5px 8px;font-weight:600;color:'
        f'{"#15803D" if c.status == "pass" else "#B91C1C" if c.status == "fail" else "#78716C"}'
        f'">{c.status}</td>'
        f'<td style="padding:5px 0;color:#44403C">{html.escape(c.detail)}</td></tr>'
        for c in conf.checks
    )
    tangle = _tanglegram_svg(conf, full_tip_labels)
    hist = _null_histogram(conf.null_draws, conf.nrf, conf.nrf_p) if conf.null_draws else ""
    numbers = (
        f'support in/out <b>{conf.support_in or "n/a"}</b>/'
        f'<b>{conf.support_out or "n/a"}</b>'
    )
    if conf.au_p_in is not None:
        numbers += f' · AU p <b>{conf.au_p_in:.3g}</b>/<b>{conf.au_p_out:.3g}</b>'
    if conf.quartet_in is not None:
        numbers += (
            f' · quartet <b>{conf.quartet_in:.0%}</b> inside / '
            f'<b>{conf.quartet_out:.0%}</b> outside'
        )
    if conf.patristic_in is not None and conf.patristic_out is not None:
        numbers += (
            f' · distance to minor parent <b>{conf.patristic_in:.4g}</b> inside vs '
            f'<b>{conf.patristic_out:.4g}</b> outside'
        )
    return (
        f'<div style="background:{bg};border:1.5px solid {border};border-radius:10px;'
        f'padding:12px 14px;margin-top:10px">'
        f'<div style="font-size:13px;font-weight:700;color:{fg}">{title}'
        f'<span style="font-weight:500"> — {html.escape(conf.reason)}</span></div>'
        f'<p class="sub" style="margin:6px 0 0">{numbers}</p>'
        f'<table style="background:none;border:none;font-size:11.5px;margin-top:8px">'
        f"{rows}</table>"
        + (_figure(tangle, f"{conf.query}.tanglegram", "Tanglegram") if tangle else "")
        + (
            _figure(
                hist,
                f"{conf.query}.null-distribution",
                "Null distribution",
                width="440px",
            )
            if hist
            else ""
        )
        + f'<p class="sub" style="margin:8px 0 0;font-size:11px">trees: '
        f'{html.escape(conf.backend)} · {html.escape(conf.model)} · '
        f'{len(conf.taxa)} taxa' + (f' · outgroup {html.escape(conf.outgroup)}'
        if conf.outgroup else "") + "</p>"
        "</div>"
    )


CSS = """
body{font:14px/1.6 system-ui,sans-serif;margin:0;background:#FAFAF9;color:#1C1917}
.wrap{max-width:1040px;margin:0 auto;padding:32px 24px 64px}
h1{font-size:24px;margin:0 0 4px;letter-spacing:-.4px}
h2{font-size:17px;margin:32px 0 12px}
h3{font-size:14px;margin:0 0 2px;font-family:ui-monospace,monospace}
.sub{color:#57534E;font-size:13px;margin:0}
table{border-collapse:collapse;width:100%;font-size:12.5px;background:#fff;
 border:1px solid #E7E5E4;border-radius:10px;overflow:hidden}
th{text-align:left;background:#FAFAF9;font-size:10.5px;text-transform:uppercase;
 letter-spacing:.5px;color:#57534E;padding:9px 11px;border-bottom:1px solid #E7E5E4}
td{padding:9px 11px;border-bottom:1px solid #F5F5F4;font-variant-numeric:tabular-nums}
tr:last-child td{border-bottom:none}
.mono{font-family:ui-monospace,monospace}
.card{background:#fff;border:1px solid #E7E5E4;border-radius:11px;padding:16px;margin:12px 0}
.plot{width:100%;height:auto;display:block}
.legend{font-size:11.5px;color:#44403C;margin-top:4px}
.key{margin-right:14px}.key i{display:inline-block;width:14px;height:3px;
 border-radius:2px;margin-right:5px;vertical-align:middle}
.fig{position:relative}
.figbar{display:flex;align-items:center;justify-content:space-between;
 font-size:11px;color:#78716C;margin-bottom:2px}
.figdl button{font:inherit;font-size:10.5px;color:#0E7490;background:#fff;
 border:1px solid #D6D3D1;border-radius:5px;padding:2px 7px;margin-left:5px;
 cursor:pointer}
.figdl button:hover{background:#F0FDFA;border-color:#0E7490}
@media print{.figdl{display:none}}
.note{background:#FFFBEB;border:1px solid #FDE68A;color:#78350F;font-size:12.5px;
 padding:11px 13px;border-radius:9px}
.meta{display:flex;gap:28px;flex-wrap:wrap;font-size:12.5px;color:#44403C}
.pill{display:inline-block;padding:2px 8px;border-radius:20px;font-size:11px;
 font-weight:700;background:#DCFCE7;color:#166534}
"""


def write_html(path, result) -> None:
    p = result.params
    rows = []
    show_verdict = bool(result.confirmations)
    for ev in result.reported:
        r = ev.as_row()
        conf = result.confirmations.get(_key(ev))
        verdict_cell = ""
        if show_verdict:
            if conf:
                _, _, fg, title = VERDICT_STYLE.get(
                    conf.verdict, ("", "", "#1C1917", conf.verdict)
                )
                verdict_cell = (
                    f'<td style="font-weight:600;color:{fg}">{title}</td>'
                )
            else:
                verdict_cell = '<td class="sub">not run</td>'
        rows.append(
            "<tr>"
            f'<td class="mono"><b>{html.escape(r["query"])}</b></td>'
            f'<td class="mono">{html.escape(r["parent_major"])}</td>'
            f'<td class="mono">{html.escape(r["parent_minor"])}</td>'
            f'<td class="mono">{r["start"]} ({r["start_ci"]})</td>'
            f'<td class="mono">{r["end"]} ({r["end_ci"]})</td>'
            f'<td class="mono">{r["length"]}</td>'
            f'<td class="mono">{r["best_p"]:.3g}</td>'
            f'<td><span class="pill">{r["n_methods"]}</span></td>'
            + verdict_cell
            + "</tr>"
        )
    events_table = (
        "<table><tr><th>Recombinant</th><th>Major parent</th><th>Minor parent</th>"
        "<th>Start (95% CI)</th><th>End (95% CI)</th><th>Length</th>"
        "<th>Best p</th><th>Methods</th>"
        + ("<th>Phylogeny</th>" if show_verdict else "")
        + "</tr>" + "".join(rows) + "</table>"
        if rows
        else '<p class="sub">No event passed the consensus threshold.</p>'
    )

    details = []
    for ev in result.reported:
        key = _key(ev)
        conf = result.confirmations.get(key)
        prof = result.profiles.get(key)
        q = prof.get("quality", {}) if prof else {}
        methods = ", ".join(f"{m} = {v:.3g}" for m, v in sorted(ev.methods.items()))
        details.append(
            '<div class="card">'
            f"<h3>{html.escape(ev.query)}</h3>"
            f'<p class="sub">major {html.escape(ev.parent_major)} · minor '
            f"{html.escape(ev.parent_minor)} · region {ev.start}–{ev.end} "
            f"({ev.length} nt)</p>"
            f'<p class="sub">{html.escape(methods)}</p>'
            + (
                # which member of a clade is the recombinant is not something
                # a scan can settle, so the ones not chosen are named here
                '<p class="sub">also reported as the recombinant of this '
                "region: "
                + html.escape(", ".join(ev.alt_queries[:8]))
                + (
                    f" and {len(ev.alt_queries) - 8} more"
                    if len(ev.alt_queries) > 8
                    else ""
                )
                + "</p>"
                if ev.alt_queries
                else ""
            )
            + (
                _figure(_svg_profile(prof), f"{ev.query}.similarity", "Similarity plot")
                if prof
                else ""
            )
            + (
                f'<p class="sub">region quality — ambiguous '
                f'{q.get("ambiguous_pct_query", "?")}% · gaps in query '
                f'{q.get("gap_pct_query", "?")}% · gaps nearby '
                f'{q.get("gap_pct_alignment_near", "?")}%</p>'
                if q
                else ""
            )
            + (
                _confirmation_block(
                    conf, getattr(p, "full_tip_labels", False)
                )
                if conf
                else ""
            )
            + "</div>"
        )

    excluded = "".join(
        f"<tr><td class='mono'>{html.escape(f.name)}</td><td>{html.escape(f.reason)}</td>"
        f"<td>{html.escape(f.detail)}</td></tr>"
        for f in result.qc.excluded
    )
    excluded_table = (
        "<table><tr><th>Sequence</th><th>Reason</th><th>Detail</th></tr>"
        + excluded
        + "</table>"
        if excluded
        else '<p class="sub">No sequence was excluded.</p>'
    )

    method_rows = "".join(
        f"<tr><td>{html.escape(m)}</td><td class='mono'>{res.n_tests}</td>"
        f"<td class='mono'>{len(res.events)}</td>"
        f"<td class='mono'>{result.timings.get(m, 0):.1f}s</td></tr>"
        for m, res in result.per_method.items()
    )

    phi = result.phi
    phi_line = (
        f"PHI test: p = {phi['p_value']:.3g} on {phi['n_sites']} biallelic sites — "
        f"{html.escape(phi['note'])}"
        if phi.get("p_value") is not None
        else f"PHI test: {html.escape(str(phi.get('note')))}"
    )

    counts: dict[str, int] = {}
    for conf in result.confirmations.values():
        counts[conf.verdict] = counts.get(conf.verdict, 0) + 1
    backend_line = ""
    if result.confirmations:
        summary = ", ".join(
            f"<b>{n}</b> {VERDICT_STYLE.get(v, ('', '', '', v))[3].lower()}"
            for v, n in sorted(counts.items())
        )
        backend_line = (
            f"<span>phylogeny: {summary} · trees by "
            f"{html.escape(result.tree_backend or 'n/a')}</span>"
        )
    elif getattr(result.params, "confirm", False):
        backend_line = '<span class="sub">phylogenetic confirmation did not run</span>'

    au_note = ""
    if result.confirmations and result.tree_backend != "iqtree":
        au_note = (
            '<p class="note">The AU topology test needs IQ-TREE and was skipped: '
            f"trees here come from {html.escape(result.tree_backend or 'n/a')}. "
            "The remaining checks still run, but a verdict of "
            "<b>confirmed</b> rests on fewer tests than it would with IQ-TREE 2 "
            "installed.</p>"
        )

    doc = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<title>RecombiScan report</title><style>{CSS}</style></head><body><div class="wrap">
<h1>RecombiScan report</h1>
<p class="sub">{result.alignment.n} sequences · {result.alignment.length} alignment
columns · {result.n_tests:,} tests · window {p.window}/{p.step} nt ·
{p.correction} correction · consensus &ge; {p.min_methods} methods</p>
<p class="sub">generated {clock.stamp()}</p>
<div class="card"><div class="meta">
<span><b>{len(result.reported)}</b> reported events</span>
<span><b>{len(result.candidates)}</b> single-method candidates</span>
<span>{phi_line}</span>
{backend_line}
</div></div>
<h2>Reported events</h2>{events_table}
<h2>Event detail</h2>{"".join(details) or '<p class="sub">Nothing to show.</p>'}
<h2>Methods</h2>
<table><tr><th>Method</th><th>Tests</th><th>Hits</th><th>Time</th></tr>{method_rows}</table>
<h2>Sequences excluded by QC</h2>{excluded_table}
{au_note}
<h2>How to read this</h2>
<p class="note">Every event above is a statistical hypothesis, not a finding.
Confirm each one against the similarity plot, against trees built separately
from inside and outside the region, and against what is known about where and
when the sequences were collected. Misalignment, sequencing error, and
variation in substitution rate along the genome all produce the same signal.</p>
</div>
{FIG_JS}</body></html>"""
    Path(path).write_text(doc)
