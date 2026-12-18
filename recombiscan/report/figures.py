"""Every figure in the report, available on its own.

The report embeds these inline; the web GUI serves the same strings as
downloadable files. Keeping one source for both means a figure the analyst
downloads is exactly the figure they were looking at.
"""
from __future__ import annotations

import re

SVG_OPEN = re.compile(r"<svg\b([^>]*)>")


def standalone(svg: str, title: str | None = None) -> str:
    """Make an inline SVG a valid standalone file."""
    if not svg.strip():
        return svg
    match = SVG_OPEN.search(svg)
    if match and "xmlns=" not in match.group(1):
        svg = svg[: match.start()] + f"<svg xmlns=\"http://www.w3.org/2000/svg\"{match.group(1)}>" + svg[match.end() :]
    header = '<?xml version="1.0" encoding="UTF-8"?>\n'
    if title:
        safe = title.replace("<", "").replace(">", "")
        header += f"<!-- {safe} -->\n"
    return header + svg


def slug(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", text).strip("_") or "figure"


def event_figures(result, key: str) -> dict[str, str]:
    """The figures belonging to one event, keyed by a short name."""
    from .writer import _null_histogram, _svg_profile, _tanglegram_svg

    out: dict[str, str] = {}
    prof = result.profiles.get(key)
    if prof:
        svg = _svg_profile(prof)
        if svg:
            out["similarity"] = svg
    conf = result.confirmations.get(key)
    if conf:
        tangle = _tanglegram_svg(
            conf, getattr(result.params, "full_tip_labels", False)
        )
        if tangle:
            out["tanglegram"] = tangle
        if conf.null_draws:
            out["null-distribution"] = _null_histogram(
                conf.null_draws, conf.nrf, conf.nrf_p
            )
    return out


def all_figures(result) -> dict[str, dict[str, str]]:
    """Every figure of a run: {event key: {figure name: svg}}."""
    keys = set(result.profiles) | set(result.confirmations)
    return {k: event_figures(result, k) for k in sorted(keys)}


def filename(event_key: str, name: str) -> str:
    return f"{slug(event_key.replace('|', '__'))}.{slug(name)}.svg"
