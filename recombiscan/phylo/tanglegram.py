"""Tanglegram: the two trees side by side, with the same tip joined across.

Branch lengths are deliberately ignored — tips are aligned in a cladogram so
the eye compares topology, which is what the confirmation is about. One line
crossing while the rest stay parallel is a clade swap. Many lines crossing
means neither tree is resolved, and nothing should be concluded from it.
"""
from __future__ import annotations

import html

from . import newick
from .newick import Node

TEAL = "#0E7490"
ORANGE = "#C2410C"
GREY = "#78716C"
FAINT = "#D6D3D1"


def _layout(root: Node) -> tuple[dict[str, float], list[tuple], int]:
    """Cladogram layout: tip y positions, drawing segments, and tree depth."""
    depth: dict[int, int] = {}

    def set_depth(n: Node, d: int) -> int:
        depth[id(n)] = d
        if n.is_tip:
            return d
        return max(set_depth(c, d + 1) for c in n.children)

    max_depth = set_depth(root, 0)

    tip_y: dict[str, float] = {}
    counter = [0]

    def assign(n: Node) -> float:
        if n.is_tip:
            y = counter[0]
            counter[0] += 1
            tip_y[n.name] = y
            return y
        ys = [assign(c) for c in n.children]
        return (min(ys) + max(ys)) / 2.0

    assign(root)

    segments: list[tuple] = []

    def draw(n: Node) -> float:
        x = max_depth if n.is_tip else depth[id(n)]
        if n.is_tip:
            return tip_y[n.name]
        ys = [draw(c) for c in n.children]
        y = (min(ys) + max(ys)) / 2.0
        segments.append(("v", x, min(ys), max(ys), n.support))
        for c, cy in zip(n.children, ys):
            cx = max_depth if c.is_tip else depth[id(c)]
            segments.append(("h", x, cx, cy, None))
        return y

    draw(root)
    return tip_y, segments, max_depth


# Tip labels are drawn in a monospace face, so the advance width of every
# character is the same fraction of the font size. 0.62 is a little above the
# 0.60 of DejaVu Sans Mono and Menlo, which keeps a small margin rather than
# letting a long name run into the column beside it.
CHAR_W = 0.62
FONT_MAX = 10.5
FONT_MIN = 8.5
PAD = 6
GAP = 8
JOIN_W = 120
MIN_TREE_W = 130
ELLIPSIS = "\u2026"


def shorten(name: str, limit: int) -> str:
    """Cut the middle out of a name, keeping both ends.

    Both ends carry identification: these labels are usually an accession
    followed by species, serotype and strain, so cutting only the tail would
    leave several tips reading alike.
    """
    if limit <= 1 or len(name) <= limit:
        return name
    keep = limit - 1
    head = (keep + 1) // 2
    tail = keep - head
    if tail <= 0:
        return name[:keep] + ELLIPSIS
    return name[:head] + ELLIPSIS + name[-tail:]


def fit_labels(
    names,
    width: int = 760,
    full: bool = False,
    font_max: float = FONT_MAX,
    font_min: float = FONT_MIN,
    min_tree_w: int = MIN_TREE_W,
):
    """Work out how to draw these tip labels without them overlapping.

    Returns (display, label_px, font_size, width, shortened).

    The figure is drawn at a fixed width and scaled to its container, so
    widening it shrinks the very text this is meant to make readable. The
    order of preference is therefore: shrink the font a little, then shorten
    the names, and only widen the figure when `full` asks for whole names.

    A name is never shortened to something another name also shortens to:
    where that would happen the limit is raised until every label is distinct
    again, which in the worst case means no shortening at all.
    """
    names = sorted(set(names))
    if not names:
        return {}, 0, font_max, width, False
    longest = max(len(n) for n in names)

    def label_width(chars: int, font: float) -> int:
        return int(chars * font * CHAR_W) + 2

    if full:
        label_px = label_width(longest, font_max)
        need = 2 * (PAD + GAP + label_px) + JOIN_W + 2 * min_tree_w
        return (
            {n: n for n in names},
            label_px,
            font_max,
            max(width, need),
            False,
        )

    # the widest label column that still leaves both trees drawable
    budget = (width - 2 * (PAD + GAP) - JOIN_W - 2 * min_tree_w) // 2
    budget = max(budget, label_width(8, font_min))

    for font in (font_max, 10.0, 9.5, 9.0, font_min):
        limit = int((budget - 2) / (font * CHAR_W))
        if limit >= longest:
            return (
                {n: n for n in names},
                label_width(longest, font),
                font,
                width,
                False,
            )

    font = font_min
    limit = max(int((budget - 2) / (font * CHAR_W)), 6)
    while limit < longest:
        display = {n: shorten(n, limit) for n in names}
        if len(set(display.values())) == len(names):
            return display, budget, font, width, True
        limit += 4

    # every attempt collided: show the names in full and widen instead
    label_px = label_width(longest, font)
    need = 2 * (PAD + GAP + label_px) + JOIN_W + 2 * min_tree_w
    return {n: n for n in names}, label_px, font, max(width, need), False


def render(
    newick_left: str,
    newick_right: str,
    query: str,
    major: str,
    minor: str,
    label_left: str = "outside the region",
    label_right: str = "inside the region",
    width: int = 760,
    row: int = 26,
    full_tip_labels: bool = False,
) -> str:
    left, right = newick.parse(newick_left), newick.parse(newick_right)
    ly, lseg, ldepth = _layout(left)
    ry, rseg, rdepth = _layout(right)

    tips = sorted(set(ly) & set(ry))
    if not tips:
        return ""
    n = max(len(ly), len(ry))
    top = 34

    asked_width = width
    display, label_px, font_size, width, shortened = fit_labels(
        set(ly) | set(ry), width=width, full=full_tip_labels
    )
    height = top + n * row + (40 if shortened else 26)

    tree_w = max(
        MIN_TREE_W, (width - 2 * (PAD + GAP + label_px) - JOIN_W) / 2
    )
    lx0, lx1 = PAD, PAD + tree_w
    llabel = lx1 + GAP
    join_a = llabel + label_px
    join_b = join_a + JOIN_W
    rlabel = join_b + label_px
    rx0, rx1 = rlabel + GAP, rlabel + GAP + tree_w
    width = int(rx1 + PAD)

    def lxp(d: int) -> float:
        return lx0 + (d / max(ldepth, 1)) * (lx1 - lx0)

    def rxp(d: int) -> float:
        return rx1 - (d / max(rdepth, 1)) * (rx1 - rx0)

    def yp(v: float) -> float:
        return top + v * row + row / 2

    # a figure that had to grow past the width asked for is drawn at its own
    # size and scrolled sideways; scaling it to the container would shrink the
    # very names the extra width was for
    fit = (
        "width:100%;height:auto"
        if width <= asked_width
        else f"width:{width}px;max-width:none;height:auto"
    )
    out: list[str] = [
        f'<svg viewBox="0 0 {width} {height}" '
        f'xmlns="http://www.w3.org/2000/svg" '
        f'style="{fit}" role="img" aria-label="'
        f'Tanglegram comparing the tree {html.escape(label_left)} with the tree '
        f'{html.escape(label_right)}. The tip {html.escape(query)} is highlighted.">'
    ]
    out.append(
        f'<text x="{lx0}" y="16" font-size="11.5" font-weight="600" fill="#1C1917">'
        f"{html.escape(label_left)}</text>"
    )
    out.append(
        f'<text x="{rx1}" y="16" font-size="11.5" font-weight="600" fill="#1C1917" '
        f'text-anchor="end">{html.escape(label_right)}</text>'
    )

    for kind, *rest in lseg:
        if kind == "v":
            x, y0, y1, sup = rest
            out.append(
                f'<line x1="{lxp(x):.1f}" y1="{yp(y0):.1f}" x2="{lxp(x):.1f}" '
                f'y2="{yp(y1):.1f}" stroke="{GREY}" stroke-width="1.4"/>'
            )
            if sup is not None:
                out.append(
                    f'<text x="{lxp(x) + 3:.1f}" y="{yp((y0 + y1) / 2) - 3:.1f}" '
                    f'font-size="8.5" fill="{GREY}">{sup:.0f}</text>'
                )
        else:
            x, cx, y, _ = rest
            out.append(
                f'<line x1="{lxp(x):.1f}" y1="{yp(y):.1f}" x2="{lxp(cx):.1f}" '
                f'y2="{yp(y):.1f}" stroke="{GREY}" stroke-width="1.4"/>'
            )
    for kind, *rest in rseg:
        if kind == "v":
            x, y0, y1, sup = rest
            out.append(
                f'<line x1="{rxp(x):.1f}" y1="{yp(y0):.1f}" x2="{rxp(x):.1f}" '
                f'y2="{yp(y1):.1f}" stroke="{GREY}" stroke-width="1.4"/>'
            )
            if sup is not None:
                out.append(
                    f'<text x="{rxp(x) - 3:.1f}" y="{yp((y0 + y1) / 2) - 3:.1f}" '
                    f'font-size="8.5" fill="{GREY}" text-anchor="end">{sup:.0f}</text>'
                )
        else:
            x, cx, y, _ = rest
            out.append(
                f'<line x1="{rxp(x):.1f}" y1="{yp(y):.1f}" x2="{rxp(cx):.1f}" '
                f'y2="{yp(y):.1f}" stroke="{GREY}" stroke-width="1.4"/>'
            )

    for tip in tips:
        colour, weight, dash = FAINT, 1.1, ' stroke-dasharray="3 3"'
        if tip == query:
            colour, weight, dash = TEAL, 2.4, ""
        elif tip == minor:
            colour, weight, dash = ORANGE, 1.8, ""
        elif tip == major:
            colour, weight, dash = "#44403C", 1.6, ""
        out.append(
            f'<line x1="{join_a}" y1="{yp(ly[tip]):.1f}" x2="{join_b}" '
            f'y2="{yp(ry[tip]):.1f}" stroke="{colour}" stroke-width="{weight}"{dash}/>'
        )

    def label(tip: str, x: float, y: float, anchor: str) -> str:
        colour = TEAL if tip == query else ORANGE if tip == minor else "#1C1917"
        bold = ' font-weight="700"' if tip in (query, minor) else ""
        shown = display.get(tip, tip)
        end = ' text-anchor="end"' if anchor == "end" else ""
        # the full name stays reachable on hover even when the label is cut
        tooltip = (
            f"<title>{html.escape(tip)}</title>" if shown != tip else ""
        )
        return (
            f'<text x="{x:.1f}" y="{y:.1f}" font-size="{font_size}" '
            f'font-family="ui-monospace,monospace" fill="{colour}"{end}{bold}>'
            f"{tooltip}{html.escape(shown)}</text>"
        )

    for tip in sorted(ly):
        out.append(label(tip, llabel, yp(ly[tip]) + 3.5, "start"))
    for tip in sorted(ry):
        out.append(label(tip, rlabel, yp(ry[tip]) + 3.5, "end"))

    out.append(
        f'<text x="{width / 2:.0f}" y="{height - (22 if shortened else 8)}" '
        f'font-size="9.5" fill="{GREY}" '
        f'text-anchor="middle">tips aligned as a cladogram; branch lengths not to '
        f"scale</text>"
    )
    if shortened:
        out.append(
            f'<text x="{width / 2:.0f}" y="{height - 7}" font-size="9.5" '
            f'fill="{GREY}" text-anchor="middle">tip names shortened in the middle '
            f"to fit; hover a name to read it in full</text>"
        )
    out.append("</svg>")
    return "".join(out)
