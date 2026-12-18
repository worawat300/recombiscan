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
    label_px: int = 86,
) -> str:
    left, right = newick.parse(newick_left), newick.parse(newick_right)
    ly, lseg, ldepth = _layout(left)
    ry, rseg, rdepth = _layout(right)

    tips = sorted(set(ly) & set(ry))
    if not tips:
        return ""
    n = max(len(ly), len(ry))
    top = 34
    height = top + n * row + 26

    tree_w = (width - 2 * label_px - 150) / 2
    lx0, lx1 = 6, 6 + tree_w
    rx1, rx0 = width - 6, width - 6 - tree_w
    llabel = lx1 + 8
    rlabel = rx0 - 8
    join_a, join_b = llabel + label_px, rlabel - label_px

    def lxp(d: int) -> float:
        return lx0 + (d / max(ldepth, 1)) * (lx1 - lx0)

    def rxp(d: int) -> float:
        return rx1 - (d / max(rdepth, 1)) * (rx1 - rx0)

    def yp(v: float) -> float:
        return top + v * row + row / 2

    out: list[str] = [
        f'<svg viewBox="0 0 {width} {height}" '
        f'xmlns="http://www.w3.org/2000/svg" '
        f'style="width:100%;height:auto" role="img" aria-label="'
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

    for tip in sorted(ly):
        colour = TEAL if tip == query else ORANGE if tip == minor else "#1C1917"
        bold = ' font-weight="700"' if tip in (query, minor) else ""
        out.append(
            f'<text x="{llabel}" y="{yp(ly[tip]) + 3.5:.1f}" font-size="10.5" '
            f'font-family="ui-monospace,monospace" fill="{colour}"{bold}>'
            f"{html.escape(tip)}</text>"
        )
    for tip in sorted(ry):
        colour = TEAL if tip == query else ORANGE if tip == minor else "#1C1917"
        bold = ' font-weight="700"' if tip in (query, minor) else ""
        out.append(
            f'<text x="{rlabel}" y="{yp(ry[tip]) + 3.5:.1f}" font-size="10.5" '
            f'font-family="ui-monospace,monospace" fill="{colour}" '
            f'text-anchor="end"{bold}>{html.escape(tip)}</text>'
        )

    out.append(
        f'<text x="{width / 2:.0f}" y="{height - 8}" font-size="9.5" fill="{GREY}" '
        f'text-anchor="middle">tips aligned as a cladogram; branch lengths not to '
        f"scale</text>"
    )
    out.append("</svg>")
    return "".join(out)
