"""Trees: Newick parsing, bipartitions, Robinson-Foulds, patristic distances.

Only what the confirmation step needs. Trees here are treated as unrooted
for comparison, because the root is an artefact of how the tree was written,
not something the data supports.
"""
from __future__ import annotations

from dataclasses import dataclass, field


@dataclass
class Node:
    name: str | None = None
    length: float | None = None
    label: str | None = None  # internal node label — usually a support value
    children: list["Node"] = field(default_factory=list)
    parent: "Node | None" = None

    @property
    def is_tip(self) -> bool:
        return not self.children

    def walk(self):
        yield self
        for c in self.children:
            yield from c.walk()

    @property
    def support(self) -> float | None:
        if self.label is None:
            return None
        try:
            v = float(self.label)
        except ValueError:
            return None
        return v * 100.0 if v <= 1.0 else v


class NewickError(ValueError):
    pass


def parse(text: str) -> Node:
    """Parse one Newick tree. Supports labels, lengths and quoted names."""
    s = text.strip()
    if not s:
        raise NewickError("empty tree string")
    if s.endswith(";"):
        s = s[:-1]
    pos = 0

    def err(msg):
        raise NewickError(f"{msg} at position {pos} in {text[:60]!r}")

    def read_token() -> str:
        nonlocal pos
        if pos < len(s) and s[pos] in "'\"":
            quote = s[pos]
            pos += 1
            start = pos
            while pos < len(s) and s[pos] != quote:
                pos += 1
            out = s[start:pos]
            pos += 1
            return out
        start = pos
        while pos < len(s) and s[pos] not in "(),:;":
            pos += 1
        return s[start:pos].strip()

    def read_node() -> Node:
        nonlocal pos
        node = Node()
        if pos < len(s) and s[pos] == "(":
            pos += 1
            while True:
                child = read_node()
                child.parent = node
                node.children.append(child)
                if pos >= len(s):
                    err("unexpected end of tree")
                if s[pos] == ",":
                    pos += 1
                    continue
                if s[pos] == ")":
                    pos += 1
                    break
                err(f"unexpected {s[pos]!r}")
            token = read_token()
            node.label = token or None
        else:
            token = read_token()
            if not token:
                err("missing tip name")
            node.name = token
        if pos < len(s) and s[pos] == ":":
            pos += 1
            start = pos
            while pos < len(s) and (s[pos].isdigit() or s[pos] in ".eE+-"):
                pos += 1
            try:
                node.length = float(s[start:pos])
            except ValueError:
                err("bad branch length")
        return node

    root = read_node()
    if pos != len(s):
        err("trailing characters")
    return root


def write(node: Node) -> str:
    def fmt(n: Node) -> str:
        if n.is_tip:
            core = n.name or ""
        else:
            core = "(" + ",".join(fmt(c) for c in n.children) + ")" + (n.label or "")
        if n.length is not None:
            core += f":{n.length:.6g}"
        return core

    return fmt(node) + ";"


def tips(root: Node) -> list[str]:
    return [n.name for n in root.walk() if n.is_tip and n.name]


def _tip_sets(root: Node) -> dict[int, frozenset[str]]:
    out: dict[int, frozenset[str]] = {}

    def rec(n: Node) -> frozenset[str]:
        if n.is_tip:
            s = frozenset([n.name]) if n.name else frozenset()
        else:
            s = frozenset().union(*(rec(c) for c in n.children))
        out[id(n)] = s
        return s

    rec(root)
    return out


def splits(root: Node, with_support: bool = False):
    """Non-trivial bipartitions of the unrooted tree.

    Each is canonicalised as the side that does NOT contain the
    alphabetically first tip, so two trees written with different roots
    still give the same set.
    """
    all_tips = frozenset(tips(root))
    if len(all_tips) < 4:
        return {} if with_support else set()
    reference = min(all_tips)
    sets = _tip_sets(root)
    found: dict[frozenset[str], float | None] = {}
    for n in root.walk():
        if n is root or n.is_tip:
            continue
        side = sets[id(n)]
        if len(side) < 2 or len(all_tips - side) < 2:
            continue
        canon = all_tips - side if reference in side else side
        support = n.support
        prev = found.get(canon)
        if prev is None or (support is not None and support > prev):
            found[canon] = support
    if with_support:
        return found
    return set(found)


def robinson_foulds(a: Node, b: Node) -> dict:
    """Unrooted RF distance, plus the normalised form used for the null test."""
    shared = set(tips(a)) & set(tips(b))
    if len(shared) < 4:
        return {"rf": 0, "nrf": 0.0, "n_tips": len(shared), "comparable": False}
    sa, sb = splits(prune(a, shared)), splits(prune(b, shared))
    rf = len(sa ^ sb)
    denom = len(sa) + len(sb)
    return {
        "rf": rf,
        "nrf": round(rf / denom, 4) if denom else 0.0,
        "n_tips": len(shared),
        "comparable": True,
    }


def prune(root: Node, keep: set[str]) -> Node:
    """Copy of the tree with only `keep` tips, collapsing the leftover nodes."""

    def rec(n: Node) -> Node | None:
        if n.is_tip:
            return Node(name=n.name, length=n.length) if n.name in keep else None
        kids = [k for k in (rec(c) for c in n.children) if k is not None]
        if not kids:
            return None
        if len(kids) == 1:
            kid = kids[0]
            if kid.length is not None and n.length is not None:
                kid.length += n.length
            elif n.length is not None:
                kid.length = n.length
            return kid
        node = Node(label=n.label, length=n.length, children=kids)
        for k in kids:
            k.parent = node
        return node

    out = rec(root)
    if out is None:
        raise NewickError("pruning removed every tip")
    out.length = None
    return out


def clade_support(
    root: Node, group: set[str], outside: set[str], mode: str = "best_support"
) -> dict:
    """Support for a clade holding `group` but none of `outside`.

    Answers the question the confirmation needs: is this set of sequences on
    one side of the tree, away from those others, and how well supported is
    that?

    Among clades of near-identical sequences no individual pairing earns
    bootstrap support, because the alternatives are equally good — so the
    default `mode` reports the best-supported qualifying clade rather than the
    smallest one. `mode="smallest"` gives the tightest grouping instead.
    """
    all_tips = set(tips(root))
    group = group & all_tips
    outside = outside & all_tips
    if len(group) < 2:
        return {"found": False, "support": None, "size": None, "sister": False}
    sets = _tip_sets(root)
    qualifying: list[tuple[int, float | None]] = []

    # consider both sides of every edge: the tree as written may be rooted
    # inside the clade we are asking about
    for n in root.walk():
        side = sets[id(n)]
        for cand in (side, all_tips - side):
            if not group <= cand or cand & outside:
                continue
            if len(cand) >= len(all_tips):
                continue
            # the edge above n defines both sides, so its support serves either
            qualifying.append((len(cand), n.support))

    if not qualifying:
        return {
            "found": False,
            "support": None,
            "size": None,
            "sister": False,
            "smallest_size": None,
        }

    smallest = min(size for size, _ in qualifying)
    if mode == "smallest":
        size, support = min(qualifying, key=lambda x: x[0])
    else:
        size, support = max(qualifying, key=lambda x: (x[1] or -1.0, -x[0]))
    return {
        "found": True,
        "support": support,
        "size": size,
        "sister": smallest == len(group),
        "smallest_size": smallest,
    }


def patristic(root: Node, a: str, b: str) -> float | None:
    """Summed branch lengths between two tips."""
    index = {n.name: n for n in root.walk() if n.is_tip and n.name}
    if a not in index or b not in index:
        return None

    def path_to_root(name: str) -> list[Node]:
        out, cur = [], index[name]
        while cur is not None:
            out.append(cur)
            cur = cur.parent
        return out

    pa, pb = path_to_root(a), path_to_root(b)
    set_b = {id(n): i for i, n in enumerate(pb)}
    total = 0.0
    for i, n in enumerate(pa):
        if id(n) in set_b:
            for m in pa[:i]:
                total += m.length or 0.0
            for m in pb[: set_b[id(n)]]:
                total += m.length or 0.0
            return round(total, 6)
    return None
