"""Lab 4: partial digest by branch and bound, plus SPDP.

Adapted from the supplied Lab 4 implementation.  The recursive ``place``
routine and the SPDP product-based search are preserved.  Solutions are sorted
canonically for deterministic reports.
"""

from __future__ import annotations

from collections import Counter
from itertools import product

__all__ = [
    "distances",
    "partial_digest",
    "place",
    "spdp",
]


def distances(y: int, X: list[int]) -> Counter:
    """Return the multiset of distances from *y* to every point in *X*."""

    return Counter(abs(y - x) for x in X)


def partial_digest(L: list[int]) -> tuple[list[list[int]], dict]:
    """Reconstruct point sets from distance multiset *L* by branch and bound.

    Returns ``(solutions, stats)`` where ``stats`` contains the ``calls`` and
    ``tested`` work counters.  An empty *L* returns no solutions and zero
    counters instead of raising.
    """

    if not L:
        return [], {"calls": 0, "tested": 0}

    L = Counter(L)
    w = max(L)
    L[w] -= 1
    if L[w] == 0:
        del L[w]

    sols: list[list[int]] = []
    stats = {"calls": 0, "tested": 0}
    place(L, [0, w], w, sols, stats)
    sols.sort()
    return sols, stats


def place(L: Counter, X: list[int], w: int, sols: list[list[int]], stats: dict) -> None:
    """Recursive helper for :func:`partial_digest`.

    This is the exact branch-and-bound routine from the supplied lab.  It
    mutates *sols* and *stats* in place and returns ``None``.
    """

    stats["calls"] += 1
    if not L:
        sols.append(sorted(X))
        return

    y = max(L)
    for c in sorted({y, w - y}, reverse=True):
        stats["tested"] += 1
        d = distances(c, X)
        if all(L[k] >= v for k, v in d.items()):
            place(L - d, X + [c], w, sols, stats)


def spdp(gamma: list[int], lam: list[int]) -> tuple:
    """Solve the simplified partial digest problem (SPDP).

    *gamma* is the first row of the distance matrix and *lam* is the multiset
    of consecutive fragment lengths.  Returns ``(w, pairs, solutions)`` exactly
    like the supplied implementation; *solutions* is sorted canonically.
    """

    if len(gamma) < 2:
        raise ValueError("gamma must contain at least two distances")

    g = sorted(gamma)
    N = len(g) // 2
    w = g[0] + g[-1]
    pairs = [(g[i], g[-1 - i]) for i in range(N)]

    out: list[list[int]] = []
    for ch in product(*pairs):
        pts = sorted((0, w, *ch))
        if Counter(b - a for a, b in zip(pts, pts[1:])) == Counter(lam):
            out.append(pts)

    out.sort()
    return w, pairs, out
