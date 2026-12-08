"""Lab 3: partial digest problem, brute-force solver.

Adapted from the supplied Lab 3 implementation.  Distances are represented by
``collections.Counter`` so that multiplicities are preserved.
"""

from __future__ import annotations

from collections import Counter
from itertools import combinations

__all__ = [
    "delta_multiset",
    "n_from_len",
    "brute_force_pdp",
    "mirror",
]


def delta_multiset(X: list[int]) -> Counter:
    """Return the multiset of pairwise absolute differences of *X*."""

    return Counter(abs(a - b) for a, b in combinations(X, 2))


def n_from_len(m: int):
    """Return *n* such that ``n * (n - 1) // 2 == m``, or ``None``."""

    n = round((1 + (1 + 8 * m) ** 0.5) / 2)
    return n if n * (n - 1) // 2 == m else None


def brute_force_pdp(L: list[int]) -> list[list[int]]:
    """Enumerate all point sets whose pairwise distance multiset is *L*.

    Solutions always contain 0 and ``max(L)``, are sorted ascending, and the
    returned list is sorted canonically.  An empty distance multiset yields an
    empty solution list.
    """

    if not L:
        return []

    L = sorted(L)
    w = max(L)
    target = Counter(L)
    n = n_from_len(len(L))
    if n is None:
        return []

    cand = sorted(v for v in set(L) if v < w)
    solutions = [
        sorted((0, w) + inner)
        for inner in combinations(cand, n - 2)
        if delta_multiset(sorted((0, w) + inner)) == target
    ]
    solutions.sort()
    return solutions


def mirror(X: list[int]) -> list[int]:
    """Return the mirrored point set ``{max(X) - x for x in X}``, sorted."""

    if not X:
        return []
    w = max(X)
    return sorted(w - x for x in X)
