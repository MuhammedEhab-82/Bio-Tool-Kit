"""Lab 3: partial digest problem, brute-force solver.

Distances are represented by collections.Counter so that
multiplicities are preserved.
"""

from __future__ import annotations

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations

__all__ = [
    "delta_multiset",
    "n_from_len",
    "brute_force_pdp",
    "brute_force_pdp_parallel",
    "mirror",
]


def delta_multiset(X: list[int]) -> Counter:
    """Return the multiset of pairwise absolute differences of X."""

    return Counter(abs(a - b) for a, b in combinations(X, 2))


def n_from_len(m: int):
    """Return n such that n * (n - 1) // 2 == m, or None."""

    n = round((1 + (1 + 8 * m) ** 0.5) / 2)
    return n if n * (n - 1) // 2 == m else None


def brute_force_pdp(L: list[int]) -> list[list[int]]:
    """Original sequential brute-force PDP implementation."""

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


def _pdp_worker(args):
    """Check all combinations belonging to one fixed first candidate."""

    first, remaining, inner_size, w, target = args

    solutions = []

    for rest in combinations(remaining, inner_size):
        points = sorted((0, w, first) + rest)

        if delta_multiset(points) == target:
            solutions.append(points)

    return solutions


def brute_force_pdp_parallel(
    L: list[int],
    max_workers: int | None = None,
) -> list[list[int]]:
    """Parallel version of brute-force PDP."""

    if not L:
        return []

    L = sorted(L)
    w = max(L)
    target = Counter(L)
    n = n_from_len(len(L))

    if n is None:
        return []

    inner_size = n - 2
    cand = sorted(v for v in set(L) if v < w)

    # The original algorithm has only one possible point set
    # when n == 2.
    if inner_size == 0:
        points = [0, w]
        return [points] if delta_multiset(points) == target else []

    tasks = [
        (
            cand[i],
            cand[i + 1 :],
            inner_size - 1,
            w,
            target,
        )
        for i in range(len(cand))
        if len(cand) - i - 1 >= inner_size - 1
    ]

    if not tasks:
        return []

    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        results = executor.map(_pdp_worker, tasks)

        solutions = [
            solution for worker_solutions in results for solution in worker_solutions
        ]

    solutions.sort()
    return solutions


def mirror(X: list[int]) -> list[int]:
    """Return the mirrored point set {max(X) - x for x in X}, sorted."""

    if not X:
        return []

    w = max(X)
    return sorted(w - x for x in X)
