"""Lab 7: genome rearrangements, reversal sorting and pancake sorting.

Adapted from the supplied Lab 7 implementation.  Reversal endpoints in
``reverse``, ``simple_reversal_sort`` and ``pancake_sort`` are 1-based and
inclusive.  Permutations are expected to contain each integer from 1 to n
exactly once.
"""

from __future__ import annotations

from collections import deque

__all__ = [
    "reverse",
    "simple_reversal_sort",
    "bfs_distances",
    "pancake_sort",
]


def _validate_permutation(p) -> tuple:
    perm = tuple(p)
    if sorted(perm) != list(range(1, len(perm) + 1)):
        raise ValueError(
            "permutation must contain each integer from 1 to n exactly once"
        )
    return perm


def reverse(p, i: int, j: int):
    """Reverse the 1-based inclusive segment ``p[i..j]`` and return a tuple."""

    p = list(p)
    return tuple(p[:i - 1] + p[i - 1:j][::-1] + p[j:])


def simple_reversal_sort(p) -> list:
    """Sort *p* by repeatedly placing the next smallest value in position.

    Returns a list of ``((i, j), permutation)`` steps, preserving the supplied
    implementation's exact output structure.
    """

    p = _validate_permutation(p)
    steps: list = []
    for k in range(1, len(p) + 1):
        if p[k - 1] != k:
            j = p.index(k) + 1
            p = reverse(p, k, j)
            steps.append(((k, j), p))
    return steps


def bfs_distances(n: int, prefix_only: bool = False) -> dict:
    """Return BFS distances from the identity to every reachable permutation.

    With ``prefix_only=True`` only reversals starting at position 1 are used.
    """

    if n < 0:
        raise ValueError("n must be non-negative")

    ident = tuple(range(1, n + 1))
    dist = {ident: 0}
    q = deque([ident])
    while q:
        p = q.popleft()
        for i in ([1] if prefix_only else range(1, n)):
            for j in range(i + 1, n + 1):
                r = reverse(p, i, j)
                if r not in dist:
                    dist[r] = dist[p] + 1
                    q.append(r)
    return dist


def pancake_sort(p) -> list:
    """Return the list of 1-based prefix-flip sizes that sorts *p*."""

    p = _validate_permutation(p)
    flips: list[int] = []
    for size in range(len(p), 1, -1):
        m = p.index(size) + 1
        if m == size:
            continue
        if m != 1:
            p = reverse(p, 1, m)
            flips.append(m)
        p = reverse(p, 1, size)
        flips.append(size)
    return flips
