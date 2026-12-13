"""Lab 7: genome rearrangements, reversal sorting and pancake sorting.

Adapted from the supplied Lab 7 implementation.  Reversal endpoints in
``reverse``, ``simple_reversal_sort`` and ``pancake_sort`` are 1-based and
inclusive.  Permutations are expected to contain each integer from 1 to n
exactly once.
"""

from __future__ import annotations

from collections import deque
from concurrent.futures import ProcessPoolExecutor
import os

__all__ = [
    "reverse",
    "simple_reversal_sort",
    "bfs_distances",
    "bfs_distances_parallel",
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
    return tuple(p[: i - 1] + p[i - 1 : j][::-1] + p[j:])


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


def _expand_bfs_frontier(args):
    frontier_chunk, n, prefix_only = args

    neighbors = set()

    for p in frontier_chunk:
        positions = [1] if prefix_only else range(1, n)

        for i in positions:
            for j in range(i + 1, n + 1):
                neighbors.add(reverse(p, i, j))

    return tuple(neighbors)


def bfs_distances_parallel(
    n: int,
    prefix_only: bool = False,
    max_workers: int | None = None,
) -> dict:
    """Return BFS distances using parallel frontier expansion."""

    if n < 0:
        raise ValueError("n must be non-negative")

    ident = tuple(range(1, n + 1))
    dist = {ident: 0}

    frontier = [ident]
    current_distance = 0

    with ProcessPoolExecutor(max_workers=max_workers) as executor:

        worker_count = max_workers if max_workers is not None else (os.cpu_count() or 1)

        while frontier:

            chunk_size = max(
                1,
                (len(frontier) + worker_count - 1) // worker_count,
            )

            tasks = [
                (
                    frontier[i : i + chunk_size],
                    n,
                    prefix_only,
                )
                for i in range(0, len(frontier), chunk_size)
            ]

            next_frontier = []

            results = executor.map(_expand_bfs_frontier, tasks)

            for neighbors in results:
                for permutation in neighbors:

                    if permutation not in dist:
                        dist[permutation] = current_distance + 1
                        next_frontier.append(permutation)

            frontier = next_frontier
            current_distance += 1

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
