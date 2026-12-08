"""Lab 6: median string search, brute force and branch and bound.

Adapted from the supplied Lab 6 implementation.  Positions returned by
``nearest_windows`` are 1-based.  Sequences are treated case-insensitively.
"""

from __future__ import annotations

from itertools import product

__all__ = [
    "ALPHABET",
    "hamming",
    "total_distance",
    "brute_force_median",
    "nearest_windows",
    "median_string_bb",
]

ALPHABET = "ACGT"


def _validate_search_input(dna: list[str], l: int) -> list[str]:
    if not dna:
        raise ValueError("at least one DNA sequence is required")
    if l <= 0:
        raise ValueError("motif length must be a positive integer")
    normalised = [s.upper() for s in dna]
    for s in normalised:
        if l > len(s):
            raise ValueError(
                f"motif length {l} exceeds sequence length {len(s)}"
            )
    return normalised


def hamming(a: str, b: str) -> int:
    """Return the Hamming distance between *a* and *b*.

    As in the supplied implementation, only aligned characters are compared;
    trailing characters of the longer string are ignored.
    """

    return sum(x != y for x, y in zip(a, b))


def total_distance(w: str, dna: list[str]) -> int:
    """Return the sum of the minimum Hamming distances from *w* to *dna*."""

    normalised = [s.upper() for s in dna]
    if not normalised:
        raise ValueError("at least one DNA sequence is required")
    l = len(w)
    if l <= 0:
        raise ValueError("motif length must be a positive integer")
    for s in normalised:
        if l > len(s):
            raise ValueError(f"motif length {l} exceeds sequence length {len(s)}")

    word = w.upper()
    return sum(
        min(hamming(word, s[i:i + l]) for i in range(len(s) - l + 1))
        for s in normalised
    )


def brute_force_median(dna: list[str], l: int) -> tuple[str, int]:
    """Return the lexicographically first minimum-distance *l*-mer and score."""

    normalised = _validate_search_input(dna, l)
    best = min(
        ("".join(w) for w in product(ALPHABET, repeat=l)),
        key=lambda w: total_distance(w, normalised),
    )
    return best, total_distance(best, normalised)


def nearest_windows(v: str, dna: list[str]) -> list[int]:
    """Return the 1-based position of the nearest window to *v* in each sequence."""

    l = len(v)
    if l <= 0:
        raise ValueError("motif length must be a positive integer")
    normalised = [s.upper() for s in dna]
    if not normalised:
        raise ValueError("at least one DNA sequence is required")
    for s in normalised:
        if l > len(s):
            raise ValueError(f"motif length {l} exceeds sequence length {len(s)}")

    word = v.upper()
    out: list[int] = []
    for s in normalised:
        d = [hamming(word, s[i:i + l]) for i in range(len(s) - l + 1)]
        out.append(d.index(min(d)) + 1)
    return out


def median_string_bb(dna: list[str], l: int) -> tuple:
    """Return the median string found by branch and bound.

    Returns ``(median, distance, visited_nodes, leaves)`` exactly like the
    supplied implementation.
    """

    normalised = _validate_search_input(dna, l)
    best: list = [None, float("inf")]
    visited = [0]
    leaves = [0]

    def visit(prefix: str) -> None:
        visited[0] += 1
        if prefix and total_distance(prefix, normalised) >= best[1]:
            return
        if len(prefix) == l:
            leaves[0] += 1
            best[0], best[1] = prefix, total_distance(prefix, normalised)
            return
        for c in ALPHABET:
            visit(prefix + c)

    visit("")
    return best[0], best[1], visited[0], leaves[0]
