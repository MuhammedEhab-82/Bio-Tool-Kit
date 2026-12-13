"""Lab 5: motif profiles, consensus, scoring and greedy/brute-force search.

Adapted from the supplied Lab 5 implementation.  Motif positions used by
``brute_force_motif`` and ``consensus_score`` are 1-based, matching the
original lab.  Sequences are treated case-insensitively.
"""

from __future__ import annotations

from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from math import log2

__all__ = [
    "profile",
    "consensus",
    "score",
    "info_content",
    "consensus_score",
    "windows",
    "greedy_motif_search",
    "brute_force_motif",
    "brute_force_motif_parallel",
]

_ALPHABET = "ACGT"


def _normalise_motifs(sub: list[str]) -> list[str]:
    if not sub:
        raise ValueError("at least one motif sequence is required")
    normalised = [s.upper() for s in sub]
    length = len(normalised[0])
    if length == 0:
        raise ValueError("motif sequences must be non-empty")
    for s in normalised:
        if len(s) != length:
            raise ValueError("all motif sequences must have the same length")
    return normalised


def _validate_search_input(dna: list[str], l: int) -> list[str]:
    if not dna:
        raise ValueError("at least one DNA sequence is required")
    if l <= 0:
        raise ValueError("motif length must be a positive integer")
    normalised = [s.upper() for s in dna]
    for s in normalised:
        if l > len(s):
            raise ValueError(f"motif length {l} exceeds sequence length {len(s)}")
    return normalised


def profile(sub: list[str]) -> dict:
    """Return per-base counts for each column of aligned *sub* sequences.

    The result maps each base in ``ACGT`` to a list of counts whose length is
    the motif length.
    """

    normalised = _normalise_motifs(sub)
    l = len(normalised[0])
    return {
        b: [sum(s[i] == b for s in normalised) for i in range(l)] for b in _ALPHABET
    }


def consensus(sub: list[str]) -> str:
    """Return the consensus string of aligned *sub* sequences.

    Ties are broken by ``Counter.most_common`` insertion order, which is
    deterministic for a given input.
    """

    normalised = _normalise_motifs(sub)
    l = len(normalised[0])
    return "".join(
        Counter(s[i] for s in normalised).most_common(1)[0][0] for i in range(l)
    )


def score(sub: list[str]) -> int:
    """Return the sum of the maximum per-column base counts."""

    normalised = _normalise_motifs(sub)
    p = profile(normalised)
    return sum(max(p[b][i] for b in _ALPHABET) for i in range(len(normalised[0])))


def info_content(counts: list[int]) -> float:
    """Return the information content in bits for one profile column.

    ``counts`` must contain non-negative integers.  An all-zero column returns
    ``0.0``.
    """

    if any(c < 0 for c in counts):
        raise ValueError("counts must be non-negative")
    total = sum(counts)
    if total == 0:
        return 0.0
    return 2 + sum((c / total) * log2(c / total) for c in counts if c > 0)


def consensus_score(dna: list[str], s: list[int], l: int) -> int:
    """Score the 1-based starting positions *s* in *dna* for motif length *l*."""

    if l <= 0:
        raise ValueError("motif length must be a positive integer")
    normalised = [seq.upper() for seq in dna]
    return score([seq[p - 1 : p - 1 + l] for seq, p in zip(normalised, s)])


def windows(s: str, l: int) -> list[str]:
    """Return all length-*l* windows of *s*.

    ``l`` must be positive and no larger than ``len(s)``.
    """

    if l <= 0:
        raise ValueError("motif length must be a positive integer")
    if l > len(s):
        raise ValueError(f"motif length {l} exceeds sequence length {len(s)}")
    return [s[i : i + l] for i in range(len(s) - l + 1)]


def greedy_motif_search(dna: list[str], l: int) -> list[str]:
    """Return one greedy motif per sequence, starting from the best pair.

    The algorithm is unchanged from Lab 5.  At least two sequences are
    required.
    """

    normalised = _validate_search_input(dna, l)
    if len(normalised) < 2:
        raise ValueError("greedy motif search requires at least two sequences")

    best_pair = max(
        ((a, b) for a in windows(normalised[0], l) for b in windows(normalised[1], l)),
        key=lambda ab: score(list(ab)),
    )
    chosen = list(best_pair)
    for s in normalised[2:]:
        chosen.append(max(windows(s, l), key=lambda w: score(chosen + [w])))
    return chosen


def brute_force_motif(dna: list[str], l: int) -> tuple:
    """Exhaustively find the best 1-based motif positions and their score.

    Returns ``(positions, score)`` exactly like the supplied implementation.
    """

    normalised = _validate_search_input(dna, l)
    best = None
    best_score = -1
    for starts in product(*[range(1, len(s) - l + 2) for s in normalised]):
        current = consensus_score(normalised, starts, l)
        if current > best_score:
            best, best_score = starts, current
    return best, best_score


def _motif_worker(args):
    """Search motif combinations assigned to one first-sequence position."""

    normalised, l, first_position = args

    best_starts = None
    best_score = -1

    remaining_ranges = [range(1, len(seq) - l + 2) for seq in normalised[1:]]

    for rest in product(*remaining_ranges):
        starts = (first_position,) + rest
        current = consensus_score(normalised, starts, l)

        if current > best_score:
            best_starts = starts
            best_score = current

    return best_starts, best_score


def brute_force_motif_parallel(
    dna: list[str],
    l: int,
    max_workers: int | None = None,
) -> tuple:
    """Parallel exhaustive motif search with original tie-breaking."""

    normalised = _validate_search_input(dna, l)

    first_positions = range(1, len(normalised[0]) - l + 2)

    tasks = [(normalised, l, position) for position in first_positions]

    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        results = list(executor.map(_motif_worker, tasks))

    best = None
    best_score = -1

    # executor.map preserves input order, so strict comparison
    # preserves the original itertools.product tie-breaking.
    for starts, current_score in results:
        if current_score > best_score:
            best = starts
            best_score = current_score

    return best, best_score
