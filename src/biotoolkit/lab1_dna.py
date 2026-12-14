"""Lab 1: DNA sequence primitives.

This module adapts the supplied Lab 1 implementation.  The public behaviour of
the original functions is preserved for valid uppercase DNA.  Case-insensitive
input is accepted and invalid DNA characters are reported with ``ValueError``.

Indexing convention: ``find_sites`` returns 0-based start offsets.
"""

from __future__ import annotations

__all__ = [
    "COMPLEMENT",
    "complement",
    "reverse_complement",
    "gc_content",
    "hydrogen_bonds",
    "is_palindromic_site",
    "find_sites",
    "most_gc_rich_window",
    "parse_fasta",
    "storage_mb",
]

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}

_VALID_DNA = frozenset(COMPLEMENT)


def _normalise_dna(seq: str) -> str:
    """Upper-case *seq* and reject characters outside A/C/G/T."""

    upper = seq.upper()
    for ch in upper:
        if ch not in _VALID_DNA:
            raise ValueError(f"Invalid DNA character: {ch!r}")
    return upper


def complement(seq: str) -> str:
    """Return the Watson-Crick complement of *seq*.

    The input is case-insensitive.  A ``ValueError`` is raised for any
    character other than A, C, G or T.  The empty string maps to ``""``.
    """

    upper = _normalise_dna(seq)
    return "".join(COMPLEMENT[ch] for ch in upper)


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of *seq* (case-insensitive)."""

    return complement(seq)[::-1]


def gc_content(seq: str) -> float:
    """Return the fraction of C/G bases in *seq*.

    Non-ACGT characters are ignored for counting.  An empty sequence returns
    ``0.0`` instead of dividing by zero.
    """

    if not seq:
        return 0.0
    upper = seq.upper()
    count = sum(1 for ch in upper if ch in "CG")
    return count / len(upper)


def hydrogen_bonds(seq: str) -> int:
    """Return the number of hydrogen bonds in a double-stranded *seq*.

    A-T pairs contribute 2 bonds and C-G pairs contribute 3 bonds.  Invalid
    characters raise ``ValueError``.
    """

    upper = _normalise_dna(seq)
    count = 0
    for ch in upper:
        if ch in "AT":
            count += 2
        else:  # C or G
            count += 3
    return count


def is_palindromic_site(seq: str) -> bool:
    """Return ``True`` when *seq* equals its own reverse complement."""

    return seq.upper() == reverse_complement(seq)


def find_sites(seq: str, site: str) -> list[int]:
    """Return 1-based biological positions of every occurrence of *site* in *seq*.

    Matching is case-insensitive and overlapping occurrences are reported.
    An empty *site* raises ``ValueError``.
    """

    if not site:
        raise ValueError("site must be a non-empty string")

    haystack = seq.upper()
    needle = site.upper()
    positions: list[int] = []

    for i in range(len(haystack)):
        j = 0
        while j < len(needle) and i + j < len(haystack) and needle[j] == haystack[i + j]:
            j += 1
        if j == len(needle):
            positions.append(i + 1)

    return positions


def most_gc_rich_window(seq: str, window: int) -> tuple[int, str, float]:
    """Return ``(start, window_sequence, gc_fraction)`` for the most GC-rich window.

    ``start`` is a 0-based offset.  Ties are resolved by choosing the earliest
    window.  ``window`` must be a positive integer no larger than ``len(seq)``.
    """

    if not isinstance(window, int) or isinstance(window, bool):
        raise ValueError("window must be an integer")
    if window <= 0:
        raise ValueError("window must be a positive integer")
    if window > len(seq):
        raise ValueError(
            f"window ({window}) exceeds sequence length ({len(seq)})"
        )

    upper = seq.upper()
    best_start = 0
    best_count = -1

    for start in range(len(upper) - window + 1):
        count = sum(1 for ch in upper[start:start + window] if ch in "CG")
        if count > best_count:
            best_count = count
            best_start = start

    best_sequence = upper[best_start:best_start + window]
    return best_start, best_sequence, best_count / window


def parse_fasta(text: str) -> dict[str, str]:
    """Parse FASTA *text* into a dictionary mapping record names to sequences.

    The record name is the first whitespace-delimited token of the header.
    Sequence lines are concatenated and upper-cased. Blank lines are ignored.
    The returned dictionary preserves FASTA record order. Duplicate record
    names follow dictionary semantics: the last occurrence replaces the earlier one.
    A missing header or sequence data before the first header raises ``ValueError``.
    """

    records: dict[str, str] = {}
    name: str | None = None
    chunks: list[str] = []

    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records[name] = "".join(chunks).upper()
            header = line[1:].strip()
            parts = header.split()
            name = parts[0] if parts else ""
            chunks = []
        else:
            if name is None:
                raise ValueError(
                    "Invalid FASTA: sequence data found before the first header"
                )
            chunks.append("".join(line.split()))

    if name is not None:
        records[name] = "".join(chunks).upper()

    if not records:
        raise ValueError("Invalid FASTA: no records found")

    return records


def storage_mb(seq: str) -> float:
    """Return the storage size of *seq* in MiB (1 byte per character).

    The original lab does not define this helper; this implementation uses the
    conventional 1024 * 1024 byte definition of a mebibyte.
    """

    return len(seq) / (1024 * 1024)
