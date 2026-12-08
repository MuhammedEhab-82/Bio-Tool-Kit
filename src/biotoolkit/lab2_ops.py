"""Lab 2: transcription, translation, mutations, PCR and digestion.

Adapted from the supplied Lab 2 implementation.  Normal inputs keep exactly the
same return types and behaviour.  Case-insensitive DNA is accepted and unsafe
edge cases (invalid codons, non-positive PCR efficiency) raise ``ValueError``.
"""

from __future__ import annotations

__all__ = [
    "CODON_TABLE",
    "transcribe",
    "translate",
    "classify",
    "pcr_copies",
    "cycles_needed",
    "digest",
    "copy_sequential",
    "copy_doubling",
]

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def transcribe(dna: str) -> str:
    """Return the mRNA transcript of *dna* (T is replaced by U)."""

    return dna.upper().replace("T", "U")


def translate(mrna: str) -> str:
    """Translate *mrna* from the first ATG to the first stop codon.

    ``U`` is treated as ``T``.  When no start codon is present the empty string
    is returned.  A trailing incomplete codon (one or two bases) is ignored,
    exactly as in the supplied implementation.  A complete codon containing an
    invalid character raises ``ValueError``.
    """

    dna = mrna.upper().replace("U", "T")
    start = dna.find("ATG")
    if start == -1:
        return ""

    out: list[str] = []
    for i in range(start, len(dna) - 2, 3):
        codon = dna[i:i + 3]
        if codon not in CODON_TABLE:
            raise ValueError(f"Invalid codon: {codon!r}")
        aa = CODON_TABLE[codon]
        if aa == "*":
            break
        out.append(aa)
    return "".join(out)


def classify(orig: str, mut: str) -> str:
    """Classify a supplied mutation as Silent, Missense, Nonsense or Frameshift.

    The classification logic is unchanged from Lab 2: the translated proteins
    are compared first, then a length change that is not a multiple of three is
    reported as a frameshift.
    """

    po, pm = translate(orig), translate(mut)
    if len(orig) != len(mut) and (len(mut) - len(orig)) % 3 != 0:
        return "Frameshift"
    if po == pm:
        return "Silent"
    if len(pm) < len(po) and po.startswith(pm):
        return "Nonsense"
    return "Missense"


def pcr_copies(cycles: int, efficiency: float = 1.0) -> float:
    """Return the theoretical number of copies after *cycles* PCR cycles."""

    return (1 + efficiency) ** cycles


def cycles_needed(target: float, efficiency: float = 1.0) -> int:
    """Return the smallest cycle count that reaches *target* copies.

    A non-positive efficiency with a target above one would loop forever in the
    original implementation, so it raises ``ValueError`` here.
    """

    if target <= pcr_copies(0, efficiency):
        return 0
    if efficiency <= 0:
        raise ValueError("efficiency must be positive when target > 1")

    n = 0
    while pcr_copies(n, efficiency) < target:
        n += 1
    return n


def digest(seq: str, site: str, cut_offset: int) -> list[str]:
    """Simulate restriction digestion of *seq* by *site*.

    Matching is case-insensitive but the returned fragments preserve the case
    of the original sequence.  ``cut_offset`` is added to each 0-based site
    start to obtain the 0-based cut position.  With no sites the whole sequence
    is returned as a single fragment.
    """

    if not site:
        raise ValueError("site must be a non-empty string")
    if cut_offset < 0:
        raise ValueError("cut_offset must be non-negative")

    haystack = seq.upper()
    needle = site.upper()
    cuts: list[int] = []
    start = haystack.find(needle)
    while start != -1:
        cuts.append(start + cut_offset)
        start = haystack.find(needle, start + 1)

    pieces: list[str] = []
    prev = 0
    for cut in cuts + [len(seq)]:
        pieces.append(seq[prev:cut])
        prev = cut
    return pieces


def copy_sequential(s: str, n: int) -> tuple[list[str], int]:
    """Return ``(copies, operations)`` for the sequential copying strategy."""

    return [s for _ in range(2 ** n)], 2 ** n


def copy_doubling(s: str, n: int) -> tuple[list[str], int]:
    """Return ``(copies, operations)`` for the doubling copying strategy."""

    pool = [s]
    for _ in range(n):
        pool = pool + pool
    return pool, n
