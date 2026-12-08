"""BioKit end-to-end six-stage pipeline.

The pipeline is the single source of truth used by both the REPL and the CLI.
It is deterministic, contains no timestamps or absolute paths, and returns the
complete report as a string.  Algorithm logic lives in the ``lab*`` modules;
this file only orchestrates and formats.
"""

from __future__ import annotations

from pathlib import Path
from typing import Iterable, Optional

from .lab1_dna import (
    find_sites,
    gc_content,
    parse_fasta,
    storage_mb,
)
from .lab2_ops import digest
from .lab3_pdp_brute import (
    brute_force_pdp,
    delta_multiset,
    mirror,
    n_from_len,
)
from .lab4_pdp_bb import partial_digest
from .lab5_motif_score import (
    brute_force_motif,
    consensus,
    greedy_motif_search,
    score,
)
from .lab6_motif_search import median_string_bb
from .lab7_rearrangements import (
    bfs_distances,
    pancake_sort,
    simple_reversal_sort,
)

__all__ = [
    "SECTION_HEADERS",
    "run_pipeline",
    "run_pipeline_from_files",
    "write_report",
    "read_text",
    "parse_permutation_text",
    "read_sequences_file",
]

SECTION_HEADERS = (
    "[Stage 1] FASTA Summary",
    "[Stage 2] Restriction Sites",
    "[Stage 3] Digest Simulation",
    "[Stage 4] Partial Digest Reconstruction",
    "[Stage 5] Motif Analysis",
    "[Stage 6] Rearrangement Analysis",
)

# Safety limits keep the exhaustive stages usable on small teaching inputs.
# They are general complexity guards, not input-specific shortcuts.
BFS_LIMIT = 8
PDP_BRUTE_LIMIT = 8


def _join_ints(values: Iterable[int]) -> str:
    items = list(values)
    return ", ".join(str(v) for v in items) if items else "(none)"


def _format_point_list(points: Iterable[int]) -> str:
    items = list(points)
    return "[" + ", ".join(str(v) for v in items) + "]"


def _format_tuple(values: Iterable) -> str:
    items = list(values)
    if len(items) == 1:
        return f"({items[0]},)"
    return "(" + ", ".join(str(v) for v in items) + ")"


def _unique_solutions(solutions: Iterable[Iterable[int]]) -> list[tuple]:
    return sorted({tuple(s) for s in solutions})


def _data_dirs() -> list[Path]:
    """Return candidate ``data`` directories, most local first."""

    candidates = [Path.cwd() / "data"]
    try:
        candidates.append(Path(__file__).resolve().parents[2] / "data")
    except IndexError:  # pragma: no cover - defensive
        pass
    return candidates


def _data_file(name: str) -> Path:
    """Return the first existing candidate data file named *name*."""

    candidates = _data_dirs()
    for directory in candidates:
        candidate = directory / name
        if candidate.is_file():
            return candidate
    return candidates[-1] / name


def read_text(path: str | Path) -> str:
    """Read a UTF-8 text file with universal newline handling."""

    with open(path, "r", encoding="utf-8") as handle:
        return handle.read()


def read_sequences_file(path: str | Path) -> list[str]:
    """Read one upper-case DNA sequence per non-empty line.

    Lines whose first non-space character is ``#`` are treated as comments.
    """

    sequences: list[str] = []
    for raw_line in read_text(path).splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        sequences.append("".join(line.split()).upper())
    return sequences


def parse_permutation_text(text: str) -> list[int]:
    """Parse a permutation from comma/space separated integers."""

    tokens = (
        text.replace(",", " ")
        .replace("[", " ")
        .replace("]", " ")
        .split()
    )
    if not tokens:
        raise ValueError("permutation is empty")
    try:
        return [int(token) for token in tokens]
    except ValueError as exc:
        raise ValueError(
            "permutation must contain integers separated by spaces or commas"
        ) from exc


def _read_default_permutation() -> list[int]:
    path = _data_file("permutation.txt")
    if not path.is_file():
        raise FileNotFoundError("data/permutation.txt not found")
    return parse_permutation_text(read_text(path))


def _read_motif_example() -> list[str]:
    path = _data_file("motif_example.txt")
    if not path.is_file():
        raise FileNotFoundError("data/motif_example.txt not found")
    sequences = read_sequences_file(path)
    if not sequences:
        raise ValueError("data/motif_example.txt contains no sequences")
    return sequences


def run_pipeline(
    fasta_text,
    enzyme,
    cut_offset=1,
    motif_len=4,
    window=20,
    permutation=None,
    input_label="input.fasta",
) -> str:
    """Run the six-stage BioKit pipeline and return the complete report.

    Parameters
    ----------
    fasta_text:
        Raw FASTA text.  Invalid text is reported gracefully, not raised.
    enzyme:
        Restriction recognition site (for example ``"GAATTC"``).
    cut_offset:
        Offset added to each 0-based site start to obtain the cut position.
    motif_len:
        Motif length used in Stage 5.
    window:
        Reserved window size reported in the header.
    permutation:
        Optional list (or text) of integers for Stage 6.  When ``None`` the
        pipeline uses ``data/permutation.txt``.
    input_label:
        Label shown in the report.  Callers should pass a base name, never an
        absolute path.

    Returns
    -------
    str
        A newline-terminated report whose six sections always appear in the
        same order.
    """

    lines: list[str] = []
    lines.append("BioKit Integrated Bioinformatics Toolkit - Pipeline Report")
    lines.append(f"Input: {input_label}")
    lines.append(f"Enzyme: {enzyme if enzyme else '(none)'}")
    lines.append(f"Cut offset: {cut_offset}")
    lines.append(f"Motif length: {motif_len}")
    lines.append(f"Window: {window}")
    lines.append("")

    # ------------------------------------------------------------------
    # Stage 1: FASTA summary
    # ------------------------------------------------------------------
    lines.append(SECTION_HEADERS[0])
    records: list[tuple[str, str]] = []
    try:
        records = parse_fasta(fasta_text)
        lines.append(f"Records: {len(records)}")
        for name, seq in records:
            lines.append(
                f"  {name}: length={len(seq)}, "
                f"gc={gc_content(seq):.3f}, "
                f"storage_mb={storage_mb(seq):.6f}"
            )
    except Exception as exc:  # invalid FASTA must not crash the report
        lines.append(f"Error: {exc}")
        lines.append("Records: 0")
    lines.append("")

    # ------------------------------------------------------------------
    # Stage 2: restriction sites
    # ------------------------------------------------------------------
    lines.append(SECTION_HEADERS[1])
    site_maps: list[tuple[str, list[int]]] = []
    if not enzyme:
        lines.append("Skipped: enzyme is empty.")
    elif not records:
        lines.append("Skipped: no FASTA records available.")
    else:
        lines.append(f"Enzyme: {enzyme}")
        for name, seq in records:
            try:
                positions = [i + 1 for i in find_sites(seq, enzyme)]
            except Exception as exc:
                lines.append(f"  {name}: error: {exc}")
                positions = []
            site_maps.append((name, positions))
            lines.append(
                f"  {name}: {len(positions)} site(s); "
                f"1-based positions: {_join_ints(positions)}"
            )
    lines.append("")

    # ------------------------------------------------------------------
    # Stage 3: digest simulation
    # ------------------------------------------------------------------
    lines.append(SECTION_HEADERS[2])
    if not enzyme:
        lines.append("Skipped: enzyme is empty.")
    elif not records:
        lines.append("Skipped: no FASTA records available.")
    else:
        lines.append(f"Cut offset: {cut_offset}")
        for name, seq in records:
            try:
                pieces = digest(seq, enzyme, cut_offset)
                lengths = [len(piece) for piece in pieces]
                lines.append(
                    f"  {name}: {len(pieces)} fragment(s); "
                    f"lengths: {_join_ints(lengths)}"
                )
            except Exception as exc:
                lines.append(f"  {name}: error: {exc}")
    lines.append("")

    # ------------------------------------------------------------------
    # Stage 4: partial digest reconstruction
    # ------------------------------------------------------------------
    lines.append(SECTION_HEADERS[3])
    if not records:
        lines.append("Skipped: no FASTA records available.")
    elif not enzyme:
        lines.append("Skipped: enzyme is empty.")
    else:
        for (name, _seq), (_site_name, positions) in zip(records, site_maps):
            points = sorted({0, *positions})
            lines.append(f"  {name}:")

            if len(points) < 2:
                lines.append("    Skipped: fewer than two coordinate points.")
                continue

            multiset = sorted(delta_multiset(points).elements())
            lines.append(f"    points X: {_join_ints(points)}")
            lines.append(
                "    distance multiset L: "
                + (_join_ints(multiset) if multiset else "(empty)")
            )
            n_value = n_from_len(len(multiset))
            lines.append(f"    n from |L|: {n_value if n_value is not None else 'None'}")

            if len(points) > PDP_BRUTE_LIMIT:
                brute_solutions: list[list[int]] = []
                lines.append(
                    f"    brute-force solutions: skipped "
                    f"(|X|={len(points)} > {PDP_BRUTE_LIMIT})"
                )
            else:
                try:
                    brute_solutions = brute_force_pdp(multiset)
                    lines.append(
                        f"    brute-force solutions: {len(brute_solutions)}"
                    )
                    for solution in brute_solutions:
                        lines.append(f"      {_format_point_list(solution)}")
                except Exception as exc:
                    brute_solutions = []
                    lines.append(f"    brute-force solutions: error: {exc}")

            try:
                partial_solutions, stats = partial_digest(multiset)
                lines.append(
                    f"    partial-digest solutions: {len(partial_solutions)}"
                )
                for solution in partial_solutions:
                    lines.append(f"      {_format_point_list(solution)}")
                lines.append(
                    f"    work counters: calls={stats['calls']}, "
                    f"tested={stats['tested']}"
                )
            except Exception as exc:
                partial_solutions = []
                stats = {"calls": 0, "tested": 0}
                lines.append(f"    partial-digest solutions: error: {exc}")
                lines.append(
                    f"    work counters: calls={stats['calls']}, "
                    f"tested={stats['tested']}"
                )

            all_solutions = _unique_solutions(
                list(brute_solutions) + list(partial_solutions)
            )
            solution_set = set(all_solutions)
            lines.append("    mirror relationships:")
            if not all_solutions:
                lines.append("      (none)")
            else:
                emitted: set[tuple] = set()
                for solution in all_solutions:
                    original = tuple(solution)
                    mirrored = tuple(mirror(solution))
                    key = min(original, mirrored)
                    if key in emitted:
                        continue
                    emitted.add(key)
                    if mirrored == original:
                        lines.append(
                            f"      {_format_point_list(solution)} <-> itself "
                            "(palindromic coordinate set)"
                        )
                    elif mirrored in solution_set:
                        lines.append(
                            f"      {_format_point_list(solution)} <-> "
                            f"{_format_point_list(mirrored)} (both present)"
                        )
                    else:
                        lines.append(
                            f"      {_format_point_list(solution)} <-> "
                            f"{_format_point_list(mirrored)} (mirror absent)"
                        )

            original_tuple = tuple(points)
            lines.append(
                "    original X recovered by brute force: "
                + ("yes" if original_tuple in {tuple(s) for s in brute_solutions} else "no")
            )
            lines.append(
                "    original X recovered by partial digest: "
                + ("yes" if original_tuple in {tuple(s) for s in partial_solutions} else "no")
            )
    lines.append("")

    # ------------------------------------------------------------------
    # Stage 5: motif analysis
    # ------------------------------------------------------------------
    lines.append(SECTION_HEADERS[4])
    motif_dna: list[str] = []
    motif_source = ""
    motif_problem = ""

    if len(records) >= 2:
        motif_dna = [seq for _name, seq in records]
        motif_source = "FASTA records"
    else:
        try:
            motif_dna = _read_motif_example()
            motif_source = "data/motif_example.txt"
        except Exception as exc:
            motif_problem = str(exc)

    if not motif_dna:
        lines.append(f"Skipped: no motif sequences available ({motif_problem}).")
    else:
        lines.append(f"Source: {motif_source}")
        lines.append(f"Motif length: {motif_len}")
        lines.append(f"Sequences: {len(motif_dna)}")
        for index, seq in enumerate(motif_dna, start=1):
            lines.append(f"  sequence {index}: {seq}")

        shortest = min(len(seq) for seq in motif_dna)
        if motif_len <= 0:
            lines.append(
                f"Skipped: motif length must be positive (got {motif_len})."
            )
        elif motif_len > shortest:
            lines.append(
                f"Skipped: motif length {motif_len} exceeds shortest "
                f"sequence length {shortest}."
            )
        else:
            if len(motif_dna) >= 2:
                try:
                    greedy = greedy_motif_search(motif_dna, motif_len)
                    lines.append(f"Greedy motifs: {', '.join(greedy)}")
                    lines.append(f"Greedy consensus: {consensus(greedy)}")
                    lines.append(f"Greedy score: {score(greedy)}")
                except Exception as exc:
                    lines.append(f"Greedy motif search: error: {exc}")
            else:
                lines.append("Greedy motifs: skipped (fewer than two sequences)")

            try:
                positions, best_score = brute_force_motif(motif_dna, motif_len)
                lines.append(
                    f"Brute-force best positions (1-based): {_format_tuple(positions)}"
                )
                lines.append(f"Brute-force score: {best_score}")
                space = 1
                for seq in motif_dna:
                    space *= len(seq) - motif_len + 1
                lines.append(f"Brute-force search space: {space}")
            except Exception as exc:
                lines.append(f"Brute-force motif search: error: {exc}")

            try:
                median, distance, visited, leaves = median_string_bb(
                    motif_dna, motif_len
                )
                lines.append(f"Median string: {median}")
                lines.append(f"Median string distance: {distance}")
                lines.append(f"Median string visited nodes: {visited}")
                lines.append(f"Median string leaves: {leaves}")
            except Exception as exc:
                lines.append(f"Median string search: error: {exc}")
    lines.append("")

    # ------------------------------------------------------------------
    # Stage 6: rearrangement analysis
    # ------------------------------------------------------------------
    lines.append(SECTION_HEADERS[5])
    perm = permutation
    explicit_problem = False
    if isinstance(perm, str):
        try:
            perm = parse_permutation_text(perm)
        except Exception as exc:
            lines.append(f"Error: {exc}")
            perm = None
            explicit_problem = True

    if perm is None and not explicit_problem:
        try:
            perm = _read_default_permutation()
        except Exception:
            lines.append(
                "Skipped: no permutation provided and data/permutation.txt "
                "could not be read."
            )
            perm = None

    if perm is not None:
        try:
            perm = list(perm)
        except Exception as exc:
            lines.append(f"Error: invalid permutation value: {exc}")
            perm = None

    if perm is not None:
        if not perm:
            lines.append("Skipped: permutation is empty.")
        else:
            lines.append(f"Permutation: {_join_ints(perm)}")
            n = len(perm)
            try:
                valid = sorted(perm) == list(range(1, n + 1))
            except TypeError:
                valid = False
            if not valid:
                lines.append(
                    "Error: permutation must contain each integer from 1 to n "
                    "exactly once."
                )
            else:
                exact: Optional[int] = None
                if n <= BFS_LIMIT:
                    distances = bfs_distances(n)
                    exact = distances.get(tuple(perm))
                    lines.append(
                        "Exact reversal distance (BFS): "
                        + (str(exact) if exact is not None else "unknown")
                    )
                    lines.append(f"BFS states: {len(distances)}")
                    lines.append(
                        f"BFS diameter: {max(distances.values()) if distances else 0}"
                    )
                else:
                    lines.append(
                        f"Exact reversal distance (BFS): skipped "
                        f"(n={n} > {BFS_LIMIT})"
                    )

                steps = simple_reversal_sort(perm)
                lines.append(
                    f"Simple reversal sort: {len(steps)} reversal(s)"
                )
                for (i, j), state in steps:
                    lines.append(f"  reverse({i}, {j}) -> {_format_tuple(state)}")

                flips = pancake_sort(perm)
                lines.append(f"Pancake sort: {len(flips)} flip(s)")
                lines.append(
                    "  flips: " + (_join_ints(flips) if flips else "(none)")
                )

                if exact is not None and exact > 0:
                    lines.append(
                        "Approximation ratio (simple reversal sort / exact): "
                        f"{len(steps) / exact:.3f}"
                    )
                    lines.append(
                        "Approximation ratio (pancake sort / exact): "
                        f"{len(flips) / exact:.3f}"
                    )
                elif exact == 0:
                    lines.append(
                        "Approximation ratio (simple reversal sort / exact): 1.000"
                    )
                    lines.append(
                        "Approximation ratio (pancake sort / exact): 1.000"
                    )
                else:
                    lines.append(
                        "Approximation ratio: n/a (exact distance unavailable)"
                    )

    return "\n".join(lines) + "\n"


def run_pipeline_from_files(
    fasta_path,
    enzyme,
    cut_offset=1,
    motif_len=4,
    window=20,
    permutation_path=None,
    input_label=None,
) -> str:
    """Read input files and call :func:`run_pipeline`.

    ``permutation_path`` may be a real file path or an inline permutation such
    as ``"3 1 4 2"``.  The input label defaults to the FASTA base name so that
    the report never contains an absolute path.
    """

    fasta_text = read_text(fasta_path)

    permutation = None
    if permutation_path is not None:
        candidate = Path(str(permutation_path))
        if candidate.is_file():
            permutation = parse_permutation_text(read_text(candidate))
        else:
            permutation = parse_permutation_text(str(permutation_path))

    label = input_label
    if label is None:
        label = Path(str(fasta_path)).name

    return run_pipeline(
        fasta_text,
        enzyme,
        cut_offset=cut_offset,
        motif_len=motif_len,
        window=window,
        permutation=permutation,
        input_label=label,
    )


def write_report(report: str, path="report.txt") -> None:
    """Write *report* as UTF-8 with LF line endings (byte-stable output)."""

    with open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(report)
        if not report.endswith("\n"):
            handle.write("\n")
