"""Command-line interface for BioKit.

Every subcommand validates its inputs, calls the corresponding core module, and
prints readable results.  The ``pipeline`` subcommand writes the same report
that the REPL writes for identical inputs.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

from .lab1_dna import (
    find_sites,
    gc_content,
    most_gc_rich_window,
    parse_fasta,
    storage_mb,
)
from .lab2_ops import (
    classify,
    digest,
    transcribe,
    translate,
)
from .lab3_pdp_brute import brute_force_pdp, mirror, n_from_len
from .lab4_pdp_bb import partial_digest
from .lab5_motif_score import (
    brute_force_motif,
    consensus,
    greedy_motif_search,
    info_content,
    profile,
    score,
)
from .lab6_motif_search import median_string_bb
from .lab7_rearrangements import bfs_distances, pancake_sort, simple_reversal_sort
from .pipeline import (
    BFS_LIMIT,
    parse_permutation_text,
    read_text,
    run_pipeline_from_files,
    write_report,
)

__all__ = ["build_parser", "main"]


def _join(values) -> str:
    items = list(values)
    return ", ".join(str(v) for v in items) if items else "(none)"


def _parse_int_list(text: str) -> list[int]:
    tokens = text.replace(",", " ").replace("[", " ").replace("]", " ").split()
    if not tokens:
        raise ValueError("integer list is empty")
    try:
        return [int(token) for token in tokens]
    except ValueError as exc:
        raise ValueError(
            "expected a comma- or space-separated list of integers"
        ) from exc


def _load_permutation(value: str) -> list[int]:
    path = Path(value)
    if path.is_file():
        return parse_permutation_text(read_text(path))
    return parse_permutation_text(value)


def _cmd_fasta(args: argparse.Namespace) -> None:
    records = parse_fasta(read_text(args.fasta))
    print(f"Records: {len(records)}")
    for name, seq in records:
        print(
            f"{name}: length={len(seq)}, gc={gc_content(seq):.3f}, "
            f"storage_mb={storage_mb(seq):.6f}"
        )
        if args.window > 0 and args.window <= len(seq):
            start, gc = most_gc_rich_window(seq, args.window)
            window_seq = seq[start:start + args.window]
            print(
                f"  most GC-rich window ({args.window}): "
                f"start={start} (0-based), gc={gc:.3f}, sequence={window_seq}"
            )
        elif args.window > len(seq):
            print(
                f"  most GC-rich window: skipped "
                f"(window {args.window} > sequence length {len(seq)})"
            )


def _cmd_translate(args: argparse.Namespace) -> None:
    sequence = args.sequence.strip()
    if not sequence:
        raise ValueError("sequence must not be empty")
    print(f"DNA: {sequence.upper()}")
    print(f"mRNA: {transcribe(sequence)}")
    protein = translate(sequence)
    print(f"Protein: {protein if protein else '(no start codon or no codons)'}")


def _cmd_mutate(args: argparse.Namespace) -> None:
    print(f"Original: {args.original}")
    print(f"Mutated: {args.mutated}")
    print(f"Classification: {classify(args.original, args.mutated)}")


def _cmd_digest(args: argparse.Namespace) -> None:
    sequence = args.sequence.strip()
    enzyme = args.enzyme.strip()
    if not sequence:
        raise ValueError("sequence must not be empty")
    positions = [i + 1 for i in find_sites(sequence, enzyme)]
    pieces = digest(sequence, enzyme, args.cut_offset)
    print(f"Enzyme: {enzyme}")
    print(f"Sites (1-based): {_join(positions)}")
    print(f"Fragments: {len(pieces)}")
    print(f"Fragment lengths: {_join(len(piece) for piece in pieces)}")


def _cmd_pdp_brute(args: argparse.Namespace) -> None:
    multiset = _parse_int_list(args.distances)
    solutions = brute_force_pdp(multiset)
    n_value = n_from_len(len(multiset))
    print(f"Distance multiset L: {_join(sorted(multiset))}")
    print(f"n from |L|: {n_value if n_value is not None else 'None'}")
    print(f"Solutions: {len(solutions)}")
    for solution in solutions:
        print(f"  {solution}  mirror={mirror(solution)}")


def _cmd_pdp_bb(args: argparse.Namespace) -> None:
    multiset = _parse_int_list(args.distances)
    solutions, stats = partial_digest(multiset)
    print(f"Distance multiset L: {_join(sorted(multiset))}")
    print(f"Solutions: {len(solutions)}")
    for solution in solutions:
        print(f"  {solution}")
    print(f"Work counters: calls={stats['calls']}, tested={stats['tested']}")


def _cmd_motif_score(args: argparse.Namespace) -> None:
    motifs = [m.upper() for m in args.motif]
    table = profile(motifs)
    print("Profile:")
    for base in "ACGT":
        print(f"  {base}: {table[base]}")
    print(f"Consensus: {consensus(motifs)}")
    print(f"Score: {score(motifs)}")
    for index in range(len(motifs[0])):
        counts = [table[base][index] for base in "ACGT"]
        print(
            f"  position {index + 1}: information={info_content(counts):.3f} bits"
        )


def _cmd_motif_search(args: argparse.Namespace) -> None:
    if args.fasta:
        dna = [seq for _name, seq in parse_fasta(read_text(args.fasta))]
    else:
        dna = ["".join(s.split()).upper() for s in args.sequences if s.strip()]

    if not dna:
        raise ValueError("at least one DNA sequence is required")

    print(f"Sequences: {len(dna)}")
    for index, seq in enumerate(dna, start=1):
        print(f"  {index}: {seq}")

    l = args.motif_len
    shortest = min(len(seq) for seq in dna)
    if l <= 0:
        raise ValueError("motif length must be a positive integer")
    if l > shortest:
        print(
            f"Motif search skipped: motif length {l} exceeds shortest "
            f"sequence length {shortest}."
        )
        return

    if len(dna) >= 2:
        greedy = greedy_motif_search(dna, l)
        print(f"Greedy motifs: {_join(greedy)}")
        print(f"Greedy consensus: {consensus(greedy)}")
        print(f"Greedy score: {score(greedy)}")
    else:
        print("Greedy motifs: skipped (fewer than two sequences)")

    positions, best_score = brute_force_motif(dna, l)
    space = 1
    for seq in dna:
        space *= len(seq) - l + 1
    print(f"Brute-force best positions (1-based): {positions}")
    print(f"Brute-force score: {best_score}")
    print(f"Brute-force search space: {space}")

    median, distance, visited, leaves = median_string_bb(dna, l)
    print(f"Median string: {median}")
    print(f"Median string distance: {distance}")
    print(f"Median string visited nodes: {visited}")
    print(f"Median string leaves: {leaves}")


def _cmd_reversals(args: argparse.Namespace) -> None:
    permutation = _load_permutation(args.permutation)
    print(f"Permutation: {_join(permutation)}")
    n = len(permutation)

    if 1 <= n <= BFS_LIMIT:
        table = bfs_distances(n)
        exact = table.get(tuple(permutation))
        print(f"Exact reversal distance (BFS): {exact}")
        print(f"BFS states: {len(table)}")
        print(f"BFS diameter: {max(table.values()) if table else 0}")
    else:
        print(
            f"Exact reversal distance (BFS): skipped "
            f"(n={n} outside 1..{BFS_LIMIT})"
        )

    steps = simple_reversal_sort(permutation)
    print(f"Simple reversal sort: {len(steps)} reversal(s)")
    for (i, j), state in steps:
        print(f"  reverse({i}, {j}) -> {state}")


def _cmd_pancake(args: argparse.Namespace) -> None:
    permutation = _load_permutation(args.permutation)
    flips = pancake_sort(permutation)
    print(f"Permutation: {_join(permutation)}")
    print(f"Flips: {flips}")
    print(f"Number of flips: {len(flips)}")


def _cmd_pipeline(args: argparse.Namespace) -> None:
    report = run_pipeline_from_files(
        args.fasta,
        args.enzyme,
        cut_offset=args.cut_offset,
        motif_len=args.motif_len,
        window=args.window,
        permutation_path=args.permutation,
    )
    write_report(report, args.output)
    print(report, end="" if report.endswith("\n") else "\n")
    print(f"Report written to {args.output}")


def build_parser() -> argparse.ArgumentParser:
    """Build the ``toolkit`` argument parser."""

    parser = argparse.ArgumentParser(
        prog="toolkit",
        description="BioKit integrated bioinformatics toolkit.",
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    fasta = subparsers.add_parser("fasta", help="Summarize FASTA records.")
    fasta.add_argument("--fasta", required=True, help="Path to a FASTA file.")
    fasta.add_argument(
        "--window",
        type=int,
        default=20,
        help="Window size for the most GC-rich window (default: 20).",
    )
    fasta.set_defaults(handler=_cmd_fasta)

    translate_parser = subparsers.add_parser(
        "translate", help="Transcribe and translate a DNA sequence."
    )
    translate_parser.add_argument("--sequence", required=True, help="DNA sequence.")
    translate_parser.set_defaults(handler=_cmd_translate)

    mutate = subparsers.add_parser(
        "mutate", help="Classify a supplied original/mutated pair."
    )
    mutate.add_argument("--original", required=True, help="Original DNA sequence.")
    mutate.add_argument("--mutated", required=True, help="Mutated DNA sequence.")
    mutate.set_defaults(handler=_cmd_mutate)

    digest_parser = subparsers.add_parser(
        "digest", help="Find restriction sites and simulate digestion."
    )
    digest_parser.add_argument("--sequence", required=True, help="DNA sequence.")
    digest_parser.add_argument("--enzyme", required=True, help="Recognition site.")
    digest_parser.add_argument(
        "--cut-offset", type=int, default=1, help="Cut offset (default: 1)."
    )
    digest_parser.set_defaults(handler=_cmd_digest)

    pdp_brute = subparsers.add_parser(
        "pdp-brute", help="Solve the partial digest problem by brute force."
    )
    pdp_brute.add_argument(
        "--distances", required=True, help="Comma/space-separated distances."
    )
    pdp_brute.set_defaults(handler=_cmd_pdp_brute)

    pdp_bb = subparsers.add_parser(
        "pdp-bb", help="Solve the partial digest problem by branch and bound."
    )
    pdp_bb.add_argument(
        "--distances", required=True, help="Comma/space-separated distances."
    )
    pdp_bb.set_defaults(handler=_cmd_pdp_bb)

    motif_score = subparsers.add_parser(
        "motif-score", help="Profile, consensus and score aligned motifs."
    )
    motif_score.add_argument(
        "--motif", nargs="+", required=True, help="Aligned motif strings."
    )
    motif_score.set_defaults(handler=_cmd_motif_score)

    motif_search = subparsers.add_parser(
        "motif-search", help="Greedy, brute-force and median motif search."
    )
    source = motif_search.add_mutually_exclusive_group(required=True)
    source.add_argument("--fasta", help="FASTA file with the sequences.")
    source.add_argument(
        "--sequences", nargs="+", help="One or more DNA sequences."
    )
    motif_search.add_argument(
        "--motif-len", type=int, default=4, help="Motif length (default: 4)."
    )
    motif_search.set_defaults(handler=_cmd_motif_search)

    reversals = subparsers.add_parser(
        "reversals", help="BFS reversal distance and simple reversal sort."
    )
    reversals.add_argument(
        "--permutation", required=True, help="Permutation list or a file path."
    )
    reversals.set_defaults(handler=_cmd_reversals)

    pancake = subparsers.add_parser("pancake", help="Pancake sort a permutation.")
    pancake.add_argument(
        "--permutation", required=True, help="Permutation list or a file path."
    )
    pancake.set_defaults(handler=_cmd_pancake)

    pipeline = subparsers.add_parser(
        "pipeline", help="Run the six-stage pipeline and write report.txt."
    )
    pipeline.add_argument("--fasta", required=True, help="Path to a FASTA file.")
    pipeline.add_argument("--enzyme", required=True, help="Recognition site.")
    pipeline.add_argument(
        "--cut-offset", type=int, default=1, help="Cut offset (default: 1)."
    )
    pipeline.add_argument(
        "--motif-len", type=int, default=4, help="Motif length (default: 4)."
    )
    pipeline.add_argument(
        "--window", type=int, default=20, help="Window size (default: 20)."
    )
    pipeline.add_argument(
        "--permutation", help="Permutation list or a file path."
    )
    pipeline.add_argument(
        "--output",
        default="report.txt",
        help="Report output path (default: report.txt).",
    )
    pipeline.set_defaults(handler=_cmd_pipeline)

    return parser


def main(argv=None) -> int:
    """CLI entry point.  Returns 0 on success and 1 on handled errors."""

    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        args.handler(args)
        return 0
    except Exception as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
