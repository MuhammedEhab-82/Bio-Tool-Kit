"""Tests for the BioKit six-stage pipeline and interface consistency.

Run with::

    python -m unittest discover -s tests -v
"""

from __future__ import annotations

import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from biotoolkit.pipeline import (  # noqa: E402
    SECTION_HEADERS,
    run_pipeline,
    run_pipeline_from_files,
    write_report,
)
from biotoolkit.repl import (  # noqa: E402
    build_registry,
    execute_line,
    pipeline_command,
)

EXAMPLE_FASTA = (
    ">seq1 first test sequence\n"
    "ATGCGAATTC\n"
    "CGTGAATTCAA\n"
    ">seq2 second test sequence\n"
    "GGGG\n"
    "AATTCTTT\n"
)


def _report(**kwargs) -> str:
    options = {
        "cut_offset": 1,
        "motif_len": 4,
        "window": 20,
        "permutation": [3, 1, 4, 2],
        "input_label": "example.fasta",
    }
    options.update(kwargs)
    return run_pipeline(EXAMPLE_FASTA, "GAATTC", **options)


class TestPipelineReport(unittest.TestCase):
    def test_successful_end_to_end(self):
        report = _report()
        self.assertIsInstance(report, str)
        self.assertTrue(report.endswith("\n"))
        self.assertIn("BioKit Integrated Bioinformatics Toolkit", report)

    def test_six_sections_in_order(self):
        report = _report()
        positions = [report.index(header) for header in SECTION_HEADERS]
        self.assertEqual(positions, sorted(positions))
        self.assertEqual(report.count("[Stage "), 6)
        for header in SECTION_HEADERS:
            self.assertEqual(report.count(header), 1)

    def test_stage1_fasta_summary_values(self):
        report = _report()
        self.assertIn("Records: 2", report)
        self.assertIn("seq1: length=21, gc=0.381", report)
        self.assertIn("seq2: length=12, gc=0.417", report)

    def test_stage2_restriction_sites(self):
        report = _report()
        self.assertIn("seq1: 2 site(s); 1-based positions: 5, 14", report)
        self.assertIn("seq2: 1 site(s); 1-based positions: 4", report)

    def test_stage3_digest_lengths(self):
        report = _report()
        self.assertIn("seq1: 3 fragment(s); lengths: 5, 9, 7", report)
        self.assertIn("seq2: 2 fragment(s); lengths: 4, 8", report)

    def test_stage4_reconstruction_and_recovery(self):
        report = _report()
        self.assertIn("points X: 0, 5, 14", report)
        self.assertIn("distance multiset L: 5, 9, 14", report)
        self.assertIn("work counters: calls=3, tested=2", report)
        self.assertIn("original X recovered by brute force: yes", report)
        self.assertIn("original X recovered by partial digest: yes", report)
        self.assertIn("[0, 5, 14] <-> [0, 9, 14] (both present)", report)

    def test_stage5_motif_results(self):
        report = _report()
        self.assertIn("Source: FASTA records", report)
        self.assertIn("Greedy consensus: GAAT", report)
        self.assertIn("Greedy score: 8", report)
        self.assertIn("Brute-force best positions (1-based): (5, 4)", report)
        self.assertIn("Brute-force search space: 162", report)
        self.assertIn("Median string: AATT", report)
        self.assertIn("Median string distance: 0", report)
        self.assertIn("Median string visited nodes: 21", report)

    def test_stage6_rearrangements(self):
        report = _report()
        self.assertIn("Permutation: 3, 1, 4, 2", report)
        self.assertIn("Exact reversal distance (BFS): 3", report)
        self.assertIn("BFS states: 24", report)
        self.assertIn("BFS diameter: 3", report)
        self.assertIn("Simple reversal sort: 3 reversal(s)", report)
        self.assertIn("Pancake sort: 4 flip(s)", report)
        self.assertIn("Approximation ratio (simple reversal sort / exact): 1.000", report)
        self.assertIn("Approximation ratio (pancake sort / exact): 1.333", report)


class TestPipelineEdgeCases(unittest.TestCase):
    def test_deterministic_byte_identical(self):
        first = _report()
        second = _report()
        self.assertEqual(first, second)
        self.assertEqual(first.encode("utf-8"), second.encode("utf-8"))

    def test_invalid_fasta_is_reported_not_raised(self):
        report = run_pipeline("not a FASTA file", "GAATTC")
        for header in SECTION_HEADERS:
            self.assertIn(header, report)
        self.assertIn("Error:", report)
        self.assertIn("Records: 0", report)

    def test_motif_length_exceeds_shortest_sequence(self):
        report = _report(motif_len=100)
        for header in SECTION_HEADERS:
            self.assertIn(header, report)
        self.assertIn(
            "Skipped: motif length 100 exceeds shortest sequence length 12.",
            report,
        )

    def test_zero_cut_enzyme(self):
        report = run_pipeline(
            EXAMPLE_FASTA,
            "TTTT",
            permutation=[3, 1, 4, 2],
            input_label="example.fasta",
        )
        self.assertIn("seq1: 1 fragment(s); lengths: 21", report)
        self.assertIn("seq2: 1 fragment(s); lengths: 12", report)
        self.assertIn("Skipped: fewer than two coordinate points.", report)
        self.assertEqual(report.count("[Stage "), 6)

    def test_empty_enzyme(self):
        report = run_pipeline(
            EXAMPLE_FASTA,
            "",
            permutation=[3, 1, 4, 2],
            input_label="example.fasta",
        )
        self.assertIn("Skipped: enzyme is empty.", report)
        self.assertEqual(report.count("[Stage "), 6)

    def test_empty_permutation(self):
        report = _report(permutation=[])
        self.assertIn("Skipped: permutation is empty.", report)

    def test_invalid_permutation(self):
        report = _report(permutation=[1, 1, 2])
        self.assertIn(
            "Error: permutation must contain each integer from 1 to n exactly once.",
            report,
        )

    def test_invalid_inline_permutation_text(self):
        report = _report(permutation="not a permutation")
        self.assertIn(
            "Error: permutation must contain integers separated by spaces or commas",
            report,
        )
        self.assertNotIn("Permutation: 3, 1, 4, 2", report)

    def test_length_one_permutation(self):
        report = _report(permutation=[1])
        self.assertIn("Exact reversal distance (BFS): 0", report)
        self.assertIn("Simple reversal sort: 0 reversal(s)", report)
        self.assertIn("Pancake sort: 0 flip(s)", report)
        self.assertIn("Approximation ratio (simple reversal sort / exact): 1.000", report)

    def test_report_contains_no_absolute_path(self):
        report = _report()
        self.assertNotIn(str(ROOT), report)
        self.assertNotIn("\\", report)

    def test_write_report_uses_lf_endings(self):
        report = _report()
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "report.txt"
            write_report(report, path)
            data = path.read_bytes()
        self.assertTrue(data.endswith(b"\n"))
        self.assertNotIn(b"\r\n", data)
        self.assertEqual(data.decode("utf-8"), report)


class TestFileHelpers(unittest.TestCase):
    def test_run_pipeline_from_files_matches_text_call(self):
        report = run_pipeline_from_files(
            ROOT / "data" / "example.fasta", "GAATTC"
        )
        self.assertIn("Input: example.fasta", report)
        self.assertEqual(report, _report())

    def test_repl_pipeline_command_writes_same_report(self):
        expected = _report()
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "report.txt"
            returned = pipeline_command(
                str(ROOT / "data" / "example.fasta"),
                "GAATTC",
                output=str(output),
            )
            written = output.read_bytes().decode("utf-8")
        self.assertEqual(returned, expected)
        self.assertEqual(written, expected)


class TestReplBehaviour(unittest.TestCase):
    def test_set_expression_assignment_and_ls(self):
        registry = build_registry()
        env: dict = {}

        output, should_quit = execute_line('set seq = "ATGC"', env, registry)
        self.assertEqual(output, "")
        self.assertFalse(should_quit)
        self.assertEqual(env["seq"], "ATGC")

        output, _ = execute_line("reverse_complement(seq)", env, registry)
        self.assertEqual(output, "'GCAT'")

        output, _ = execute_line('sites = find_sites(seq, "ATGC")', env, registry)
        self.assertEqual(output, "")
        self.assertEqual(env["sites"], [0])

        output, _ = execute_line("ls", env, registry)
        self.assertIn("seq = 'ATGC'", output)
        self.assertIn("sites = [0]", output)

    def test_help_and_quit(self):
        registry = build_registry()
        env: dict = {}
        output, _ = execute_line("help", env, registry)
        self.assertIn("BioKit REPL commands", output)
        self.assertIn("reverse_complement", output)

        output, _ = execute_line("help reverse_complement", env, registry)
        self.assertIn("reverse_complement", output)

        _, should_quit = execute_line("quit", env, registry)
        self.assertTrue(should_quit)

    def test_invalid_input_is_graceful(self):
        registry = build_registry()
        env: dict = {}

        output, _ = execute_line("__import__('os')", env, registry)
        self.assertIn("Error:", output)

        output, _ = execute_line("unknown_function(1)", env, registry)
        self.assertIn("Error:", output)

        output, _ = execute_line("1 + 2", env, registry)
        self.assertIn("Error:", output)

        output, _ = execute_line("complement(123)", env, registry)
        self.assertIn("Error:", output)


class TestInterfaceConsistency(unittest.TestCase):
    def test_cli_and_repl_reports_are_byte_identical(self):
        environment = os.environ.copy()
        existing = environment.get("PYTHONPATH", "")
        environment["PYTHONPATH"] = (
            str(SRC) + (os.pathsep + existing if existing else "")
        )
        fasta_path = ROOT / "data" / "example.fasta"

        with tempfile.TemporaryDirectory() as directory:
            workdir = Path(directory)

            cli_run = subprocess.run(
                [
                    sys.executable,
                    "-m",
                    "biotoolkit.cli",
                    "pipeline",
                    "--fasta",
                    str(fasta_path),
                    "--enzyme",
                    "GAATTC",
                ],
                cwd=workdir,
                env=environment,
                capture_output=True,
                text=True,
            )
            self.assertEqual(cli_run.returncode, 0, cli_run.stderr)
            cli_report = (workdir / "report.txt").read_bytes()
            (workdir / "report.txt").unlink()

            command = f"pipeline({str(fasta_path)!r}, 'GAATTC')\nquit\n"
            repl_run = subprocess.run(
                [sys.executable, "-m", "biotoolkit"],
                cwd=workdir,
                env=environment,
                input=command,
                capture_output=True,
                text=True,
            )
            self.assertEqual(repl_run.returncode, 0, repl_run.stderr)
            repl_report = (workdir / "report.txt").read_bytes()

        self.assertEqual(cli_report, repl_report)
        self.assertEqual(cli_report, _report().encode("utf-8"))


if __name__ == "__main__":
    unittest.main()
