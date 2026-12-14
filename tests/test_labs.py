"""Unit tests for the seven BioKit lab modules.

Run with::

    python -m unittest discover -s tests -v
"""

from __future__ import annotations

import sys
import unittest
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from biotoolkit.lab1_dna import (  # noqa: E402
    complement,
    find_sites,
    gc_content,
    hydrogen_bonds,
    is_palindromic_site,
    most_gc_rich_window,
    parse_fasta,
    reverse_complement,
    storage_mb,
)
from biotoolkit.lab2_ops import (  # noqa: E402
    classify,
    copy_doubling,
    copy_sequential,
    cycles_needed,
    digest,
    pcr_copies,
    transcribe,
    translate,
)
from biotoolkit.lab3_pdp_brute import (  # noqa: E402
    brute_force_pdp,
    brute_force_pdp_parallel,
    delta_multiset,
    mirror,
    n_from_len,
)
from biotoolkit.lab4_pdp_bb import distances, partial_digest, spdp  # noqa: E402
from biotoolkit.lab5_motif_score import (  # noqa: E402
    brute_force_motif,
    brute_force_motif_parallel,
    consensus,
    consensus_score,
    greedy_motif_search,
    info_content,
    profile,
    score,
    windows,
)
from biotoolkit.lab6_motif_search import (  # noqa: E402
    brute_force_median,
    hamming,
    median_string_bb,
    nearest_windows,
    total_distance,
)
from biotoolkit.lab7_rearrangements import (  # noqa: E402
    bfs_distances,
    bfs_distances_parallel,
    pancake_sort,
    reverse,
    simple_reversal_sort,
)


class TestLab1DNA(unittest.TestCase):
    def test_complement(self):
        self.assertEqual(complement("ATGC"), "TACG")
        self.assertEqual(complement("atgc"), "TACG")
        self.assertEqual(complement(""), "")
        with self.assertRaises(ValueError):
            complement("ATGN")

    def test_reverse_complement(self):
        self.assertEqual(reverse_complement("ATGC"), "GCAT")
        self.assertEqual(reverse_complement("GAATTC"), "GAATTC")
        self.assertEqual(reverse_complement(""), "")

    def test_gc_content(self):
        self.assertEqual(gc_content("ATGC"), 0.5)
        self.assertEqual(gc_content("GGCC"), 1.0)
        self.assertEqual(gc_content("ATAT"), 0.0)
        self.assertEqual(gc_content(""), 0.0)
        self.assertEqual(gc_content("NNGC"), 0.5)
        self.assertEqual(gc_content("ggcc"), 1.0)

    def test_hydrogen_bonds(self):
        self.assertEqual(hydrogen_bonds("ATCG"), 10)
        self.assertEqual(hydrogen_bonds(""), 0)
        self.assertEqual(hydrogen_bonds("atcg"), 10)
        with self.assertRaises(ValueError):
            hydrogen_bonds("ATN")

    def test_is_palindromic_site(self):
        self.assertTrue(is_palindromic_site("GAATTC"))
        self.assertTrue(is_palindromic_site("gaattc"))
        self.assertFalse(is_palindromic_site("ATGC"))
        self.assertTrue(is_palindromic_site(""))

    def test_find_sites(self):
        self.assertEqual(find_sites("ATGCGTACGT", "CGT"), [4, 8])
        self.assertEqual(find_sites("AAAA", "AA"), [1, 2, 3])
        self.assertEqual(find_sites("ATGC", "GG"), [])
        self.assertEqual(find_sites("atgcgtacgt", "cgt"), [4, 8])

        with self.assertRaises(ValueError):
            find_sites("ATGC", "")

    def test_most_gc_rich_window(self):
        self.assertEqual(
            most_gc_rich_window("ATGCGCAT", 3),
            (2, "GCG", 1.0)
        )

        self.assertEqual(
            most_gc_rich_window("ATATAT", 2),
            (0, "AT", 0.0)
        )

        self.assertEqual(
            most_gc_rich_window("GCGC", 4),
            (0, "GCGC", 1.0)
        )

        with self.assertRaises(ValueError):
            most_gc_rich_window("ATGC", 5)

        with self.assertRaises(ValueError):
            most_gc_rich_window("ATGC", 0)

    def test_parse_fasta(self):
        text = ">seq1 description\nATG C\nGG\n\n>seq2\nTT\n"

        self.assertEqual(
            parse_fasta(text),
            {
                "seq1": "ATGCGG",
                "seq2": "TT"
            }
        )

        self.assertEqual(
            parse_fasta(">only\nacgt\n"),
            {"only": "ACGT"}
        )

        with self.assertRaises(ValueError):
            parse_fasta("ATGC\n")

        with self.assertRaises(ValueError):
            parse_fasta("")
    def test_storage_mb(self):
        self.assertAlmostEqual(storage_mb("A" * 1024), 0.0009765625, places=10)
        self.assertEqual(storage_mb(""), 0.0)

class TestLab2Ops(unittest.TestCase):
    def test_transcribe(self):
        self.assertEqual(transcribe("ATGC"), "AUGC")
        self.assertEqual(transcribe("atgc"), "AUGC")
        self.assertEqual(transcribe(""), "")

    def test_translate(self):
        self.assertEqual(translate("ATGGCTTAA"), "MA")
        self.assertEqual(translate("ATGGCC"), "MA")  # incomplete trailing codon
        self.assertEqual(translate("CCC"), "")  # no start codon
        self.assertEqual(translate("ATG"), "M")
        self.assertEqual(translate("atggcttaa"), "MA")
        with self.assertRaises(ValueError):
            translate("ATGNNN")

    def test_classify(self):
        self.assertEqual(classify("ATGGCTTAA", "ATGGCTTAG"), "Silent")
        self.assertEqual(classify("ATGGCTTAA", "ATGGTTTAA"), "Missense")
        self.assertEqual(classify("ATGGCTTAA", "ATGTAA"), "Nonsense")
        self.assertEqual(classify("ATGGCTTAA", "ATGGCTTAAG"), "Frameshift")
        self.assertEqual(classify("", ""), "Silent")

    def test_pcr(self):
        self.assertEqual(pcr_copies(3, 1.0), 8.0)
        self.assertEqual(pcr_copies(0, 1.0), 1.0)
        self.assertAlmostEqual(pcr_copies(2, 0.5), 2.25, places=10)
        self.assertEqual(cycles_needed(1), 0)
        self.assertEqual(cycles_needed(2), 1)
        self.assertEqual(cycles_needed(10**6), 20)
        with self.assertRaises(ValueError):
            cycles_needed(2, efficiency=0)

    def test_digest(self):
        self.assertEqual(
            digest("AAGAATTCCTGAATTCGG", "GAATTC", 1),
            ["AAG", "AATTCCTG", "AATTCGG"],
        )
        self.assertEqual(digest("ATGC", "GG", 1), ["ATGC"])
        self.assertEqual(
            digest("aagaattcctgaattcgg", "GAATTC", 1),
            ["aag", "aattcctg", "aattcgg"],
        )
        with self.assertRaises(ValueError):
            digest("ATGC", "", 1)
        with self.assertRaises(ValueError):
            digest("ATGC", "AT", -1)

    def test_copy_strategies(self):
        self.assertEqual(copy_sequential("ATG", 2), (["ATG", "ATG", "ATG", "ATG"], 4))
        self.assertEqual(copy_doubling("ATG", 2), (["ATG", "ATG", "ATG", "ATG"], 2))
        self.assertEqual(copy_sequential("ATG", 0), (["ATG"], 1))
        self.assertEqual(copy_doubling("ATG", 0), (["ATG"], 0))


class TestLab3PDPBrute(unittest.TestCase):
    def test_delta_multiset(self):
        result = delta_multiset([0, 2, 4, 7, 10])
        self.assertIsInstance(result, Counter)
        self.assertEqual(sorted(result.elements()), [2, 2, 3, 3, 4, 5, 6, 7, 8, 10])

    def test_n_from_len(self):
        self.assertEqual(n_from_len(10), 5)
        self.assertEqual(n_from_len(6), 4)
        self.assertEqual(n_from_len(0), 1)
        self.assertIsNone(n_from_len(5))

    def test_brute_force_pdp(self):
        multiset = [2, 2, 3, 3, 4, 5, 6, 7, 8, 10]
        solutions = brute_force_pdp(multiset)
        self.assertEqual(solutions, [[0, 2, 4, 7, 10], [0, 3, 6, 8, 10]])
        self.assertEqual(brute_force_pdp([]), [])
        self.assertEqual(brute_force_pdp([1, 2]), [])

    def test_mirror(self):
        self.assertEqual(mirror([0, 2, 4, 7, 10]), [0, 3, 6, 8, 10])
        self.assertEqual(mirror([]), [])

    def test_brute_force_pdp_parallel(self):
        test_cases = [
            [2, 2, 3, 3, 4, 5, 6, 7, 8, 10],
            [1, 2, 3],
            [1, 1, 2],
            [],
            [1, 2, 4, 8],
        ]

        for multiset in test_cases:
            expected = brute_force_pdp(multiset)

            for k in (1, 2, 4):
                with self.subTest(multiset=multiset, workers=k):
                    actual = brute_force_pdp_parallel(
                        multiset,
                        max_workers=k,
                    )
                    self.assertEqual(actual, expected)


class TestLab4PDPBB(unittest.TestCase):
    def test_distances(self):
        result = distances(3, [0, 2])
        self.assertIsInstance(result, Counter)
        self.assertEqual(result, Counter({1: 1, 3: 1}))

    def test_partial_digest(self):
        multiset = [2, 2, 3, 3, 4, 5, 6, 7, 8, 10]
        solutions, stats = partial_digest(multiset)
        self.assertEqual(solutions, [[0, 2, 4, 7, 10], [0, 3, 6, 8, 10]])
        self.assertEqual(stats, {"calls": 7, "tested": 10})

    def test_partial_digest_empty(self):
        self.assertEqual(partial_digest([]), ([], {"calls": 0, "tested": 0}))

    def test_spdp(self):
        gamma = [2, 12, 4, 10, 5, 9]
        lam = [2, 2, 5, 5]
        w, pairs, solutions = spdp(gamma, lam)
        self.assertEqual(w, 14)
        self.assertEqual(pairs, [(2, 12), (4, 10), (5, 9)])
        self.assertEqual(solutions, [[0, 2, 4, 9, 14], [0, 5, 10, 12, 14]])

    def test_spdp_empty(self):
        with self.assertRaises(ValueError):
            spdp([], [])


class TestLab5MotifScore(unittest.TestCase):
    def test_profile(self):
        self.assertEqual(
            profile(["ACGT", "ACGT"]),
            {
                "A": [2, 0, 0, 0],
                "C": [0, 2, 0, 0],
                "G": [0, 0, 2, 0],
                "T": [0, 0, 0, 2],
            },
        )
        with self.assertRaises(ValueError):
            profile([])
        with self.assertRaises(ValueError):
            profile(["ACGT", "ACG"])

    def test_consensus_and_score(self):
        sub = ["ACGT", "ACGT", "ACGA"]
        self.assertEqual(consensus(sub), "ACGT")
        self.assertEqual(score(sub), 11)
        self.assertEqual(consensus(["acgt", "acgt", "acga"]), "ACGT")

    def test_info_content(self):
        self.assertAlmostEqual(info_content([3, 1, 0, 0]), 1.188721875540867, places=3)
        self.assertEqual(info_content([0, 0, 0, 0]), 0.0)
        with self.assertRaises(ValueError):
            info_content([-1, 2])

    def test_consensus_score(self):
        self.assertEqual(consensus_score(["ATGCGTAC", "ATGCGTTC"], [1, 1], 4), 8)

    def test_windows(self):
        self.assertEqual(windows("ACGT", 2), ["AC", "CG", "GT"])
        self.assertEqual(windows("ACGT", 4), ["ACGT"])
        with self.assertRaises(ValueError):
            windows("ACGT", 0)
        with self.assertRaises(ValueError):
            windows("ACGT", 5)

    def test_greedy_motif_search(self):
        dna = ["ATGCGTAC", "ATGCGTTC", "ATGTGTAC"]
        self.assertEqual(greedy_motif_search(dna, 4), ["ATGC", "ATGC", "ATGT"])
        self.assertEqual(
            greedy_motif_search([s.lower() for s in dna], 4),
            ["ATGC", "ATGC", "ATGT"],
        )
        with self.assertRaises(ValueError):
            greedy_motif_search(["ATGC", "AT"], 5)
        with self.assertRaises(ValueError):
            greedy_motif_search(["ATGC"], 3)

    def test_brute_force_motif(self):
        dna = ["ATGCGTAC", "ATGCGTTC", "ATGTGTAC"]
        self.assertEqual(brute_force_motif(dna, 4), ((1, 1, 1), 11))
        with self.assertRaises(ValueError):
            brute_force_motif(["ATGC", "AT"], 5)
        with self.assertRaises(ValueError):
            brute_force_motif([], 3)

    def test_brute_force_motif_parallel(self):
        test_cases = [
            (["ATGCGTAC", "ATGCGTTC", "ATGTGTAC"], 4),
            (["AAAA", "AAAA"], 2),
            (["ACGT", "TGCA"], 2),
            (["ATGC"], 2),
            (["ACGTAC", "ACGTAC"], 3),
        ]

        for dna, motif_length in test_cases:
            expected = brute_force_motif(dna, motif_length)

            for k in (1, 2, 4):
                with self.subTest(dna=dna, length=motif_length, workers=k):
                    actual = brute_force_motif_parallel(
                        dna,
                        motif_length,
                        max_workers=k,
                    )
                    self.assertEqual(actual, expected)


class TestLab6MotifSearch(unittest.TestCase):
    def test_hamming(self):
        self.assertEqual(hamming("ATGC", "ATGA"), 1)
        self.assertEqual(hamming("AT", "ATG"), 0)
        self.assertEqual(hamming("", ""), 0)

    def test_total_distance(self):
        dna = ["ATGCGT", "ATGCGC", "ATGTGT"]
        self.assertEqual(total_distance("ATG", dna), 0)
        self.assertEqual(total_distance("AAA", ["ATGCGT"]), 2)
        with self.assertRaises(ValueError):
            total_distance("AAAA", ["ATG"])

    def test_brute_force_median(self):
        dna = ["ATGCGT", "ATGCGC", "ATGTGT"]
        self.assertEqual(brute_force_median(dna, 3), ("ATG", 0))
        with self.assertRaises(ValueError):
            brute_force_median(["ATG"], 4)
        with self.assertRaises(ValueError):
            brute_force_median([], 3)

    def test_nearest_windows(self):
        dna = ["ATGCGT", "ATGCGC", "ATGTGT"]
        self.assertEqual(nearest_windows("ATG", dna), [1, 1, 1])
        with self.assertRaises(ValueError):
            nearest_windows("AAAA", ["ATG"])

    def test_median_string_bb(self):
        dna = ["ATGCGT", "ATGCGC", "ATGTGT"]
        self.assertEqual(median_string_bb(dna, 3), ("ATG", 0, 17, 3))
        with self.assertRaises(ValueError):
            median_string_bb(["ATG"], 4)


class TestLab7Rearrangements(unittest.TestCase):
    def test_reverse(self):
        self.assertEqual(reverse((1, 2, 3, 4, 5, 6), 2, 4), (1, 4, 3, 2, 5, 6))
        self.assertEqual(reverse((1,), 1, 1), (1,))

    def test_simple_reversal_sort(self):
        self.assertEqual(
            simple_reversal_sort((2, 3, 4, 5, 1)),
            [
                ((1, 5), (1, 5, 4, 3, 2)),
                ((2, 5), (1, 2, 3, 4, 5)),
            ],
        )
        self.assertEqual(simple_reversal_sort((1,)), [])
        self.assertEqual(simple_reversal_sort(()), [])
        with self.assertRaises(ValueError):
            simple_reversal_sort((1, 1, 2))

    def test_bfs_distances(self):
        table = bfs_distances(5)
        self.assertEqual(len(table), 120)
        self.assertEqual(max(table.values()), 4)
        self.assertEqual(table[(1, 2, 3, 4, 5)], 0)
        self.assertEqual(bfs_distances(1), {(1,): 0})

    def test_bfs_distances_parallel(self):
        test_cases = [
            (1, False),
            (3, False),
            (4, False),
            (5, False),
            (3, True),
            (5, True),
        ]

        for n, prefix_only in test_cases:
            expected = bfs_distances(n, prefix_only=prefix_only)

            for k in (1, 2, 4):
                with self.subTest(n=n, prefix_only=prefix_only, workers=k):
                    actual = bfs_distances_parallel(
                        n,
                        prefix_only=prefix_only,
                        max_workers=k,
                    )
                    self.assertEqual(actual, expected)

    def test_pancake_sort(self):
        self.assertEqual(pancake_sort((3, 1, 4, 2)), [3, 4, 2, 3])
        self.assertEqual(pancake_sort((1, 2, 3)), [])
        self.assertEqual(pancake_sort((1,)), [])
        with self.assertRaises(ValueError):
            pancake_sort((1, 3, 4))


if __name__ == "__main__":
    unittest.main()
