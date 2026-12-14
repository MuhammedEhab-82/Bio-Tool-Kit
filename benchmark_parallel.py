"""Benchmark sequential and parallel implementations of Bio-Tool-Kit."""

import os
import random
import statistics
import sys
import time
from pathlib import Path

# Allow running directly from the repository root.
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

from biotoolkit.lab3_pdp_brute import (
    brute_force_pdp,
    brute_force_pdp_parallel,
    delta_multiset,
)
from biotoolkit.lab5_motif_score import (
    brute_force_motif,
    brute_force_motif_parallel,
)
from biotoolkit.lab7_rearrangements import (
    bfs_distances,
    bfs_distances_parallel,
)

WORKER_COUNTS = [1, 2, 4, 8]
REPEATS = 3


def median_runtime(function, expected_result, label, repeats=REPEATS):
    """Return the median runtime after validating every execution."""
    durations = []

    for run in range(repeats):
        start = time.perf_counter()
        result = function()
        elapsed = time.perf_counter() - start

        # Validate after timing so comparison overhead is excluded.
        if result != expected_result:
            raise AssertionError(
                f"{label}: result mismatch on run {run + 1}"
            )

        durations.append(elapsed)

    return statistics.median(durations)


def benchmark(name, sequential_function, parallel_function):
    print(f"\n{'=' * 65}")
    print(f"Benchmark: {name}")
    print("=" * 65)

    # Calculate the reference result.
    expected = sequential_function()

    # Validate every parallel worker configuration before benchmarking.
    for workers in WORKER_COUNTS:
        actual = parallel_function(workers)

        if actual != expected:
            raise AssertionError(
                f"{name}: results differ with max_workers={workers}"
            )

    print("Initial result validation: PASS")

    # Every sequential timed run is also checked against the reference.
    sequential_time = median_runtime(
        sequential_function,
        expected,
        f"{name} sequential",
    )

    print(f"Sequential median: {sequential_time:.4f} seconds")
    print("-" * 65)
    print(f"{'Workers':<12}{'Median (s)':<18}{'Speedup':<15}")

    for workers in WORKER_COUNTS:
        parallel_time = median_runtime(
            lambda: parallel_function(workers),
            expected,
            f"{name} parallel (K={workers})",
        )

        speedup = sequential_time / parallel_time

        print(
            f"{workers:<12}"
            f"{parallel_time:<18.4f}"
            f"{speedup:.2f}x"
        )

    print("All timed executions passed result validation.")


def run_pdp_benchmark():
    # Eight points with irregular gaps produce a non-trivial distance set.
    points = [0, 3, 8, 14, 23, 35, 50, 68]
    distances = list(delta_multiset(points).elements())

    benchmark(
        "Partial Digest Problem (PDP)",
        lambda: brute_force_pdp(distances),
        lambda workers: brute_force_pdp_parallel(
            distances,
            max_workers=workers,
        ),
    )


def run_motif_benchmark():
    # Fixed seed makes the workload reproducible.
    rng = random.Random(42)
    dna = ["".join(rng.choices("ACGT", k=18)) for _ in range(6)]
    motif_length = 7

    benchmark(
        "Motif Brute Force",
        lambda: brute_force_motif(dna, motif_length),
        lambda workers: brute_force_motif_parallel(
            dna,
            motif_length,
            max_workers=workers,
        ),
    )


def run_bfs_benchmark():
    # 8! = 40,320 permutations in the full reversal graph.
    n = 8
    prefix_only = False

    benchmark(
        "Reversal Distance BFS",
        lambda: bfs_distances(n, prefix_only=prefix_only),
        lambda workers: bfs_distances_parallel(
            n,
            prefix_only=prefix_only,
            max_workers=workers,
        ),
    )


def main():
    print("Bio-Tool-Kit Parallel Processing Benchmark")
    print(f"Logical CPUs: {os.cpu_count()}")
    print(f"Worker counts: {WORKER_COUNTS}")
    print(f"Timed repetitions per configuration: {REPEATS}")
    print("\nNote: process startup time is included in parallel timings.")
    print("Result comparisons are performed outside the timed section.")

    run_pdp_benchmark()
    run_motif_benchmark()
    run_bfs_benchmark()

    print("\nAll benchmarks completed successfully.")


if __name__ == "__main__":
    main()