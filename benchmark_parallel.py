"""Benchmark sequential and parallel implementations of Bio-Tool-Kit."""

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


def median_runtime(function, repeats=REPEATS):
    """Return the median runtime and the last function result."""
    durations = []
    result = None

    for _ in range(repeats):
        start = time.perf_counter()
        result = function()
        durations.append(time.perf_counter() - start)

    return statistics.median(durations), result


def benchmark(name, sequential_function, parallel_function):
    print(f"\n{'=' * 65}")
    print(f"Benchmark: {name}")
    print("=" * 65)

    # Calculate the reference result and verify the parallel versions.
    expected = sequential_function()

    for workers in WORKER_COUNTS:
        actual = parallel_function(workers)
        if actual != expected:
            raise AssertionError(f"{name}: results differ with max_workers={workers}")

    print("Result validation: PASS")

    sequential_time, _ = median_runtime(sequential_function)
    print(f"Sequential median: {sequential_time:.4f} seconds")
    print("-" * 65)
    print(f"{'Workers':<12}{'Median (s)':<18}{'Speedup':<15}")

    for workers in WORKER_COUNTS:
        parallel_time, _ = median_runtime(lambda: parallel_function(workers))
        speedup = sequential_time / parallel_time

        print(f"{workers:<12}" f"{parallel_time:<18.4f}" f"{speedup:.2f}x")


def run_pdp_benchmark():
    # Eight points with irregular gaps produce a non-trivial distance set.
    points = [0, 3, 8, 14, 23, 35, 50, 68]
    distances = list(delta_multiset(points).elements())

    benchmark(
        "Partial Digest Problem (PDP)",
        lambda: brute_force_pdp(distances),
        lambda workers: brute_force_pdp_parallel(distances, max_workers=workers),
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
            dna, motif_length, max_workers=workers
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
    print(f"Logical CPUs: {__import__('os').cpu_count()}")
    print(f"Worker counts: {WORKER_COUNTS}")
    print(f"Timed repetitions per configuration: {REPEATS}")
    print("\nNote: process startup time is included in parallel timings.")

    run_pdp_benchmark()
    run_motif_benchmark()
    run_bfs_benchmark()

    print("\nAll benchmarks completed successfully.")


if __name__ == "__main__":
    main()
