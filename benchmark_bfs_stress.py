"""Standalone stress benchmark for sequential and parallel BFS."""

import gc
import math
import os
import statistics
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

from biotoolkit.lab7_rearrangements import (
    bfs_distances,
    bfs_distances_parallel,
)

# Start with n=9. Increase to 10 only after reviewing memory usage.
N = 9
WORKER_COUNTS = [1, 2, 4, 8]
PREFIX_ONLY = False
REPEATS = 3


def timed_run(label, function, expected_result=None):
    """Run repeatedly, validate every result, and return median runtime."""
    print(f"\nRunning {label}...", flush=True)

    durations = []
    reference_result = expected_result

    for run in range(REPEATS):
        start = time.perf_counter()
        result = function()
        elapsed = time.perf_counter() - start

        # The first sequential run establishes the reference result.
        if reference_result is None:
            reference_result = result
        elif result != reference_result:
            raise AssertionError(
                f"{label}: result mismatch on run {run + 1}"
            )

        # Validation happens after timing.
        durations.append(elapsed)

        print(
            f"Run {run + 1}: {elapsed:.3f} seconds | "
            "Result validation: PASS",
            flush=True,
        )

        if run < REPEATS - 1:
            del result
            gc.collect()

    median_time = statistics.median(durations)

    print(f"Median: {median_time:.3f} seconds", flush=True)
    print(
        f"Discovered states: {len(reference_result):,}",
        flush=True,
    )

    return reference_result, median_time


def main():
    print("BFS Stress Benchmark")
    print(f"Logical CPUs: {os.cpu_count()}")
    print(f"n: {N}")
    print(f"Total possible permutations: {math.factorial(N):,}")
    print(f"Prefix only: {PREFIX_ONLY}")
    print(f"Workers: {WORKER_COUNTS}")
    print(f"Repetitions per configuration: {REPEATS}")
    print("Process startup time is included.")
    print("Result comparisons are performed outside the timed section.")

    expected, sequential_time = timed_run(
        "Sequential BFS",
        lambda: bfs_distances(N, prefix_only=PREFIX_ONLY),
    )

    results = []

    for workers in WORKER_COUNTS:
        actual, parallel_time = timed_run(
            f"Parallel BFS (K={workers})",
            lambda: bfs_distances_parallel(
                N,
                prefix_only=PREFIX_ONLY,
                max_workers=workers,
            ),
            expected_result=expected,
        )

        matches = actual == expected

        if not matches:
            raise AssertionError(
                f"BFS results differ with max_workers={workers}"
            )

        speedup = sequential_time / parallel_time

        print(f"Overall validation: PASS")
        print(f"Speedup: {speedup:.2f}x", flush=True)

        results.append((workers, parallel_time, speedup))

        del actual
        gc.collect()

    print("\n" + "=" * 60)
    print("FINAL RESULTS")
    print("=" * 60)
    print(f"Sequential: {sequential_time:.3f} seconds")
    print(f"{'Workers':<12}{'Time (s)':<16}{'Speedup':<12}")

    for workers, elapsed, speedup in results:
        print(
            f"{workers:<12}"
            f"{elapsed:<16.3f}"
            f"{speedup:.2f}x"
        )

    print("\nAll benchmark executions passed validation.")


if __name__ == "__main__":
    main()