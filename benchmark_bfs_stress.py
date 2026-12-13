"""Standalone stress benchmark for sequential and parallel BFS."""

import gc
import os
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


def timed_run(label, function):
    print(f"\nRunning {label}...", flush=True)

    durations = []
    result = None

    for run in range(3):
        start = time.perf_counter()
        result = function()
        durations.append(time.perf_counter() - start)

        print(
            f"Run {run + 1}: {durations[-1]:.3f} seconds",
            flush=True,
        )

    import statistics

    median_time = statistics.median(durations)

    print(f"Median: {median_time:.3f} seconds", flush=True)
    print(f"Discovered states: {len(result):,}", flush=True)

    return result, median_time


def main():
    print("BFS Stress Benchmark")
    print(f"Logical CPUs: {os.cpu_count()}")
    print(f"n: {N}")
    print(f"Total possible permutations: {__import__('math').factorial(N):,}")
    print(f"Prefix only: {PREFIX_ONLY}")
    print(f"Workers: {WORKER_COUNTS}")
    print("\nEach configuration runs three times.")
    print("Process startup time is included.", flush=True)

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
        )

        matches = actual == expected
        speedup = sequential_time / parallel_time

        print(f"Result validation: {'PASS' if matches else 'FAIL'}")
        print(f"Speedup: {speedup:.2f}x", flush=True)

        results.append((workers, parallel_time, speedup, matches))

        del actual
        gc.collect()

        if not matches:
            raise AssertionError(f"BFS results differ with max_workers={workers}")

    print("\n" + "=" * 60)
    print("FINAL RESULTS")
    print("=" * 60)
    print(f"Sequential: {sequential_time:.3f} seconds")
    print(f"{'Workers':<12}{'Time (s)':<16}{'Speedup':<12}")

    for workers, elapsed, speedup, _ in results:
        print(f"{workers:<12}{elapsed:<16.3f}{speedup:.2f}x")

    print("\nAll BFS configurations passed validation.")


if __name__ == "__main__":
    main()
