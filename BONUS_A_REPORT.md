# Bonus A — Parallel Processing Report

## 1. Overview

This report documents the implementation and evaluation of parallel processing for three computationally intensive algorithms in Bio-Tool-Kit:

1. Partial Digest Problem (PDP) brute force.
2. Motif brute-force search.
3. Reversal Distance BFS.

The implementation uses Python's `concurrent.futures.ProcessPoolExecutor` to distribute independent computational tasks across multiple worker processes.

The original sequential implementations and their public APIs remain unchanged. Parallel implementations are provided as additional functions.

### Objectives

- Introduce parallel execution without breaking existing functionality.
- Preserve the correctness and deterministic behavior of the sequential algorithms.
- Allow users to configure the number of worker processes.
- Validate parallel results against their sequential equivalents.
- Measure performance using different worker counts.

## 2. Implementation Details

### 2.1 Partial Digest Problem (PDP)

**Parallel API:** `brute_force_pdp_parallel(L, max_workers=None)`

**Module:** `src/biotoolkit/lab3_pdp_brute.py`

The PDP brute-force implementation distributes the search space by partitioning candidates according to the first inner candidate.

Each worker processes an independent portion of the search space and returns its valid solutions.

The parent process collects the results and combines them into the final solution.

**Correctness considerations:**

- The original sequential implementation remains unchanged.
- Workers operate on independent candidate partitions.
- The parallel result is validated against the sequential result.

### 2.2 Motif Brute Force

**Parallel API:** `brute_force_motif_parallel(dna, l, max_workers=None)`

**Module:** `src/biotoolkit/lab5_motif_score.py`

The motif search distributes the search space by partitioning candidate starting positions in the first DNA sequence.

Each worker evaluates the corresponding candidate combinations across the DNA sequences.

The implementation uses ordered result collection and preserves the original strict comparison behavior (`>`), maintaining the sequential algorithm's tie-breaking behavior.

**Correctness considerations:**

- The original sequential implementation remains unchanged.
- Candidate partitions are processed independently.
- Result ordering and tie-breaking behavior are preserved.
- Parallel output is validated against the sequential implementation.

### 2.3 Reversal Distance BFS

**Parallel API:** `bfs_distances_parallel(n, prefix_only=False, max_workers=None)`

**Module:** `src/biotoolkit/lab7_rearrangements.py`

The parallel BFS uses level-synchronous frontier expansion.

For each BFS level:

1. The current frontier is divided into smaller chunks.
2. Worker processes independently expand their assigned chunks.
3. Each worker performs local deduplication using a set.
4. The parent process merges the generated states.
5. Global deduplication is performed against the visited-distance dictionary.
6. Newly discovered states are assigned the next BFS distance and form the next frontier.

Local deduplication reduces the number of duplicate states transferred between worker processes.

**Correctness considerations:**

- BFS levels are processed synchronously.
- Global visited-state tracking remains in the parent process.
- Each state receives its shortest BFS distance.
- The resulting distance mapping is validated against the sequential BFS.

## 3. Configuration and Compatibility

All three parallel functions accept an optional `max_workers` parameter.

This allows the caller to configure the number of worker processes.

The default behavior delegates worker-count selection to `ProcessPoolExecutor`.

The parallel APIs are additive. Existing sequential functions, signatures, and behavior are preserved.

| Algorithm | Sequential API      | Parallel API                 |
| --------- | ------------------- | ---------------------------- |
| PDP       | `brute_force_pdp`   | `brute_force_pdp_parallel`   |
| Motif     | `brute_force_motif` | `brute_force_motif_parallel` |
| BFS       | `bfs_distances`     | `bfs_distances_parallel`     |

All parallel functions are included in their respective modules' `__all__` exports.

## 4. Testing and Correctness

Parallel implementations were tested against their sequential equivalents.

The permanent unit test suite includes dedicated tests for:

- Parallel PDP result equivalence.
- Parallel motif result equivalence.
- Parallel BFS distance equivalence.

The complete test suite was executed using:

```powershell
py -m unittest discover -s tests -v
```

**Result: 68 tests passed.**

Additional benchmark validation was performed before recording performance measurements. Every benchmark reported `Result validation: PASS`.

## 5. Benchmark Methodology

The benchmark evaluates worker counts:

- K = 1
- K = 2
- K = 4
- K = 8

The benchmark environment reported **16 logical CPUs**.

Each configuration was executed three times, and the median execution time was used.

Process startup and shutdown time are included in parallel measurements.

Before timing results were accepted, parallel outputs were validated against the corresponding sequential outputs.

Speedup is calculated as:

```text
Speedup = Sequential Median Time / Parallel Median Time
```

A speedup greater than 1.0 indicates an improvement over the sequential implementation.

## 6. Benchmark Results

### 6.1 Partial Digest Problem

| Configuration | Median Time (seconds) |   Speedup |
| ------------- | --------------------: | --------: |
| Sequential    |                1.3754 |     1.00x |
| K = 1         |                1.5158 |     0.91x |
| K = 2         |                0.9457 |     1.45x |
| K = 4         |                0.6792 | **2.03x** |
| K = 8         |                0.7558 |     1.82x |

**Best configuration: K = 4**

The parallel implementation achieved a 2.03x speedup compared with the sequential implementation.

### 6.2 Motif Brute Force

| Configuration | Median Time (seconds) |   Speedup |
| ------------- | --------------------: | --------: |
| Sequential    |               66.8713 |     1.00x |
| K = 1         |               66.2087 |     1.01x |
| K = 2         |               36.2560 |     1.84x |
| K = 4         |               20.8306 |     3.21x |
| K = 8         |               16.6531 | **4.02x** |

**Best configuration: K = 8**

The parallel implementation achieved a 4.02x speedup, the highest measured speedup among the three algorithms in the unified benchmark.

### 6.3 Reversal Distance BFS — Unified Benchmark

**Input size: n = 8 (40,320 permutations)**

| Configuration | Median Time (seconds) |   Speedup |
| ------------- | --------------------: | --------: |
| Sequential    |                0.7347 |     1.00x |
| K = 1         |                1.0140 |     0.72x |
| K = 2         |                0.7503 |     0.98x |
| K = 4         |                0.7168 | **1.02x** |
| K = 8         |                0.8550 |     0.86x |

**Best configuration: K = 4**

The unified benchmark achieved approximately 1.02x speedup.

The relatively small improvement is associated with the smaller benchmark workload, where process-management and communication overhead represent a large portion of the total execution time.

### 6.4 Reversal Distance BFS — Larger Workload

An additional stress benchmark was conducted to evaluate BFS on a larger state space.

**Configuration:**

- Input size: n = 9
- Total permutations: 362,880
- Repetitions: 3
- Worker counts: K = 1, 2, 4, 8

| Configuration | Median Time (seconds) |   Speedup |
| ------------- | --------------------: | --------: |
| Sequential    |                10.253 |     1.00x |
| K = 1         |                11.735 |     0.87x |
| K = 2         |                 7.948 |     1.29x |
| K = 4         |                 6.431 | **1.59x** |
| K = 8         |                 6.441 |     1.59x |

**Best configuration: K = 4**

The larger workload achieved approximately 1.59x speedup compared with the sequential implementation.

This demonstrates that BFS benefits more from parallel execution as the computational workload increases, although multiprocessing overhead still limits the maximum improvement.

## 7. Performance Analysis

The benchmark results demonstrate that parallel processing does not guarantee faster execution for every workload.

The main factors affecting performance include:

- Process creation and shutdown overhead.
- Work distribution between processes.
- Inter-process communication.
- Result collection and merging.
- The amount of computation performed by each worker.

The best worker count also depends on the algorithm and workload size.

| Algorithm         | Best Worker Count | Best Measured Speedup |
| ----------------- | ----------------: | --------------------: |
| PDP               |                 4 |                 2.03x |
| Motif Brute Force |                 8 |                 4.02x |
| BFS (n = 8)       |                 4 |                 1.02x |
| BFS (n = 9)       |                 4 |                 1.59x |

The results show that larger computational workloads can better amortize multiprocessing overhead.

## 8. Limitations

- Parallel execution may be slower than sequential execution for small workloads.
- The optimal worker count depends on the algorithm and input size.
- Process startup and inter-process communication introduce additional overhead.
- The benchmark results represent the tested environment and workloads; they are not universal performance guarantees.
- The existing pipeline's BFS size limit remains unchanged. The larger BFS stress benchmark evaluates the parallel function directly and does not change the pipeline's configured limit.

## 9. Running Tests and Benchmarks

Run the complete unit test suite:

```powershell
py -m unittest discover -s tests -v
```

Run the unified parallel benchmark:

```powershell
py benchmark_parallel.py
```

Run the larger BFS stress benchmark:

```powershell
py benchmark_bfs_stress.py
```

## 10. Conclusion

Bonus A introduces parallel implementations for PDP brute force, motif brute-force search, and reversal-distance BFS using Python multiprocessing.

The implementation preserves the original sequential APIs, validates parallel results against sequential references, and supports configurable worker counts.

The measured results demonstrate:

- 2.03x speedup for PDP.
- 4.02x speedup for motif search.
- 1.02x speedup for BFS on the unified benchmark workload (n = 8).
- 1.59x speedup for BFS on the larger stress-test workload (n = 9).

All benchmark correctness validations passed, and the complete unit test suite passed with 68 tests.

The implementation demonstrates the benefits and limitations of multiprocessing across different computational workloads.
