# BioKit Technical Contract

This document is the public technical contract for **BioKit: Integrated
Bioinformatics Toolkit**. It describes every exported module, public function,
signature, return type, indexing convention, edge case, and ownership
placeholder.

The project preserves the algorithms and return structures of the supplied Lab
1-7 implementations. Integration adaptations are limited to input validation,
case-insensitive DNA handling, deterministic sorting, and the pipeline
orchestration.

---

## 1. Global conventions

### 1.1 Runtime

- Python **3.10+**.
- Standard library only at runtime.
- No third-party runtime packages.
- Hatchling is used only as the build backend.

### 1.2 DNA alphabet

- Valid DNA characters are `A`, `C`, `G`, `T`.
- Functions that require valid DNA raise `ValueError` for other characters.
- Functions documented as case-insensitive upper-case their input internally.
- `gc_content` ignores non-C/G characters when counting.

### 1.3 Indexing

| Function / stage                                            | Convention                                                 |
| ----------------------------------------------------------- | ---------------------------------------------------------- |
| `lab1_dna.find_sites`                                       | **1-based** biological start positions                                  |
| `lab1_dna.most_gc_rich_window`                              | **0-based** window start                                   |
| `lab2_ops.digest`                                           | 0-based cut positions (`site_start + cut_offset`)          |
| Pipeline Stage 2 positions                                  | **1-based** biological coordinates                         |
| Pipeline Stage 4 points                                     | coordinate values (integers), not an index into a sequence |
| `lab5_motif_score.consensus_score`                          | **1-based** motif start positions                          |
| `lab5_motif_score.brute_force_motif`                        | **1-based** motif start positions                          |
| `lab6_motif_search.nearest_windows`                         | **1-based** motif start positions                          |
| `lab7_rearrangements.reverse`                               | **1-based inclusive** endpoints                            |
| `lab7_rearrangements.simple_reversal_sort` / `pancake_sort` | **1-based inclusive** reversal endpoints                   |
| Permutations                                                | values `1..n`, each exactly once                           |

### 1.4 Determinism

- All multiset output is sorted with multiplicities preserved.
- All solution lists are sorted canonically.
- No timestamps, absolute paths, hostnames, or locale-dependent formatting are
  written into pipeline reports.
- The algorithms do not use randomness. If randomness were introduced, the
  required seed is `42`.

---

## 2. `biotoolkit.lab1_dna`

**Responsibility:** DNA complements, GC content, hydrogen bonds, palindromic
sites, site search, FASTA parsing, storage size.

```python
COMPLEMENT: dict[str, str]

def complement(seq: str) -> str
def reverse_complement(seq: str) -> str
def gc_content(seq: str) -> float
def hydrogen_bonds(seq: str) -> int
def is_palindromic_site(seq: str) -> bool
def find_sites(seq: str, site: str) -> list[int]
def most_gc_rich_window(seq: str, window: int) -> tuple[int, str, float]
def parse_fasta(text: str) -> dict[str, str]
def storage_mb(seq: str) -> float
```

| Function              | Responsibility and edge cases                                                                                                                                                  |
| --------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `complement`          | Watson-Crick complement. Empty string maps to `""`. Invalid character raises `ValueError`.                                                                                     |
| `reverse_complement`  | Reverse complement. Empty string maps to `""`.                                                                                                                                 |
| `gc_content`          | Fraction of C/G. Empty sequence returns `0.0`. Non-ACGT characters are ignored for counting.                                                                                   |
| `hydrogen_bonds`      | A-T = 2, C-G = 3. Empty sequence returns `0`. Invalid character raises `ValueError`.                                                                                           |
| `is_palindromic_site` | `seq == reverse_complement(seq)`. Empty string returns `True`.                                                                                                                 |
| `find_sites`          | All **1-based** biological start positions, including overlapping matches. Empty `site` raises `ValueError`.                                                                                |
| `most_gc_rich_window` | Returns `(0-based start, window_sequence, gc_fraction)`. Ties choose the earliest window. Non-positive or oversized `window` raises `ValueError`.                                               |
| `parse_fasta`         | Returns a dictionary mapping the first header token to each concatenated, upper-cased sequence. Missing header or leading sequence data raises `ValueError`. |
| `storage_mb`          | `len(seq) / (1024 * 1024)` (1 byte per character). Empty sequence returns `0.0`.                                                                                               |

---

## 3. `biotoolkit.lab2_ops`

**Responsibility:** transcription, translation, mutation classification, PCR
arithmetic, restriction digestion, copying strategies.

```python
CODON_TABLE: dict[str, str]

def transcribe(dna: str) -> str
def translate(mrna: str) -> str
def classify(orig: str, mut: str) -> str
def pcr_copies(cycles: int, efficiency: float = 1.0) -> float
def cycles_needed(target: float, efficiency: float = 1.0) -> int
def digest(seq: str, site: str, cut_offset: int) -> list[str]
def copy_sequential(s: str, n: int) -> tuple[list[str], int]
def copy_doubling(s: str, n: int) -> tuple[list[str], int]
```

| Function                   | Responsibility and edge cases                                                                                                                                                                      |
| -------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `transcribe`               | Replaces `T` with `U`. Case-insensitive.                                                                                                                                                           |
| `translate`                | Translates from the first `ATG` to the first stop codon. `U` is treated as `T`. No start codon returns `""`. A trailing incomplete codon is ignored. A complete invalid codon raises `ValueError`. |
| `classify`                 | Returns `"Silent"`, `"Missense"`, `"Nonsense"`, or `"Frameshift"` using the supplied lab logic.                                                                                                    |
| `pcr_copies`               | `(1 + efficiency) ** cycles`.                                                                                                                                                                      |
| `cycles_needed`            | Smallest cycle count reaching `target`. Returns `0` when already reached. Non-positive efficiency with `target > 1` raises `ValueError` instead of looping forever.                                |
| `digest`                   | Returns fragments in sequence order, preserving input case. No sites returns the whole sequence as one fragment. Empty `site` raises `ValueError`.                                                 |
| `copy_sequential`          | Returns `(copies, 2**n)`.                                                                                                                                                                          |
| `copy_doubling`            | Returns `(copies, n)`.                                                                                                                                                                             |
| `brute_force_pdp_parallel` | Parallel version of `brute_force_pdp`. Uses multiple processes when configured; returns the same canonically sorted solutions.                                                                     |

---

## 4. `biotoolkit.lab3_pdp_brute`

**Responsibility:** brute-force partial digest problem (PDP).

```python
def delta_multiset(X: list[int]) -> collections.Counter
def n_from_len(m: int) -> int | None
def brute_force_pdp(L: list[int]) -> list[list[int]]
def brute_force_pdp_parallel(
    L: list[int], max_workers: int | None = None
) -> list[list[int]]
def mirror(X: list[int]) -> list[int]
```

| Function          | Responsibility and edge cases                                                                                                                           |
| ----------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `delta_multiset`  | Pairwise absolute differences as a `Counter`, preserving multiplicity.                                                                                  |
| `n_from_len`      | Returns `n` when `n * (n - 1) // 2 == m`, otherwise `None`.                                                                                             |
| `brute_force_pdp` | Returns all sorted point sets containing `0` and `max(L)`. Empty `L`, or a length that is not triangular, returns `[]`. Results are sorted canonically. |
| `mirror`          | Returns `sorted(max(X) - x for x in X)`. Empty input returns `[]`.                                                                                      |

---

## 5. `biotoolkit.lab4_pdp_bb`

**Responsibility:** branch-and-bound partial digest and simplified partial
digest (SPDP).

```python
def distances(y: int, X: list[int]) -> collections.Counter
def partial_digest(L: list[int]) -> tuple[list[list[int]], dict]
def place(L: collections.Counter, X: list[int], w: int,
          sols: list[list[int]], stats: dict) -> None
def spdp(gamma: list[int], lam: list[int]) -> tuple
def spdp(gamma: list[int], lam: list[int]) -> tuple
```

| Function         | Responsibility and edge cases                                                                                                                          |
| ---------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `distances`      | Multiset of `abs(y - x)` for `x` in `X`.                                                                                                               |
| `partial_digest` | Returns `(solutions, stats)` with `stats == {"calls": int, "tested": int}`. Empty `L` returns `([], {"calls": 0, "tested": 0})`. Solutions are sorted. |
| `place`          | Exact recursive branch-and-bound helper from Lab 4. Mutates `sols` and `stats`.                                                                        |
| `spdp`           | Returns `(w, pairs, solutions)`. Solutions are sorted. Fewer than two `gamma` values raises `ValueError`.                                              |

---

## 6. `biotoolkit.lab5_motif_score`

**Responsibility:** motif profiles, consensus, scores, information content,
greedy motif search, brute-force motif search.

```python
def profile(sub: list[str]) -> dict
def consensus(sub: list[str]) -> str
def score(sub: list[str]) -> int
def info_content(counts: list[int]) -> float
def consensus_score(dna: list[str], s: list[int], l: int) -> int
def windows(s: str, l: int) -> list[str]
def greedy_motif_search(dna: list[str], l: int) -> list[str]
def brute_force_motif(dna: list[str], l: int) -> tuple
def brute_force_motif_parallel(
    dna: list[str], l: int, max_workers: int | None = None
) -> tuple
```

| Function              | Responsibility and edge cases                                                                                                     |
| --------------------- | --------------------------------------------------------------------------------------------------------------------------------- |
| `profile`             | `{base: [counts...]}` for `A`, `C`, `G`, `T`. Empty input, empty strings, or unequal lengths raise `ValueError`.                  |
| `consensus`           | Most common base per column. Ties use `Counter.most_common` insertion order. Empty or unequal input raises `ValueError`.          |
| `score`               | Sum of maximum per-column counts.                                                                                                 |
| `info_content`        | `2 + sum(p * log2(p))` over positive counts. All-zero counts return `0.0`. Negative counts raise `ValueError`.                    |
| `consensus_score`     | Scores substrings at **1-based** start positions `s` for length `l`.                                                              |
| `windows`             | Returns every length-`l` window of `s`. Non-positive `l` or `l > len(s)` raises `ValueError`.                                     |
| `greedy_motif_search` | Returns one motif per sequence. Requires at least two sequences. Motif length must be positive and no longer than every sequence. |
| `brute_force_motif`   | Returns `(1-based positions, score)`. Requires at least one sequence and a valid motif length.                                    |

---

## 7. `biotoolkit.lab6_motif_search`

**Responsibility:** Hamming distance, total distance, brute-force median,
nearest windows, branch-and-bound median string.

```python
ALPHABET: str  # "ACGT"

def hamming(a: str, b: str) -> int
def total_distance(w: str, dna: list[str]) -> int
def brute_force_median(dna: list[str], l: int) -> tuple[str, int]
def nearest_windows(v: str, dna: list[str]) -> list[int]
def median_string_bb(dna: list[str], l: int) -> tuple
```

| Function                 | Responsibility and edge cases                                                                                                                            |
| ------------------------ | -------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `hamming`                | Counts mismatches over aligned characters only.                                                                                                          |
| `total_distance`         | Sum of minimum Hamming distances from `w` to each sequence. Empty `dna`, non-positive length, or a motif longer than a sequence raises `ValueError`.     |
| `brute_force_median`     | Returns `(median, distance)`. Uses lexicographic tie-breaking via `min`.                                                                                 |
| `nearest_windows`        | Returns **1-based** nearest-window positions. Invalid lengths raise `ValueError`.                                                                        |
| `median_string_bb`       | Returns `(median, distance, visited_nodes, leaves)`. Invalid lengths raise `ValueError`.                                                                 |
| `bfs_distances_parallel` | Parallel level-synchronous BFS. Workers expand frontier partitions; local and global deduplication preserve the same distance mapping as sequential BFS. |

---

## 8. `biotoolkit.lab7_rearrangements`

**Responsibility:** reversals, simple reversal sort, BFS reversal distance,
pancake sort.

```python
def reverse(p, i: int, j: int)
def simple_reversal_sort(p) -> list
def bfs_distances(n: int, prefix_only: bool = False) -> dict
def pancake_sort(p) -> list
def bfs_distances_parallel(
    n: int, prefix_only: bool = False, max_workers: int | None = None
) -> dict
```

| Function               | Responsibility and edge cases                                                                                                                           |
| ---------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `reverse`              | Reverses the **1-based inclusive** segment `i..j` and returns a tuple.                                                                                  |
| `simple_reversal_sort` | Returns `[((i, j), permutation), ...]`. Length-0 and length-1 permutations return `[]`. Invalid permutations raise `ValueError`.                        |
| `bfs_distances`        | Returns a dictionary mapping every reachable permutation to its distance from the identity. `n=1` yields `{(1,): 0}`. Negative `n` raises `ValueError`. |
| `pancake_sort`         | Returns the list of 1-based prefix-flip sizes. Length-0 and length-1 permutations return `[]`. Invalid permutations raise `ValueError`.                 |

---

## 9. `biotoolkit.pipeline`

**Responsibility:** the single six-stage end-to-end pipeline used by both the
REPL and the CLI.

```python
SECTION_HEADERS: tuple[str, ...]

def run_pipeline(
    fasta_text,
    enzyme,
    cut_offset=1,
    motif_len=4,
    window=20,
    permutation=None,
    input_label="input.fasta",
) -> str

def run_pipeline_from_files(
    fasta_path,
    enzyme,
    cut_offset=1,
    motif_len=4,
    window=20,
    permutation_path=None,
    input_label=None,
) -> str

def read_text(path: str | Path) -> str
def read_sequences_file(path: str | Path) -> list[str]
def parse_permutation_text(text: str) -> list[int]
def write_report(report: str, path="report.txt") -> None
```

### 9.1 Six stages

The report always contains these six sections in this order:

1. `[Stage 1] FASTA Summary` - record names, lengths, GC content, storage.
2. `[Stage 2] Restriction Sites` - **1-based** recognition-site positions.
3. `[Stage 3] Digest Simulation` - fragment counts and lengths.
4. `[Stage 4] Partial Digest Reconstruction` - point set `X` (0 plus 1-based
   site positions), distance multiset `L`, brute-force solutions,
   branch-and-bound solutions, work counters, mirror relationships, and
   whether the original `X` was recovered.
5. `[Stage 5] Motif Analysis` - greedy, brute-force, and median-string results.
   Uses the FASTA records when there are at least two; otherwise uses
   `data/motif_example.txt`.
6. `[Stage 6] Rearrangement Analysis` - BFS exact reversal distance, simple
   reversal sort, pancake sort, and approximation ratios. Uses the explicit
   permutation when supplied; otherwise `data/permutation.txt`.

### 9.2 Pipeline edge cases

- Invalid FASTA text produces an error line inside Stage 1; the report is still
  returned with all six sections.
- An empty enzyme skips Stages 2-4.
- A motif length longer than the shortest sequence skips Stage 5 with a clear
  message.
- An empty or invalid permutation is reported in Stage 6 without crashing.
- `run_pipeline` never writes files. Callers use `write_report`.
- `run_pipeline_from_files` uses the FASTA base name as the report label, so no
  absolute path enters the report.
- `write_report` writes UTF-8 with LF (`\n`) line endings.

### 9.3 Complexity guards

These are general safety limits, not input-specific shortcuts:

- `BFS_LIMIT = 8` - Stage 6 skips BFS above this permutation length.
- `PDP_BRUTE_LIMIT = 8` - Stage 4 skips brute-force PDP above this point count.

---

## 10. `biotoolkit.repl`

**Responsibility:** interactive environment with persistent variables and a
safe, explicit function registry.

```python
def build_registry() -> dict
def pipeline_command(fasta, enzyme, cut_offset=1, motif_len=4, window=20,
                     permutation=None, output="report.txt",
                     input_label=None)
def evaluate_expression(source: str, env: dict, registry: dict)
def execute_line(line: str, env: dict, registry: dict) -> tuple[str, bool]
def run_repl() -> None
def main() -> int
```

- Built-ins: `help`, `help <name>`, `ls`, `set <name> = <expr>`, `quit`
  (`exit` is an alias).
- Bare assignment `name = <expr>` is also accepted.
- Expressions support literals, variables, list/tuple displays, unary `+`/`-`
  on numbers, and direct calls to registered functions. Arbitrary Python
  `eval`, attribute access, imports, comprehensions, and operators are
  rejected.
- `pipeline(...)` calls `run_pipeline_from_files`, writes `report.txt`, and
  returns the report string.

---

## 11. `biotoolkit.cli`

**Responsibility:** `argparse` subcommand interface.

Subcommands: `fasta`, `translate`, `mutate`, `digest`, `pdp-brute`, `pdp-bb`,
`motif-score`, `motif-search`, `reversals`, `pancake`, `pipeline`.

- `mutate` classifies the **supplied** original/mutated pair; it does not
  generate a mutation.
- `pipeline` writes the report to `report.txt` by default and prints it.
- Handled errors print `Error: ...` to stderr and return exit code `1`.
- `argparse` usage errors return exit code `2`.

---

---

## 12. Parallel Processing (Bonus A)

Bonus A introduces parallel alternatives to three existing algorithms using
Python's `concurrent.futures.ProcessPoolExecutor`.

| Parallel API                 | Sequential counterpart | Parallelization strategy                                                             |
| ---------------------------- | ---------------------- | ------------------------------------------------------------------------------------ |
| `brute_force_pdp_parallel`   | `brute_force_pdp`      | Partitions the search by candidate points.                                           |
| `brute_force_motif_parallel` | `brute_force_motif`    | Partitions candidate motif start positions.                                          |
| `bfs_distances_parallel`     | `bfs_distances`        | Expands BFS frontier partitions level by level, with local and global deduplication. |

All parallel functions accept an optional `max_workers` argument. When omitted,
the executor chooses its default worker count.

The original sequential functions remain available and unchanged. Parallel
functions preserve their corresponding sequential results. Parallel execution
may be slower for small workloads because of process startup and communication
overhead.

Benchmark results and methodology are documented in `BONUS_A_REPORT.md`.

## 13. Ownership and review

Team member names are not available in the supplied workspace. Replace the
placeholders below before submission.

| Module                   | Primary owner                | Secondary reviewer                |
| ------------------------ | ---------------------------- | --------------------------------- |
| `lab1_dna.py`            | `[PRIMARY_OWNER_LAB1]`       | `[SECONDARY_REVIEWER_LAB1]`       |
| `lab2_ops.py`            | `[PRIMARY_OWNER_LAB2]`       | `[SECONDARY_REVIEWER_LAB2]`       |
| `lab3_pdp_brute.py`      | `[PRIMARY_OWNER_LAB3]`       | `[SECONDARY_REVIEWER_LAB3]`       |
| `lab4_pdp_bb.py`         | `[PRIMARY_OWNER_LAB4]`       | `[SECONDARY_REVIEWER_LAB4]`       |
| `lab5_motif_score.py`    | `[PRIMARY_OWNER_LAB5]`       | `[SECONDARY_REVIEWER_LAB5]`       |
| `lab6_motif_search.py`   | `[PRIMARY_OWNER_LAB6]`       | `[SECONDARY_REVIEWER_LAB6]`       |
| `lab7_rearrangements.py` | `[PRIMARY_OWNER_LAB7]`       | `[SECONDARY_REVIEWER_LAB7]`       |
| `pipeline.py`            | `[PRIMARY_OWNER_PIPELINE]`   | `[SECONDARY_REVIEWER_PIPELINE]`   |
| `repl.py` / `cli.py`     | `[PRIMARY_OWNER_INTERFACES]` | `[SECONDARY_REVIEWER_INTERFACES]` |
| `tests/`                 | `[PRIMARY_OWNER_TESTS]`      | `[SECONDARY_REVIEWER_TESTS]`      |
