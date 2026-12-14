# BioKit Technical Contract

This document explains the public functions of **BioKit: Integrated Bioinformatics Toolkit**. It records what each module does, the inputs and outputs of its functions, indexing rules, and important edge cases.

The seven lab modules keep the behavior and return formats of the supplied lab implementations. The project adds input handling, consistent output ordering, the pipeline, user interfaces, and the parallel functions listed in the Bonus A section.

---

## 1. Project-wide rules

### Python and dependencies

- Requires Python **3.10 or newer**.
- Uses only the Python standard library at runtime.
- Has no third-party runtime dependencies.
- Uses Hatchling only to build the package.
- The desktop GUI uses Tkinter, which is normally included with Python.

### DNA input

- The DNA alphabet used by functions that validate DNA is `A`, `C`, `G`, and `T`.
- Those validation functions accept lowercase input by converting it to uppercase.
- Invalid DNA characters raise `ValueError` in functions that validate the DNA alphabet.
- `gc_content` is different: it counts `C` and `G`, then divides by the full sequence length. Other characters are not counted as `C` or `G`, but they remain part of the denominator.

### Indexing rules

| Function or operation | Indexing rule |
|---|---|
| `lab1_dna.find_sites` | Returns **1-based** start positions. |
| `lab1_dna.most_gc_rich_window` | Returns a **0-based** start position. |
| `lab2_ops.digest` | Uses **0-based** cut positions. The cut is `site_start + cut_offset`. |
| Pipeline Stage 2 | Displays restriction-site positions as **1-based** biological positions. |
| Pipeline Stage 4 | Uses point coordinates as values, not as sequence indexes. |
| `lab5_motif_score.consensus_score` | Takes **1-based** motif start positions. |
| `lab5_motif_score.brute_force_motif` | Returns **1-based** motif start positions. |
| `lab6_motif_search.nearest_windows` | Returns **1-based** motif start positions. |
| `lab7_rearrangements.reverse` | Uses **1-based, inclusive** endpoints. |
| Reversal-sort functions | Return reversal endpoints using **1-based, inclusive** positions. |
| Permutations | Contain each integer from `1` to `n` exactly once. |

### Repeatable results

- Multisets keep repeated values (their multiplicities).
- Solution lists are sorted in a consistent order.
- Pipeline reports do not include timestamps, absolute paths, hostnames, or locale-dependent formatting.
- The algorithms do not use randomness. If randomness is added later, use seed `42`.

---

## 2. Package information

- `biotoolkit.__version__` contains the package version (`"0.1.0"`).
- Running `python -m biotoolkit` starts the REPL through `__main__.py`.

---

## 3. Lab 1 — `lab1_dna.py`

**Purpose:** Basic DNA operations, GC content, hydrogen bonds, restriction-site search, FASTA parsing, and sequence storage size.

### Public API

| Name | Return value | Description and important cases |
|---|---|---|
| `COMPLEMENT` | `dict[str, str]` | Maps each DNA base to its complementary base. |
| `complement(seq)` | `str` | Returns the DNA complement. Empty input returns `""`. Invalid DNA characters raise `ValueError`. |
| `reverse_complement(seq)` | `str` | Returns the reverse complement. Empty input returns `""`. |
| `gc_content(seq)` | `float` | Returns the fraction of the sequence made of `C` and `G`. Empty input returns `0.0`. |
| `hydrogen_bonds(seq)` | `int` | Counts 2 bonds for each A-T pair and 3 for each C-G pair. Empty input returns `0`; invalid DNA characters raise `ValueError`. |
| `is_palindromic_site(seq)` | `bool` | Returns whether the sequence equals its reverse complement. Empty input returns `True`. |
| `find_sites(seq, site)` | `list[int]` | Finds every matching site, including overlapping matches. Positions are 1-based. An empty `site` raises `ValueError`. Matching is case-insensitive. |
| `most_gc_rich_window(seq, window)` | `tuple[int, str, float]` | Returns `(0-based start, window sequence, GC fraction)`. If two windows tie, returns the earlier one. A non-positive window or a window longer than the sequence raises `ValueError`. |
| `parse_fasta(text)` | `dict[str, str]` | Returns `{record_name: sequence}`. Uses the first word in each FASTA header as the name, joins sequence lines, and converts sequences to uppercase. Blank lines are ignored. Missing headers, sequence text before the first header, or text with no records raise `ValueError`. Duplicate names are replaced by the last record. |
| `storage_mb(seq)` | `float` | Returns the sequence size in MiB, using 1 byte per character and `1024 * 1024` bytes per MiB. Empty input returns `0.0`. |

---

## 4. Lab 2 — `lab2_ops.py`

**Purpose:** Transcription, translation, mutation classification, PCR calculations, restriction digestion, and sequence-copying strategies.

### Public API

| Name | Return value | Description and important cases |
|---|---|---|
| `CODON_TABLE` | `dict[str, str]` | Maps DNA codons to amino acids. Stop codons map to `"*"`. |
| `transcribe(dna)` | `str` | Converts DNA to mRNA by replacing `T` with `U`. |
| `translate(mrna)` | `str` | Starts translating at the first `ATG` and stops at the first stop codon. Treats `U` as `T`. Returns `""` if there is no start codon. Ignores an incomplete final codon. A complete invalid codon raises `ValueError`. |
| `classify(orig, mut)` | `str` | Classifies the supplied original and mutated sequences as `"Silent"`, `"Missense"`, `"Nonsense"`, or `"Frameshift"`. It classifies the given change; it does not create a mutation. |
| `pcr_copies(cycles, efficiency=1.0)` | `float` | Returns `(1 + efficiency) ** cycles`. |
| `cycles_needed(target, efficiency=1.0)` | `int` | Returns the smallest cycle count that reaches the target. Returns `0` if the target is already reached. If `target > 1` and efficiency is not positive, raises `ValueError`. |
| `digest(seq, site, cut_offset)` | `list[str]` | Splits the sequence at restriction sites and returns fragments in sequence order. Matching is case-insensitive; fragments keep the original sequence's letter case. No matching site returns the whole sequence as one fragment. An empty site or negative offset raises `ValueError`. |
| `copy_sequential(s, n)` | `tuple[list[str], int]` | Returns `(copies, operation_count)`. The number of copies and operations is `2 ** n`. |
| `copy_doubling(s, n)` | `tuple[list[str], int]` | Returns `(copies, operation_count)`. The number of copies is `2 ** n`; the operation count is `n`. |

---

## 5. Lab 3 — `lab3_pdp_brute.py`

**Purpose:** Solve the Partial Digest Problem (PDP) using brute force.

### Public API

| Name | Return value | Description and important cases |
|---|---|---|
| `delta_multiset(X)` | `Counter` | Returns the multiset of all pairwise absolute differences between points in `X`. Repeated distances are kept. |
| `n_from_len(m)` | `int` or `None` | Returns `n` when `n * (n - 1) // 2 == m`; otherwise returns `None`. |
| `brute_force_pdp(L)` | `list[list[int]]` | Returns the valid point sets, each containing `0` and `max(L)`. Returns `[]` for empty `L` or when its length is not triangular. Solutions are sorted. |
| `brute_force_pdp_parallel(L, max_workers=None)` | `list[list[int]]` | Parallel version of `brute_force_pdp`. It returns the same sorted solutions. `max_workers` optionally sets the number of worker processes. |
| `mirror(X)` | `list[int]` | Returns the sorted mirrored points `max(X) - x`. Empty input returns `[]`. |

---

## 6. Lab 4 — `lab4_pdp_bb.py`

**Purpose:** Solve the Partial Digest Problem using branch and bound, and solve the simplified version (SPDP).

### Public API

| Name | Return value | Description and important cases |
|---|---|---|
| `distances(y, X)` | `Counter` | Returns the multiset of distances from `y` to every point in `X`. |
| `partial_digest(L)` | `tuple[list[list[int]], dict]` | Returns `(solutions, stats)`. `stats` contains integer counters named `calls` and `tested`. Empty `L` returns `([], {"calls": 0, "tested": 0})`. Solutions are sorted. |
| `place(L, X, w, sols, stats)` | `None` | Recursive helper used by `partial_digest`. It updates `sols` and `stats` in place. |
| `spdp(gamma, lam)` | `tuple` | Returns `(w, pairs, solutions)`. Solutions are sorted. Fewer than two values in `gamma` raises `ValueError`. |

---

## 7. Lab 5 — `lab5_motif_score.py`

**Purpose:** Build motif profiles, find consensus sequences, calculate scores and information content, and search for motifs.

### Public API

| Name | Return value | Description and important cases |
|---|---|---|
| `profile(sub)` | `dict[str, list[int]]` | Returns the counts for `A`, `C`, `G`, and `T` at each column. Requires at least one non-empty motif and equal motif lengths. |
| `consensus(sub)` | `str` | Returns the most common base in each column. Ties follow `Counter.most_common` insertion order. Requires non-empty motifs of equal length. |
| `score(sub)` | `int` | Returns the sum of the highest base count in each column. |
| `info_content(counts)` | `float` | Returns the information content in bits for one column. Negative counts raise `ValueError`; all-zero counts return `0.0`. |
| `consensus_score(dna, s, l)` | `int` | Scores motifs of length `l` at the supplied 1-based start positions `s`. |
| `windows(s, l)` | `list[str]` | Returns every substring of length `l`. A non-positive `l` or `l > len(s)` raises `ValueError`. |
| `greedy_motif_search(dna, l)` | `list[str]` | Returns one motif for each sequence. Requires at least two sequences and a positive motif length that fits every sequence. |
| `brute_force_motif(dna, l)` | `tuple` | Returns `(1-based positions, score)`. Requires at least one sequence and a positive motif length that fits every sequence. |
| `brute_force_motif_parallel(dna, l, max_workers=None)` | `tuple` | Parallel version of `brute_force_motif`. Keeps the same result and tie-breaking behavior. `max_workers` optionally sets the number of worker processes. |

---

## 8. Lab 6 — `lab6_motif_search.py`

**Purpose:** Calculate Hamming distances and find median strings using brute force or branch and bound.

### Public API

| Name | Return value | Description and important cases |
|---|---|---|
| `ALPHABET` | `str` | The search alphabet: `"ACGT"`. |
| `hamming(a, b)` | `int` | Counts mismatches at aligned positions. Any extra characters at the end of the longer string are ignored. |
| `total_distance(w, dna)` | `int` | Adds the minimum Hamming distance from `w` to each sequence. Empty `dna`, an empty motif, or a motif longer than a sequence raises `ValueError`. |
| `brute_force_median(dna, l)` | `tuple[str, int]` | Returns `(median_string, total_distance)`. Ties are resolved by choosing the alphabetically first string. |
| `nearest_windows(v, dna)` | `list[int]` | Returns the 1-based position of the closest window to `v` in each sequence. Empty input, an empty motif, or a motif longer than a sequence raises `ValueError`. |
| `median_string_bb(dna, l)` | `tuple` | Returns `(median, distance, visited_nodes, leaves)`. Requires at least one sequence and a positive motif length that fits every sequence. |

---

## 9. Lab 7 — `lab7_rearrangements.py`

**Purpose:** Sort permutations using reversals and calculate reversal distances.

### Public API

| Name | Return value | Description and important cases |
|---|---|---|
| `reverse(p, i, j)` | `tuple` | Reverses the segment from `i` to `j`, including both endpoints. The endpoints are 1-based. |
| `simple_reversal_sort(p)` | `list` | Returns each step as `((i, j), permutation_after_step)`. Endpoints are 1-based and inclusive. Empty or one-item permutations return `[]`. Invalid permutations raise `ValueError`. |
| `bfs_distances(n, prefix_only=False)` | `dict` | Returns each reachable permutation and its distance from the identity permutation. With `prefix_only=True`, only reversals starting at position 1 are used. Negative `n` raises `ValueError`; `n=1` returns `{(1,): 0}`. |
| `bfs_distances_parallel(n, prefix_only=False, max_workers=None)` | `dict` | Parallel version of `bfs_distances`. It returns the same distance mapping. Negative `n` raises `ValueError`. `max_workers` optionally sets the number of worker processes. |
| `pancake_sort(p)` | `list[int]` | Returns the sizes of the prefix reversals used to sort the permutation. The sizes are 1-based. Empty or one-item permutations return `[]`. Invalid permutations raise `ValueError`. |

---

## 10. The six-stage pipeline — `pipeline.py`

**Purpose:** Run the project's six analysis stages in one place. The CLI and REPL use this same pipeline.

### Public API

| Name | Return value | Description |
|---|---|---|
| `SECTION_HEADERS` | `tuple[str, ...]` | The six report section headers, in order. |
| `run_pipeline(fasta_text, enzyme, cut_offset=1, motif_len=4, window=20, permutation=None, input_label="input.fasta")` | `str` | Runs the pipeline on FASTA text and returns the complete report. It does not write a file. `window` is currently written to the report header; it does not affect the analysis. |
| `run_pipeline_from_files(fasta_path, enzyme, cut_offset=1, motif_len=4, window=20, permutation_path=None, input_label=None)` | `str` | Reads the input files, runs the pipeline, and returns the report. |
| `read_text(path)` | `str` | Reads a text file. |
| `read_sequences_file(path)` | `list[str]` | Reads sequences from a file and returns them as a list. |
| `parse_permutation_text(text)` | `list[int]` | Parses integer values from permutation text. |
| `write_report(report, path="report.txt")` | `None` | Writes the report as UTF-8 text using `\n` line endings. |

### Pipeline stages

The report always includes these six sections in this order:

1. **FASTA Summary:** record names, sequence lengths, GC content, and storage size.
2. **Restriction Sites:** recognition-site positions, shown as 1-based positions.
3. **Digest Simulation:** number of fragments and their lengths.
4. **Partial Digest Reconstruction:** point set `X`, distance multiset `L`, solutions from both PDP algorithms, work counters, mirror relationships, and whether the original point set was recovered. `X` contains `0` and the 1-based site positions.
5. **Motif Analysis:** greedy, brute-force, and median-string results. Uses the FASTA sequences when at least two records are available; otherwise it uses `data/motif_example.txt`.
6. **Rearrangement Analysis:** BFS reversal distance, simple reversal sort, pancake sort, and approximation ratios. Uses the supplied permutation; if none is supplied, it uses `data/permutation.txt`.

### Pipeline special cases

- Invalid FASTA input is reported in Stage 1. The pipeline still returns a report with all six sections.
- An empty enzyme causes Stages 2–4 to be skipped.
- If the motif length is longer than the shortest sequence, Stage 5 is skipped with a message.
- An empty or invalid permutation is reported in Stage 6 without crashing the pipeline.
- `run_pipeline` does not write files. Use `write_report` when a file is needed.
- `run_pipeline_from_files` uses the FASTA file's base name as the report label, not its full path.

### Runtime limits for expensive steps

- `BFS_LIMIT = 8`: Stage 6 skips BFS when the permutation length is greater than 8.
- `PDP_BRUTE_LIMIT = 8`: Stage 4 skips brute-force PDP when the point count is greater than 8.

These limits prevent expensive searches from taking too long on large inputs.

---

## 11. Interactive interface — `repl.py`

**Purpose:** Provide an interactive session where users can call registered BioKit functions and keep variables between commands.

### Public API

| Name | Return value | Description |
|---|---|---|
| `build_registry()` | `dict` | Builds the list of functions available in the REPL. |
| `evaluate_expression(source, env, registry)` | `object` | Evaluates one supported expression using stored variables and registered functions. |
| `execute_line(line, env, registry)` | `tuple[str, bool]` | Executes one command and returns its output and whether the REPL should continue. |
| `run_repl()` | `None` | Starts the interactive session. |
| `main()` | `int` | REPL command-line entry point. |

The REPL supports these built-in commands:

- `help` and `help <name>`: show general help or help for one function.
- `ls`: list variables stored in the current session.
- `set <name> = <expression>`: evaluate an expression and save its result.
- `quit` or `exit`: leave the REPL.
- `name = <expression>`: direct variable assignment is also supported.

Expressions can contain basic values, variables, lists, tuples, unary `+` or `-` on numbers, and direct calls to registered functions. The REPL does not use Python `eval`. It rejects imports, attribute access, comprehensions, arbitrary operators, and other unsupported Python expressions.

The registered `pipeline(...)` command calls `run_pipeline_from_files`, writes `report.txt` by default, and returns the report text.

---

## 12. Command-line interface — `cli.py`

**Purpose:** Provide BioKit commands through `argparse`.

### Public API

| Name | Return value | Description |
|---|---|---|
| `build_parser()` | `argparse.ArgumentParser` | Creates the command-line parser and its subcommands. |
| `main(argv=None)` | `int` | Runs the selected command and returns an exit code. |

Available subcommands:

`fasta`, `translate`, `mutate`, `digest`, `pdp-brute`, `pdp-bb`, `motif-score`, `motif-search`, `reversals`, `pancake`, and `pipeline`.

Important behavior:

- `mutate` compares and classifies the original and mutated sequences supplied by the user. It does not generate a mutation.
- `pipeline` writes `report.txt` by default and prints the report.
- Handled command errors are printed to standard error and return exit code `1`.
- `argparse` usage errors return exit code `2`.

---

## 13. Graphical interface — `gui.py`

**Purpose:** Provide a desktop interface using Tkinter. The GUI calls existing BioKit functions instead of implementing the core algorithms again.

Main items:

- `BioKitGUI`: builds the window, pages, controls, and visualizations.
- `main()`: creates the Tkinter window and starts the GUI event loop.

The GUI supports:

1. **FASTA import:** loads `.fasta`, `.fa`, and `.fna` files and shows sequence summaries.
2. **Restriction map:** finds restriction sites, simulates digestion, and draws the restriction map.
3. **GC analysis:** calculates GC content across windows and draws a chart.
4. **Motif logo:** runs greedy motif search and displays the motif profile, consensus, score, and information content.
5. **Permutation visualization:** shows the steps produced by `simple_reversal_sort` and lets the user move between steps.

Run the GUI from the project root with:

```powershell
python -m biotoolkit.gui
```

---

## 14. Parallel processing — Bonus A

Bonus A adds parallel versions of three existing algorithms. They use `ProcessPoolExecutor` from Python's standard library.

| Parallel function | Module | Sequential function | How the work is divided |
|---|---|---|---|
| `brute_force_pdp_parallel` | `lab3_pdp_brute.py` | `brute_force_pdp` | Divides the candidate point combinations among worker processes. |
| `brute_force_motif_parallel` | `lab5_motif_score.py` | `brute_force_motif` | Divides the candidate start positions in the first DNA sequence. |
| `bfs_distances_parallel` | `lab7_rearrangements.py` | `bfs_distances` | Divides each BFS frontier into smaller groups and processes them level by level. |

All three parallel functions accept `max_workers=None`. This allows the caller to set the worker count; when omitted, Python chooses the default.

The original sequential functions are still available and unchanged. The parallel functions are designed to return the same results as their sequential versions. They may be slower for small inputs because starting processes and sharing results adds overhead.

Benchmark methods and results are documented in `BONUS_A_REPORT.md`. The benchmark scripts are `benchmark_parallel.py` and `benchmark_bfs_stress.py`.

---

## 15. Module ownership and review

Before submission, enter one team member as the **Primary Owner** and another as the **Secondary Reviewer** for every listed module or interface component. The owner is mainly responsible for the item; the reviewer checks it.

Replace each `[Name]` placeholder with an actual team member's name. These placeholders are temporary and must not remain in the submitted version.

| Module or component | Primary owner      | Secondary reviewer |
|---|--------------------|--------------------|
| `pipeline.py` | `[Ehab]`           | `[Ahmed]`          |
| `repl.py` — REPL | `[Mariam]`         | `[Nour]`     |
| `cli.py` — CLI | `[Mohamed Yasser]` | `[Abdelrahman]`           |
| `gui.py` — GUI | `[Mariam]`         | `[Nour]`            |
| `benchmark_parallel.py` — Bonus A | `[Mohamed Yasser]` | `[Abdelrahman]`           |
| `benchmark_bfs_stress.py` — Bonus A | `[Mohamed Yasser]` | `[Abdelrahman]`           |
| `tests/test_labs.py` | `[Ehab]`           | `[Ahmed]`             |
| `tests/test_pipeline.py` | `[Ehab]`           | `[Ahmed]`             |
