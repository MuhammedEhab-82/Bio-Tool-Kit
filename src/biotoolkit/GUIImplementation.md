# BioKit GUI – Implementation Summary

## Overview

This contribution adds a graphical user interface (GUI) to the existing **BioKit: Bioinformatics Toolkit** project.

The GUI is implemented in Python using **Tkinter** and **tkinter.Canvas**. It provides a visual way to explore selected bioinformatics operations while keeping the existing command-line interface (CLI), REPL, pipeline, and core algorithms separate and unchanged.

## Implemented Features

### 1. FASTA File Import
- Load `.fasta`, `.fa`, and `.fna` files.
- Parse FASTA records using the existing `parse_fasta()` function.
- Display a summary containing:
  - Number of sequences.
  - Total number of bases.
  - Overall GC content.
  - Individual sequence lengths and GC percentages.
- Keep the loaded FASTA records available when navigating between GUI pages.

### 2. Restriction Map
- Select a DNA sequence from the loaded FASTA file.
- Enter a restriction enzyme recognition sequence.
- Set the cut offset.
- Find recognition sites using the existing `find_sites()` function.
- Simulate digestion using the existing `digest()` function.
- Draw a to-scale restriction map on a Tkinter Canvas.
- Display recognition sites, cut boundaries, fragment lengths, and digest results.

### 3. GC Analysis
- Select a DNA sequence.
- Configure the sliding-window size and step size.
- Calculate GC percentage for each valid window using the existing `gc_content()` function.
- Draw the GC percentages as a line plot using Tkinter Canvas.
- Highlight all windows tied for the highest GC percentage.
- Display the average GC percentage, highest GC percentage, and window positions.

### 4. Motif Logo
- Configure the motif length.
- Run the existing `greedy_motif_search()` algorithm on the loaded sequences.
- Use existing motif functions to calculate the profile, consensus, score, and information content:
  - `profile()`
  - `consensus()`
  - `score()`
  - `info_content()`
- Draw a motif sequence logo using Tkinter Canvas.
- Display the discovered motifs, consensus sequence, motif score, information content, and nucleotide profile table.

### 5. Permutation Visualization
- Enter a permutation manually or load it from a text file.
- Generate reversal-sorting steps using the existing `simple_reversal_sort()` algorithm.
- Display the permutation state at each step.
- Highlight the section reversed in the current step.
- Navigate through the steps using **Previous** and **Next**.
- Display the number of reversal operations and the final sorted permutation.

## Design and Interface
- Single-window interface with an Overview page and separate pages for the four visualizations.
- Simple navigation between analysis tools.
- Dark color palette with clear contrast.
- Scrollable content area.
- Visualizations are drawn using `tkinter.Canvas`.

## Technical Implementation

### Main GUI file
`src/biotoolkit/gui.py`

### Main class and entry point
- `BioKitGUI`: builds the application interface and manages GUI state.
- `main()`: creates the Tkinter root window and starts the application event loop.

### Existing project functions reused
The GUI imports and reuses functions from the existing project modules:

- `lab1_dna.py`: `parse_fasta`, `gc_content`, `find_sites`
- `lab2_ops.py`: `digest`
- `lab5_motif_score.py`: `profile`, `consensus`, `score`, `info_content`, `greedy_motif_search`
- `lab7_rearrangements.py`: `simple_reversal_sort`

The GUI does not reimplement these core algorithms. It calls the existing functions and focuses on collecting input, presenting results, and drawing visualizations.

## Requirements

- Python 3.10 or newer, as specified by the project.
- Tkinter (normally included with standard Python installations).
- No additional third-party GUI framework is required.
- The project uses its existing package configuration and dependencies.

## How to Run the GUI

Run the following commands from the **project root directory**.

First, install the project in editable mode if it has not already been installed:

```bash
python -m pip install -e .
```

Then launch the GUI:

```bash
python -m biotoolkit.gui
```

The GUI opens in a separate desktop window.

## Existing CLI and REPL

The GUI is an additional interface. It does not replace the existing CLI or REPL.

Run the REPL using:

```bash
python -m biotoolkit
```

Run the CLI help using:

```bash
python -m biotoolkit.cli --help
```

## Scope of This Contribution

- Added a Tkinter-based GUI in `src/biotoolkit/gui.py`.
- Connected the GUI to existing BioKit algorithms.
- Added visual representations for restriction mapping, GC sliding-window analysis, motif analysis, and permutation reversal sorting.
- Kept the existing CLI, REPL, and pipeline as separate interfaces.
- No new third-party GUI dependency is required.

## Verification Checklist

Before merging the GUI branch, run these checks from the project root:

```bash
python -m py_compile src/biotoolkit/gui.py
python -m biotoolkit.gui
python -m compileall src/biotoolkit
python -m unittest discover -s tests -v
```

Also test the GUI manually:
1. Open the GUI.
2. Load a FASTA file.
3. Open each of the four analysis pages.
4. Test the controls and confirm that results update correctly.
5. Confirm that the CLI and REPL still launch independently.
