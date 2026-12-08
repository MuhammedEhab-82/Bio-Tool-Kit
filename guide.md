# BioKit – Windows User Guide

This guide explains how to install, run, and use **BioKit: Integrated Bioinformatics Toolkit** on Windows.

## 1. Requirements

- Windows 10 or later.
- Python 3.10 or newer.
- VS Code (optional).

Check if Python is installed:

```powershell
py --version
```

If Python is not installed, download it from [python.org](https://www.python.org/downloads/). During installation, enable **Add Python to PATH**.

## 2. Install BioKit

Open the project folder in VS Code, then open a PowerShell terminal.

Make sure you are inside the project root (the folder containing `pyproject.toml`).

Example:

```powershell
cd E:\7mhab\coding\bio_project\BioKit
```

Create a virtual environment:

```powershell
py -m venv .venv
```

Activate it:

```powershell
.\.venv\Scripts\Activate.ps1
```

If PowerShell blocks script execution, run:

```powershell
Set-ExecutionPolicy -Scope Process -ExecutionPolicy Bypass
```

Then activate the environment again.

Install BioKit:

```powershell
python -m pip install -e .
```

Installation is now complete.

> **Important:** If you move the project to another folder, delete the old `.venv` and create a new one. Virtual environments are linked to their original project location.

## 3. Run BioKit

### Interactive Mode (REPL)

Start the interactive environment:

```powershell
biotoolkit
```

You should see:

```text
biotoolkit>
```

Available built-in commands:

| Command | Description |
|---|---|
| `help` | Display available commands and functions. |
| `ls` | List session variables. |
| `help function_name` | Display information about a specific function. |
| `quit` | Exit the program. |

Example:

```text
biotoolkit> reverse_complement("ATGC")
'GCAT'
```

### Command Line Interface (CLI)

Display all available commands:

```powershell
toolkit --help
```

Display help for a specific command:

```powershell
toolkit fasta --help
```

Examples:

**FASTA analysis:**

```powershell
toolkit fasta --fasta data/example.fasta --window 20
```

**DNA translation:**

```powershell
toolkit translate --sequence ATGGCTTAA
```

**Restriction digestion:**

```powershell
toolkit digest --sequence AAGAATTCCTGAATTCGG --enzyme GAATTC --cut-offset 1
```

## 4. Run the Full Pipeline

The pipeline executes all six project stages and combines their results into a single report.

Run:

```powershell
toolkit pipeline --fasta data/example.fasta --enzyme GAATTC --motif-len 4 --window 20
```

After execution, a file named `report.txt` will be created in the project directory.

It contains the results of all six stages.

You can also run the same pipeline from the REPL:

```text
biotoolkit> pipeline("data/example.fasta", "GAATTC", motif_len=4, window=20)
```

## 5. Run Tests

To verify that the project is working correctly, run:

```powershell
python -m unittest discover -s tests -v
```

If all tests pass, you should see an output similar to:

```text
Ran 65 tests

OK
```

## 6. Starting BioKit Next Time

Whenever you reopen the project:

1. Open the BioKit project folder.
2. Open a PowerShell terminal inside the folder.
3. Activate the virtual environment:

```powershell
.\.venv\Scripts\Activate.ps1
```

4. Start BioKit:

```powershell
biotoolkit
```

**Note:** You do not need to run `pip install -e .` every time. It is only required when setting up the environment for the first time or when reinstallation is necessary.

## 7. Troubleshooting

### Python was not found

Try:

```powershell
py --version
```

If the Python Launcher is available, use `py` instead of `python` when creating the virtual environment.

### Unable to activate the virtual environment

Make sure you are inside the correct project folder and that the `.venv` directory exists.

### Fatal error in launcher when using pip

This usually happens when the virtual environment was created in an old project location or the project was moved.

Delete the old environment and recreate it:

```powershell
deactivate
Remove-Item -Recurse -Force .venv
py -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -e .
```

### biotoolkit is not recognized

Make sure the virtual environment is activated, then reinstall the package:

```powershell
python -m pip install -e .
```

### ModuleNotFoundError

Make sure you are inside the project root, the virtual environment is activated, and the package is installed correctly.

---

**BioKit is ready to use!**