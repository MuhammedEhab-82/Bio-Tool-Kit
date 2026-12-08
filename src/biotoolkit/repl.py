"""Interactive BioKit REPL.

The REPL is deliberately independent of the algorithm implementations: it
dispatches only through an explicit registry and evaluates a tiny, safe
expression language with :mod:`ast`.  Arbitrary Python ``eval`` is never used.
"""

from __future__ import annotations

import ast
import inspect
import re
import sys

from .lab1_dna import (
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
from .lab2_ops import (
    classify,
    copy_doubling,
    copy_sequential,
    cycles_needed,
    digest,
    pcr_copies,
    transcribe,
    translate,
)
from .lab3_pdp_brute import brute_force_pdp, delta_multiset, mirror, n_from_len
from .lab4_pdp_bb import distances, partial_digest, spdp
from .lab5_motif_score import (
    brute_force_motif,
    consensus,
    consensus_score,
    greedy_motif_search,
    info_content,
    profile,
    score,
    windows,
)
from .lab6_motif_search import (
    brute_force_median,
    hamming,
    median_string_bb,
    nearest_windows,
    total_distance,
)
from .lab7_rearrangements import (
    bfs_distances,
    pancake_sort,
    reverse,
    simple_reversal_sort,
)
from .pipeline import run_pipeline_from_files, write_report

__all__ = [
    "build_registry",
    "evaluate_expression",
    "execute_line",
    "run_repl",
    "main",
]

_SET_RE = re.compile(r"^set\s+([A-Za-z_]\w*)\s*=(?!=)\s*(.+)$")
_ASSIGN_RE = re.compile(r"^([A-Za-z_]\w*)\s*=(?!=)\s*(.+)$")

_BUILTIN_HELP = {
    "help": "help [name] - show REPL help or help for one function.",
    "ls": "ls - list all variables currently stored in the REPL.",
    "set": "set <name> = <expr> - evaluate an expression and store it.",
    "quit": "quit - leave the REPL (``exit`` is an alias).",
}


def pipeline_command(
    fasta,
    enzyme,
    cut_offset=1,
    motif_len=4,
    window=20,
    permutation=None,
    output="report.txt",
    input_label=None,
):
    """Run the six-stage pipeline, write *output*, and return the report.

    This is the REPL-facing wrapper around
    :func:`biotoolkit.pipeline.run_pipeline`.  ``fasta`` and ``permutation``
    are file paths (``permutation`` may also be an inline permutation string).
    """

    report = run_pipeline_from_files(
        fasta,
        enzyme,
        cut_offset=cut_offset,
        motif_len=motif_len,
        window=window,
        permutation_path=permutation,
        input_label=input_label,
    )
    write_report(report, output)
    return report


def build_registry() -> dict:
    """Return the explicit allowlist of callable functions."""

    return {
        # Lab 1
        "complement": complement,
        "reverse_complement": reverse_complement,
        "gc_content": gc_content,
        "hydrogen_bonds": hydrogen_bonds,
        "is_palindromic_site": is_palindromic_site,
        "find_sites": find_sites,
        "most_gc_rich_window": most_gc_rich_window,
        "parse_fasta": parse_fasta,
        "storage_mb": storage_mb,
        # Lab 2
        "transcribe": transcribe,
        "translate": translate,
        "classify": classify,
        "pcr_copies": pcr_copies,
        "cycles_needed": cycles_needed,
        "digest": digest,
        "copy_sequential": copy_sequential,
        "copy_doubling": copy_doubling,
        # Lab 3
        "delta_multiset": delta_multiset,
        "n_from_len": n_from_len,
        "brute_force_pdp": brute_force_pdp,
        "mirror": mirror,
        # Lab 4
        "distances": distances,
        "partial_digest": partial_digest,
        "spdp": spdp,
        # Lab 5
        "profile": profile,
        "consensus": consensus,
        "score": score,
        "info_content": info_content,
        "consensus_score": consensus_score,
        "windows": windows,
        "greedy_motif_search": greedy_motif_search,
        "brute_force_motif": brute_force_motif,
        # Lab 6
        "hamming": hamming,
        "total_distance": total_distance,
        "brute_force_median": brute_force_median,
        "nearest_windows": nearest_windows,
        "median_string_bb": median_string_bb,
        # Lab 7
        "reverse": reverse,
        "simple_reversal_sort": simple_reversal_sort,
        "bfs_distances": bfs_distances,
        "pancake_sort": pancake_sort,
        # Pipeline
        "pipeline": pipeline_command,
    }


class _SafeEvaluator:
    """Evaluate a restricted subset of Python expressions.

    Supported nodes: literals (str/int/float/bool/None), names stored in the
    environment, list/tuple displays, unary +/- on numbers, and direct calls to
    names present in the registry (with keyword arguments).
    """

    def __init__(self, env: dict, registry: dict):
        self.env = env
        self.registry = registry

    def evaluate(self, source: str):
        try:
            tree = ast.parse(source, mode="eval")
        except SyntaxError as exc:
            raise ValueError(f"Invalid expression: {exc.msg}") from None
        return self.visit(tree.body)

    def visit(self, node):
        method = getattr(self, f"visit_{type(node).__name__}", None)
        if method is None:
            raise ValueError(
                f"Unsupported expression element: {type(node).__name__}"
            )
        return method(node)

    def visit_Constant(self, node):
        value = node.value
        if isinstance(value, (str, int, float, bool)) or value is None:
            return value
        raise ValueError(f"Unsupported literal: {value!r}")

    def visit_Name(self, node):
        if node.id in self.env:
            return self.env[node.id]
        raise NameError(f"Unknown variable: {node.id}")

    def visit_List(self, node):
        return [self.visit(element) for element in node.elts]

    def visit_Tuple(self, node):
        return tuple(self.visit(element) for element in node.elts)

    def visit_UnaryOp(self, node):
        value = self.visit(node.operand)
        if not isinstance(value, (int, float)) or isinstance(value, bool):
            raise ValueError("Unary +/- is only supported for numbers")
        if isinstance(node.op, ast.USub):
            return -value
        if isinstance(node.op, ast.UAdd):
            return +value
        raise ValueError("Unsupported unary operator")

    def visit_Call(self, node):
        if not isinstance(node.func, ast.Name):
            raise ValueError("Only direct calls to registered functions are allowed")
        name = node.func.id
        if name not in self.registry:
            raise NameError(f"Unknown function: {name}")

        args = []
        for argument in node.args:
            if isinstance(argument, ast.Starred):
                raise ValueError("Starred arguments are not supported")
            args.append(self.visit(argument))

        kwargs = {}
        for keyword in node.keywords:
            if keyword.arg is None:
                raise ValueError("**kwargs are not supported")
            kwargs[keyword.arg] = self.visit(keyword.value)

        return self.registry[name](*args, **kwargs)


def evaluate_expression(source: str, env: dict, registry: dict):
    """Safely evaluate one expression using *env* and *registry*."""

    return _SafeEvaluator(env, registry).evaluate(source)


def _format_result(result) -> str:
    if isinstance(result, str) and "\n" in result:
        return result.rstrip("\n")
    return repr(result)


def _help_overview(registry: dict) -> str:
    lines = [
        "BioKit REPL commands:",
        "  help                  Show this help text.",
        "  help <name>           Show the signature and description of a function.",
        "  ls                    List variables stored in this session.",
        "  set <name> = <expr>   Evaluate <expr> and store it in <name>.",
        "  <name> = <expr>       Short assignment form.",
        "  quit                  Exit the REPL (``exit`` also works).",
        "",
        "Available functions:",
    ]
    lines.extend(f"  {name}" for name in sorted(registry))
    return "\n".join(lines)


def _help_for(name: str, registry: dict) -> str:
    if name in _BUILTIN_HELP:
        return _BUILTIN_HELP[name]
    function = registry.get(name)
    if function is None:
        return f"Unknown function or command: {name}"
    try:
        signature = str(inspect.signature(function))
    except (TypeError, ValueError):  # pragma: no cover - defensive
        signature = "(...)"
    description = inspect.getdoc(function) or "(no description available)"
    return f"{name}{signature}\n{description}"


def execute_line(line: str, env: dict, registry: dict) -> tuple[str, bool]:
    """Execute one REPL line.

    Returns ``(text_to_print, should_quit)``.  Errors are converted into a
    printable message so the REPL never crashes on user input.
    """

    stripped = line.strip()
    if not stripped:
        return "", False

    if stripped in {"quit", "exit"}:
        return "", True

    if stripped == "help":
        return _help_overview(registry), False

    if stripped.startswith("help "):
        name = stripped[5:].strip()
        return _help_for(name, registry), False

    if stripped == "ls":
        if not env:
            return "(no variables)", False
        return "\n".join(
            f"{name} = {value!r}" for name, value in sorted(env.items())
        ), False

    match = _SET_RE.match(stripped)
    if match:
        name, expression = match.group(1), match.group(2)
        try:
            env[name] = evaluate_expression(expression, env, registry)
        except Exception as exc:
            return f"Error: {exc}", False
        return "", False

    match = _ASSIGN_RE.match(stripped)
    if match:
        name, expression = match.group(1), match.group(2)
        try:
            env[name] = evaluate_expression(expression, env, registry)
        except Exception as exc:
            return f"Error: {exc}", False
        return "", False

    try:
        result = evaluate_expression(stripped, env, registry)
    except Exception as exc:
        return f"Error: {exc}", False
    return _format_result(result), False


def run_repl() -> None:
    """Run the interactive read-eval-print loop until EOF or ``quit``."""

    registry = build_registry()
    env: dict = {}
    interactive = sys.stdin.isatty()
    prompt = "biotoolkit> " if interactive else ""

    while True:
        try:
            line = input(prompt)
        except EOFError:
            if interactive:
                print()
            break
        except KeyboardInterrupt:
            print("\nKeyboardInterrupt (type ``quit`` to exit)")
            continue

        output, should_quit = execute_line(line, env, registry)
        if output:
            print(output)
        if should_quit:
            break


def main() -> int:
    """Console entry point for ``biotoolkit`` and ``python -m biotoolkit``."""

    run_repl()
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
