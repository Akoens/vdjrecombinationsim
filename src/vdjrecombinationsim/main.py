"""
Simulates V(D)J recombination of the variable region of a B-cell immunoglobulin heavy chain.

Usage:
  vdjsim [--seed=<n>] [--count=<n>] [--germline=<fasta>] [--visual] [--delay=<ms>]
  vdjsim -h | --help

Options:
  --seed=<n>          Random seed; the same seed gives the same output [default: 42].
  --count=<n>         Stop after this many functional rearrangements [default: 10].
  --germline=<fasta>  Germline locus FASTA (default: the packaged artificial locus).
  --visual            Open a window that animates the rearrangements instead of printing.
  --delay=<ms>        Visual mode: milliseconds per animation step [default: 700].
  -h --help           Show this help.

Created on 2024-12-16 11:23
A F Koens
"""
import os
import sys
from collections import Counter

from docopt import docopt

from . import germline as germline_module
from .recombination import Rearrangement
from .simulator import RecombinationSimulation


def describe(r: Rearrangement) -> str:
    status = "FUNCTIONAL" if r.functional else f"NON-FUNCTIONAL ({r.status})"
    return (f"#{r.attempt}  {r.v.name}-{r.d.name}-{r.j.name}  {status}\n"
            f"DNA      {r.dna}\n"
            f"Protein  {r.protein}\n")


def summary(statuses: Counter) -> str:
    total = sum(statuses.values())
    failed = total - statuses["functional"]
    return (f"{statuses['functional']} functional / {total} attempts "
            f"({failed} non-functional: {statuses['frameshift']} frameshift, {statuses['stop codon']} stop codon)")


def number(args: dict, option: str, minimum: int) -> int:
    """Read a whole-number option, or stop with a readable message instead of a traceback."""
    value = args[option]
    if not value.lstrip("-").isdigit() or int(value) < minimum:
        raise SystemExit(f"{option} must be a whole number of at least {minimum}, got {value!r}. See vdjsim --help.")
    return int(value)


def main(argv: list[str] | None = None) -> None:
    args = docopt(str(__doc__), argv=argv)
    seed, count, delay = number(args, "--seed", 0), number(args, "--count", 1), number(args, "--delay", 1)
    try:
        germline = germline_module.load(args["--germline"] or germline_module.DEFAULT_FASTA)
    except (OSError, ValueError) as error:
        raise SystemExit(f"Could not read the germline: {error}")
    simulation = RecombinationSimulation(germline, seed=seed, count=count)

    if args["--visual"]:
        try:
            from .visual import show  # tkinter is only imported when asked for
        except ImportError as error:
            raise SystemExit(f"--visual needs Tk, which this Python lacks ({error}). Use `uv run vdjsim --visual`, "
                             "which uses a Python that includes Tk, or run without --visual.")
        show(simulation, delay=delay)
        return

    statuses = Counter()
    try:
        for r in simulation.run():
            statuses[r.status] += 1
            print(describe(r))
        print(summary(statuses))
    except (ValueError, RuntimeError) as error:  # the germline cannot produce valid rearrangements
        raise SystemExit(f"The simulation stopped: {error}")
    except BrokenPipeError:
        # Output piped into e.g. `head` that stopped reading: exit quietly (recipe from the Python docs).
        os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())


if __name__ == "__main__":
    main()
