"""
Simulates V(D)J recombination of the variable region of a B-cell immunoglobulin heavy chain.
Run `vdjsim --help` for the options.

Created on 2024-12-16 11:23
A F Koens
"""
import argparse
import os
import sys
from collections import Counter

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


def whole_number(minimum: int):
    """An argparse type: a whole number of at least `minimum`, with a readable error otherwise."""
    def parse(text: str) -> int:
        if not text.lstrip("-").isdigit() or int(text) < minimum:
            raise argparse.ArgumentTypeError(f"must be a whole number of at least {minimum}, got {text!r}")
        return int(text)
    return parse


def parse_args(argv: list[str] | None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        prog="vdjsim",
        description="Simulates V(D)J recombination of the variable region of a B-cell heavy chain.")
    parser.add_argument("--seed", type=whole_number(0), default=42, metavar="N",
                        help="random seed; the same seed gives the same output (default: 42)")
    parser.add_argument("--count", type=whole_number(1), default=10, metavar="N",
                        help="stop after this many functional rearrangements (default: 10)")
    parser.add_argument("--germline", metavar="FASTA", default=germline_module.DEFAULT_FASTA,
                        help="germline locus FASTA (default: the packaged artificial locus)")
    parser.add_argument("--visual", action="store_true",
                        help="open a window that animates the rearrangements instead of printing")
    parser.add_argument("--delay", type=whole_number(1), default=700, metavar="MS",
                        help="visual mode: milliseconds per animation step (default: 700)")
    return parser.parse_args(argv)


def main(argv: list[str] | None = None) -> None:
    args = parse_args(argv)
    try:
        germline = germline_module.load(args.germline)
    except (OSError, ValueError) as error:
        raise SystemExit(f"Could not read the germline: {error}")
    simulation = RecombinationSimulation(germline, seed=args.seed, count=args.count)

    if args.visual:
        try:
            from .visual import show  # tkinter is only imported when asked for
        except ImportError as error:
            raise SystemExit(f"--visual needs Tk, which this Python lacks ({error}). Use `uv run vdjsim --visual`, "
                             "which uses a Python that includes Tk, or run without --visual.")
        show(simulation, delay=args.delay)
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
