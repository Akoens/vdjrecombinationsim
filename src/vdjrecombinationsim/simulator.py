from __future__ import annotations

import random
from collections.abc import Iterator

from .germline import Germline
from .recombination import Rearrangement, recombine

# Stop with an error when this many attempts in a row fail: the germline can probably never work
# (e.g. a stop codon inside every V). Normally about 1 in 4 attempts is functional.
MAX_FAILURES_IN_A_ROW = 10_000


class RecombinationSimulation:
    def __init__(self, germline: Germline, seed: int = 42, count: int = 10) -> None:
        """
        :param germline: the scanned germline locus.
        :param seed: seed for the random generator; the same seed gives the same run.
        :param count: number of functional rearrangements to stop at.
        """
        self.germline = germline
        self.seed = seed
        self.count = count

    def run(self) -> Iterator[Rearrangement]:
        """Yield every attempt, functional or not, until `count` functional ones were made."""
        rng = random.Random(self.seed)
        functional = attempt = failures = 0
        while functional < self.count:
            attempt += 1
            rearrangement = recombine(self.germline, rng, attempt)
            functional += rearrangement.functional
            failures = 0 if rearrangement.functional else failures + 1
            yield rearrangement
            if failures >= MAX_FAILURES_IN_A_ROW:
                raise RuntimeError(f"{failures} attempts in a row were non-functional; this germline "
                                   "probably can never produce a functional chain.")
