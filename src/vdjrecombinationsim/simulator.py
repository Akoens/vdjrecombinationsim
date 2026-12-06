from __future__ import annotations

import random
from collections.abc import Iterator

from .germline import Germline
from .recombination import Rearrangement, recombine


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
        functional = attempt = 0
        while functional < self.count:
            attempt += 1
            rearrangement = recombine(self.germline, rng, attempt)
            functional += rearrangement.functional
            yield rearrangement
