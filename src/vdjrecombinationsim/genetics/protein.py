from .sequence import Sequence


class Protein(Sequence):
    """A protein as one-letter amino acid codes; '*' marks a stop codon."""

    def __init__(self, sequence: str) -> None:
        super().__init__(sequence)
