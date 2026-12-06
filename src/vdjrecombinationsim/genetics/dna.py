from __future__ import annotations

from .constants import CODON_TO_AMINO_ACIDS, COMPLEMENT_NUCLEOTIDES, NUCLEOTIDES
from .protein import Protein
from .sequence import Sequence


class DNA(Sequence):
    """A DNA sequence (A, C, G, T), read 5' -> 3'."""

    def __init__(self, sequence: str) -> None:
        """
        This class is initialized with a sequence of valid DNA nucleotides in the form of capital ATCG characters.
        :param sequence: a string containing DNA nucleotides.
        """

        if not set(sequence) <= NUCLEOTIDES:
            raise ValueError('Sequence must contain valid nucleotides.')

        super().__init__(sequence)

    def _complement(self) -> str:
        """
        This functions generates a complement string to the DNA sequence str.
        :return: a complement DNA sequence as a string.
        """
        complement_sequence = ''.join(COMPLEMENT_NUCLEOTIDES[nucleotide] for nucleotide in self.sequence)
        return complement_sequence

    def complement(self) -> DNA:
        """
        Creates a complemented DNA sequence.
        :return: DNA instance containing a complemented DNA sequence.
        """
        complement = self._complement()
        return DNA(complement)

    def reverse_complement(self) -> DNA:
        """
        Creates a reverse complemented DNA sequence.
        :return: DNA instance containing a reverse complemented DNA sequence.
        """
        reverse_complement_sequence = self._complement()[::-1]
        return DNA(reverse_complement_sequence)

    def translate(self, start_from: int | str = 0) -> Protein:
        """
        Translates the DNA sequence to a protein sequence.
        :param start_from: start index of the DNA sequence or start from index of subsequence matching string.
        :return: A protein sequence as an instance of Sequence.
        """

        if type(start_from) is not int and type(start_from) is not str:
            raise TypeError(f"Keyword argument 'start_from' can only be int or str, {type(start_from)} was given.")

        # If a subsequence str is given as an argument find the first match in the sequence
        if type(start_from) is int:
            sliding_window = start_from
        else:
            sliding_window = self.sequence.find(start_from)

        if sliding_window < 0:
            raise ValueError(f"{start_from!r} not found in sequence.")

        # Split into codons from the start position; a trailing partial codon is ignored.
        # Stop codons are kept as '*' so callers can see where they are.
        codons = [self.sequence[i:i + 3] for i in range(sliding_window, len(self.sequence) - 2, 3)]

        # Translate the codons to acids and combine them to form a protein.
        acids = "".join([CODON_TO_AMINO_ACIDS[codon] for codon in codons])
        protein = Protein(acids)

        return protein


