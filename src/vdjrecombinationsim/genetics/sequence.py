from __future__ import annotations
from abc import ABC, abstractmethod


class Sequence(ABC):
    """Base class for an immutable biological sequence (DNA, protein) stored as a string."""


    @abstractmethod
    def __init__(self, sequence: str):
        """
        Check that the sequence is a non-empty string, then store it.
        :param sequence: the sequence as a string of one-letter codes.
        """

        if type(sequence) is not str:
            raise TypeError("Sequence must be a string")

        if len(sequence) == 0:
            raise ValueError("Empty sequence")

        # Keep sequence as a private variable
        self._sequence = sequence

    @property
    def sequence(self):
        """
        Read-only: a property without a setter, so the sequence can not be altered externally.
        :return: The content of the sequence as a string.
        """
        return self._sequence

    def __len__(self) -> int:
        """
        Returns the length of the sequence.
        :return: length of sequence as int.
        """
        return len(self.sequence)

    def __eq__(self, other: Sequence) -> bool:
        """
        Compares the _sequence of this instance against the other. So the two can be differentiated
        :param other: Another Sequence instance.
        :return: Boolean of equality between the two instances.
        """
        # Only another Sequence can be equal
        if not isinstance(other, Sequence):
            return False
        # Return equality of sequences
        return self.sequence == other.sequence

    def __str__(self) -> str:
        """
        Returns the sequence string, so the object prints readably.
        :return: the sequence as a string.
        """
        return self.sequence