"""
One V(D)J recombination attempt on the heavy-chain germline.

Order (heavy chain): D-J join first, then V-DJ. At every coding end:
P-addition (hairpin palindrome) -> exonuclease trimming; then N-addition (TdT) between the ends.
"""
from __future__ import annotations

import random
from dataclasses import dataclass

from .genetics.constants import CONSTANT_AA
from .genetics.dna import DNA
from .germline import Germline, Segment

LENGTHS = (1, 10)  # inclusive range for P-addition, trimming and N-addition
N_WEIGHTS = {"G": 35, "C": 35, "A": 15, "T": 15}  # TdT prefers G/C


@dataclass(frozen=True)
class Junction:
    left_p: int      # P nucleotides added to the 3' end of the left segment
    left_trim: int   # nucleotides then trimmed from that end
    n: str           # N nucleotides inserted
    right_p: int     # P nucleotides added to the 5' end of the right segment
    right_trim: int


@dataclass(frozen=True)
class Rearrangement:
    attempt: int
    v: Segment
    d: Segment
    j: Segment
    vd: Junction
    dj: Junction
    trimmed: tuple[tuple[str, str], ...]  # (kind, seq) in order: V D J C P N pieces, and T = bases trimmed away
    dna: str
    protein: str
    status: str  # "functional" | "frameshift" | "stop codon"

    @property
    def pieces(self) -> tuple[tuple[str, str], ...]:
        """The pieces of the final DNA, in order (the trimmed bases left out)."""
        return tuple(piece for piece in self.trimmed if piece[0] != "T")

    @property
    def functional(self) -> bool:
        return self.status == "functional"


def revcomp(seq: str) -> str:
    return DNA(seq).reverse_complement().sequence


def check_12_23(left: Segment, right: Segment) -> None:
    """The 12/23 rule: a 12-bp-spacer RSS only joins a 23-bp-spacer RSS."""
    if {left.rss3, right.rss5} != {12, 23}:
        raise ValueError(f"12/23 rule: {left.name} ({left.rss3}) cannot join {right.name} ({right.rss5}).")


def open_3prime(seq: str, p: int, trim: int) -> tuple[str, str, str]:
    """
    Open the hairpin at the 3' end of `seq`, then trim it.
    :return: (remaining germline, remaining P nucleotides, trimmed nucleotides)
    """
    # The RAG hairpin is nicked off-centre: the last p bases fold back, adding their
    # reverse complement (a palindrome) after the segment end.
    opened = seq + revcomp(seq[-p:])
    # The exonuclease then chews `trim` bases off that end; it reaches the P bases first.
    kept, trimmed = opened[:len(opened) - trim], opened[len(opened) - trim:]
    return kept[:len(seq)], kept[len(seq):], trimmed


def open_5prime(seq: str, p: int, trim: int) -> tuple[str, str, str]:
    """
    Mirror image of open_3prime for the 5' (left) end of `seq`.
    :return: (trimmed nucleotides, remaining P nucleotides, remaining germline)
    """
    opened = revcomp(seq[:p]) + seq
    trimmed, kept = opened[:trim], opened[trim:]
    p_left = max(0, p - trim)  # P bases that survived trimming
    return trimmed, kept[:p_left], kept[p_left:]


def _n(rng: random.Random) -> str:
    """N-addition: 1-10 random nucleotides, as added by TdT (biased towards G and C)."""
    return "".join(rng.choices(list(N_WEIGHTS), weights=list(N_WEIGHTS.values()), k=rng.randint(*LENGTHS)))


def _junction(rng: random.Random) -> Junction:
    """Draw the random edits for one junction."""
    return Junction(rng.randint(*LENGTHS), rng.randint(*LENGTHS), _n(rng), rng.randint(*LENGTHS), rng.randint(*LENGTHS))


def classify(protein: str, vdj_length: int, constant_frame: int) -> str:
    """
    Decide whether the rearranged chain makes a working protein.
    :param vdj_length: length of the rearranged DNA before the constant region.
    :param constant_frame: offset in the constant region where its codons start.
    """
    # Reading from the ATG, codons fall on positions 0, 3, 6, ... The constant region's codons
    # start at vdj_length + constant_frame, so J is in frame only if that is a multiple of 3.
    if (vdj_length + constant_frame) % 3:
        return "frameshift"
    if "*" in protein:
        return "stop codon"
    if not protein.endswith(CONSTANT_AA):
        raise ValueError("An in-frame protein without stop codons does not end in the expected constant region "
                         "amino acids: check the constant region of the germline.")
    return "functional"


def assemble(germline: Germline, v: Segment, d: Segment, j: Segment, dj: Junction, vd: Junction,
             attempt: int = 0) -> Rearrangement:
    """Join D-J, then V-DJ, with the given junction edits. Everything not in the result is cut out."""
    check_12_23(d, j)
    check_12_23(v, d)

    # Heavy chain: D-J first. Both coding ends of the junction are opened and trimmed.
    d_core, d_p3, d_t3 = open_3prime(d.seq, dj.left_p, dj.left_trim)
    j_t5, j_p5, j_core = open_5prime(j.seq, dj.right_p, dj.right_trim)
    # Then V to the DJ; the D's other (5') end is opened now.
    v_core, v_p3, v_t3 = open_3prime(v.seq, vd.left_p, vd.left_trim)
    d_t5, d_p5, d_core = open_5prime(d_core, vd.right_p, vd.right_trim)

    # Everything between the joined segments (other segments, RSSs, fillers) is gone:
    # only these pieces remain, in this order. N bases sit between the two opened ends.
    trimmed = tuple((kind, seq) for kind, seq in (
        ("V", v_core), ("P", v_p3), ("T", v_t3), ("N", vd.n), ("T", d_t5), ("P", d_p5), ("D", d_core),
        ("P", d_p3), ("T", d_t3), ("N", dj.n), ("T", j_t5), ("P", j_p5), ("J", j_core), ("C", germline.constant),
    ) if seq)
    dna = "".join(seq for kind, seq in trimmed if kind != "T")
    protein = DNA(dna).translate().sequence
    status = classify(protein, len(dna) - len(germline.constant), germline.constant_frame)
    return Rearrangement(attempt, v, d, j, vd, dj, trimmed, dna, protein, status)


def recombine(germline: Germline, rng: random.Random, attempt: int = 0) -> Rearrangement:
    """One random attempt: pick V, D and J, draw junction edits, assemble."""
    v = rng.choice(germline.of_kind("V"))
    d = rng.choice(germline.of_kind("D"))
    j = rng.choice(germline.of_kind("J"))
    dj = _junction(rng)
    vd = _junction(rng)
    return assemble(germline, v, d, j, dj, vd, attempt)
