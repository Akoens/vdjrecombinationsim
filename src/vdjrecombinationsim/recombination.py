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
    pieces: tuple[tuple[str, str], ...]  # (kind, seq), kind in V D J C P N, in assembled order
    dna: str
    protein: str
    status: str  # "functional" | "frameshift" | "stop codon"

    @property
    def functional(self) -> bool:
        return self.status == "functional"


def _revcomp(seq: str) -> str:
    return DNA(seq).reverse_complement().sequence


def check_12_23(left: Segment, right: Segment) -> None:
    """The 12/23 rule: a 12-bp-spacer RSS only joins a 23-bp-spacer RSS."""
    if {left.rss3, right.rss5} != {12, 23}:
        raise ValueError(f"12/23 rule: {left.name} ({left.rss3}) cannot join {right.name} ({right.rss5}).")


def open_3prime(seq: str, p: int, trim: int) -> tuple[str, str]:
    """P-add then trim the 3' end of `seq`. Returns (remaining germline, remaining P nucleotides)."""
    kept = (seq + _revcomp(seq[-p:]))[:len(seq) + p - trim]
    return kept[:len(seq)], kept[len(seq):]


def open_5prime(seq: str, p: int, trim: int) -> tuple[str, str]:
    """P-add then trim the 5' end of `seq`. Returns (remaining P nucleotides, remaining germline)."""
    kept = (_revcomp(seq[:p]) + seq)[trim:]
    p_left = max(0, p - trim)
    return kept[:p_left], kept[p_left:]


def _n(rng: random.Random) -> str:
    return "".join(rng.choices(list(N_WEIGHTS), weights=list(N_WEIGHTS.values()), k=rng.randint(*LENGTHS)))


def _junction(rng: random.Random) -> Junction:
    return Junction(rng.randint(*LENGTHS), rng.randint(*LENGTHS), _n(rng), rng.randint(*LENGTHS), rng.randint(*LENGTHS))


def classify(protein: str, vdj_length: int, constant_frame: int) -> str:
    if (vdj_length + constant_frame) % 3:
        return "frameshift"
    if "*" in protein:
        return "stop codon"
    if not protein.endswith(CONSTANT_AA):
        raise AssertionError("In-frame, stop-free protein does not end in the constant region; germline is broken.")
    return "functional"


def assemble(germline: Germline, v: Segment, d: Segment, j: Segment, dj: Junction, vd: Junction,
             attempt: int = 0) -> Rearrangement:
    """Join D-J, then V-DJ, with the given junction edits. Everything not in the result is cut out."""
    check_12_23(d, j)
    check_12_23(v, d)

    d_core, d_p3 = open_3prime(d.seq, dj.left_p, dj.left_trim)
    j_p5, j_core = open_5prime(j.seq, dj.right_p, dj.right_trim)
    v_core, v_p3 = open_3prime(v.seq, vd.left_p, vd.left_trim)
    d_p5, d_core = open_5prime(d_core, vd.right_p, vd.right_trim)

    pieces = tuple((kind, seq) for kind, seq in (
        ("V", v_core), ("P", v_p3), ("N", vd.n), ("P", d_p5), ("D", d_core),
        ("P", d_p3), ("N", dj.n), ("P", j_p5), ("J", j_core), ("C", germline.constant),
    ) if seq)
    dna = "".join(seq for _, seq in pieces)
    protein = DNA(dna).translate().sequence
    status = classify(protein, len(dna) - len(germline.constant), germline.constant_frame)
    return Rearrangement(attempt, v, d, j, vd, dj, pieces, dna, protein, status)


def recombine(germline: Germline, rng: random.Random, attempt: int = 0) -> Rearrangement:
    """One random attempt: pick V, D and J, draw junction edits, assemble."""
    v = rng.choice(germline.of_kind("V"))
    d = rng.choice(germline.of_kind("D"))
    j = rng.choice(germline.of_kind("J"))
    dj = _junction(rng)
    vd = _junction(rng)
    return assemble(germline, v, d, j, dj, vd, attempt)
