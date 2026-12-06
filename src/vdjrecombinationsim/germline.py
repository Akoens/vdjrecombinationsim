"""
The germline heavy-chain locus and the RAG scan that finds its V, D and J segments.

Segments are found only through their recombination signal sequences (RSS):
- V: 3' RSS only (starts at its ATG leader)
- D: RSS on both sides
- J: 5' RSS only (ends where the next J's RSS or the constant region starts)
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

from .genetics.constants import CONSTANT_AA, CONSTANT_START, HEPTAMER, NONAMER, NUCLEOTIDES, SPACERS
from .genetics.dna import DNA

_SPACER = "|".join(f".{{{n}}}" for n in SPACERS)
# 3' RSS: heptamer-spacer-nonamer. 5' RSS: the reverse complement of that.
RSS3 = re.compile(f"{HEPTAMER}({_SPACER}){NONAMER}")
RSS5 = re.compile(f"{DNA(NONAMER).reverse_complement()}({_SPACER}){DNA(HEPTAMER).reverse_complement()}")

DEFAULT_FASTA = Path(__file__).parent / "data" / "germline.fasta"


@dataclass(frozen=True)
class Segment:
    name: str
    kind: str  # "V" | "D" | "J"
    seq: str
    rss5: int | None  # spacer length of the 5' RSS, None if absent
    rss3: int | None


@dataclass(frozen=True)
class Germline:
    dna: str
    segments: tuple[Segment, ...]
    constant: str
    constant_frame: int  # offset in `constant` where its codons start

    def of_kind(self, kind: str) -> list[Segment]:
        return [s for s in self.segments if s.kind == kind]


def read_fasta(path: str | Path = DEFAULT_FASTA) -> str:
    """Return the sequence of a single-record FASTA file, uppercased."""
    lines = Path(path).read_text().splitlines()
    return "".join(line.strip() for line in lines if not line.startswith(">")).upper()


def scan(dna: str) -> Germline:
    """The RAG step: locate every RSS and derive the V, D and J segments and the constant region."""
    # Check the input before using it, so a bad file gives one clear message, not a crash later.
    if not dna:
        raise ValueError("The germline sequence is empty.")
    invalid = set(dna) - NUCLEOTIDES
    if invalid:
        raise ValueError(f"The germline contains characters other than A, C, G and T: {' '.join(sorted(invalid))}")
    constant_at = dna.find(CONSTANT_START)
    if constant_at < 0:
        raise ValueError(f"Constant region start {CONSTANT_START} not found.")

    # (start, end, side, spacer) for every RSS, in genome order.
    events = sorted(
        [(m.start(), m.end(), 3, len(m.group(1))) for m in RSS3.finditer(dna)]
        + [(m.start(), m.end(), 5, len(m.group(1))) for m in RSS5.finditer(dna)]
    )

    found: list[tuple[str, str, int | None, int | None]] = []
    cursor = 0  # end of the previous feature
    open5: tuple[int, int] | None = None  # (end, spacer) of a 5' RSS waiting for its segment end
    for start, end, side, spacer in events:
        if side == 3:
            if open5:  # 5' RSS ... 3' RSS -> D
                found.append(("D", dna[open5[0]:start], open5[1], spacer))
                open5 = None
            else:  # nothing ... 3' RSS -> V, starting at its ATG leader
                atg = dna.find("ATG", cursor, start)
                if atg < 0:
                    raise ValueError(f"No ATG before the 3' RSS at {start}.")
                found.append(("V", dna[atg:start], None, spacer))
        else:
            if open5:  # 5' RSS ... 5' RSS -> J ends where the next J's RSS starts
                found.append(("J", dna[open5[0]:start], open5[1], None))
            open5 = (end, spacer)
        cursor = end
    if open5:  # last J runs up to the constant region
        found.append(("J", dna[open5[0]:constant_at], open5[1], None))

    counts = {"V": 0, "D": 0, "J": 0}
    segments = []
    for kind, seq, rss5, rss3 in found:
        counts[kind] += 1
        segments.append(Segment(f"{kind}{counts[kind]}", kind, seq, rss5, rss3))

    for kind, name in (("V", "V (3' 23-RSS)"), ("D", "D (12-RSS on both sides)"), ("J", "J (5' 23-RSS)")):
        if not counts[kind]:
            raise ValueError(f"No {name} segment found: every attempt needs one V, one D and one J.")
    # Every V must be able to join every D, and every D every J (the 12/23 rule).
    by_kind = {kind: [s for s in segments if s.kind == kind] for kind in "VDJ"}
    for left_kind, right_kind in (("V", "D"), ("D", "J")):
        for left in by_kind[left_kind]:
            for right in by_kind[right_kind]:
                if {left.rss3, right.rss5} != {12, 23}:
                    raise ValueError(f"{left.name} ({left.rss3}-RSS) cannot join {right.name} ({right.rss5}-RSS): "
                                     "the 12/23 rule needs one 12 and one 23 bp spacer.")

    constant = dna[constant_at:]
    frame = next((f for f in range(3) if DNA(constant).translate(f).sequence.startswith(CONSTANT_AA[:6])), None)
    if frame is None:
        raise ValueError("Constant region does not encode the expected amino acids in any frame.")
    return Germline(dna, tuple(segments), constant, frame)


def load(path: str | Path = DEFAULT_FASTA) -> Germline:
    return scan(read_fasta(path))
