"""
Generate the artificial heavy-chain germline: 5 V, 4 D, 3 J and the constant region.

    uv run python scripts/make_germline.py

Writes src/vdjrecombinationsim/data/germline.fasta and checks that the RAG scan recovers
exactly the segments that were generated. The seed is fixed, so the output is stable.
"""
import random
from pathlib import Path

from vdjrecombinationsim.genetics.constants import CODON_TO_AMINO_ACIDS, CONSTANT_AA, CONSTANT_START, HEPTAMER, NONAMER
from vdjrecombinationsim.genetics.dna import DNA
from vdjrecombinationsim.germline import RSS3, RSS5, scan

OUT = Path(__file__).parent.parent / "src" / "vdjrecombinationsim" / "data" / "germline.fasta"
rng = random.Random(2024)

CODONS = {}
for codon, aa in CODON_TO_AMINO_ACIDS.items():
    CODONS.setdefault(aa, []).append(codon)
SENSE = [c for aa, cs in CODONS.items() if aa != "*" for c in cs]
# Real IGHJ tail: ...W G Q G T L V T V S S + split G that completes the constant's first codon.
J_TAIL = "TGGGGCCAAGGGACCCTGGTCACCGTCTCCTCAG"


def revcomp(seq: str) -> str:
    return DNA(seq).reverse_complement().sequence


def nt(n: int) -> str:
    return "".join(rng.choices("ACGT", k=n))


def clean(seq: str) -> bool:
    """True if `seq` contains no RSS motif and no constant-region start."""
    return not (RSS3.search(seq) or RSS5.search(seq) or CONSTANT_START in seq)


def filler(n: int) -> str:
    while True:
        s = nt(n)
        if "ATG" not in s and clean(s):
            return s


def stop_free(seq: str, frames=(0, 1, 2)) -> bool:
    return all("*" not in DNA(seq).translate(f).sequence for f in frames)


def rss3(spacer: int) -> str:
    return HEPTAMER + nt(spacer) + NONAMER


def v_segment() -> str:
    """ATG leader + stop-free codons; may end mid-codon, like real V segments."""
    return "ATG" + "".join(rng.choices(SENSE, k=rng.randint(30, 36))) + nt(rng.randint(0, 2))


def d_segment() -> str:
    """30-36 nt (long enough to survive trimming on both ends), stop-free in all three frames,
    because junction edits can put a D in any reading frame."""
    while True:
        s = nt(rng.randint(30, 36))
        if stop_free(s):
            return s


def j_segment() -> str:
    """1-2 nt, then codons in the frame of the constant region, then the shared JH tail ending in G."""
    prefix = nt(rng.randint(1, 2))
    return prefix + "".join(rng.choices(SENSE, k=rng.randint(3, 5))) + J_TAIL


def constant() -> str:
    """Back-translate CONSTANT_AA. The leading CC plus the J's final G form the first codon (GCC),
    so the constant region's own codons start at offset 2 and begin with CONSTANT_START."""
    first = ["TCC", "ACC", "AAG"]  # S T K, fixed by CONSTANT_START: CC|TCC ACC AAG G..
    return "CC" + "".join(first) + "".join(rng.choice(CODONS[aa]) for aa in CONSTANT_AA[3:])


def build() -> tuple[str, list[tuple[str, str]]]:
    """Lay out 5 V, 4 D and 3 J with their RSSs and random filler DNA, then the constant region.
    Returns the genome and the (kind, sequence) of every segment, to check the scan against."""
    vs = [v_segment() for _ in range(5)]
    ds = [d_segment() for _ in range(4)]
    js = [j_segment() for _ in range(3)]
    parts = []
    for v in vs:
        parts += [filler(rng.randint(40, 80)), v, rss3(23)]
    for d in ds:
        parts += [filler(rng.randint(40, 80)), revcomp(rss3(12)), d, rss3(12)]
    parts.append(filler(rng.randint(40, 80)))
    for j in js:
        parts += [revcomp(rss3(23)), j]
    parts.append(constant())
    expected = [("V", s) for s in vs] + [("D", s) for s in ds] + [("J", s) for s in js]
    return "".join(parts), expected


def main() -> None:
    # Retry until the RAG scan recovers exactly the generated segments: random filler could by
    # chance create a stray RSS or ATG, and that layout is then simply discarded.
    while True:
        dna, expected = build()
        try:
            germline = scan(dna)
        except ValueError:
            continue
        got = [(s.kind, s.seq) for s in germline.segments]
        if got == expected and dna.count(CONSTANT_START) == 1 and all(
            stop_free(seq, (0,)) for kind, seq in expected if kind == "V"
        ):
            break
    lines = [dna[i:i + 60] for i in range(0, len(dna), 60)]
    OUT.write_text(">IGH artificial heavy-chain germline locus (5 V, 4 D, 3 J, C)\n" + "\n".join(lines) + "\n")
    print(f"wrote {OUT} ({len(dna)} nt)")


if __name__ == "__main__":
    main()
