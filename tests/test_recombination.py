import random

import pytest

from vdjrecombinationsim.genetics.constants import CONSTANT_AA
from vdjrecombinationsim.germline import load
from vdjrecombinationsim.recombination import (
    Junction,
    assemble,
    check_12_23,
    open_3prime,
    open_5prime,
    recombine,
)
from vdjrecombinationsim.simulator import RecombinationSimulation

GERMLINE = load()


def test_rag_scan_finds_all_segments_with_their_spacers():
    kinds = [(s.kind, s.rss5, s.rss3) for s in GERMLINE.segments]
    assert kinds == [("V", None, 23)] * 5 + [("D", 12, 12)] * 4 + [("J", 23, None)] * 3
    assert all(s.seq.startswith("ATG") for s in GERMLINE.of_kind("V"))
    assert all(len(s.seq) >= 30 for s in GERMLINE.of_kind("D"))


def test_12_23_rule_refuses_direct_v_to_j():
    v, d, j = GERMLINE.of_kind("V")[0], GERMLINE.of_kind("D")[0], GERMLINE.of_kind("J")[0]
    check_12_23(v, d)
    check_12_23(d, j)
    with pytest.raises(ValueError):
        check_12_23(v, j)


def test_p_addition_is_palindromic_and_trimming_eats_p_first():
    assert open_3prime("AAACG", p=2, trim=0) == ("AAACG", "CG", "")   # ...CG|CG
    assert open_3prime("AAACG", p=2, trim=1) == ("AAACG", "C", "G")
    assert open_3prime("AAACG", p=2, trim=4) == ("AAA", "", "CGCG")
    assert open_5prime("GTAAA", p=2, trim=0) == ("", "AC", "GTAAA")   # AC|GT...
    assert open_5prime("GTAAA", p=2, trim=3) == ("ACG", "", "TAAA")


def test_junction_lengths_stay_in_range_and_n_is_gc_biased():
    rng = random.Random(1)
    n_nucleotides = ""
    for _ in range(500):
        r = recombine(GERMLINE, rng)
        for junction in (r.vd, r.dj):
            for value in (junction.left_p, junction.left_trim, len(junction.n), junction.right_p, junction.right_trim):
                assert 1 <= value <= 10
            n_nucleotides += junction.n
    gc = sum(n_nucleotides.count(b) for b in "GC") / len(n_nucleotides)
    assert 0.6 < gc < 0.8


def _built(vd_n: str):
    v, d, j = GERMLINE.of_kind("V")[0], GERMLINE.of_kind("D")[0], GERMLINE.of_kind("J")[0]
    dj = Junction(1, 1, "GGG", 1, 1)
    return assemble(GERMLINE, v, d, j, dj, Junction(1, 1, vd_n, 1, 1))


def test_status_frameshift_stop_and_functional():
    # Find an N insert that puts J in frame, then shift it by one or add a stop.
    in_frame = next(n for n in ("G", "GG", "GGG") if _built(n).status != "frameshift")
    assert _built(in_frame + "G").status == "frameshift"
    base = _built(in_frame)
    if base.functional:
        assert base.protein.endswith(CONSTANT_AA)
    # 12 nt (frame kept) with a TAA in every frame, so one is read wherever the junction falls.
    assert _built(in_frame + "TAAGTAAGTAAG").status == "stop codon"


def test_trimmed_view_is_pieces_plus_removed_bases():
    r = recombine(GERMLINE, random.Random(3))
    assert tuple(p for p in r.trimmed if p[0] != "T") == r.pieces
    removed = sum(len(seq) for kind, seq in r.trimmed if kind == "T")
    assert removed == r.vd.left_trim + r.vd.right_trim + r.dj.left_trim + r.dj.right_trim


def test_seed_reproducible_and_runs_until_count():
    first = [r.dna for r in RecombinationSimulation(GERMLINE, seed=7, count=5).run()]
    second = [r.dna for r in RecombinationSimulation(GERMLINE, seed=7, count=5).run()]
    assert first == second
    results = list(RecombinationSimulation(GERMLINE, seed=7, count=5).run())
    assert sum(r.functional for r in results) == 5 and results[-1].functional
    assert all(r.protein.endswith(CONSTANT_AA) for r in results if r.functional)
    assert all(r.dna.startswith("ATG") for r in results)
