import json
import random

import pytest

from vdjrecombinationsim import settings, simulator
from vdjrecombinationsim.germline import load, read_fasta, scan
from vdjrecombinationsim.recombination import recombine

GERMLINE = load()
DNA = read_fasta()


@pytest.mark.parametrize("dna, message", [
    ("", "empty"),
    (DNA[:50] + "N" + DNA[51:], "other than A, C, G and T"),
    (DNA.replace("CCTCCACCAAGG", "AAAAAAAAAAAA"), "Constant region"),
    (DNA[:DNA.index("ATG")] + DNA[DNA.index("GGTTTTTGT"):], "No V"),  # drop every V segment
])
def test_scan_rejects_broken_germlines_with_a_message(dna, message):
    with pytest.raises(ValueError, match=message):
        scan(dna)


def test_simulation_gives_up_on_a_germline_that_never_works(monkeypatch):
    failing = next(r for r in (recombine(GERMLINE, random.Random(s)) for s in range(50)) if not r.functional)
    monkeypatch.setattr(simulator, "recombine", lambda *_args: failing)
    monkeypatch.setattr(simulator, "MAX_FAILURES_IN_A_ROW", 20)
    with pytest.raises(RuntimeError, match="20 attempts in a row"):
        list(simulator.RecombinationSimulation(GERMLINE).run())


def test_settings_fall_back_to_defaults(tmp_path, monkeypatch):
    file = tmp_path / "settings.json"
    monkeypatch.setattr(settings, "path", lambda: file)
    assert settings.load() == settings.DEFAULTS  # no file yet
    file.write_text("{not json")
    assert settings.load() == settings.DEFAULTS
    file.write_text(json.dumps({"font_size": 99, "theme": "light", "tooltips": "yes", "unknown": 1}))
    assert settings.load() == {**settings.DEFAULTS, "theme": "light"}  # only the valid value is kept


def test_settings_round_trip(tmp_path, monkeypatch):
    monkeypatch.setattr(settings, "path", lambda: tmp_path / "sub" / "settings.json")
    chosen = {**settings.DEFAULTS, "font_size": 16, "palette": "colour-blind safe", "animate": "functional"}
    settings.save(chosen)
    assert settings.load() == chosen
