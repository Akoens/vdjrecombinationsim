# vdjrecombinationsim


https://en.wikipedia.org/wiki/V(D)J_recombination
https://en.wikipedia.org/wiki/Recombination-activating_gene
https://en.wikipedia.org/wiki/Recombination_signal_sequences
Simulates V(D)J recombination of a B-cell heavy chain (IGH) until 10 functional
rearrangements are found. Design: [`docs/sdd.md`](docs/sdd.md).

## Usage

```sh
uv sync
uv run vdjsim                     # headless: print every attempt, seed 42
uv run vdjsim --seed 7 --count 20
uv run vdjsim --visual            # animated tkinter panel
uv run pytest
```

Regenerate the artificial germline with `uv run python scripts/make_germline.py`.
