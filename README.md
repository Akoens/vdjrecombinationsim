# vdjrecombinationsim

Simulates **V(D)J recombination** in a developing B cell: how one V, one D and one J gene segment
are cut out of the germline DNA and joined into the variable part of an antibody **heavy chain**.
Random edits at the joins (P-addition, exonuclease trimming, N-addition) make every receptor
unique, but most attempts break the reading frame. The simulator keeps trying until it has
10 functional rearrangements, and shows each attempt at DNA and protein level.

By default it opens a window that animates every step with explanations. Add `--headless` to
print the results in the terminal at full speed.

## Download and run (nothing to install)

Get the file for your system from the
[latest release](https://github.com/Akoens/vdjrecombinationsim/releases/latest):

| System | File | First run |
| --- | --- | --- |
| Linux | `vdjsim-linux-x86_64` | `chmod +x vdjsim-linux-x86_64`, then `./vdjsim-linux-x86_64` |
| Windows | `vdjsim-windows-x86_64.exe` | In PowerShell: `Unblock-File .\vdjsim-windows-x86_64.exe`, then `.\vdjsim-windows-x86_64.exe`. If SmartScreen still warns: *More info → Run anyway*. |
| macOS (Apple silicon) | `vdjsim-macos-arm64` | `chmod +x vdjsim-macos-arm64 && xattr -d com.apple.quarantine vdjsim-macos-arm64`, then `./vdjsim-macos-arm64` |

This opens the animated window. Add `--headless` for text output, e.g. `./vdjsim-linux-x86_64 --headless`.
The binaries are not code-signed, which is why Windows and macOS ask for confirmation (see
[Limitations](#limitations-and-disclaimers)). They are 25–65 MB, because they contain Python and Qt.

## Run from source

1. Install [uv](https://docs.astral.sh/uv/getting-started/installation/):
   `curl -LsSf https://astral.sh/uv/install.sh | sh` (Linux/macOS) or
   `powershell -c "irm https://astral.sh/uv/install.ps1 | iex"` (Windows).
2. In this folder, run:

```sh
uv run vdjsim                 # animated window
uv run vdjsim --headless      # print every attempt until 10 are functional
```

uv downloads the right Python (3.13) and the dependencies (PySide6 for the window, about 250 MB) on first run.

## Options

| Option | Default | Meaning |
| --- | --- | --- |
| `--seed=<n>` | `42` | Random seed. The same seed gives exactly the same run. |
| `--count=<n>` | `10` | Stop after this many functional rearrangements. |
| `--germline=<fasta>` | packaged locus | Use your own germline FASTA (see [`docs/sdd.md`](docs/sdd.md) §4.1 for the layout). |
| `--headless` | off | Print to the terminal at full speed instead of opening the window. |
| `--delay=<ms>` | `700` | Window: milliseconds per animation step (also a slider in the window). |

`vdjsim --help` shows the same list. Both `--seed 7` and `--seed=7` work.

## Example output

```text
#1  V1-D1-J3  NON-FUNCTIONAL (frameshift)
DNA      ATGATGTACGTTGATGAAGAAGCACAAGATAGCGCACACGTCGCGAGTCTTGAGCG…
Protein  MMYVDEEAQDSAHVASLERKDRWQARGEQTDISSAGESVRYTYTRTVPSVLGPRDP…

#2  V2-D4-J1  NON-FUNCTIONAL (stop codon)
…
10 functional / 28 attempts (18 non-functional: 17 frameshift, 1 stop codon)
```

A functional protein ends in the constant region `STKGPS…HAQGEG`. A `*` is a stop codon.

## The visual window

Each attempt is shown in six steps: **RAG scan → D-J join → V-DJ join → remove unused →
junctions → translate & check**. The box under the step bar explains in plain words what the
current step does.

- Hover any block, triangle, base or amino acid for a tooltip. The `?` icons explain each row.
- **Space** pauses and resumes. **← / →** go one step back or forward. **H** opens or closes help,
  **S** settings; **Esc** or the **Close** button closes them too.
- Click a step in the bar to jump to it. Click an attempt in the log to view it again.
- **Seed** and **Count** above the log change the run; **New run** (or Enter) starts over with them.
- The window and the divider between the picture and the log can be resized. The picture scrolls with
  the mouse wheel when it doesn't fit.

**Settings** (button or **S**) are saved between runs in `~/.config/vdjsim/settings.json`
(`%APPDATA%\vdjsim\settings.json` on Windows):

| Setting | Choices |
| --- | --- |
| Font size | 9–22 pt (default 13); the whole picture scales with it |
| Theme | Dark, Light |
| Colours | Standard, Colour-blind safe (Okabe-Ito palette) |
| Tooltips | On, Off (the `?` icons always work) |
| Animate | Every attempt, or functional only (the rest go straight to the log) |

## When something goes wrong

Problems stop the program with a one-line message instead of a crash, for example:

- a bad option value: `--count must be a whole number of at least 1, got 'abc'`
- a germline file that is missing, contains letters other than A, C, G and T, lacks V, D or J
  segments, or breaks the 12/23 rule: `Could not read the germline: No J (5' 23-RSS) segment found…`
- a germline that can never give a functional chain: the run stops after 10 000 failures in a row
- no screen (e.g. over SSH) without `--headless`: `Cannot open a window…`

A settings file that is unreadable or edited by hand never stops the program: invalid values fall
back to the defaults.

## How it works

1. **RAG scan.** The germline is one unannotated DNA sequence. Segments are found only by their
   recombination signal sequences (RSS: heptamer `CACAGTG`, 12 or 23 bp spacer, nonamer `ACAAAAACC`).
2. **12/23 rule.** A 12-RSS only joins a 23-RSS, so the heavy chain joins D-J first, then V-DJ.
3. **Joining.** At each cut end: P-addition, then exonuclease trimming, then N-addition
   (each 1–10 nt, N biased towards G/C).
4. **Translate and check.** Functional means: in frame, no stop codon, and the protein ends in the
   constant region. About 2 in 3 attempts shift the frame.

The full design is in [`docs/sdd.md`](docs/sdd.md). The assignment it implements is in
[`docs/assignment-5-gene-rearrangement.md`](docs/assignment-5-gene-rearrangement.md) (English) and
[`docs/opdracht-genherrangschikking-immunologie.md`](docs/opdracht-genherrangschikking-immunologie.md)
(Dutch original).

## Project layout

```text
src/vdjrecombinationsim/
├── main.py            command line (argparse) and text output
├── germline.py        load the FASTA, RAG scan: find V, D, J by their RSSs
├── recombination.py   one attempt: P/trim/N at the joins, assemble, translate, classify
├── simulator.py       repeat attempts until enough are functional
├── visual.py          Qt (PySide6) window (not loaded with --headless)
├── settings.py        window settings: defaults, themes, colour palettes, saving
├── data/germline.fasta  artificial heavy-chain locus: 5 V, 4 D, 3 J, constant region
└── genetics/          DNA, Protein and Sequence classes, genetic code, RSS constants
scripts/make_germline.py  regenerates data/germline.fasta
tests/                    pytest suite
.github/workflows/build.yml  tests, binaries for Linux/Windows/macOS, releases
```

## Development

```sh
uv run pytest                                  # run the tests
uv run python scripts/make_germline.py         # regenerate the germline (same seed, same file)
uv run --group build pyinstaller --onefile --name vdjsim \
  --add-data "src/vdjrecombinationsim/data/germline.fasta:vdjrecombinationsim/data" \
  src/vdjrecombinationsim/__main__.py           # standalone binary in dist/ for this OS
```

**Releasing:** push a version tag, e.g. `git tag v0.2.0 && git push origin v0.2.0`. GitHub Actions
tests the code, builds the Linux, Windows and macOS binaries and attaches them to a new release.
Every push to `main` also builds the binaries; they are downloadable from the workflow run.

## Background reading

- [V(D)J recombination](https://en.wikipedia.org/wiki/V(D)J_recombination)
- [Recombination-activating gene (RAG)](https://en.wikipedia.org/wiki/Recombination-activating_gene)
- [Recombination signal sequences](https://en.wikipedia.org/wiki/Recombination_signal_sequences)
- Janeway's *Immunobiology*, chapter 5 ([5th edition, free](https://www.ncbi.nlm.nih.gov/books/NBK10757/))

## Limitations and disclaimers

- **For learning only.** The germline is synthetic (5 V, 4 D, 3 J segments generated by
  `scripts/make_germline.py`) and the biology is simplified: no allelic exclusion, no light chain,
  no somatic hypermutation, fixed length ranges for P, trimming and N. Do not use the output for
  research or clinical work.
- **Unsigned binaries.** Windows SmartScreen and macOS Gatekeeper warn on first run, and some
  antivirus programs flag PyInstaller executables as suspicious (a known false positive). Build from
  source if you prefer: see [Run from source](#run-from-source).
- **Linux on X11** may need the system package `libxcb-cursor0` (Debian/Ubuntu) or `xcb-util-cursor`
  (Arch, Fedora) for the window; Wayland sessions do not. `--headless` always works.
- **macOS** binaries are built for Apple silicon only. On an Intel Mac, run from source.
- **Testing.** CI tests the simulation and runs every binary with `--headless`. The window itself is
  checked by hand, not by automated tests.

## License

GPL-3.0. See [`LICENSE`](LICENSE).
