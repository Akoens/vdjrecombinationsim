"""
tkinter panel that animates each rearrangement of a RecombinationSimulation.

Per attempt: germline with the chosen segments -> D-J join -> V-DJ join -> assembled DNA
-> junction zoom at nucleotide level -> protein with its status. Only reads Rearrangement
records; all biology lives in the core.
"""
from __future__ import annotations

import tkinter as tk
from collections import Counter

from .genetics.constants import CONSTANT_AA
from .recombination import Rearrangement
from .simulator import RecombinationSimulation

BG, FG, DIM = "#1e1f29", "#e6e6e6", "#4a4c5c"
COLOURS = {"V": "#5b9bd5", "D": "#70c070", "J": "#e8c547", "C": "#9a9aa8", "P": "#e57ec8", "N": "#f0645a"}
RSS_COLOURS = {12: "#f0a040", 23: "#a070e0"}
WIDTH, LEFT = 1240, 110
MONO = ("TkFixedFont", 11)
LABEL = ("TkDefaultFont", 11)
STEPS = ("germline", "dj", "vdj", "assembled", "junction", "protein")


class Panel:
    def __init__(self, root: tk.Tk, simulation: RecombinationSimulation, delay: int) -> None:
        self.root = root
        self.simulation = simulation
        self.germline = simulation.germline
        self.attempts = simulation.run()
        self.current: Rearrangement | None = None
        self.step = 0
        self.done = False
        self.statuses: Counter = Counter()
        self.paused = False

        root.title("V(D)J recombination: IGH heavy chain")
        root.configure(bg=BG)
        self.canvas = tk.Canvas(root, width=WIDTH, height=560, bg=BG, highlightthickness=0)
        self.canvas.pack(side="top", fill="both", expand=True)

        bar = tk.Frame(root, bg=BG)
        bar.pack(side="top", fill="x", padx=10, pady=6)
        self.pause_button = tk.Button(bar, text="Pause", width=8, command=self.toggle_pause)
        self.pause_button.pack(side="left")
        tk.Button(bar, text="Step", width=8, command=self.advance).pack(side="left", padx=6)
        tk.Label(bar, text="ms per step", bg=BG, fg=FG).pack(side="left", padx=(20, 4))
        self.speed = tk.Scale(bar, from_=10, to=2000, orient="horizontal", length=300,
                              bg=BG, fg=FG, highlightthickness=0)
        self.speed.set(delay)
        self.speed.pack(side="left")
        self.log = tk.Listbox(root, height=8, bg="#15161e", fg=FG, font=MONO, highlightthickness=0)
        self.log.pack(side="top", fill="both", padx=10, pady=(0, 10))

        self.tick()

    # --- control ---------------------------------------------------------------------------
    def toggle_pause(self) -> None:
        self.paused = not self.paused
        self.pause_button.configure(text="Resume" if self.paused else "Pause")

    def tick(self) -> None:
        if not self.paused:
            self.advance()
        self.root.after(self.speed.get(), self.tick)

    def advance(self) -> None:
        if self.done:
            return
        if self.current is not None and self.step < len(STEPS) - 1:
            self.step += 1
        else:
            if self.current is not None:
                self.record(self.current)
            try:
                self.current = next(self.attempts)
            except StopIteration:
                self.finish()
                return
            self.step = 0
        self.draw()

    def record(self, r: Rearrangement) -> None:
        self.statuses[r.status] += 1
        mark = "✔" if r.functional else "✘"
        self.log.insert(0, f"{mark} #{r.attempt:<4} {r.v.name}-{r.d.name}-{r.j.name}  {r.status:<11} {r.protein[:90]}")
        self.log.itemconfigure(0, fg=COLOURS["D"] if r.functional else COLOURS["N"])

    def finish(self) -> None:
        self.done = True
        self.draw()  # refresh the counters with the last attempt included
        if not self.paused:
            self.toggle_pause()
        self.pause_button.configure(state="disabled")
        total = sum(self.statuses.values())
        self.canvas.create_text(WIDTH // 2, 540, fill=COLOURS["D"], font=("TkDefaultFont", 14, "bold"),
                                text=f"Done: {self.statuses['functional']} functional / {total} attempts")

    # --- drawing ---------------------------------------------------------------------------
    def draw(self) -> None:
        r, step = self.current, STEPS[self.step]
        c = self.canvas
        c.delete("all")
        functional = self.statuses["functional"]
        total = sum(self.statuses.values())
        c.create_text(20, 20, anchor="w", fill=FG, font=("TkDefaultFont", 14, "bold"),
                      text=f"Attempt #{r.attempt}   {r.v.name} · {r.d.name} · {r.j.name}")
        c.create_text(WIDTH - 20, 20, anchor="e", fill=FG, font=LABEL,
                      text=f"functional {functional}/{self.simulation.count}   attempts {total}   "
                           f"frameshift {self.statuses['frameshift']}   stop codon {self.statuses['stop codon']}")
        self.draw_germline(r, step)
        if self.step >= STEPS.index("assembled"):
            self.draw_assembled(r)
        if self.step >= STEPS.index("junction"):
            self.draw_junction(r)
        if step == "protein":
            self.draw_protein(r)
        self.draw_legend()

    def draw_germline(self, r: Rearrangement, step: str) -> None:
        c = self.canvas
        captions = {"germline": "RAG scan: RSSs found, V, D and J chosen",
                    "dj": f"D-J join  ({r.d.name} 12-RSS + {r.j.name} 23-RSS)",
                    "vdj": f"V-DJ join  ({r.v.name} 23-RSS + {r.d.name} 12-RSS); unused DNA cut out"}
        joined = {"germline": set(), "dj": {"D", "J"}}.get(step, {"V", "D", "J"})
        c.create_text(20, 70, anchor="w", fill=FG, font=LABEL, text="Germline")
        c.create_text(LEFT, 50, anchor="w", fill=FG, font=LABEL, text=captions.get(step, "Recombined"))

        chosen = {r.v.name, r.d.name, r.j.name}
        x, y = LEFT, 60
        widths = {"V": 60, "D": 44, "J": 40}
        for seg in self.germline.segments:
            if seg.rss5:
                c.create_polygon(x, y + 20, x + 8, y + 12, x + 8, y + 28, fill=RSS_COLOURS[seg.rss5])
                x += 10
            w = widths[seg.kind]
            picked = seg.name in chosen
            cut = step in ("dj", "vdj", "assembled", "junction", "protein") and not picked and (
                seg.kind in joined)
            fill = COLOURS[seg.kind] if picked or step == "germline" else DIM
            c.create_rectangle(x, y + 4, x + w, y + 36, fill=fill, outline=FG if picked else "",
                               width=2, stipple="gray25" if cut else "")
            c.create_text(x + w / 2, y + 20, text=seg.name, fill=BG if fill != DIM else FG, font=LABEL)
            x += w
            if seg.rss3:
                c.create_polygon(x + 2, y + 12, x + 10, y + 20, x + 2, y + 28, fill=RSS_COLOURS[seg.rss3])
                x += 12
            x += 8 if seg.kind == "J" else 18
        c.create_rectangle(x, y + 4, x + 120, y + 36, fill=COLOURS["C"], outline="")
        c.create_text(x + 60, y + 20, text="C (constant)", fill=BG, font=LABEL)

        if step in ("dj", "vdj"):
            names = [r.d.name, r.j.name] if step == "dj" else [r.v.name, r.d.name, r.j.name]
            c.create_text(LEFT, 120, anchor="w", fill=COLOURS["N"], font=LABEL,
                          text=" → ".join(names) + "   (12/23 rule ✓)")

    def draw_assembled(self, r: Rearrangement) -> None:
        c = self.canvas
        c.create_text(20, 175, anchor="w", fill=FG, font=LABEL, text="Rearranged")
        variable = sum(len(seq) for kind, seq in r.pieces if kind != "C")
        scale = (WIDTH - LEFT - 160) / variable
        x, y = LEFT, 158
        for kind, seq in r.pieces:
            w = 130 if kind == "C" else max(2, len(seq) * scale)
            c.create_rectangle(x, y, x + w, y + 34, fill=COLOURS[kind], outline=BG)
            if w > 22:
                c.create_text(x + w / 2, y + 17, text=kind if kind in "PN" else
                              {"V": r.v.name, "D": r.d.name, "J": r.j.name, "C": "C"}[kind], fill=BG, font=LABEL)
            x += w
        c.create_text(LEFT, 205, anchor="w", fill=DIM, font=LABEL,
                      text=f"{len(r.dna)} nt from ATG   ·   V-D: P{r.vd.left_p}/-{r.vd.left_trim}  "
                           f"N{len(r.vd.n)}  P{r.vd.right_p}/-{r.vd.right_trim}   ·   D-J: P{r.dj.left_p}/"
                           f"-{r.dj.left_trim}  N{len(r.dj.n)}  P{r.dj.right_p}/-{r.dj.right_trim}")

    def draw_junction(self, r: Rearrangement) -> None:
        """Nucleotides from the last bases of V to the first bases of J, coloured by origin."""
        c = self.canvas
        c.create_text(20, 260, anchor="w", fill=FG, font=LABEL, text="Junctions")
        letters = [(i, ch, kind) for i, (kind, ch) in enumerate(
            (kind, ch) for kind, seq in r.pieces for ch in seq)]
        v_end = max(i for i, _, kind in letters if kind == "V")
        j_start = min(i for i, _, kind in letters if kind == "J")
        window = letters[max(0, v_end - 9): j_start + 10]
        step = min(10.0, (WIDTH - LEFT - 20) / len(window))
        x, y = LEFT, 258
        for i, ch, kind in window:
            c.create_text(x, y, anchor="w", text=ch, fill=COLOURS[kind], font=MONO)
            if i % 3 == 0:  # codon boundary of the reading frame started at the ATG
                c.create_line(x, y + 11, x, y + 16, fill=DIM)
            x += step

    def draw_protein(self, r: Rearrangement) -> None:
        c = self.canvas
        c.create_text(20, 320, anchor="w", fill=FG, font=LABEL, text="Protein")
        if r.functional:
            variable = r.protein[:-len(CONSTANT_AA)]
            text = [(variable, FG), (f"{CONSTANT_AA[:12]}…{CONSTANT_AA[-6:]}", COLOURS["C"])]
        else:
            shown = r.protein[:120] + ("…" if len(r.protein) > 120 else "")
            text = [(shown, FG)]
        x, y = LEFT, 320
        for part, colour in text:
            for ch in part:
                c.create_text(x, y, anchor="w", text=ch, fill=COLOURS["N"] if ch == "*" else colour, font=MONO)
                x += 9
        ok = r.functional
        c.create_text(LEFT, 365, anchor="w", font=("TkDefaultFont", 16, "bold"),
                      fill=COLOURS["D"] if ok else COLOURS["N"],
                      text="✔ FUNCTIONAL: in frame, no stop, ends in the constant region" if ok
                      else f"✘ NON-FUNCTIONAL: {r.status}")

    def draw_legend(self) -> None:
        c = self.canvas
        x, y = LEFT, 470
        items = [("V", "V"), ("D", "D"), ("J", "J"), ("C", "constant"), ("P", "P nucleotides"),
                 ("N", "N nucleotides")]
        for kind, name in items:
            c.create_rectangle(x, y, x + 14, y + 14, fill=COLOURS[kind], outline="")
            c.create_text(x + 20, y + 7, anchor="w", text=name, fill=FG, font=LABEL)
            x += 40 + 8 * len(name)
        for spacer, colour in RSS_COLOURS.items():
            c.create_polygon(x, y, x + 12, y + 7, x, y + 14, fill=colour)
            c.create_text(x + 18, y + 7, anchor="w", text=f"{spacer}-RSS", fill=FG, font=LABEL)
            x += 90


def show(simulation: RecombinationSimulation, delay: int = 400) -> None:
    root = tk.Tk()
    Panel(root, simulation, delay)
    root.mainloop()
