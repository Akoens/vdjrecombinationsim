"""
tkinter panel that animates each rearrangement of a RecombinationSimulation, step by step.

Steps per attempt: RAG scan -> D-J join -> V-DJ join -> remove unused -> junctions -> protein.
Every step has a plain-language explanation; "?" icons and hover tooltips explain each part.
The panel only reads Rearrangement records: all biology lives in the core modules.
The layout is computed from the window size on every redraw, so the window can be resized.
"""
from __future__ import annotations

import tkinter as tk
from collections import Counter

from .genetics.constants import AMINO_ACIDS, CONSTANT_AA
from .germline import Segment
from .recombination import Junction, Rearrangement
from .simulator import RecombinationSimulation

BG, PANEL, FG, DIM, MUTED, ACCENT = "#1e1f29", "#2a2c3a", "#e6e6e6", "#4a4c5c", "#9a9cb0", "#5b9bd5"
COLOURS = {"V": "#5b9bd5", "D": "#70c070", "J": "#e8c547", "C": "#9a9aa8",
           "P": "#e57ec8", "N": "#f0645a", "T": "#6a6c7c"}
RSS_COLOURS = {12: "#f0a040", 23: "#a070e0"}
FONT, SMALL, BOLD = ("TkDefaultFont", 11), ("TkDefaultFont", 9), ("TkDefaultFont", 11, "bold")
TITLE, MONO = ("TkDefaultFont", 15, "bold"), ("TkFixedFont", 11)
MARGIN, LEFT = 20, 140  # rows start at LEFT; their labels sit between MARGIN and LEFT

NAMES = {"V": "Variable (V) segment", "D": "Diversity (D) segment", "J": "Joining (J) segment",
         "C": "Constant region", "P": "P nucleotides", "N": "N nucleotides", "T": "Trimmed (removed)"}
KIND_HELP = {
    "P": "P nucleotides: when RAG's hairpin at a cut end is opened off-centre, a mirror copy "
         "(palindrome) of the last bases is added.",
    "N": "N nucleotides: random bases added without a template by the enzyme TdT, mostly G and C.",
    "T": "Trimmed: an exonuclease chewed these bases off the end. They are not in the final DNA.",
    "C": "Constant region (CH1). Its first codon is completed by the last G of the J segment.",
}
RSS_HELP = ("{n}-RSS: recombination signal sequence = heptamer CACAGTG + {n} bp spacer + nonamer "
            "ACAAAAACC. The 12/23 rule: a 12-RSS only pairs with a 23-RSS.")

# (title, explanation) per step; shown in the box under the step bar.
STEPS = (
    ("RAG scan",
     ("The RAG enzymes scan the germline DNA for recombination signal sequences (RSS, the triangles). "
     "RSSs mark the gene segments: V segments have one after them, D segments on both sides, J segments "
     "one before them. One V, one D and one J are picked at random (white outline).")),
    ("D-J join",
     ("Heavy chains join D to J first. RAG cuts next to the D's 12-RSS and the J's 23-RSS (the 12/23 rule "
     "allows this pair). The DNA in between, including the RSSs and unused D and J segments, is looped "
     "out and lost. The cut ends are joined, adding variation (step 5).")),
    ("V-DJ join",
     ("Next a V joins the DJ: the V's 23-RSS pairs with the D's remaining 12-RSS. Everything between them "
     "is deleted. A V can never join a J directly: both have a 23-RSS, and 23 cannot pair with 23.")),
    ("Remove unused",
     ("Transcription starts at the chosen V's ATG, so V segments upstream are not used. J segments after "
     "the chosen J are spliced out of the RNA, so J sits directly against the constant region. Left: "
     "V · D · J · C, with junction nucleotides (P, N) where the segments were joined.")),
    ("Junctions",
     ("A close-up of the two joins. At each cut end: P nucleotides (a mirror copy of the end) are added, then "
     "an exonuclease trims bases (grey, struck out), then TdT adds random N nucleotides between the ends. "
     "These random edits make every receptor unique. Ticks mark codon starts in the reading frame.")),
    ("Translate & check",
     ("The DNA is read in codons of three, starting at the ATG. The chain is functional if J stays in the "
     "same reading frame as V, there is no stop codon (*), and the protein ends in the constant region. "
     "About 2 in 3 attempts shift the frame.")),
)
ROW_HELP = {
    "Germline": "The heavy-chain locus as inherited, before recombination: 5 V, 4 D, 3 J segments and the "
                "constant region. Hover a segment or RSS for details.",
    "After join": "The same chromosome after the joins so far. Deleted DNA is listed below the row.",
    "Rearranged": "The final rearranged gene: only the used parts remain. Block widths are proportional "
                  "to length (the constant region is shortened).",
    "Junctions": "Nucleotide view of both joins, from the end of V to the start of J. Hover a base to "
                 "see where it came from.",
    "Protein": "The translated protein. Hover an amino acid for its name.",
}
CONTROLS = ("Space: pause/resume   ← →: previous/next step   H: help\n"
            "Click a step in the bar to jump to it. Click an attempt in the log to view it again.")


class Panel:
    def __init__(self, root: tk.Tk, simulation: RecombinationSimulation, delay: int) -> None:
        self.root = root
        self.simulation = simulation
        self.germline = simulation.germline
        self.attempts = simulation.run()
        self.current: Rearrangement | None = None
        self.step = 0
        self.done = False
        self.paused = False
        self.statuses: Counter = Counter()
        self.history: dict[int, Rearrangement] = {}
        self.log_attempts: list[int] = []  # attempt number per log line, newest first
        self.tips: dict[int, str] = {}     # canvas item id -> tooltip text
        self.width, self.height = 900, 560

        root.title("V(D)J recombination: B-cell heavy chain")
        root.configure(bg=BG)
        root.minsize(980, 700)

        bar = tk.Frame(root, bg=BG)
        bar.pack(side="bottom", fill="x", padx=10, pady=6)
        self.pause_button = tk.Button(bar, text="Pause", width=8, command=self.toggle_pause)
        self.pause_button.pack(side="left")
        tk.Button(bar, text="◀ Back", width=8, command=self.back).pack(side="left", padx=(6, 0))
        tk.Button(bar, text="Step ▶", width=8, command=self.step_forward).pack(side="left", padx=6)
        tk.Label(bar, text="speed (ms per step)", bg=BG, fg=FG).pack(side="left", padx=(20, 4))
        self.speed = tk.Scale(bar, from_=10, to=3000, orient="horizontal", length=260,
                              bg=BG, fg=FG, highlightthickness=0)
        self.speed.set(delay)
        self.speed.pack(side="left")
        tk.Button(bar, text="? Help", width=8, command=self.open_help).pack(side="right")

        # The canvas and the attempt log share the window; drag the divider to resize them.
        panes = tk.PanedWindow(root, orient="vertical", bg=DIM, sashwidth=5, bd=0)
        panes.pack(side="top", fill="both", expand=True)
        self.canvas = tk.Canvas(panes, bg=BG, highlightthickness=0, height=640)
        log_frame = tk.Frame(panes, bg=BG)
        tk.Label(log_frame, text="Attempts (click one to view it again)", bg=BG, fg=MUTED,
                 anchor="w").pack(fill="x", padx=10)
        self.log = tk.Listbox(log_frame, height=6, bg="#15161e", fg=FG, font=MONO, highlightthickness=0,
                              selectbackground=DIM, activestyle="none")
        self.log.pack(fill="both", expand=True, padx=10)
        panes.add(self.canvas, stretch="always", minsize=600)
        panes.add(log_frame, stretch="never", minsize=80)

        c = self.canvas
        # Tag bindings outlive the items, so they are set once: anything tagged "hover" shows a tooltip.
        c.tag_bind("hover", "<Enter>", self.show_tip)
        c.tag_bind("hover", "<Leave>", lambda _e: c.delete("tip"))
        for i in range(len(STEPS)):
            c.tag_bind(f"step{i}", "<Button-1>", lambda _e, i=i: self.goto(i))
        c.bind("<Configure>", lambda _e: self.draw())
        root.bind("<space>", lambda _e: self.toggle_pause())
        root.bind("<Right>", lambda _e: self.step_forward())
        root.bind("<Left>", lambda _e: self.back())
        root.bind("h", lambda _e: self.open_help())
        self.log.bind("<<ListboxSelect>>", self.revisit)

        self.tick()

    # --- control -----------------------------------------------------------------------------
    def tick(self) -> None:
        if not self.paused:
            self.advance()
        self.root.after(int(self.speed.get()), self.tick)

    def toggle_pause(self, paused: bool | None = None) -> None:
        if self.done:
            return
        self.paused = (not self.paused) if paused is None else paused
        self.pause_button.configure(text="Resume" if self.paused else "Pause")

    def advance(self) -> None:
        """Next step of this attempt, or the next attempt after its last step."""
        if self.current is not None and self.step < len(STEPS) - 1:
            self.step += 1
        elif not self.done:
            if self.current is not None:
                self.record(self.current)
            try:
                self.current = next(self.attempts)
            except StopIteration:
                self.toggle_pause(True)
                self.done = True
                self.pause_button.configure(state="disabled")
            else:
                self.step = 0
        self.draw()

    def step_forward(self) -> None:
        self.toggle_pause(True)
        self.advance()

    def back(self) -> None:
        self.toggle_pause(True)
        self.step = max(0, self.step - 1)
        self.draw()

    def goto(self, step: int) -> None:
        self.toggle_pause(True)
        self.step = step
        self.draw()

    def record(self, r: Rearrangement) -> None:
        if r.attempt in self.history:  # a revisited attempt is already logged
            return
        self.history[r.attempt] = r
        self.statuses[r.status] += 1
        self.log_attempts.insert(0, r.attempt)
        mark = "✔" if r.functional else "✘"
        self.log.insert(0, f"{mark} #{r.attempt:<4} {r.v.name}-{r.d.name}-{r.j.name}  {r.status:<11} {r.protein[:90]}")
        self.log.itemconfigure(0, fg=COLOURS["D"] if r.functional else COLOURS["N"])

    def revisit(self, _event: tk.Event) -> None:
        selection = self.log.curselection()
        if not selection:
            return
        self.toggle_pause(True)
        if self.current is not None:
            self.record(self.current)  # don't lose the attempt that was on screen
        self.current = self.history[self.log_attempts[selection[0]]]
        self.step = len(STEPS) - 1
        self.draw()

    def open_help(self) -> None:
        window = tk.Toplevel(self.root, bg=BG)
        window.title("How to read this panel")
        text = tk.Text(window, wrap="word", width=90, height=34, bg=PANEL, fg=FG, font=FONT,
                       padx=14, pady=10, relief="flat")
        text.tag_configure("h", font=TITLE, spacing3=6, spacing1=10)
        text.tag_configure("b", font=BOLD)
        text.insert("end", "What is simulated\n", "h")
        text.insert("end", "A developing B cell builds the variable part of its antibody heavy chain by cutting "
                           "and joining one V, one D and one J gene segment (V(D)J recombination). Random edits at "
                           "the joins make each receptor unique, but most attempts break the reading frame. The "
                           "simulation repeats attempts until enough are functional.\n")
        text.insert("end", "Steps\n", "h")
        for i, (title, explanation) in enumerate(STEPS, 1):
            text.insert("end", f"{i}. {title}: ", "b")
            text.insert("end", explanation + "\n\n")
        text.insert("end", "Colours\n", "h")
        for kind, name in NAMES.items():
            text.tag_configure(kind, foreground=COLOURS[kind], font=BOLD)
            text.insert("end", f"■ {name}", kind)
            text.insert("end", f"  {KIND_HELP.get(kind, '')}\n")
        for spacer, colour in RSS_COLOURS.items():
            text.tag_configure(f"rss{spacer}", foreground=colour, font=BOLD)
            text.insert("end", f"▶ {spacer}-RSS", f"rss{spacer}")
            text.insert("end", "  " + RSS_HELP.format(n=spacer) + "\n")
        text.insert("end", "Controls\n", "h")
        text.insert("end", CONTROLS + "\n")
        text.configure(state="disabled")
        text.pack(fill="both", expand=True)

    # --- tooltips ----------------------------------------------------------------------------
    def hover(self, item: int, text: str) -> int:
        """Give a canvas item a tooltip."""
        self.canvas.addtag_withtag("hover", item)
        self.tips[item] = text
        return item

    def show_tip(self, event: tk.Event) -> None:
        c = self.canvas
        c.delete("tip")
        under = c.find_withtag("current")
        text = self.tips.get(under[0]) if under else None
        if not text:
            return
        # Offset from the pointer, so the tooltip never sits under it (that would fire <Leave>).
        label = c.create_text(event.x + 16, event.y + 16, anchor="nw", text=text, width=340,
                              fill=FG, font=FONT, tags="tip")
        x0, y0, x1, y1 = c.bbox(label)
        dx = min(0, c.winfo_width() - 10 - x1)  # keep it inside the window on the right
        dy = -(y1 - y0) - 40 if y1 > c.winfo_height() - 10 else 0  # flip above the pointer near the bottom
        c.move(label, dx, dy)
        x0, y0, x1, y1 = c.bbox(label)
        box = c.create_rectangle(x0 - 8, y0 - 6, x1 + 8, y1 + 6, fill=PANEL, outline=MUTED, tags="tip")
        c.tag_lower(box, label)

    def help_icon(self, x: float, y: float, text: str) -> None:
        c = self.canvas
        self.hover(c.create_oval(x - 8, y - 8, x + 8, y + 8, outline=MUTED, fill=BG), text)
        self.hover(c.create_text(x, y, text="?", fill=MUTED, font=SMALL), text)

    def row_label(self, y: float, name: str, help_key: str) -> None:
        self.canvas.create_text(MARGIN, y, anchor="w", text=name, fill=FG, font=BOLD)
        self.help_icon(LEFT - 18, y, ROW_HELP[help_key])

    # --- drawing -----------------------------------------------------------------------------
    def draw(self) -> None:
        """Redraw everything for the current attempt and step (also on every window resize)."""
        if self.current is None:
            return
        c, r = self.canvas, self.current
        c.delete("all")
        self.tips.clear()
        self.width = max(c.winfo_width(), 900)
        self.height = max(c.winfo_height(), 560)

        self.draw_header(r)
        y = self.draw_steps(52)
        y = self.draw_explanation(y + 12)
        y = self.draw_germline(r, y + 30)
        y = self.draw_joined(r, y + 34)
        if self.step >= 3:
            y = self.draw_rearranged(r, y + 34)
        if self.step >= 4:
            y = self.draw_junction(r, y + 40)
        if self.step >= 5:
            self.draw_protein(r, y + 34)
        self.draw_legend(self.height - 22)

    def draw_header(self, r: Rearrangement) -> None:
        c = self.canvas
        c.create_text(MARGIN, 22, anchor="w", fill=FG, font=TITLE,
                      text=f"Attempt #{r.attempt}    {r.v.name} · {r.d.name} · {r.j.name}")
        total = sum(self.statuses.values())
        done = "   ✔ Done" if self.done else ""
        c.create_text(self.width - MARGIN, 22, anchor="e", fill=COLOURS["D"] if self.done else FG, font=FONT,
                      text=f"functional {self.statuses['functional']}/{self.simulation.count}    attempts {total}"
                           f"    frameshift {self.statuses['frameshift']}    stop codon "
                           f"{self.statuses['stop codon']}{done}")

    def draw_steps(self, y: float) -> float:
        """The step bar: one clickable pill per step, the current one highlighted."""
        c = self.canvas
        gap = 18
        w = (self.width - 2 * MARGIN - gap * (len(STEPS) - 1)) / len(STEPS)
        for i, (title, explanation) in enumerate(STEPS):
            x = MARGIN + i * (w + gap)
            now, past = i == self.step, i < self.step
            tags = (f"step{i}",)
            box = c.create_rectangle(x, y, x + w, y + 30, fill=ACCENT if now else PANEL if past else BG,
                                     outline=ACCENT if now or past else DIM, tags=tags)
            label = c.create_text(x + w / 2, y + 15, text=f"{i + 1}  {title}", tags=tags,
                                  fill=BG if now else FG if past else MUTED, font=BOLD if now else FONT)
            for item in (box, label):
                self.hover(item, f"{explanation}\n\n(click to show this step)")
            if i:
                c.create_text(x - gap / 2, y + 15, text="›", fill=MUTED, font=TITLE)
        return y + 30

    def draw_explanation(self, y: float) -> float:
        """The box that explains, in plain words, what the current step does."""
        c = self.canvas
        title, explanation = STEPS[self.step]
        text = c.create_text(MARGIN + 14, y + 10, anchor="nw", width=self.width - 2 * MARGIN - 28,
                             text=f"Step {self.step + 1} of {len(STEPS)}: {title}\n{explanation}",
                             fill=FG, font=FONT)
        bottom = c.bbox(text)[3] + 10
        c.tag_lower(c.create_rectangle(MARGIN, y, self.width - MARGIN, bottom, fill=PANEL, outline=""), text)
        return bottom

    def draw_blocks(self, y: float, items: list[tuple]) -> None:
        """
        Draw a row of blocks scaled to the window width.
        Items: ("block", label, colour, weight, outlined, tip) | ("rss", spacer, pointing_right) |
               ("gap", px) | ("joint",)
        """
        c = self.canvas
        fixed = {"rss": 13, "joint": 10}
        fixed_px = sum(item[1] if item[0] == "gap" else fixed.get(item[0], 0) for item in items)
        weight = sum(item[3] for item in items if item[0] == "block")
        scale = (self.width - LEFT - MARGIN - fixed_px) / weight  # px per unit of block weight
        x, top, bottom = LEFT, y - 15, y + 15
        for item in items:
            if item[0] == "block":
                _, label, colour, w, outlined, tip = item
                w *= scale
                self.hover(c.create_rectangle(x, top, x + w, bottom, fill=colour,
                                              outline=FG if outlined else BG, width=2 if outlined else 1), tip)
                if w > 8 * len(label):
                    self.hover(c.create_text(x + w / 2, y, text=label, fill=BG, font=FONT), tip)
                x += w
            elif item[0] == "rss":
                _, spacer, right = item
                if right:
                    points = (x + 2, y - 8, x + 11, y, x + 2, y + 8)
                else:
                    points = (x + 11, y - 8, x + 2, y, x + 11, y + 8)
                self.hover(c.create_polygon(*points, fill=RSS_COLOURS[spacer]), RSS_HELP.format(n=spacer))
                x += fixed["rss"]
            elif item[0] == "gap":
                x += item[1]
            else:  # a join: the two cut ends were fused here
                self.hover(c.create_line(x + 5, top - 6, x + 5, bottom + 6, fill=COLOURS["N"], width=3),
                           "Join: the two cut ends were fused here, with P and N nucleotides in between.")
                x += fixed["joint"]

    def segment_tip(self, seg: Segment, chosen: bool) -> str:
        rss = []
        if seg.rss5:
            rss.append(f"{seg.rss5}-RSS before it")
        if seg.rss3:
            rss.append(f"{seg.rss3}-RSS after it")
        pick = " Picked for this attempt." if chosen else ""
        return f"{seg.name}: {NAMES[seg.kind]}, {len(seg.seq)} nt, {' and '.join(rss)}.{pick}"

    def segment_items(self, segments: list[Segment], chosen: set[str],
                      cut5: frozenset[str] = frozenset(), cut3: frozenset[str] = frozenset()) -> list[tuple]:
        """Blocks for segments. Segments named in cut5/cut3 lost the RSS on that side to a join."""
        weights = {"V": 6, "D": 4, "J": 3.5}
        items: list[tuple] = []
        for seg in segments:
            if seg.rss5 and seg.name not in cut5:
                items.append(("rss", seg.rss5, False))
            items.append(("block", seg.name, COLOURS[seg.kind], weights[seg.kind], seg.name in chosen,
                          self.segment_tip(seg, seg.name in chosen)))
            if seg.rss3 and seg.name not in cut3:
                items.append(("rss", seg.rss3, True))
            items.append(("gap", 4 if seg.kind == "J" else 12))
        return items

    @staticmethod
    def constant_item() -> tuple:
        return "block", "C", COLOURS["C"], 8, False, KIND_HELP["C"]

    def draw_germline(self, r: Rearrangement, y: float) -> float:
        self.row_label(y, "Germline", "Germline")
        chosen = {r.v.name, r.d.name, r.j.name}
        self.draw_blocks(y, self.segment_items(list(self.germline.segments), chosen) + [self.constant_item()])
        return y + 15

    def draw_joined(self, r: Rearrangement, y: float) -> float:
        """The chromosome after the joins made so far, and what they deleted."""
        if self.step == 0:
            return y - 34  # nothing joined yet: no row
        segs = list(self.germline.segments)
        index = {s.name: i for i, s in enumerate(segs)}
        v, d, j = index[r.v.name], index[r.d.name], index[r.j.name]
        chosen = {r.v.name, r.d.name, r.j.name}
        joint = [("joint",)]
        if self.step == 1:  # D-J: everything strictly between D and J is gone
            label = "After D-J"
            items = (self.segment_items(segs[:d + 1], chosen, cut3=frozenset({r.d.name})) + joint
                     + self.segment_items(segs[j:], chosen, cut5=frozenset({r.j.name})))
            deleted = segs[d + 1:j]
        else:  # V-DJ: also everything between V and D
            label = "After V-DJ"
            items = (self.segment_items(segs[:v + 1], chosen, cut3=frozenset({r.v.name})) + joint
                     + self.segment_items([segs[d]], chosen, frozenset({r.d.name}), frozenset({r.d.name})) + joint
                     + self.segment_items(segs[j:], chosen, cut5=frozenset({r.j.name})))
            deleted = segs[v + 1:d] + segs[d + 1:j]
        self.row_label(y, label, "After join")
        self.draw_blocks(y, items + [self.constant_item()])
        names = " ".join(s.name for s in deleted) or "no other segments"
        self.canvas.create_text(LEFT, y + 26, anchor="w", fill=MUTED, font=SMALL,
                                text=f"✂ looped out and lost: {names}, and the RSSs between the joined segments")
        return y + 30

    def draw_rearranged(self, r: Rearrangement, y: float) -> float:
        self.row_label(y, "Rearranged", "Rearranged")
        variable = sum(len(seq) for kind, seq in r.pieces if kind != "C")
        germline_lengths = {"V": len(r.v.seq), "D": len(r.d.seq), "J": len(r.j.seq)}
        names = {"V": r.v.name, "D": r.d.name, "J": r.j.name, "C": "C", "P": "P", "N": "N"}
        items = []
        for kind, seq in r.pieces:
            if kind in germline_lengths:
                tip = (f"{names[kind]}: {len(seq)} of its {germline_lengths[kind]} nt kept "
                       f"({germline_lengths[kind] - len(seq)} trimmed).")
            else:
                tip = f"{KIND_HELP.get(kind, NAMES[kind])} ({len(seq)} nt)"
            weight = variable * 0.2 if kind == "C" else len(seq)  # the long constant region is shortened
            items.append(("block", names[kind], COLOURS[kind], weight, False, tip))
        self.draw_blocks(y, items)
        self.canvas.create_text(LEFT, y + 26, anchor="w", fill=MUTED, font=SMALL,
                                text=f"{variable} nt from the ATG to the end of J, then "
                                     f"{len(self.germline.constant)} nt of constant region (shown shortened)")
        return y + 30

    def draw_junction(self, r: Rearrangement, y: float) -> float:
        """Nucleotides from the last bases of V to the first bases of J, coloured by origin."""
        c = self.canvas
        self.row_label(y, "Junctions", "Junctions")
        # Flatten to (base, kind, position in the final DNA, or None if it was trimmed away).
        bases, position = [], 0
        for kind, seq in r.trimmed:
            for base in seq:
                bases.append((base, kind, None if kind == "T" else position))
                position += kind != "T"
        v_end = max(i for i, (_, kind, _) in enumerate(bases) if kind == "V")
        j_start = min(i for i, (_, kind, _) in enumerate(bases) if kind == "J")
        window = bases[max(0, v_end - 8): j_start + 9]  # 9 bases of V and J for context
        step = min(13.0, (self.width - LEFT - MARGIN) / len(window))  # px per base, shrinks with the window
        font = ("TkFixedFont", max(7, min(12, int(step))))

        tips = {"V": f"{r.v.name} (V) germline base", "D": f"{r.d.name} (D) germline base",
                "J": f"{r.j.name} (J) germline base", **KIND_HELP}
        x = LEFT
        runs: list[list] = []  # [kind, x_start, x_end] of consecutive bases from the same origin
        for base, kind, pos in window:
            self.hover(c.create_text(x + step / 2, y, text=base, fill=COLOURS[kind], font=font), tips[kind])
            if kind == "T":  # strike through trimmed bases
                c.create_line(x + 1, y, x + step - 1, y, fill=MUTED)
            elif pos % 3 == 0:  # a codon starts here (reading frame counted from the ATG)
                c.create_line(x + 1, y - 12, x + 1, y - 8, fill=MUTED)
            if runs and runs[-1][0] == kind:
                runs[-1][2] = x + step
            else:
                runs.append([kind, x, x + step])
            x += step
        for kind, x0, x1 in runs:  # coloured bracket and label under each run
            c.create_line(x0 + 1, y + 11, x1 - 1, y + 11, fill=COLOURS[kind], width=2)
            short = {"T": "✂", "V": r.v.name, "D": r.d.name, "J": r.j.name, "P": "P", "N": "N"}[kind]
            if x1 - x0 >= 7 * len(short):
                c.create_text((x0 + x1) / 2, y + 21, text=short, fill=COLOURS[kind], font=SMALL)

        def summary(name: str, j: Junction) -> str:
            return (f"{name}:  left end +{j.left_p} P, −{j.left_trim} trimmed   ·   {len(j.n)} N ({j.n})   ·   "
                    f"right end +{j.right_p} P, −{j.right_trim} trimmed")
        c.create_text(LEFT, y + 38, anchor="w", fill=MUTED, font=SMALL, text=summary(f"{r.v.name}–{r.d.name}", r.vd))
        c.create_text(LEFT, y + 53, anchor="w", fill=MUTED, font=SMALL, text=summary(f"{r.d.name}–{r.j.name}", r.dj))
        return y + 58

    def verdict(self, r: Rearrangement) -> str:
        """Why this attempt is (not) functional, in plain words."""
        if r.functional:
            return "In frame, no stop codon, and the protein ends in the constant region: a working heavy chain."
        if r.status == "frameshift":
            vdj = len(r.dna) - len(self.germline.constant)
            shift = (vdj + self.germline.constant_frame) % 3
            return (f"The joins added or removed a number of bases that is not a multiple of 3, so J and the "
                    f"constant region are read {shift} base{'s' * (shift > 1)} out of frame. "
                    f"Everything after the junction is nonsense.")
        first = r.protein.index("*")
        # Walk the pieces to find which one holds the first base of the stop codon.
        start, origin = first * 3, "?"
        for kind, seq in r.pieces:
            if start < len(seq):
                origin = NAMES[kind]
                break
            start -= len(seq)
        codon = r.dna[first * 3:first * 3 + 3]
        return f"Stop codon {codon} at amino acid {first + 1} (in the {origin}): translation would end there."

    def draw_protein(self, r: Rearrangement, y: float) -> None:
        c = self.canvas
        self.row_label(y, "Protein", "Protein")
        ok = r.functional
        c.create_text(LEFT, y, anchor="w", font=TITLE, fill=COLOURS["D"] if ok else COLOURS["N"],
                      text="✔ FUNCTIONAL" if ok else f"✘ NON-FUNCTIONAL: {r.status}")
        c.create_text(LEFT, y + 16, anchor="nw", width=self.width - LEFT - MARGIN, fill=FG, font=FONT,
                      text=self.verdict(r))

        # (letter, colour, tooltip) per shown amino acid; a functional chain's constant part is shortened.
        letters = []
        variable = r.protein[:-len(CONSTANT_AA)] if ok else r.protein
        for i, aa in enumerate(variable):
            letters.append((aa, COLOURS["N"] if aa == "*" else FG,
                            "Stop codon" if aa == "*" else f"{AMINO_ACIDS[aa]} (amino acid {i + 1})"))
        if ok:
            tip = f"Constant region, {len(CONSTANT_AA)} amino acids (shortened here)."
            letters += [(aa, COLOURS["C"], tip) for aa in f"{CONSTANT_AA[:12]}…{CONSTANT_AA[-6:]}"]
        step = 9.5
        per_line = int((self.width - LEFT - MARGIN) / step)
        max_lines = 4
        if len(letters) > per_line * max_lines:
            letters = letters[:per_line * max_lines - 1] + [("…", MUTED, f"{len(r.protein)} amino acids in total")]
        top = y + 62
        for i, (aa, colour, tip) in enumerate(letters):
            row, col = divmod(i, per_line)
            self.hover(c.create_text(LEFT + col * step, top + row * 18, anchor="w", text=aa, fill=colour,
                                     font=MONO), tip)

    def draw_legend(self, y: float) -> None:
        c = self.canvas
        x = MARGIN
        # (colour, is an RSS triangle, label, tooltip)
        entries = [(COLOURS[kind], False, name.replace(" segment", ""), KIND_HELP.get(kind, name))
                   for kind, name in NAMES.items()]
        entries += [(colour, True, f"{spacer}-RSS", RSS_HELP.format(n=spacer)) for spacer, colour in RSS_COLOURS.items()]
        for colour, triangle, name, tip in entries:
            if triangle:
                self.hover(c.create_polygon(x, y - 7, x + 12, y, x, y + 7, fill=colour), tip)
            else:
                self.hover(c.create_rectangle(x, y - 7, x + 14, y + 7, fill=colour, outline=""), tip)
            label = self.hover(c.create_text(x + 20, y, anchor="w", text=name, fill=FG, font=SMALL), tip)
            x = c.bbox(label)[2] + 18  # measured, so entries never overlap whatever the font
        hint = c.create_text(self.width - MARGIN, y, anchor="e", fill=MUTED, font=SMALL,
                             text="hover anything for details · H for help")
        if c.bbox(hint)[0] < x:  # no room left on this line
            c.delete(hint)


def show(simulation: RecombinationSimulation, delay: int = 600) -> None:
    root = tk.Tk()
    Panel(root, simulation, delay)
    root.mainloop()
