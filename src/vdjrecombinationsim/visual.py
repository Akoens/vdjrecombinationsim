"""
tkinter panel that animates each rearrangement of a RecombinationSimulation, step by step.

Steps per attempt: RAG scan -> D-J join -> V-DJ join -> remove unused -> junctions -> protein.
Every step has a plain-language explanation; "?" icons and hover tooltips explain each part.
The panel only reads Rearrangement records: all biology lives in the core modules.

Layout: every distance is designed for font size 11 and multiplied by `self.k` (chosen size / 11),
and widths are computed from the window size on every redraw, so both font size and window scale.
Font size, theme, colours and more are set in the Settings window (see settings.py).
"""
from __future__ import annotations

import tkinter as tk
from collections import Counter
from tkinter import font as tkfont

from . import settings as settings_store
from .genetics.constants import AMINO_ACIDS, CONSTANT_AA
from .germline import Segment
from .recombination import Junction, Rearrangement
from .simulator import RecombinationSimulation

BLOCK_TEXT = "#1e1f29"  # labels on coloured blocks: dark on every theme
MARGIN = 20
BASE_SIZE = 11  # the font size the distances below were designed for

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
      "one before them. One V, one D and one J are picked at random (outlined).")),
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
     ("A close-up of the two joins. At each cut end: P nucleotides (a mirror copy of the end) are added, "
      "then an exonuclease trims bases (grey, struck out), then TdT adds random N nucleotides between the "
      "ends. These random edits make every receptor unique. Ticks mark codon starts in the reading frame.")),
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
CONTROLS = ("Space: pause/resume   ← →: previous/next step   H: help   S: settings\n"
            "Click a step in the bar to jump to it. Click an attempt in the log to view it again.\n"
            "Scroll with the mouse wheel when the window is smaller than the picture.")
ROW_LABELS = ("Germline", "After V-DJ", "Rearranged", "Junctions", "Protein")


def darken(colour: str, factor: float = 0.6) -> str:
    """A darker shade of a #rrggbb colour, so light colours stay readable as text on a light theme."""
    r, g, b = (int(colour[i:i + 2], 16) for i in (1, 3, 5))
    return f"#{int(r * factor):02x}{int(g * factor):02x}{int(b * factor):02x}"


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
        self.error: str | None = None      # set when the simulation itself fails
        self.statuses: Counter = Counter()
        self.history: dict[int, Rearrangement] = {}
        self.log_attempts: list[int] = []  # attempt number per log line, newest first
        self.tips: dict[int, str] = {}     # canvas item id -> tooltip text
        self.roles: dict[tk.Misc, str] = {}  # widget -> style role, so a theme change can restyle all
        self.settings_window: tk.Toplevel | None = None
        self.help_text: tk.Text | None = None
        self.width, self.height, self.left = 900.0, 600.0, 140.0

        self.settings = settings_store.load()
        family = tkfont.nametofont("TkDefaultFont").actual("family")
        mono = tkfont.nametofont("TkFixedFont").actual("family")
        # Named fonts: changing their size later updates every widget and canvas item that uses them.
        self.fonts = {
            "normal": tkfont.Font(root, family=family),
            "small": tkfont.Font(root, family=family),
            "bold": tkfont.Font(root, family=family, weight="bold"),
            "title": tkfont.Font(root, family=family, weight="bold"),
            "mono": tkfont.Font(root, family=mono),
            "junction": tkfont.Font(root, family=mono),  # shrinks when the junction doesn't fit
        }
        self.k = 1.0
        self.theme = settings_store.THEMES[self.settings["theme"]]
        self.palette = settings_store.PALETTES[self.settings["palette"]]

        root.title("V(D)J recombination: B-cell heavy chain")
        root.minsize(820, 560)
        self.register(root, "bg")

        bar = self.register(tk.Frame(root), "bg")
        bar.pack(side="bottom", fill="x", padx=10, pady=8)
        self.pause_button = self.button(bar, "Pause", self.toggle_pause)
        self.pause_button.pack(side="left")
        self.button(bar, "Back", self.back).pack(side="left", padx=(6, 0))
        self.button(bar, "Step", self.step_forward).pack(side="left", padx=6)
        self.register(tk.Label(bar, text="Speed"), "label").pack(side="left", padx=(20, 6))
        # showvalue=False: the scale's own value label would share the slider's colour; a separate label reads better.
        self.speed = self.register(tk.Scale(bar, from_=10, to=3000, orient="horizontal", length=240,
                                            showvalue=False, command=lambda v: speed_label.configure(
                                                text=f"{int(float(v))} ms per step")), "scale")
        speed_label = self.register(tk.Label(bar, width=16, anchor="w"), "label")
        self.speed.set(delay)
        self.speed.pack(side="left")
        speed_label.pack(side="left", padx=6)
        self.button(bar, "Help", self.open_help).pack(side="right")
        self.button(bar, "Settings", self.open_settings).pack(side="right", padx=6)

        # The picture and the attempt log share the window; drag the divider to resize them.
        panes = self.register(tk.PanedWindow(root, orient="vertical", sashwidth=5, bd=0), "divider")
        panes.pack(side="top", fill="both", expand=True)
        view = self.register(tk.Frame(panes), "bg")
        self.canvas = self.register(tk.Canvas(view, highlightthickness=0, height=640), "canvas")
        scrollbar = self.register(tk.Scrollbar(view, orient="vertical", command=self.canvas.yview), "scroll")
        self.canvas.configure(yscrollcommand=scrollbar.set)
        scrollbar.pack(side="right", fill="y")
        self.canvas.pack(side="left", fill="both", expand=True)
        log_frame = self.register(tk.Frame(panes), "bg")
        self.register(tk.Label(log_frame, text="Attempts (click one to view it again)", anchor="w"),
                      "muted").pack(fill="x", padx=10, pady=(4, 2))
        self.log = self.register(tk.Listbox(log_frame, height=6, activestyle="none"), "log")
        self.log.pack(fill="both", expand=True, padx=10, pady=(0, 4))
        panes.add(view, stretch="always", minsize=300)
        panes.add(log_frame, stretch="never", minsize=80)

        c = self.canvas
        # Tag bindings outlive the items, so they are set once: anything tagged "hover" shows a tooltip.
        c.tag_bind("hover", "<Enter>", self.show_tip)
        c.tag_bind("hover", "<Leave>", lambda _e: c.delete("tip"))
        for i in range(len(STEPS)):
            c.tag_bind(f"step{i}", "<Button-1>", lambda _e, i=i: self.goto(i))
        c.bind("<Configure>", lambda _e: self.draw())
        # Mouse wheel: Windows and macOS send <MouseWheel>, X11 sends buttons 4 and 5.
        c.bind("<MouseWheel>", lambda e: c.yview_scroll(-1 if e.delta > 0 else 1, "units"))
        c.bind("<Button-4>", lambda _e: c.yview_scroll(-1, "units"))
        c.bind("<Button-5>", lambda _e: c.yview_scroll(1, "units"))
        root.bind("<space>", lambda _e: self.toggle_pause())
        root.bind("<Right>", lambda _e: self.step_forward())
        root.bind("<Left>", lambda _e: self.back())
        root.bind("h", lambda _e: self.open_help())
        root.bind("s", lambda _e: self.open_settings())
        self.log.bind("<<ListboxSelect>>", self.revisit)

        self.apply_settings()
        self.tick()

    # --- styling -----------------------------------------------------------------------------
    def register(self, widget, role: str):
        """Remember a widget's style role and style it now; apply_settings restyles it later."""
        self.roles[widget] = role
        self.style(widget)
        return widget

    def style(self, widget: tk.Misc) -> None:
        t, f = self.theme, self.fonts
        options = {
            "bg": {"bg": t["bg"]},
            "canvas": {"bg": t["bg"]},
            "label": {"bg": t["bg"], "fg": t["fg"], "font": f["normal"]},
            "heading": {"bg": t["bg"], "fg": t["fg"], "font": f["bold"]},
            "muted": {"bg": t["bg"], "fg": t["muted"], "font": f["small"]},
            "button": {"bg": t["panel"], "fg": t["fg"], "font": f["normal"]},
            "button-on": {"bg": t["accent"], "fg": t["bg"], "font": f["bold"]},
            "button-off": {"bg": t["bg"], "fg": t["dim"], "font": f["normal"]},
            # A Scale draws its slider in the "bg" colour.
            "scale": {"bg": t["accent"], "troughcolor": t["panel"], "activebackground": t["fg"],
                      "highlightthickness": 0, "bd": 0, "sliderrelief": "flat", "width": int(14 * self.k),
                      "sliderlength": int(22 * self.k)},
            "scroll": {"bg": t["panel"], "troughcolor": t["bg"], "activebackground": t["dim"],
                       "highlightthickness": 0, "bd": 0},
            "log": {"bg": t["log"], "fg": t["fg"], "selectbackground": t["dim"], "selectforeground": t["fg"],
                    "font": f["mono"], "highlightthickness": 0, "bd": 0},
            "divider": {"bg": t["dim"]},
            "text": {"bg": t["panel"], "fg": t["fg"], "font": f["normal"], "highlightthickness": 0, "bd": 0},
        }[self.roles[widget]]
        widget.configure(**options)

    def set_role(self, widget: tk.Misc, role: str) -> None:
        self.roles[widget] = role
        self.style(widget)

    def button(self, parent: tk.Misc, text: str, command) -> tk.Label:
        """A flat, themed button. Built from a Label because macOS ignores tk.Button colours."""
        b = tk.Label(parent, text=text, padx=12, pady=5, cursor="hand2")
        self.register(b, "button")
        b.bind("<Button-1>", lambda _e: self.roles[b] != "button-off" and command())
        b.bind("<Enter>", lambda _e: self.roles[b] == "button" and b.configure(bg=self.theme["dim"]))
        b.bind("<Leave>", lambda _e: self.style(b))
        return b

    def ink(self, colour: str) -> str:
        """A palette colour used as text on the background: darkened on the light theme."""
        return darken(colour) if self.settings["theme"] == "light" else colour

    def apply_settings(self) -> None:
        """Apply font size, theme and colours to every widget, then redraw."""
        s = self.settings
        self.theme = settings_store.THEMES[s["theme"]]
        self.palette = settings_store.PALETTES[s["palette"]]
        size = s["font_size"]
        self.k = size / BASE_SIZE
        for name, font_size in (("normal", size), ("small", max(8, size - 2)), ("bold", size),
                                ("title", size + 4), ("mono", size), ("junction", size)):
            self.fonts[name].configure(size=font_size)
        self.roles = {w: role for w, role in self.roles.items() if w.winfo_exists()}  # drop closed windows
        for widget in self.roles:
            self.style(widget)
        for line, attempt in enumerate(self.log_attempts):
            good = self.history[attempt].functional
            self.log.itemconfigure(line, fg=self.theme["good"] if good else self.theme["bad"])
        if self.settings_window is not None and self.settings_window.winfo_exists():
            self.fill_settings()
        if self.help_text is not None and self.help_text.winfo_exists():
            self.fill_help()
        self.draw()

    def change(self, key: str, value: object) -> None:
        self.settings[key] = value
        settings_store.save(self.settings)
        self.apply_settings()

    # --- control -----------------------------------------------------------------------------
    def tick(self) -> None:
        if not self.paused:
            self.advance()
        self.root.after(int(self.speed.get()), self.tick)

    def toggle_pause(self, paused: bool | None = None) -> None:
        if self.done or self.error:
            return
        self.paused = (not self.paused) if paused is None else paused
        self.pause_button.configure(text="Resume" if self.paused else "Pause")

    def stop(self, label: str) -> None:
        self.toggle_pause(True)
        self.paused = True
        self.pause_button.configure(text=label)
        self.set_role(self.pause_button, "button-off")

    def advance(self) -> None:
        """Next step of this attempt, or the next attempt after its last step."""
        if self.error:
            return
        if self.current is not None and self.step < len(STEPS) - 1:
            self.step += 1
        elif not self.done:
            if self.current is not None:
                self.record(self.current)
            try:
                upcoming = next(self.attempts)
                # "Functional only": log non-functional attempts without animating them.
                while self.settings["animate"] == "functional" and not upcoming.functional:
                    self.record(upcoming)
                    upcoming = next(self.attempts)
            except StopIteration:
                self.stop("Done")
                self.done = True
            except (ValueError, RuntimeError) as error:  # e.g. a germline that can never work
                self.stop("Stopped")
                self.error = str(error)
            else:
                self.current = upcoming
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
        self.log.insert(0, f"#{r.attempt:<4} {r.v.name}-{r.d.name}-{r.j.name}  {r.status:<11} {r.protein[:90]}")
        self.log.itemconfigure(0, fg=self.theme["good"] if r.functional else self.theme["bad"])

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

    # --- settings and help windows -------------------------------------------------------------
    def open_settings(self) -> None:
        if self.settings_window is not None and self.settings_window.winfo_exists():
            self.settings_window.lift()
            return
        window = self.register(tk.Toplevel(self.root), "bg")
        window.title("Settings")
        window.resizable(False, False)
        self.settings_window = window
        self.settings_body = self.register(tk.Frame(window), "bg")
        self.settings_body.pack(padx=18, pady=14)
        self.fill_settings()

    def fill_settings(self) -> None:
        """(Re)build the settings window, so it always shows the current choices."""
        body, s = self.settings_body, self.settings
        for child in body.winfo_children():
            child.destroy()

        def row(index: int, title: str, hint: str) -> tk.Frame:
            self.register(tk.Label(body, text=title), "heading").grid(row=2 * index, column=0, sticky="w",
                                                                      padx=(0, 18), pady=(8, 0))
            controls = self.register(tk.Frame(body), "bg")
            controls.grid(row=2 * index, column=1, sticky="w", pady=(8, 0))
            self.register(tk.Label(body, text=hint, anchor="w", justify="left"), "muted").grid(
                row=2 * index + 1, column=1, sticky="w")
            return controls

        def choice(controls: tk.Frame, key: str, options: list[tuple[object, str]]) -> None:
            for value, label in options:
                b = self.button(controls, label, lambda v=value: self.change(key, v))
                if s[key] == value:
                    self.set_role(b, "button-on")
                b.pack(side="left", padx=(0, 4))

        sizes = settings_store.FONT_SIZES
        controls = row(0, "Font size", "Text size everywhere; the picture scales with it.")
        smaller = self.button(controls, "A−", lambda: self.change("font_size", s["font_size"] - 1))
        smaller.pack(side="left")
        self.register(tk.Label(controls, text=f"{s['font_size']} pt", width=6), "label").pack(side="left")
        larger = self.button(controls, "A+", lambda: self.change("font_size", s["font_size"] + 1))
        larger.pack(side="left")
        if s["font_size"] <= sizes[0]:
            self.set_role(smaller, "button-off")
        if s["font_size"] >= sizes[-1]:
            self.set_role(larger, "button-off")

        choice(row(1, "Theme", "Dark or light background."), "theme", [("dark", "Dark"), ("light", "Light")])
        choice(row(2, "Colours", "Colour-blind safe uses the Okabe-Ito palette."), "palette",
               [("standard", "Standard"), ("colour-blind safe", "Colour-blind safe")])
        choice(row(3, "Tooltips", "Hover details. The ? icons always work."), "tooltips",
               [(True, "On"), (False, "Off")])
        choice(row(4, "Animate", "Functional only: other attempts go straight to the log."), "animate",
               [("all", "Every attempt"), ("functional", "Functional only")])

        footer = self.register(tk.Frame(body), "bg")
        footer.grid(row=10, column=0, columnspan=2, sticky="we", pady=(16, 0))
        self.button(footer, "Reset to defaults", self.reset_settings).pack(side="left")
        self.register(tk.Label(footer, text=f"Saved in {settings_store.path()}"), "muted").pack(side="left", padx=12)

    def reset_settings(self) -> None:
        self.settings = dict(settings_store.DEFAULTS)
        settings_store.save(self.settings)
        self.apply_settings()

    def open_help(self) -> None:
        if self.help_text is not None and self.help_text.winfo_exists():
            self.help_text.winfo_toplevel().lift()
            return
        window = self.register(tk.Toplevel(self.root), "bg")
        window.title("How to read this panel")
        self.help_text = self.register(tk.Text(window, wrap="word", width=90, height=34, padx=14, pady=10), "text")
        self.help_text.pack(fill="both", expand=True)
        self.fill_help()

    def fill_help(self) -> None:
        text = self.help_text
        assert text is not None
        text.configure(state="normal")
        text.delete("1.0", "end")
        text.tag_configure("h", font=self.fonts["title"], spacing3=6, spacing1=10)
        text.tag_configure("b", font=self.fonts["bold"])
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
            text.tag_configure(kind, foreground=self.ink(self.palette[kind]), font=self.fonts["bold"])
            text.insert("end", name, kind)
            text.insert("end", f"  {KIND_HELP.get(kind, '')}\n")
        for spacer in (12, 23):
            text.tag_configure(f"rss{spacer}", foreground=self.ink(self.palette[spacer]), font=self.fonts["bold"])
            text.insert("end", f"{spacer}-RSS", f"rss{spacer}")
            text.insert("end", "  " + RSS_HELP.format(n=spacer) + "\n")
        text.insert("end", "Controls\n", "h")
        text.insert("end", CONTROLS + "\n")
        text.configure(state="disabled")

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
        if not under or under[0] not in self.tips:
            return
        if not self.settings["tooltips"] and "help" not in c.gettags(under[0]):
            return
        # Canvas coordinates (the canvas may be scrolled), offset from the pointer so the tooltip
        # never sits under it: that would fire <Leave> and make it flicker.
        x, y = c.canvasx(event.x) + 16, c.canvasy(event.y) + 16
        label = c.create_text(x, y, anchor="nw", text=self.tips[under[0]], width=340 * self.k,
                              fill=self.theme["fg"], font=self.fonts["normal"], tags="tip")
        x0, y0, x1, y1 = c.bbox(label)
        dx = min(0.0, c.canvasx(c.winfo_width()) - 10 - x1)  # keep it inside the window on the right
        dy = -(y1 - y0) - 40 if y1 > c.canvasy(c.winfo_height()) - 10 else 0  # flip above near the bottom
        c.move(label, dx, dy)
        x0, y0, x1, y1 = c.bbox(label)
        box = c.create_rectangle(x0 - 8, y0 - 6, x1 + 8, y1 + 6, fill=self.theme["panel"],
                                 outline=self.theme["muted"], tags="tip")
        c.tag_lower(box, label)

    def help_icon(self, x: float, y: float, text: str) -> None:
        c, r = self.canvas, 8 * self.k
        for item in (c.create_oval(x - r, y - r, x + r, y + r, outline=self.theme["muted"], fill=self.theme["bg"],
                                   tags="help"),
                     c.create_text(x, y, text="?", fill=self.theme["muted"], font=self.fonts["small"], tags="help")):
            self.hover(item, text)

    def row_label(self, y: float, name: str, help_key: str) -> None:
        self.canvas.create_text(MARGIN, y, anchor="w", text=name, fill=self.theme["fg"], font=self.fonts["bold"])
        self.help_icon(self.left - 18 * self.k, y, ROW_HELP[help_key])

    def caption(self, y: float, text: str) -> None:
        self.canvas.create_text(self.left, y, anchor="w", fill=self.theme["muted"], font=self.fonts["small"],
                                text=text)

    # --- drawing -----------------------------------------------------------------------------
    def draw(self) -> None:
        """Redraw everything for the current attempt and step (also on resize and settings changes)."""
        c, k = self.canvas, self.k
        c.delete("all")
        self.tips.clear()
        self.width = max(c.winfo_width(), 600)
        self.height = c.winfo_height()
        # Row labels sit between MARGIN and self.left; leave room for the widest one and a "?" icon.
        self.left = max(self.fonts["bold"].measure(label) for label in ROW_LABELS) + MARGIN + 36 * k

        y = 0.0
        r = self.current
        if r is not None:
            y = self.draw_header(r)
            y = self.draw_steps(y + 14 * k)
            y = self.draw_explanation(y + 12 * k)
            y = self.draw_germline(r, y + 34 * k)
            if self.step >= 1:
                y = self.draw_joined(r, y + 38 * k)
            if self.step >= 3:
                y = self.draw_rearranged(r, y + 38 * k)
            if self.step >= 4:
                y = self.draw_junction(r, y + 44 * k)
            if self.step >= 5:
                y = self.draw_protein(r, y + 38 * k)
        if self.error:
            y = self.draw_error(y + 30 * k)
        if r is not None:
            y = self.draw_legend(max(y + 40 * k, self.height - 22 * k))
        c.configure(scrollregion=(0, 0, self.width, max(y + 16 * k, self.height)))

    def draw_error(self, y: float) -> float:
        text = self.canvas.create_text(
            MARGIN, y, anchor="nw", width=self.width - 2 * MARGIN, fill=self.theme["bad"], font=self.fonts["bold"],
            text=f"The simulation stopped: {self.error}")
        return self.canvas.bbox(text)[3]

    def draw_header(self, r: Rearrangement) -> float:
        c, k, t = self.canvas, self.k, self.theme
        y = 22 * k
        title = c.create_text(MARGIN, y, anchor="w", fill=t["fg"], font=self.fonts["title"],
                              text=f"Attempt #{r.attempt}    {r.v.name} · {r.d.name} · {r.j.name}")
        total = sum(self.statuses.values())
        done = "    Done" if self.done else ""
        counters = (f"functional {self.statuses['functional']}/{self.simulation.count}    attempts {total}    "
                    f"frameshift {self.statuses['frameshift']}    stop codon {self.statuses['stop codon']}{done}")
        fits = c.bbox(title)[2] + 40 + self.fonts["normal"].measure(counters) < self.width - MARGIN
        if fits:  # counters on the right of the title, otherwise on their own line below it
            c.create_text(self.width - MARGIN, y, anchor="e", text=counters, font=self.fonts["normal"],
                          fill=t["good"] if self.done else t["fg"])
            return c.bbox(title)[3]
        line = c.create_text(MARGIN, c.bbox(title)[3] + 12 * k, anchor="w", text=counters, font=self.fonts["normal"],
                             fill=t["good"] if self.done else t["fg"])
        return c.bbox(line)[3]

    def draw_steps(self, y: float) -> float:
        """The step bar: one clickable pill per step, the current one highlighted."""
        c, k, t = self.canvas, self.k, self.theme
        gap, h = 18 * k, 32 * k
        w = (self.width - 2 * MARGIN - gap * (len(STEPS) - 1)) / len(STEPS)
        for i, (title, explanation) in enumerate(STEPS):
            x = MARGIN + i * (w + gap)
            now, past = i == self.step, i < self.step
            font = self.fonts["bold"] if now else self.fonts["normal"]
            text = f"{i + 1}  {title}"
            if font.measure(text) > w - 10:  # too narrow for the title: number only (title is in the tooltip)
                text = str(i + 1)
            tags = (f"step{i}",)
            box = c.create_rectangle(x, y, x + w, y + h, fill=t["accent"] if now else t["panel"] if past else t["bg"],
                                     outline=t["accent"] if now or past else t["dim"], tags=tags)
            label = c.create_text(x + w / 2, y + h / 2, text=text, tags=tags, font=font,
                                  fill=t["bg"] if now else t["fg"] if past else t["muted"])
            for item in (box, label):
                self.hover(item, f"{i + 1}. {title}: {explanation}\n\n(click to show this step)")
            if i:
                c.create_text(x - gap / 2, y + h / 2, text="›", fill=t["muted"], font=self.fonts["title"])
        return y + h

    def draw_explanation(self, y: float) -> float:
        """The box that explains, in plain words, what the current step does."""
        c, k = self.canvas, self.k
        title, explanation = STEPS[self.step]
        text = c.create_text(MARGIN + 14 * k, y + 10 * k, anchor="nw", width=self.width - 2 * MARGIN - 28 * k,
                             text=f"Step {self.step + 1} of {len(STEPS)}: {title}\n{explanation}",
                             fill=self.theme["fg"], font=self.fonts["normal"])
        bottom = c.bbox(text)[3] + 10 * k
        c.tag_lower(c.create_rectangle(MARGIN, y, self.width - MARGIN, bottom, fill=self.theme["panel"], outline=""),
                    text)
        return bottom

    def draw_blocks(self, y: float, items: list[tuple]) -> None:
        """
        Draw a row of blocks scaled to the window width.
        Items: ("block", label, colour, weight, outlined, tip) | ("rss", spacer, pointing_right) |
               ("gap", px) | ("joint",)
        """
        c, k = self.canvas, self.k
        fixed = {"rss": 13 * k, "joint": 10 * k}
        fixed_px = sum(item[1] if item[0] == "gap" else fixed.get(item[0], 0) for item in items)
        weight = sum(item[3] for item in items if item[0] == "block")
        scale = max(0.1, self.width - self.left - MARGIN - fixed_px) / weight  # px per unit of block weight
        x, top, bottom = self.left, y - 15 * k, y + 15 * k
        for item in items:
            if item[0] == "block":
                _, label, colour, w, outlined, tip = item
                w *= scale
                self.hover(c.create_rectangle(x, top, x + w, bottom, fill=colour, width=2 if outlined else 1,
                                              outline=self.theme["fg"] if outlined else self.theme["bg"]), tip)
                if w > self.fonts["normal"].measure(label) + 6:
                    self.hover(c.create_text(x + w / 2, y, text=label, fill=BLOCK_TEXT, font=self.fonts["normal"]), tip)
                x += w
            elif item[0] == "rss":
                _, spacer, right = item
                a, b, h = x + 2 * k, x + 11 * k, 8 * k  # triangle pointing away from its segment
                points = (a, y - h, b, y, a, y + h) if right else (b, y - h, a, y, b, y + h)
                self.hover(c.create_polygon(*points, fill=self.palette[spacer]), RSS_HELP.format(n=spacer))
                x += fixed["rss"]
            elif item[0] == "gap":
                x += item[1]
            else:  # a join: the two cut ends were fused here
                self.hover(c.create_line(x + 5 * k, top - 6 * k, x + 5 * k, bottom + 6 * k, fill=self.palette["N"],
                                         width=3), "Join: the two cut ends were fused here, with P and N "
                                                   "nucleotides in between.")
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
            items.append(("block", seg.name, self.palette[seg.kind], weights[seg.kind], seg.name in chosen,
                          self.segment_tip(seg, seg.name in chosen)))
            if seg.rss3 and seg.name not in cut3:
                items.append(("rss", seg.rss3, True))
            items.append(("gap", (4 if seg.kind == "J" else 12) * self.k))
        return items

    def constant_item(self) -> tuple:
        return "block", "C", self.palette["C"], 8, False, KIND_HELP["C"]

    def draw_germline(self, r: Rearrangement, y: float) -> float:
        self.row_label(y, "Germline", "Germline")
        chosen = {r.v.name, r.d.name, r.j.name}
        self.draw_blocks(y, self.segment_items(list(self.germline.segments), chosen) + [self.constant_item()])
        return y + 15 * self.k

    def draw_joined(self, r: Rearrangement, y: float) -> float:
        """The chromosome after the joins made so far, and what they deleted."""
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
        self.caption(y + 28 * self.k, f"Looped out and lost: {names}, and the RSSs between the joined segments")
        return y + 34 * self.k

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
            items.append(("block", names[kind], self.palette[kind], weight, False, tip))
        self.draw_blocks(y, items)
        self.caption(y + 28 * self.k, f"{variable} nt from the ATG to the end of J, then "
                                      f"{len(self.germline.constant)} nt of constant region (shown shortened)")
        return y + 34 * self.k

    def draw_junction(self, r: Rearrangement, y: float) -> float:
        """Nucleotides from the last bases of V to the first bases of J, coloured by origin."""
        c, k, t = self.canvas, self.k, self.theme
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

        # px per base: the natural width of a letter, unless the window is too narrow; then the font shrinks.
        natural = self.fonts["mono"].measure("M") * 1.15
        step = min(natural, (self.width - self.left - MARGIN) / len(window))
        size = self.settings["font_size"]
        self.fonts["junction"].configure(size=size if step >= natural else max(6, int(size * step / natural)))

        tips = {"V": f"{r.v.name} (V) germline base", "D": f"{r.d.name} (D) germline base",
                "J": f"{r.j.name} (J) germline base", **KIND_HELP}
        x = self.left
        runs: list[list] = []  # [kind, x_start, x_end] of consecutive bases from the same origin
        for base, kind, pos in window:
            colour = self.ink(self.palette[kind])
            self.hover(c.create_text(x + step / 2, y, text=base, fill=colour, font=self.fonts["junction"]), tips[kind])
            if kind == "T":  # strike through trimmed bases
                c.create_line(x + 1, y, x + step - 1, y, fill=t["muted"])
            elif pos % 3 == 0:  # a codon starts here (reading frame counted from the ATG)
                c.create_line(x + 1, y - 13 * k, x + 1, y - 9 * k, fill=t["muted"])
            if runs and runs[-1][0] == kind:
                runs[-1][2] = x + step
            else:
                runs.append([kind, x, x + step])
            x += step
        for kind, x0, x1 in runs:  # coloured bracket and label under each run
            colour = self.ink(self.palette[kind])
            c.create_line(x0 + 1, y + 12 * k, x1 - 1, y + 12 * k, fill=colour, width=2)
            short = {"T": "cut", "V": r.v.name, "D": r.d.name, "J": r.j.name, "P": "P", "N": "N"}[kind]
            if x1 - x0 >= self.fonts["small"].measure(short) + 2:
                c.create_text((x0 + x1) / 2, y + 23 * k, text=short, fill=colour, font=self.fonts["small"])

        def summary(name: str, j: Junction) -> str:
            return (f"{name}:  left end +{j.left_p} P, −{j.left_trim} trimmed   ·   {len(j.n)} N ({j.n})   ·   "
                    f"right end +{j.right_p} P, −{j.right_trim} trimmed")
        line = self.fonts["small"].metrics("linespace") + 3
        self.caption(y + 32 * k + line / 2, summary(f"{r.v.name}–{r.d.name}", r.vd))
        self.caption(y + 32 * k + line * 1.5, summary(f"{r.d.name}–{r.j.name}", r.dj))
        return y + 32 * k + line * 2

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

    def draw_protein(self, r: Rearrangement, y: float) -> float:
        c, k, t = self.canvas, self.k, self.theme
        self.row_label(y, "Protein", "Protein")
        ok = r.functional
        c.create_text(self.left, y, anchor="w", font=self.fonts["title"], fill=t["good"] if ok else t["bad"],
                      text="FUNCTIONAL" if ok else f"NON-FUNCTIONAL: {r.status}")
        reason = c.create_text(self.left, y + 16 * k, anchor="nw", width=self.width - self.left - MARGIN,
                               fill=t["fg"], font=self.fonts["normal"], text=self.verdict(r))

        # (letter, colour, tooltip) per shown amino acid; a functional chain's constant part is shortened.
        letters = []
        variable = r.protein[:-len(CONSTANT_AA)] if ok else r.protein
        for i, aa in enumerate(variable):
            letters.append((aa, t["bad"] if aa == "*" else t["fg"],
                            "Stop codon" if aa == "*" else f"{AMINO_ACIDS[aa]} (amino acid {i + 1})"))
        if ok:
            tip = f"Constant region, {len(CONSTANT_AA)} amino acids (shortened here)."
            colour = self.ink(self.palette["C"])
            letters += [(aa, colour, tip) for aa in f"{CONSTANT_AA[:12]}…{CONSTANT_AA[-6:]}"]
        step = self.fonts["mono"].measure("M")
        per_line = max(10, int((self.width - self.left - MARGIN) / step))
        max_lines = 4
        if len(letters) > per_line * max_lines:
            letters = letters[:per_line * max_lines - 1] + [("…", t["muted"], f"{len(r.protein)} amino acids in total")]
        line = self.fonts["mono"].metrics("linespace") + 4
        top = c.bbox(reason)[3] + 12 * k + line / 2
        for i, (aa, colour, tip) in enumerate(letters):
            row, col = divmod(i, per_line)
            self.hover(c.create_text(self.left + col * step, top + row * line, anchor="w", text=aa, fill=colour,
                                     font=self.fonts["mono"]), tip)
        return top + (len(letters) - 1) // per_line * line + line / 2

    def draw_legend(self, y: float) -> float:
        c, k = self.canvas, self.k
        x, h = MARGIN, 7 * k
        # (colour, is an RSS triangle, label, tooltip)
        entries = [(self.palette[kind], False, name.replace(" segment", ""), KIND_HELP.get(kind, name))
                   for kind, name in NAMES.items()]
        entries += [(self.palette[spacer], True, f"{spacer}-RSS", RSS_HELP.format(n=spacer)) for spacer in (12, 23)]
        for colour, triangle, name, tip in entries:
            if triangle:
                self.hover(c.create_polygon(x, y - h, x + 12 * k, y, x, y + h, fill=colour), tip)
            else:
                self.hover(c.create_rectangle(x, y - h, x + 2 * h, y + h, fill=colour, outline=""), tip)
            label = self.hover(c.create_text(x + 20 * k, y, anchor="w", text=name, fill=self.theme["fg"],
                                             font=self.fonts["small"]), tip)
            x = c.bbox(label)[2] + 18 * k  # measured, so entries never overlap whatever the font
        hint = c.create_text(self.width - MARGIN, y, anchor="e", fill=self.theme["muted"], font=self.fonts["small"],
                             text="hover anything for details · H help · S settings")
        if c.bbox(hint)[0] < x:  # no room left on this line
            c.delete(hint)
        return y + h


def show(simulation: RecombinationSimulation, delay: int = 700) -> None:
    try:
        root = tk.Tk()
    except tk.TclError as error:  # no display: e.g. over SSH or on a server
        raise SystemExit(f"Cannot open a window ({error}). Run without --visual for text output.")
    Panel(root, simulation, delay)
    root.mainloop()
