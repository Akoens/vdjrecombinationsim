"""
Qt (PySide6) window that animates each rearrangement of a RecombinationSimulation, step by step.

Steps per attempt: RAG scan -> D-J join -> V-DJ join -> remove unused -> junctions -> protein.
Every step has a plain-language explanation; "?" icons and hover tooltips explain each part.
The window only reads Rearrangement records: all biology lives in the core modules.

The picture is painted with QPainter on every update. Every distance is designed for font size 11
and multiplied by `self.k` (chosen size / 11); widths follow the window. So both the font size
(Settings) and the window size scale the picture. Buttons, log and dialogs are standard Qt widgets,
styled by one stylesheet built from the theme.
"""
from __future__ import annotations

import html
import os
import sys
from collections import Counter
from collections.abc import Callable

from PySide6.QtCore import QPointF, QRectF, Qt, QTimer
from PySide6.QtGui import (
    QColor,
    QFont,
    QFontDatabase,
    QFontMetricsF,
    QKeySequence,
    QPainter,
    QPen,
    QPolygonF,
    QShortcut,
)
from PySide6.QtWidgets import (
    QApplication,
    QButtonGroup,
    QDialog,
    QFrame,
    QGridLayout,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QScrollArea,
    QSlider,
    QSpinBox,
    QSplitter,
    QTextBrowser,
    QToolTip,
    QVBoxLayout,
    QWidget,
)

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
CONTROLS = ("Space: pause/resume. Left/Right arrow: previous/next step. H: open/close help. "
            "S: open/close settings. Esc also closes them. "
            "Click a step in the bar to jump to it. Click an attempt in the log to view it again. "
            "Scroll when the window is smaller than the picture.")
ROW_LABELS = ("Germline", "After V-DJ", "Rearranged", "Junctions", "Protein")


def darken(colour: str, factor: float = 0.6) -> str:
    """A darker shade of a #rrggbb colour, so light colours stay readable as text on a light theme."""
    r, g, b = (int(colour[i:i + 2], 16) for i in (1, 3, 5))
    return f"#{int(r * factor):02x}{int(g * factor):02x}{int(b * factor):02x}"


def stylesheet(t: dict, size: int, mono: str) -> str:
    """Qt stylesheet for all widgets, from a theme (settings.THEMES) and the font size."""
    return f"""
        QWidget {{ background: {t['bg']}; color: {t['fg']}; font-size: {size}pt; }}
        QPushButton {{ background: {t['panel']}; border: none; border-radius: 4px; padding: 6px 14px; }}
        QPushButton:hover {{ background: {t['dim']}; }}
        QPushButton:checked {{ background: {t['accent']}; color: {t['bg']}; }}
        QPushButton:disabled {{ background: {t['bg']}; color: {t['dim']}; }}
        QListWidget {{ background: {t['log']}; border: none; font-family: "{mono}"; }}
        QListWidget::item:selected {{ background: {t['dim']}; }}
        QTextBrowser {{ background: {t['panel']}; border: none; padding: 10px; }}
        QLabel#muted {{ color: {t['muted']}; font-size: {max(8, size - 2)}pt; }}
        QLabel#heading {{ font-weight: bold; }}
        QSlider::groove:horizontal {{ background: {t['panel']}; height: 8px; border-radius: 4px; }}
        QSlider::handle:horizontal {{ background: {t['accent']}; width: 18px; margin: -6px 0; border-radius: 9px; }}
        QSpinBox {{ background: {t['panel']}; border: none; border-radius: 4px; padding: 5px 6px; }}
        QSplitter::handle {{ background: {t['dim']}; height: 4px; }}
        QScrollBar:vertical {{ background: {t['bg']}; width: 12px; }}
        QScrollBar::handle:vertical {{ background: {t['panel']}; border-radius: 6px; min-height: 30px; }}
        QScrollBar:horizontal {{ background: {t['bg']}; height: 12px; }}
        QScrollBar::handle:horizontal {{ background: {t['panel']}; border-radius: 6px; min-width: 30px; }}
        QScrollBar::add-line, QScrollBar::sub-line {{ height: 0; width: 0; }}
        QToolTip {{ background: {t['panel']}; color: {t['fg']}; border: 1px solid {t['muted']}; padding: 6px; }}
    """


class Canvas:
    """Small drawing helper around a QPainter, that also collects hover tooltips and click areas."""

    def __init__(self, painter: QPainter) -> None:
        self.p = painter
        self.tips: list[tuple[QRectF, str, bool]] = []  # (area, text, is a "?" help icon)
        self.clicks: list[tuple[QRectF, Callable[[], None]]] = []

    def text(self, x: float, y: float, text: str, font: QFont, colour: str, anchor: str = "w",
             width: float | None = None) -> QRectF:
        """
        Draw text and return its box. anchor: "w" (left, vertically centred on y), "e" (right),
        "center", or "nw" (top-left at x, y). With `width`, the text wraps at that width.
        """
        metrics = QFontMetricsF(font)
        flags = Qt.AlignmentFlag.AlignLeft.value | Qt.AlignmentFlag.AlignTop.value
        if width:
            flags |= Qt.TextFlag.TextWordWrap.value
            box = metrics.boundingRect(QRectF(0, 0, width, 1e6), flags, text)
        else:
            box = QRectF(0, 0, metrics.horizontalAdvance(text), metrics.height())
        w, h = box.width(), box.height()
        left = {"w": x, "nw": x, "e": x - w, "center": x - w / 2}[anchor]
        top = y if anchor == "nw" else y - h / 2
        self.p.setFont(font)
        self.p.setPen(QColor(colour))
        self.p.drawText(QRectF(left, top, width or w + 1, h), flags, text)
        return QRectF(left, top, w, h)

    def rect(self, x0: float, y0: float, x1: float, y1: float, fill: str | None = None,
             outline: str | None = None, width: float = 1) -> QRectF:
        box = QRectF(QPointF(x0, y0), QPointF(x1, y1))
        self.p.setPen(QPen(QColor(outline), width) if outline else Qt.PenStyle.NoPen)
        self.p.setBrush(QColor(fill) if fill else Qt.BrushStyle.NoBrush)
        self.p.drawRect(box)
        return box

    def ellipse(self, box: QRectF, fill: str, outline: str) -> QRectF:
        self.p.setPen(QPen(QColor(outline), 1))
        self.p.setBrush(QColor(fill))
        self.p.drawEllipse(box)
        return box

    def polygon(self, points: list[tuple[float, float]], fill: str) -> QRectF:
        shape = QPolygonF([QPointF(x, y) for x, y in points])
        self.p.setPen(Qt.PenStyle.NoPen)
        self.p.setBrush(QColor(fill))
        self.p.drawPolygon(shape)
        return shape.boundingRect()

    def line(self, x0: float, y0: float, x1: float, y1: float, colour: str, width: float = 1) -> QRectF:
        self.p.setPen(QPen(QColor(colour), width))
        self.p.drawLine(QPointF(x0, y0), QPointF(x1, y1))
        return QRectF(QPointF(x0, y0 - width), QPointF(x1, y1 + width)).normalized()

    def tip(self, box: QRectF, text: str, is_help: bool = False) -> None:
        self.tips.append((box, text, is_help))


class Picture(QWidget):
    """The painted area. Painting, tooltips and clicks are handled by the Panel."""

    def __init__(self, panel: Panel) -> None:
        super().__init__()
        self.panel = panel
        self.setMouseTracking(True)  # mouse moves arrive without a button pressed: tooltips and the hand cursor
        self.shown_tip: str | None = None

    def paintEvent(self, _event) -> None:
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        height = int(self.panel.paint(painter, self.width()))
        painter.end()
        if height != self.minimumHeight():  # grow or shrink the scroll area to fit the picture
            self.setMinimumHeight(height)

    def mousePressEvent(self, event) -> None:
        self.panel.click_at(event.position())

    def mouseMoveEvent(self, event) -> None:
        clickable = self.panel.clickable_at(event.position())
        self.setCursor(Qt.CursorShape.PointingHandCursor if clickable else Qt.CursorShape.ArrowCursor)
        # Tooltips are shown here instead of through Qt's ToolTip event, which needs the window to be
        # focused and is not delivered on some Wayland compositors.
        text = self.panel.tip_at(event.position())
        if text != self.shown_tip:
            self.shown_tip = text
            if text:  # rich text, so Qt wraps long tooltips instead of drawing one very long line
                QToolTip.showText(event.globalPosition().toPoint(),
                                  f"<p>{html.escape(text).replace(chr(10), '<br>')}</p>", self)
            else:
                QToolTip.hideText()

    def leaveEvent(self, _event) -> None:
        self.shown_tip = None
        QToolTip.hideText()


class Panel(QWidget):
    def __init__(self, simulation: RecombinationSimulation, delay: int) -> None:
        super().__init__()
        self.germline = simulation.germline
        self.reset(simulation)
        self.canvas: Canvas | None = None  # the last paint: its tooltips and click areas
        self.settings_dialog: QDialog | None = None
        self.help_dialog: QDialog | None = None
        self.width_, self.left = 900.0, 140.0

        self.settings = settings_store.load()
        self.theme = settings_store.THEMES[self.settings["theme"]]
        self.colours = settings_store.PALETTES[self.settings["palette"]]
        self.k = 1.0
        self.mono_family = QFontDatabase.systemFont(QFontDatabase.SystemFont.FixedFont).family()
        self.fonts: dict[str, QFont] = {}

        self.setWindowTitle("V(D)J recombination: B-cell heavy chain")
        self.picture = Picture(self)
        scroll = QScrollArea()
        scroll.setWidget(self.picture)
        scroll.setWidgetResizable(True)  # the picture follows the window width; its height is set when painted
        scroll.setFrameShape(QFrame.Shape.NoFrame)

        log_box = QWidget()
        log_layout = QVBoxLayout(log_box)
        log_layout.setContentsMargins(10, 4, 10, 0)
        log_label = QLabel("Attempts (click one to view it again)")
        log_label.setObjectName("muted")
        self.log = QListWidget()
        self.log.itemClicked.connect(self.revisit)
        log_header = QHBoxLayout()
        log_header.addWidget(log_label)
        log_header.addStretch()
        # Run parameters: change them, then "New run" starts over (same as --seed and --count).
        self.seed_box = self.number_box("Seed", 0, 999_999, simulation.seed, log_header,
                                        "Random seed: the same seed gives the same run")
        self.count_box = self.number_box("Count", 1, 1000, simulation.count, log_header,
                                         "Stop after this many functional rearrangements")
        log_header.addWidget(self.button("New run", self.new_run))
        log_layout.addLayout(log_header)
        log_layout.addWidget(self.log)

        # The picture and the attempt log share the window; drag the divider to resize them.
        splitter = QSplitter(Qt.Orientation.Vertical)
        splitter.addWidget(scroll)
        splitter.addWidget(log_box)
        splitter.setStretchFactor(0, 1)
        splitter.setSizes([720, 170])

        bar = QHBoxLayout()
        bar.setContentsMargins(10, 6, 10, 8)
        self.pause_button = self.button("Pause", self.toggle_pause)
        bar.addWidget(self.pause_button)
        bar.addWidget(self.button("Back", self.back))
        bar.addWidget(self.button("Step", self.step_forward))
        bar.addSpacing(20)
        speed_title = QLabel("Speed")
        speed_title.setToolTip("Milliseconds per animation step")
        bar.addWidget(speed_title)
        self.speed = QSlider(Qt.Orientation.Horizontal)
        self.speed.setRange(10, 3000)
        self.speed.setMinimumWidth(80)
        self.speed.setMaximumWidth(260)
        self.speed.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        speed_label = QLabel()
        self.speed.valueChanged.connect(lambda ms: (speed_label.setText(f"{ms} ms"), self.timer.setInterval(ms)))
        bar.addWidget(self.speed)
        bar.addWidget(speed_label)
        bar.addStretch()
        bar.addWidget(self.button("Settings", self.toggle_settings))
        bar.addWidget(self.button("Help", self.toggle_help))

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(splitter, 1)
        layout.addLayout(bar)

        for key, action in (("Space", self.toggle_pause), ("Right", self.step_forward), ("Left", self.back),
                            ("H", self.toggle_help), ("S", self.toggle_settings)):
            QShortcut(QKeySequence(key), self, action)

        self.timer = QTimer(self)
        self.timer.timeout.connect(self.tick)
        self.speed.setValue(delay)  # also sets the timer interval and the label
        self.apply_settings()
        self.timer.start(delay)

    def reset(self, simulation: RecombinationSimulation) -> None:
        """Start showing a (new) simulation from its first attempt."""
        self.simulation = simulation
        self.attempts = simulation.run()
        self.current: Rearrangement | None = None
        self.step = 0
        self.done = False
        self.paused = False
        self.error: str | None = None      # set when the simulation itself fails
        self.statuses: Counter = Counter()
        self.history: dict[int, Rearrangement] = {}
        self.log_attempts: list[int] = []  # attempt number per log line, newest first

    def new_run(self) -> None:
        self.reset(RecombinationSimulation(self.germline, seed=self.seed_box.value(), count=self.count_box.value()))
        self.log.clear()
        self.pause_button.setEnabled(True)
        self.pause_button.setText("Pause")
        self.advance()  # show the first attempt right away
        self.setFocus()  # out of the number box, so Space and the arrow keys control the animation again

    # --- widgets and settings ------------------------------------------------------------------
    def number_box(self, label: str, low: int, high: int, value: int, row: QHBoxLayout, tip: str) -> QSpinBox:
        title = QLabel(label)
        title.setToolTip(tip)
        box = QSpinBox()
        box.setRange(low, high)
        box.setValue(value)
        box.setButtonSymbols(QSpinBox.ButtonSymbols.NoButtons)  # type it, or scroll the mouse wheel
        box.setToolTip(tip)
        box.lineEdit().returnPressed.connect(self.new_run)  # Enter in the box starts the new run
        row.addWidget(title)
        row.addWidget(box)
        return box

    def button(self, text: str, action: Callable[[], None], checkable: bool = False) -> QPushButton:
        b = QPushButton(text)
        b.setCheckable(checkable)
        b.setFocusPolicy(Qt.FocusPolicy.NoFocus)  # so Space pauses instead of pressing the focused button
        b.setCursor(Qt.CursorShape.PointingHandCursor)
        b.clicked.connect(lambda: action())  # lambda: clicked() passes a "checked" flag the actions don't take
        return b

    def ink(self, colour: str) -> str:
        """A palette colour used as text on the background: darkened on the light theme."""
        return darken(colour) if self.settings["theme"] == "light" else colour

    def apply_settings(self) -> None:
        """Apply font size, theme and colours everywhere, then repaint."""
        s = self.settings
        self.theme = settings_store.THEMES[s["theme"]]
        self.colours = settings_store.PALETTES[s["palette"]]
        size = s["font_size"]
        self.k = size / BASE_SIZE
        family = QApplication.font().family()

        def font(points: int, bold: bool = False, mono: bool = False) -> QFont:
            f = QFont(self.mono_family if mono else family)
            f.setPointSize(points)
            f.setBold(bold)
            return f
        self.fonts = {"normal": font(size), "small": font(max(8, size - 2)), "bold": font(size, bold=True),
                      "title": font(size + 4, bold=True), "mono": font(size, mono=True)}
        app = QApplication.instance()
        if isinstance(app, QApplication):
            app.setStyleSheet(stylesheet(self.theme, size, self.mono_family))
            # Re-polish every widget: a stylesheet change alone keeps the old sizes, which clips the text.
            for widget in app.allWidgets():
                widget.style().unpolish(widget)
                widget.style().polish(widget)
                widget.updateGeometry()
        for line, attempt in enumerate(self.log_attempts):
            good = self.history[attempt].functional
            self.log.item(line).setForeground(QColor(self.theme["good"] if good else self.theme["bad"]))
        # Wide enough for its longest text, so it doesn't change size (or clip) when toggled.
        self.pause_button.setMinimumWidth(int(QFontMetricsF(self.fonts["normal"]).horizontalAdvance("Resume")) + 40)
        if self.settings_dialog is not None:
            self.update_settings_dialog()
        if self.help_dialog is not None:
            self.help_browser.setHtml(self.help_html())
        self.picture.update()

    def change(self, key: str, value: object) -> None:
        self.settings[key] = value
        settings_store.save(self.settings)
        self.apply_settings()

    @staticmethod
    def toggle(dialog: QDialog | None, open_it: Callable[[], None]) -> None:
        """Close the dialog if it is open, otherwise open it."""
        if dialog is not None and dialog.isVisible():
            dialog.hide()
        else:
            open_it()

    def toggle_settings(self) -> None:
        self.toggle(self.settings_dialog, self.open_settings)

    def toggle_help(self) -> None:
        self.toggle(self.help_dialog, self.open_help)

    def open_settings(self) -> None:
        if self.settings_dialog is None:
            self.settings_dialog = dialog = QDialog(self)
            dialog.setWindowTitle("Settings")
            grid = QGridLayout(dialog)
            grid.setContentsMargins(18, 14, 18, 14)
            grid.setVerticalSpacing(2)
            self.choice_buttons: dict[tuple[str, object], QPushButton] = {}

            def row(index: int, title: str, hint: str) -> QHBoxLayout:
                heading = QLabel(title)
                heading.setObjectName("heading")
                note = QLabel(hint)
                note.setObjectName("muted")
                controls = QHBoxLayout()
                controls.setSpacing(4)
                grid.addWidget(heading, 2 * index, 0)
                grid.addLayout(controls, 2 * index, 1)
                grid.addWidget(note, 2 * index + 1, 1)
                grid.setRowMinimumHeight(2 * index + 1, 28)
                grid.setColumnMinimumWidth(0, 120)
                return controls

            def choice(controls: QHBoxLayout, key: str, options: list[tuple[object, str]]) -> None:
                group = QButtonGroup(dialog)  # exactly one option of a setting is checked
                for value, label in options:
                    b = self.button(label, lambda v=value: self.change(key, v), checkable=True)
                    group.addButton(b)
                    controls.addWidget(b)
                    self.choice_buttons[(key, value)] = b
                controls.addStretch()

            controls = row(0, "Font size", "Text size everywhere; the picture scales with it.")
            self.smaller = self.button("A−", lambda: self.change("font_size", self.settings["font_size"] - 1))
            self.size_label = QLabel()
            self.size_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
            self.size_label.setMinimumWidth(70)
            self.larger = self.button("A+", lambda: self.change("font_size", self.settings["font_size"] + 1))
            for widget in (self.smaller, self.size_label, self.larger):
                controls.addWidget(widget)
            controls.addStretch()
            choice(row(1, "Theme", "Dark or light background."), "theme", [("dark", "Dark"), ("light", "Light")])
            choice(row(2, "Colours", "Colour-blind safe uses the Okabe-Ito palette."), "palette",
                   [("standard", "Standard"), ("colour-blind safe", "Colour-blind safe")])
            choice(row(3, "Tooltips", "Hover details. The ? icons always work."), "tooltips",
                   [(True, "On"), (False, "Off")])
            choice(row(4, "Animate", "Functional only: other attempts go straight to the log."), "animate",
                   [("all", "Every attempt"), ("functional", "Functional only")])
            footer = QHBoxLayout()
            footer.addWidget(self.button("Reset to defaults", self.reset_settings))
            saved_in = QLabel(f"Saved in {settings_store.path()}")
            saved_in.setObjectName("muted")
            footer.addWidget(saved_in)
            footer.addStretch()
            footer.addWidget(self.button("Close", dialog.hide))
            QShortcut(QKeySequence("S"), dialog, dialog.hide)  # the key that opened it closes it (Esc works too)
            grid.addLayout(footer, 10, 0, 1, 2)
            self.update_settings_dialog()
        self.settings_dialog.show()
        self.settings_dialog.raise_()

    def update_settings_dialog(self) -> None:
        """Show the current choices in the settings dialog."""
        s, sizes = self.settings, settings_store.FONT_SIZES
        self.size_label.setText(f"{s['font_size']} pt")
        self.smaller.setEnabled(s["font_size"] > sizes[0])
        self.larger.setEnabled(s["font_size"] < sizes[-1])
        for (key, value), b in self.choice_buttons.items():
            b.setChecked(s[key] == value)
        if self.settings_dialog is not None:
            self.settings_dialog.adjustSize()

    def reset_settings(self) -> None:
        self.settings = dict(settings_store.DEFAULTS)
        settings_store.save(self.settings)
        self.apply_settings()

    def open_help(self) -> None:
        if self.help_dialog is None:
            self.help_dialog = dialog = QDialog(self)
            dialog.setWindowTitle("How to read this window")
            dialog.resize(760, 640)
            self.help_browser = QTextBrowser()
            help_layout = QVBoxLayout(dialog)
            help_layout.addWidget(self.help_browser)
            close_row = QHBoxLayout()
            close_row.addStretch()
            close_row.addWidget(self.button("Close", dialog.hide))
            QShortcut(QKeySequence("H"), dialog, dialog.hide)  # the key that opened it closes it (Esc works too)
            help_layout.addLayout(close_row)
            self.help_browser.setHtml(self.help_html())
        self.help_dialog.show()
        self.help_dialog.raise_()

    def help_html(self) -> str:
        def coloured(text: str, colour: str) -> str:
            return f"<b style='color:{self.ink(colour)}'>{html.escape(text)}</b>"
        parts = [("<h2>What is simulated</h2><p>A developing B cell builds the variable part of its antibody heavy "
                  "chain by cutting and joining one V, one D and one J gene segment (V(D)J recombination). Random "
                  "edits at the joins make each receptor unique, but most attempts break the reading frame. The "
                  "simulation repeats attempts until enough are functional.</p><h2>Steps</h2>")]
        parts += [f"<p><b>{i}. {title}:</b> {html.escape(text)}</p>" for i, (title, text) in enumerate(STEPS, 1)]
        parts.append("<h2>Colours</h2>")
        parts += [f"<p>{coloured(name, self.colours[kind])} {html.escape(KIND_HELP.get(kind, ''))}</p>"
                  for kind, name in NAMES.items()]
        parts += [f"<p>{coloured(f'{n}-RSS', self.colours[n])} {html.escape(RSS_HELP.format(n=n))}</p>"
                  for n in (12, 23)]
        parts.append(f"<h2>Controls</h2><p>{html.escape(CONTROLS)}</p>")
        return "".join(parts)

    # --- control -----------------------------------------------------------------------------
    def tick(self) -> None:
        if not self.paused:
            self.advance()

    def toggle_pause(self, paused: bool | None = None) -> None:
        if self.done or self.error:
            return
        self.paused = (not self.paused) if paused is None else paused
        self.pause_button.setText("Resume" if self.paused else "Pause")

    def stop(self, label: str) -> None:
        self.toggle_pause(True)
        self.pause_button.setText(label)
        self.pause_button.setEnabled(False)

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
        self.picture.update()

    def step_forward(self) -> None:
        self.toggle_pause(True)
        self.advance()

    def back(self) -> None:
        self.toggle_pause(True)
        self.step = max(0, self.step - 1)
        self.picture.update()

    def goto(self, step: int) -> None:
        self.toggle_pause(True)
        self.step = step
        self.picture.update()

    def record(self, r: Rearrangement) -> None:
        if r.attempt in self.history:  # a revisited attempt is already logged
            return
        self.history[r.attempt] = r
        self.statuses[r.status] += 1
        self.log_attempts.insert(0, r.attempt)
        item = QListWidgetItem(f"#{r.attempt:<4} {r.v.name}-{r.d.name}-{r.j.name}  {r.status:<11} {r.protein[:90]}")
        item.setForeground(QColor(self.theme["good"] if r.functional else self.theme["bad"]))
        self.log.insertItem(0, item)

    def revisit(self, item: QListWidgetItem) -> None:
        self.toggle_pause(True)
        if self.current is not None:
            self.record(self.current)  # don't lose the attempt that was on screen
        self.current = self.history[self.log_attempts[self.log.row(item)]]
        self.step = len(STEPS) - 1
        self.picture.update()

    # --- tooltips and clicks (areas collected during the last paint) ---------------------------
    def tip_at(self, point: QPointF) -> str | None:
        if self.canvas is None:
            return None
        for box, text, is_help in reversed(self.canvas.tips):  # last drawn is on top
            if box.contains(point):
                return text if (is_help or self.settings["tooltips"]) else None
        return None

    def clickable_at(self, point: QPointF) -> Callable[[], None] | None:
        if self.canvas is None:
            return None
        return next((action for box, action in self.canvas.clicks if box.contains(point)), None)

    def click_at(self, point: QPointF) -> None:
        action = self.clickable_at(point)
        if action:
            action()

    # --- painting ------------------------------------------------------------------------------
    def paint(self, painter: QPainter, width: float) -> float:
        """Paint the current attempt and step; returns the height the picture needs."""
        self.canvas = c = Canvas(painter)
        k = self.k
        self.width_ = max(width, 600)
        c.rect(0, 0, width, painter.device().height(), fill=self.theme["bg"])  # background
        # Row labels sit between MARGIN and self.left; leave room for the widest one and a "?" icon.
        self.left = max(QFontMetricsF(self.fonts["bold"]).horizontalAdvance(label) for label in ROW_LABELS) \
            + MARGIN + 36 * k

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
            y = c.text(MARGIN, y + 30 * k, f"The simulation stopped: {self.error}", self.fonts["bold"],
                       self.theme["bad"], anchor="nw", width=self.width_ - 2 * MARGIN).bottom()
        if r is not None:
            y = self.draw_legend(y + 40 * k)
        return y + 16 * k

    def measure(self, text: str, font: str) -> float:
        return QFontMetricsF(self.fonts[font]).horizontalAdvance(text)

    def row_label(self, y: float, name: str, help_key: str) -> None:
        c, k = self.canvas, self.k
        assert c is not None
        c.text(MARGIN, y, name, self.fonts["bold"], self.theme["fg"])
        x, radius = self.left - 18 * k, 9 * k
        icon = c.ellipse(QRectF(x - radius, y - radius, 2 * radius, 2 * radius), self.theme["bg"], self.theme["muted"])
        c.text(x, y, "?", self.fonts["small"], self.theme["muted"], anchor="center")
        c.tip(icon, ROW_HELP[help_key], is_help=True)

    def caption(self, y: float, text: str) -> None:
        assert self.canvas is not None
        self.canvas.text(self.left, y, text, self.fonts["small"], self.theme["muted"])

    def draw_header(self, r: Rearrangement) -> float:
        c, k, t = self.canvas, self.k, self.theme
        assert c is not None
        y = 24 * k
        title = c.text(MARGIN, y, f"Attempt #{r.attempt}    {r.v.name} · {r.d.name} · {r.j.name}",
                       self.fonts["title"], t["fg"])
        total = sum(self.statuses.values())
        done = "    Done" if self.done else ""
        counters = (f"functional {self.statuses['functional']}/{self.simulation.count}    attempts {total}    "
                    f"frameshift {self.statuses['frameshift']}    stop codon {self.statuses['stop codon']}{done}")
        colour = t["good"] if self.done else t["fg"]
        if title.right() + 40 + self.measure(counters, "normal") < self.width_ - MARGIN:
            c.text(self.width_ - MARGIN, y, counters, self.fonts["normal"], colour, anchor="e")
            return title.bottom()
        # Too narrow for one line: counters go below the title.
        return c.text(MARGIN, title.bottom() + 12 * k, counters, self.fonts["normal"], colour).bottom()

    def draw_steps(self, y: float) -> float:
        """The step bar: one clickable pill per step, the current one highlighted."""
        c, k, t = self.canvas, self.k, self.theme
        assert c is not None
        gap, h = 18 * k, 34 * k
        w = (self.width_ - 2 * MARGIN - gap * (len(STEPS) - 1)) / len(STEPS)
        for i, (title, explanation) in enumerate(STEPS):
            x = MARGIN + i * (w + gap)
            now, past = i == self.step, i < self.step
            font = "bold" if now else "normal"
            text = f"{i + 1}  {title}"
            if self.measure(text, font) > w - 10:  # too narrow for the title: number only (title is in the tooltip)
                text = str(i + 1)
            box = c.rect(x, y, x + w, y + h, fill=t["accent"] if now else t["panel"] if past else t["bg"],
                         outline=t["accent"] if now or past else t["dim"])
            c.text(x + w / 2, y + h / 2, text, self.fonts[font], t["bg"] if now else t["fg"] if past else t["muted"],
                   anchor="center")
            c.tip(box, f"{i + 1}. {title}: {explanation}\n\n(click to show this step)")
            c.clicks.append((box, lambda i=i: self.goto(i)))
            if i:
                c.text(x - gap / 2, y + h / 2, "›", self.fonts["title"], t["muted"], anchor="center")
        return y + h

    def draw_explanation(self, y: float) -> float:
        """The box that explains, in plain words, what the current step does."""
        c, k = self.canvas, self.k
        assert c is not None
        title, explanation = STEPS[self.step]
        text = f"Step {self.step + 1} of {len(STEPS)}: {title}\n{explanation}"
        inner = self.width_ - 2 * MARGIN - 28 * k
        flags = Qt.AlignmentFlag.AlignLeft.value | Qt.TextFlag.TextWordWrap.value
        height = QFontMetricsF(self.fonts["normal"]).boundingRect(QRectF(0, 0, inner, 1e6), flags, text).height()
        bottom = y + height + 20 * k
        c.rect(MARGIN, y, self.width_ - MARGIN, bottom, fill=self.theme["panel"])
        c.text(MARGIN + 14 * k, y + 10 * k, text, self.fonts["normal"], self.theme["fg"], anchor="nw", width=inner)
        return bottom

    def draw_blocks(self, y: float, items: list[tuple]) -> None:
        """
        Draw a row of blocks scaled to the window width.
        Items: ("block", label, colour, weight, outlined, tip) | ("rss", spacer, pointing_right) |
               ("gap", px) | ("joint",)
        """
        c, k, t = self.canvas, self.k, self.theme
        assert c is not None
        fixed = {"rss": 13 * k, "joint": 10 * k}
        fixed_px = sum(item[1] if item[0] == "gap" else fixed.get(item[0], 0) for item in items)
        weight = sum(item[3] for item in items if item[0] == "block")
        scale = max(0.1, self.width_ - self.left - MARGIN - fixed_px) / weight  # px per unit of block weight
        x, top, bottom = self.left, y - 16 * k, y + 16 * k
        for item in items:
            if item[0] == "block":
                _, label, colour, w, outlined, tip = item
                w *= scale
                box = c.rect(x, top, x + w, bottom, fill=colour, outline=t["fg"] if outlined else t["bg"],
                             width=2.5 if outlined else 1)
                for font in ("normal", "small"):  # a smaller label when the block is narrow; none if even that won't fit
                    if w > self.measure(label, font) + 4:
                        c.text(x + w / 2, y, label, self.fonts[font], BLOCK_TEXT, anchor="center")
                        break
                c.tip(box, tip)
                x += w
            elif item[0] == "rss":
                _, spacer, right = item
                a, b, h = x + 2 * k, x + 11 * k, 8 * k  # triangle pointing away from its segment
                points = [(a, y - h), (b, y), (a, y + h)] if right else [(b, y - h), (a, y), (b, y + h)]
                c.tip(c.polygon(points, self.colours[spacer]), RSS_HELP.format(n=spacer))
                x += fixed["rss"]
            elif item[0] == "gap":
                x += item[1]
            else:  # a join: the two cut ends were fused here
                line = c.line(x + 5 * k, top - 6 * k, x + 5 * k, bottom + 6 * k, self.colours["N"], 3)
                c.tip(line.adjusted(-4, 0, 4, 0), "Join: the two cut ends were fused here, with P and N "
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
            items.append(("block", seg.name, self.colours[seg.kind], weights[seg.kind], seg.name in chosen,
                          self.segment_tip(seg, seg.name in chosen)))
            if seg.rss3 and seg.name not in cut3:
                items.append(("rss", seg.rss3, True))
            items.append(("gap", (4 if seg.kind == "J" else 12) * self.k))
        return items

    def constant_item(self) -> tuple:
        return "block", "C", self.colours["C"], 8, False, KIND_HELP["C"]

    def draw_germline(self, r: Rearrangement, y: float) -> float:
        self.row_label(y, "Germline", "Germline")
        chosen = {r.v.name, r.d.name, r.j.name}
        self.draw_blocks(y, self.segment_items(list(self.germline.segments), chosen) + [self.constant_item()])
        return y + 16 * self.k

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
        self.caption(y + 30 * self.k, f"Looped out and lost: {names}, and the RSSs between the joined segments")
        return y + 36 * self.k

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
            items.append(("block", names[kind], self.colours[kind], weight, False, tip))
        self.draw_blocks(y, items)
        self.caption(y + 30 * self.k, f"{variable} nt from the ATG to the end of J, then "
                                      f"{len(self.germline.constant)} nt of constant region (shown shortened)")
        return y + 36 * self.k

    def draw_junction(self, r: Rearrangement, y: float) -> float:
        """Nucleotides from the last bases of V to the first bases of J, coloured by origin."""
        c, k, t = self.canvas, self.k, self.theme
        assert c is not None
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

        # Letters keep their readable size; when the window is too narrow they wrap onto more lines.
        font = self.fonts["mono"]
        step = QFontMetricsF(font).horizontalAdvance("M") * 1.15  # px per base
        per_line = max(10, int((self.width_ - self.left - MARGIN) / step))
        line_height = 48 * k

        tips = {"V": f"{r.v.name} (V) germline base", "D": f"{r.d.name} (D) germline base",
                "J": f"{r.j.name} (J) germline base", **KIND_HELP}
        for line_start in range(0, len(window), per_line):
            yy = y + line_start // per_line * line_height
            x = self.left
            runs: list[list] = []  # [kind, x_start, x_end] of consecutive bases from the same origin
            for base, kind, pos in window[line_start:line_start + per_line]:
                box = c.text(x + step / 2, yy, base, font, self.ink(self.colours[kind]), anchor="center")
                c.tip(QRectF(x, box.top(), step, box.height()), tips[kind])
                if kind == "T":  # strike through trimmed bases
                    c.line(x + 1, yy, x + step - 1, yy, t["muted"])
                elif pos % 3 == 0:  # a codon starts here (reading frame counted from the ATG)
                    c.line(x + 1, yy - 14 * k, x + 1, yy - 10 * k, t["muted"])
                if runs and runs[-1][0] == kind:
                    runs[-1][2] = x + step
                else:
                    runs.append([kind, x, x + step])
                x += step
            for kind, x0, x1 in runs:  # coloured bracket and label under each run
                colour = self.ink(self.colours[kind])
                c.line(x0 + 1, yy + 13 * k, x1 - 1, yy + 13 * k, colour, 2)
                short = {"T": "cut", "V": r.v.name, "D": r.d.name, "J": r.j.name, "P": "P", "N": "N"}[kind]
                if x1 - x0 >= self.measure(short, "small") + 2:
                    c.text((x0 + x1) / 2, yy + 25 * k, short, self.fonts["small"], colour, anchor="center")
        y += (len(window) - 1) // per_line * line_height  # extra lines used

        def summary(name: str, j: Junction) -> str:
            return (f"{name}:  left end +{j.left_p} P, −{j.left_trim} trimmed   ·   {len(j.n)} N ({j.n})   ·   "
                    f"right end +{j.right_p} P, −{j.right_trim} trimmed")
        line = QFontMetricsF(self.fonts["small"]).height() + 3
        self.caption(y + 36 * k + line / 2, summary(f"{r.v.name}–{r.d.name}", r.vd))
        self.caption(y + 36 * k + line * 1.5, summary(f"{r.d.name}–{r.j.name}", r.dj))
        return y + 36 * k + line * 2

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
        assert c is not None
        self.row_label(y, "Protein", "Protein")
        ok = r.functional
        heading = c.text(self.left, y, "FUNCTIONAL" if ok else f"NON-FUNCTIONAL: {r.status}", self.fonts["title"],
                         t["good"] if ok else t["bad"])
        reason = c.text(self.left, heading.bottom() + 4 * k, self.verdict(r), self.fonts["normal"], t["fg"],
                        anchor="nw", width=self.width_ - self.left - MARGIN)

        # (letter, colour, tooltip) per shown amino acid; a functional chain's constant part is shortened.
        letters = []
        variable = r.protein[:-len(CONSTANT_AA)] if ok else r.protein
        for i, aa in enumerate(variable):
            letters.append((aa, t["bad"] if aa == "*" else t["fg"],
                            "Stop codon" if aa == "*" else f"{AMINO_ACIDS[aa]} (amino acid {i + 1})"))
        if ok:
            tip = f"Constant region, {len(CONSTANT_AA)} amino acids (shortened here)."
            colour = self.ink(self.colours["C"])
            letters += [(aa, colour, tip) for aa in f"{CONSTANT_AA[:12]}…{CONSTANT_AA[-6:]}"]
        metrics = QFontMetricsF(self.fonts["mono"])
        step = metrics.horizontalAdvance("M")
        per_line = max(10, int((self.width_ - self.left - MARGIN) / step))
        max_lines = 4
        if len(letters) > per_line * max_lines:
            letters = letters[:per_line * max_lines - 1] + [("…", t["muted"], f"{len(r.protein)} amino acids in total")]
        line = metrics.height() + 4
        top = reason.bottom() + 12 * k + line / 2
        for i, (aa, colour, tip) in enumerate(letters):
            row, col = divmod(i, per_line)
            c.tip(c.text(self.left + col * step, top + row * line, aa, self.fonts["mono"], colour), tip)
        return top + (len(letters) - 1) // per_line * line + line / 2

    def draw_legend(self, y: float) -> float:
        c, k = self.canvas, self.k
        assert c is not None
        x, h = float(MARGIN), 7 * k
        # (colour, is an RSS triangle, label, tooltip)
        entries = [(self.colours[kind], False, name.replace(" segment", ""), KIND_HELP.get(kind, name))
                   for kind, name in NAMES.items()]
        entries += [(self.colours[spacer], True, f"{spacer}-RSS", RSS_HELP.format(n=spacer)) for spacer in (12, 23)]
        for colour, triangle, name, tip in entries:
            if x + 20 * k + self.measure(name, "small") > self.width_ - MARGIN:  # wrap onto a new line
                x, y = float(MARGIN), y + 26 * k
            if triangle:
                mark = c.polygon([(x, y - h), (x + 12 * k, y), (x, y + h)], colour)
            else:
                mark = c.rect(x, y - h, x + 2 * h, y + h, fill=colour)
            label = c.text(x + 20 * k, y, name, self.fonts["small"], self.theme["fg"])
            c.tip(mark.united(label), tip)
            x = label.right() + 18 * k
        hint = "hover anything for details · H help · S settings"
        if x + self.measure(hint, "small") < self.width_ - MARGIN:  # only if there is room
            c.text(self.width_ - MARGIN, y, hint, self.fonts["small"], self.theme["muted"], anchor="e")
        return y + h


def show(simulation: RecombinationSimulation, delay: int = 700) -> None:
    no_display = not (os.environ.get("DISPLAY") or os.environ.get("WAYLAND_DISPLAY"))
    # Qt platforms that need no display (QT_QPA_PLATFORM is often set to e.g. "wayland;xcb" desktop-wide).
    displayless = os.environ.get("QT_QPA_PLATFORM", "").split(";")[0] in ("offscreen", "minimal", "vnc")
    if sys.platform.startswith("linux") and no_display and not displayless:
        # Checked here because Qt aborts the whole process when it cannot connect to a display.
        raise SystemExit("Cannot open a window: no display found (e.g. over SSH). Add --headless "
                         "for text output.")
    app = QApplication.instance() or QApplication([])
    panel = Panel(simulation, delay)
    panel.resize(1280, 900)
    panel.show()
    app.exec()
