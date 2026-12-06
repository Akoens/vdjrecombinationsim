"""
Options for the visual panel (font size, theme, colours, ...), saved between runs as JSON in the
user's config folder. A missing, unreadable or edited-by-hand file never stops the program:
unknown keys and invalid values fall back to the defaults.
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

DEFAULTS: dict = {
    "font_size": 13,
    "theme": "dark",
    "palette": "standard",
    "tooltips": True,
    "animate": "all",  # "all" attempts, or "functional" only (others go straight to the log)
}
FONT_SIZES = range(9, 23)
ANIMATE = ("all", "functional")

# Interface colours per theme.
THEMES = {
    "dark": {"bg": "#1e1f29", "panel": "#2a2c3a", "fg": "#e6e6e6", "dim": "#4a4c5c", "muted": "#9a9cb0",
             "accent": "#5b9bd5", "log": "#15161e", "good": "#70c070", "bad": "#f0645a"},
    "light": {"bg": "#f6f6f9", "panel": "#e2e3ec", "fg": "#1e1f29", "dim": "#c2c4d0", "muted": "#55576a",
              "accent": "#2f6db5", "log": "#ffffff", "good": "#2e8b3e", "bad": "#c8382c"},
}
# Colours for the DNA pieces (V D J C P N, T = trimmed) and the RSS triangles (12, 23).
# "colour-blind safe" uses the Okabe-Ito palette, distinguishable with all common colour-vision types.
PALETTES = {
    "standard": {"V": "#5b9bd5", "D": "#70c070", "J": "#e8c547", "C": "#9a9aa8", "P": "#e57ec8",
                 "N": "#f0645a", "T": "#8a8c9c", 12: "#f0a040", 23: "#a070e0"},
    "colour-blind safe": {"V": "#56b4e9", "D": "#009e73", "J": "#f0e442", "C": "#a0a0a0", "P": "#cc79a7",
                          "N": "#d55e00", "T": "#8a8a8a", 12: "#e69f00", 23: "#0072b2"},
}


def path() -> Path:
    """Where the settings live: %APPDATA% on Windows, $XDG_CONFIG_HOME or ~/.config elsewhere."""
    if sys.platform == "win32" and os.environ.get("APPDATA"):
        base = Path(os.environ["APPDATA"])
    else:
        base = Path(os.environ.get("XDG_CONFIG_HOME") or Path.home() / ".config")
    return base / "vdjsim" / "settings.json"


def valid(key: str, value: object) -> bool:
    checks = {
        "font_size": lambda v: isinstance(v, int) and not isinstance(v, bool) and v in FONT_SIZES,
        "theme": lambda v: v in THEMES,
        "palette": lambda v: v in PALETTES,
        "tooltips": lambda v: isinstance(v, bool),
        "animate": lambda v: v in ANIMATE,
    }
    return key in checks and checks[key](value)


def load() -> dict:
    """The saved settings, with defaults for anything missing or invalid."""
    try:
        saved = json.loads(path().read_text())
    except (OSError, ValueError):  # no file yet, unreadable, or not valid JSON
        saved = {}
    settings = dict(DEFAULTS)
    if isinstance(saved, dict):
        settings.update({key: value for key, value in saved.items() if valid(key, value)})
    return settings


def save(settings: dict) -> None:
    """Save the settings. A read-only or full disk only costs persistence, so it just warns."""
    try:
        path().parent.mkdir(parents=True, exist_ok=True)
        path().write_text(json.dumps(settings, indent=2))
    except OSError as error:
        print(f"vdjsim: could not save settings to {path()}: {error}", file=sys.stderr)
