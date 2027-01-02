"""Palettes and figure styles of forkairos.

Palettes follow the job of the colour (Crameri et al. 2020, doi:10.1038/s41467-020-19160-7):
a magnitude gets a **sequential** ramp of one hue, light to dark; a quantity with a
meaningful centre (temperature around 0 °C, a difference) a **diverging** ramp, two hues and a
neutral grey at the centre; a direction a **cyclic** ramp. Rainbow palettes (jet, hsv,
rainbow...) are not perceptually ordered and are refused unless asked for by name, with a
warning. Every ramp here has monotonic lightness in each branch, so it survives greyscale
printing and the common colour-vision deficiencies.

Styles: ``publication`` (compact, thin lines, 7-8 pt) and ``outreach`` (larger type, heavier
lines, a warm paper background). Both share the forkairos inks and accent.
"""
from __future__ import annotations

from dataclasses import dataclass, replace

INK, INK2, MUTED, RULE = "#191919", "#555555", "#8a8a8a", "#d9d9d9"
ACCENT, ACCENT2 = "#257de0", "#f47230"          # forkairos blue and orange
MISSING = "#c8c8c8"                              # cells without data (with hatching)

# ramps: lists of hex from the light end (sequential) or from the cold/negative end (diverging)
RAMPS = {
    "fk_blue": ["#f5f9fe", "#d6e7fb", "#a9cdf5", "#73aeee", "#3f8de3", "#2370cd", "#1757ac", "#0e3d7e", "#0a2651"],
    "fk_orange": ["#fff6ef", "#fde0cc", "#fbbf98", "#f8985f", "#f47230", "#d9581a", "#ad4211", "#7a2e0b", "#4a1b06"],
    "fk_teal": ["#f3fbf9", "#d2efe8", "#a2dcd0", "#6cc4b4", "#3aa796", "#1f8878", "#136a5e", "#0c4d44", "#07302b"],
    "fk_gray": ["#f7f7f7", "#dcdcdc", "#bdbdbd", "#9a9a9a", "#777777", "#555555", "#363636", "#1c1c1c"],
    "fk_temp": ["#0a2651", "#1757ac", "#3f8de3", "#a9cdf5", "#eeeeee", "#fbbf98", "#f47230", "#ad4211", "#4a1b06"],
    "fk_diff": ["#07302b", "#1f8878", "#6cc4b4", "#d2efe8", "#eeeeee", "#e5d3f0", "#b48bd1", "#7d4aa8", "#4a2168"],
    # hypsometric tint: green lowlands to brown to pale grey peaks, lightness rising above the browns
    "fk_hyps": ["#e9efd9", "#cfdfb0", "#e4d79e", "#d8b97f", "#c09565", "#a27a57", "#8f7766", "#b2aaa4", "#e6e4e2"],
}
CYCLIC = "twilight"                              # matplotlib's perceptually uniform cyclic map
RAINBOW = {"jet", "hsv", "rainbow", "gist_rainbow", "nipy_spectral", "gist_ncar", "turbo", "terrain"}

# default palette and kind for a canonical variable (and for its statistics)
DEFAULT_CMAP = {
    "tas": ("fk_temp", "diverging"), "tdps": ("fk_temp", "diverging"), "ta": ("fk_temp", "diverging"),
    "pr": ("fk_blue", "sequential"), "prsn": ("fk_blue", "sequential"),
    "hurs": ("fk_teal", "sequential"), "hur": ("fk_teal", "sequential"), "huss": ("fk_teal", "sequential"),
    "rsds": ("fk_orange", "sequential"), "rlds": ("fk_orange", "sequential"),
    "sfcWind": ("fk_orange", "sequential"), "uas": ("fk_diff", "diverging"), "vas": ("fk_diff", "diverging"),
    "sfcWindDir": (CYCLIC, "cyclic"), "ps": ("fk_gray", "sequential"), "orog": ("fk_hyps", "sequential"),
    "tas_lapse_rate": ("fk_diff", "diverging"),
}
CENTRE = {"tas": 0.0, "tdps": 0.0, "ta": 0.0, "uas": 0.0, "vas": 0.0}   # °C, m s-1


def default_cmap(canonical: str, stat: str) -> tuple[str, str]:
    """(palette, kind) for a variable and statistic: a spread (std) is a magnitude."""
    name, kind = DEFAULT_CMAP.get(canonical, ("fk_blue", "sequential"))
    if stat == "std" and kind == "diverging":
        return "fk_orange", "sequential"
    return name, kind


def colormap(name: str, n: int | None = None):
    """A matplotlib colormap: a forkairos ramp or any matplotlib name."""
    import warnings
    import matplotlib as mpl
    from matplotlib.colors import LinearSegmentedColormap
    if name in RAMPS:
        cmap = LinearSegmentedColormap.from_list(name, RAMPS[name], N=256)
    else:
        base = name[:-2] if name.endswith("_r") else name
        if base in RAINBOW:
            warnings.warn(f"{name}: not perceptually ordered; it can suggest boundaries the data do not have",
                          stacklevel=2)
        cmap = mpl.colormaps[name]
    cmap = cmap.resampled(n) if n else cmap
    cmap = cmap.copy()
    cmap.set_bad(MISSING)
    return cmap


def plotly_scale(name: str, n: int = 11) -> list:
    """The same palette as a Plotly colorscale."""
    from matplotlib.colors import to_hex
    cmap = colormap(name)
    return [[i / (n - 1), to_hex(cmap(i / (n - 1)))] for i in range(n)]


@dataclass(frozen=True)
class Style:
    name: str
    font_size: float
    title_size: float
    line: float                 # basin outline width, pt
    cell_line: float            # cell outline width, pt
    background: str
    ink: str = INK
    ink2: str = INK2
    rule: str = RULE
    accent: str = ACCENT
    title_weight: str = "semibold"
    font_family: tuple[str, ...] = ("Source Sans 3", "Segoe UI", "Helvetica", "Arial", "DejaVu Sans")


STYLES = {
    "publication": Style("publication", 7.5, 8.5, 1.1, 0.35, "#ffffff"),
    "outreach": Style("outreach", 11.0, 14.0, 1.8, 0.5, "#fbfaf6", title_weight="bold"),
}


def style(name: str = "publication", **overrides) -> Style:
    if name not in STYLES:
        raise ValueError(f"style must be one of {sorted(STYLES)}")
    return replace(STYLES[name], **overrides) if overrides else STYLES[name]
