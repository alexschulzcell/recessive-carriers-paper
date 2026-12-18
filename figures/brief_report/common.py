"""Shared settings for the two figures of the Brief Report: the style of the repository (figures/style.py), the
P-value format of the figures and the panel heading. Figures are written to figures/brief_report/."""
import sys
from pathlib import Path

import numpy as np

BR_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(BR_DIR.parent))
import style  # noqa: E402
from style import *  # noqa: E402,F401,F403

style.OUT_MAIN = BR_DIR            # save() writes PDF and PNG next to the scripts
# PNAS medium figure: at most 110 x 110 mm, smallest font 6 pt (read by apply_style() and check_layout at save time)
style.FONT_MIN, style.FONT_LETTER = 6.0, 8.0
style.WIDTH_MM, style.HEIGHT_MAX = (100.0, 110.0), 111 * style.MM
W = 110 * style.MM
SOURCE = BR_DIR / "source_data"
SOURCE.mkdir(exist_ok=True)


def p_text(p):
    """0.012 or 2 x 10^-4: at most two significant digits, from the unrounded value."""
    if p >= 0.1:
        return f"{p:.2f}"
    if p >= 0.00095:
        return f"{p:.3f}"
    e = int(np.floor(np.log10(p))); m = round(p / 10 ** e)
    if m == 10:
        m, e = 1, e + 1
    return rf"{m} × 10$^{{−{-e}}}$"


def heading(fig, x, y, letter, title):
    """Panel letter and title at (x, y) in mm from the top left corner."""
    fw, fh = fig.get_figwidth() / MM, fig.get_figheight() / MM
    fig.text(x / fw, 1 - y / fh, letter, fontsize=8, fontweight="bold", ha="left", va="center")
    fig.text((x + 3.8) / fw, 1 - y / fh, title, fontsize=7, fontweight="bold", ha="left", va="center")
