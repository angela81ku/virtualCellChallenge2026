"""Plotting setup.

Why this exists: matplotlib's default font has no CJK glyphs, so any Chinese in a figure
title turns into tofu boxes (`Glyph 20301 missing from font(s) Arial`). The two laptops are
macOS and Windows with different fonts available, so we try candidates in platform order.
"""

from __future__ import annotations

import matplotlib as mpl
from matplotlib import font_manager

# In preference order: macOS first, Windows next, Linux/CI last.
CJK_FONT_CANDIDATES = (
    "PingFang TC",  # macOS, Traditional Chinese
    "PingFang SC",
    "Heiti TC",
    "Hiragino Sans GB",
    "Arial Unicode MS",
    "Microsoft JhengHei",  # Windows, Traditional Chinese
    "Microsoft YaHei",
    "Noto Sans CJK TC",  # Linux
    "Noto Sans CJK SC",
    "Source Han Sans TW",
    "WenQuanYi Zen Hei",
)


def available_cjk_fonts() -> list[str]:
    """Return the candidate fonts actually installed on this machine, in preference order."""
    installed = {f.name for f in font_manager.fontManager.ttflist}
    return [name for name in CJK_FONT_CANDIDATES if name in installed]


def setup_matplotlib(dpi: int = 120) -> str | None:
    """Configure a CJK font and the usual defaults. Returns the chosen font name, or None.

    Finding no font does not raise -- CI's Linux runner usually has no CJK fonts, and it does
    not draw figures anyway. Check the return value if the caller needs to know.
    """
    found = available_cjk_fonts()
    chosen = found[0] if found else None

    if chosen is not None:
        # Keep DejaVu Sans as the fallback so non-CJK glyphs are still handled by it
        mpl.rcParams["font.sans-serif"] = [chosen, "DejaVu Sans"]
        mpl.rcParams["font.family"] = "sans-serif"

    # Once a CJK font is set the minus sign renders as tofu; this line fixes that
    mpl.rcParams["axes.unicode_minus"] = False
    mpl.rcParams["figure.dpi"] = dpi
    mpl.rcParams["savefig.bbox"] = "tight"

    return chosen
