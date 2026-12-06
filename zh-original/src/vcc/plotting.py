"""繪圖設定。

存在的理由: matplotlib 預設字型沒有中文字符, 圖表標題會變成豆腐方塊
(`Glyph 20301 missing from font(s) Arial`)。兩台筆電是 macOS 與 Windows,
可用字型不同, 所以按平台依序嘗試。
"""

from __future__ import annotations

import matplotlib as mpl
from matplotlib import font_manager

# 依偏好排序。macOS 前段、Windows 中段、Linux/CI 後段。
CJK_FONT_CANDIDATES = (
    "PingFang TC",  # macOS 繁中
    "PingFang SC",
    "Heiti TC",
    "Hiragino Sans GB",
    "Arial Unicode MS",
    "Microsoft JhengHei",  # Windows 繁中
    "Microsoft YaHei",
    "Noto Sans CJK TC",  # Linux
    "Noto Sans CJK SC",
    "Source Han Sans TW",
    "WenQuanYi Zen Hei",
)


def available_cjk_fonts() -> list[str]:
    """回傳這台機器上實際裝了的候選字型, 依偏好排序。"""
    installed = {f.name for f in font_manager.fontManager.ttflist}
    return [name for name in CJK_FONT_CANDIDATES if name in installed]


def setup_matplotlib(dpi: int = 120) -> str | None:
    """設定中文字型與常用預設值。回傳選中的字型名稱, 都找不到則回傳 None。

    找不到字型時不會 raise —— CI 的 Linux runner 通常沒有 CJK 字型,
    但那裡本來就不畫圖。呼叫端想知道的話自己檢查回傳值。
    """
    found = available_cjk_fonts()
    chosen = found[0] if found else None

    if chosen is not None:
        # 保留 DejaVu Sans 當後備, 中文以外的字符仍由它處理
        mpl.rcParams["font.sans-serif"] = [chosen, "DejaVu Sans"]
        mpl.rcParams["font.family"] = "sans-serif"

    # 設了中文字型之後負號會變成豆腐, 這行修掉它
    mpl.rcParams["axes.unicode_minus"] = False
    mpl.rcParams["figure.dpi"] = dpi
    mpl.rcParams["savefig.bbox"] = "tight"

    return chosen
