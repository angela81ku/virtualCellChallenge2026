"""GSE314342 的 guide 名稱解析。

兩個會靜默掉資料的地雷, 各有一組測試守著。
"""

from __future__ import annotations

import sys
from importlib import import_module
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
guide_target = import_module("11_build_cd4_table").guide_target


@pytest.mark.parametrize(
    ("name", "want"),
    [
        ("ARMC5-1", "ARMC5"),
        ("DDB1-2", "DDB1"),
        ("SLC35F6-3", "SLC35F6"),
        ("C22orf46-1", "C22ORF46"),  # 混合大小寫要正規化成大寫
    ],
)
def test_strips_guide_suffix(name: str, want: str) -> None:
    assert guide_target(name) == want


@pytest.mark.parametrize("name", ["NTC-001", "ntc-042", "NTC-1762"])
def test_control_guides_return_none(name: str) -> None:
    """對照 guide 叫 NTC-xxx。**先判斷 NTC 再去後綴** ——
    順序反了的話 `NTC-001` 會被當成一個叫 "NTC" 的標的基因。"""
    assert guide_target(name) is None


@pytest.mark.parametrize(("name", "want"), [("1-Jun", "JUN"), ("2-Jun", "JUN")])
def test_excel_date_corruption_is_recovered(name: str, want: str) -> None:
    """`JUN-1` 被 Excel 存成 `1-Jun`。不處理的話這個基因會靜默消失。

    這是基因名稱最有名的資料損壞（MARCH1、SEPT2 等也會中）。
    """
    assert guide_target(name) == want


def test_knt_prefixed_gene_is_not_mistaken_for_control() -> None:
    """KNTC1 名字裡含 'ntc', 但它是真的標的基因, 不是對照。"""
    assert guide_target("KNTC1-1") == "KNTC1"
