"""基因的功能分類。目前只有「是不是序列專一性轉錄因子」。

為什麼需要: 2026-09-17 量到 **TF 標的的跨細胞株轉移顯著比非 TF 差**
(中位 r 0.041 vs 0.099, Mann-Whitney p=0.00046)。這個切分同時被
`scripts/05_tf_transfer.py` 與 `scripts/06_tf_subset_scores.py` 使用,
所以放在這裡而不是各自複製一份。

分類是**人工核對的**, 不是查資料庫 —— 官方 300 個標的的規模夠小,
而引入 Lambert 2018 之類的外部清單會多一個下載相依與版本問題。
鋅指家族用字首規則涵蓋: ZNF* / ZKSCAN* / ZBTB* / ZFP* 在人類基因組裡
幾乎都是 C2H2 型轉錄因子。
"""

from __future__ import annotations

import re
from collections.abc import Iterable

#: 字首即可判定的 C2H2 鋅指家族。
ZINC_FINGER = re.compile(r"^(ZNF\d|ZKSCAN\d?|ZBTB\d|ZFP\d)")

#: 不屬於鋅指家族、但確定是序列專一性 TF 的標的。
TF_EXPLICIT = frozenset(
    {
        "BCL6",
        "DEAF1",
        "DMTF1",
        "E2F1",
        "E2F4",
        "ELK1",
        "FOXN2",
        "FOXO4",
        "GLI3",
        "GMEB2",
        "GTF2IRD1",
        "HOMEZ",
        "MTF1",
        "MYPOP",
        "MYRF",
        "NFE2L1",
        "PLAGL2",
        "STAT6",
        "TEAD4",
        "TFCP2",
        "THAP3",
        "THAP7",
        "ZHX3",
    }
)

#: 染色質修飾與轉錄輔因子。**不是**序列專一性 TF —— 它們不直接認 motif,
#: 所以 CellOracle 這類 motif-based GRN 工具也涵蓋不到。分開記是為了讓
#: 「TF 佔多少」這個問題有一個不含糊的答案。
CHROMATIN_COFACTOR = frozenset(
    {
        "ANP32B",
        "BRD1",
        "BRPF1",
        "CARM1",
        "CDK8",
        "CHD3",
        "CHD6",
        "DEK",
        "DNTTIP1",
        "EPC2",
        "EPM2AIP1",
        "EZH2",
        "GLYR1",
        "HDAC1",
        "HDAC8",
        "HMGN3",
        "HMGN4",
        "HMGXB3",
        "KDM5A",
        "KMT2A",
        "MBD4",
        "MED13",
        "MED15",
        "MED25",
        "MTA1",
        "PCGF1",
        "PCGF6",
        "PHF8",
        "PHF11",
        "PHF19",
        "PHF23",
        "PRMT2",
        "PRMT6",
        "PRMT7",
        "RNF2",
        "SAP30L",
        "SIN3B",
        "SMARCA5",
        "SMARCC2",
        "SMYD2",
        "SUPT7L",
        "TAF4",
        "TAF15",
        "TRIP4",
    }
)


def is_transcription_factor(symbol: str) -> bool:
    """序列專一性轉錄因子嗎？染色質輔因子回傳 False。"""
    s = symbol.upper()
    return bool(ZINC_FINGER.match(s)) or s in TF_EXPLICIT


def split_by_tf(symbols: Iterable[str]) -> tuple[list[str], list[str]]:
    """切成 (TF, 非 TF) 兩份, 各自保留原始大小寫與順序。"""
    syms = list(symbols)
    tf = [s for s in syms if is_transcription_factor(s)]
    non_tf = [s for s in syms if not is_transcription_factor(s)]
    return tf, non_tf


def composition(symbols: Iterable[str]) -> dict[str, int]:
    """三分類計數, 用來回答「TF 佔多少」。"""
    syms = [str(s) for s in symbols]
    tf = [s for s in syms if is_transcription_factor(s)]
    chrom = [s for s in syms if not is_transcription_factor(s) and s.upper() in CHROMATIN_COFACTOR]
    return {
        "total": len(syms),
        "transcription_factor": len(tf),
        "zinc_finger": sum(1 for s in tf if ZINC_FINGER.match(s.upper())),
        "chromatin_cofactor": len(chrom),
        "neither": len(syms) - len(tf) - len(chrom),
    }
