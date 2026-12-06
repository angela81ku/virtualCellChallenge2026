"""Functional classification of genes. Currently only "is it a sequence-specific TF".

Why this is needed: on 2026-09-17 we measured that **cross-cell-line transfer is significantly
worse for TF targets than for non-TFs** (median r 0.041 vs 0.099, Mann-Whitney p=0.00046).
This split is used by both `scripts/05_tf_transfer.py` and `scripts/06_tf_subset_scores.py`,
so it lives here instead of being copied into each.

The classification is **checked by hand**, not looked up in a database -- 300 official targets
is a small enough set, and pulling in an external list like Lambert 2018 would add a download
dependency and a versioning problem. The zinc-finger families are covered by a prefix rule:
ZNF* / ZKSCAN* / ZBTB* / ZFP* are almost all C2H2-type TFs in the human genome.
"""

from __future__ import annotations

import re
from collections.abc import Iterable

#: Zinc-finger C2H2 families decidable from the prefix alone.
ZINC_FINGER = re.compile(r"^(ZNF\d|ZKSCAN\d?|ZBTB\d|ZFP\d)")

#: Targets outside the zinc-finger families that are definitely sequence-specific TFs.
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

#: Chromatin modifiers and transcriptional co-factors. **Not** sequence-specific TFs -- they do
#: not read motifs directly, so motif-based GRN tools like CellOracle do not cover them either.
#: Tracked separately so that "what fraction are TFs" has one unambiguous answer.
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
    """Is this a sequence-specific transcription factor? Chromatin co-factors return False."""
    s = symbol.upper()
    return bool(ZINC_FINGER.match(s)) or s in TF_EXPLICIT


def split_by_tf(symbols: Iterable[str]) -> tuple[list[str], list[str]]:
    """Split into (TF, non-TF), each keeping the original casing and order."""
    syms = list(symbols)
    tf = [s for s in syms if is_transcription_factor(s)]
    non_tf = [s for s in syms if not is_transcription_factor(s)]
    return tf, non_tf


def composition(symbols: Iterable[str]) -> dict[str, int]:
    """Three-way counts, to answer "what fraction are TFs"."""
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
