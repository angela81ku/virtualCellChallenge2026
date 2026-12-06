#!/usr/bin/env python3
"""trans-eQTL 幫得上這些標的嗎？

動機: 前面否決的工具 (CellOracle、seq2func、scATAC) 都從「基因自身的性質」
出發; trans-eQTL 是第一個真的在量**反式效應**的外部資料。值得認真查。

查兩層:

1. 我們的標的附近有沒有顯著的 trans-eQTL? (2026-09-17 實測: 28 個未覆蓋標的
   裡有 20 個有 —— 我原本預測一個都沒有, **錯了**)
2. 那個 trans-band 歸不歸得到我們的基因? 同窗口內還有幾個蛋白編碼基因?
   (實測歸因先驗只有 1-6%, 而猜錯 mediator 會產生「有自信的錯方向」,
   比預測「沒效應」更差)

D/E/F 在 2026-10-22 換一批標的時直接重跑這支。

    uv run python scripts/07_trans_eqtl_check.py --download

⚠️ 需要網路。eQTLGen 的顯著 trans-eQTL 約 1.8 MB, Ensembl GRCh37 REST 查座標。
"""

from __future__ import annotations

import argparse
import collections
import gzip
import json
import urllib.request
from pathlib import Path

EQTLGEN_URL = (
    "https://download.gcc.rug.nl/downloads/eqtlgen/trans-eqtl/"
    "2018-09-04-trans-eQTLsFDR0.05-CohortInfoRemoved-BonferroniAdded.txt.gz"
)
#: eQTLGen 用 Ensembl v71 = GRCh37, 所以座標也要跟 GRCh37 要, 不能用主站。
ENSEMBL = "https://grch37.rest.ensembl.org"


def ensembl_coords(symbols: list[str]) -> dict[str, tuple[str, int, int]]:
    """GRCh37 的 (染色體, 起, 迄)。查不到的 symbol 直接略過。"""
    out: dict[str, tuple[str, int, int]] = {}
    for i in range(0, len(symbols), 150):
        chunk = symbols[i : i + 150]
        request = urllib.request.Request(
            f"{ENSEMBL}/lookup/symbol/homo_sapiens",
            data=json.dumps({"symbols": chunk}).encode(),
            headers={"Content-Type": "application/json", "Accept": "application/json"},
        )
        with urllib.request.urlopen(request, timeout=120) as response:
            found = json.load(response)
        for symbol, record in found.items():
            out[symbol] = (
                str(record["seq_region_name"]),
                int(record["start"]),
                int(record["end"]),
            )
    return out


def genes_near(chrom: str, pos: int, window: int) -> int:
    """某個位置 ±window 內有幾個蛋白編碼基因 —— 歸因模糊度的分母。"""
    url = (
        f"{ENSEMBL}/overlap/region/human/{chrom}:{max(1, pos - window)}-{pos + window}"
        "?feature=gene;biotype=protein_coding;content-type=application/json"
    )
    with urllib.request.urlopen(url, timeout=120) as response:
        return len(json.load(response))


def load_trans(path: Path) -> tuple[dict[str, tuple[str, int]], collections.Counter]:
    snps: dict[str, tuple[str, int]] = {}
    band: collections.Counter = collections.Counter()
    with gzip.open(path, "rt") as handle:
        next(handle)
        for line in handle:
            field = line.split("\t")
            snps[field[1]] = (field[2], int(field[3]))
            band[field[1]] += 1
    return snps, band


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--perts", type=Path, default=Path("data/reference/pert_counts.csv"))
    ap.add_argument("--trans", type=Path, default=Path("trans-eqtl-fdr05.txt.gz"))
    ap.add_argument("--download", action="store_true", help="沒有檔案時先抓 eQTLGen")
    ap.add_argument("--window", type=int, default=1_000_000, help="標的附近多遠算「有」")
    ap.add_argument("--top", type=int, default=8, help="對前幾個 band 查歸因模糊度")
    args = ap.parse_args()

    if args.download and not args.trans.exists():
        print(f"下載 eQTLGen → {args.trans}")
        urllib.request.urlretrieve(EQTLGEN_URL, args.trans)
    if not args.trans.exists():
        raise SystemExit(f"找不到 {args.trans} —— 加 --download")

    targets = [line.strip() for line in args.perts.read_text().splitlines()[1:] if line.strip()]
    snps, band = load_trans(args.trans)
    print(f"顯著 trans-eQTL: {len(snps):,} 個 SNP → {sum(band.values()):,} 筆關聯")
    print("⚠️ eQTLGen 只測了 10,317 個 trait-associated SNP, 不是全基因組 ——")
    print("   覆蓋到哪些標的取決於「那位置剛好是 GWAS 命中」, 與有無 regulon 無關\n")

    coords = ensembl_coords(targets)
    print(f"GRCh37 座標: {len(coords)}/{len(targets)}\n")

    best: dict[str, tuple[str, int]] = {}
    for symbol, (chrom, start, end) in coords.items():
        near = [
            (rs, band[rs])
            for rs, (snp_chrom, snp_pos) in snps.items()
            if snp_chrom == chrom and start - args.window <= snp_pos <= end + args.window
        ]
        if near:
            best[symbol] = max(near, key=lambda x: x[1])

    print(f"{len(best)}/{len(coords)} 個標的 ±{args.window // 1000}kb 內有顯著 trans-eQTL\n")
    print(f"{'標的':12s}{'SNP':13s}{'trans band':>11s}{'±窗內基因':>10s}{'歸因先驗':>10s}")
    ranked = sorted(best.items(), key=lambda x: -x[1][1])[: args.top]
    for symbol, (rs, n_band) in ranked:
        chrom, pos = snps[rs]
        n_genes = genes_near(chrom, pos, args.window)
        print(f"{symbol:12s}{rs:13s}{n_band:>11d}{n_genes:>10d}{1 / n_genes:>10.1%}")

    print("\n判讀: 歸因先驗低 = 那個 trans-band 多半屬於鄰居而不是我們的標的。")
    print("      猜錯 mediator 會產生「有自信的錯方向」—— pds 方向錯付雙倍代價,")
    print("      fid 直接計錯誤比例。比預測「沒效應」更差。")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
