#!/usr/bin/env python3
"""從 GSE314342（CD4+ T 細胞 genome-scale CRISPRi）建 pseudo-bulk 查表。

## 為什麼

2026-09-20 發現的事: **我們的查表對官方 300 個標的其實是「單一細胞株」。**

    K562 gwps       ∩ 官方 300 = 272
    RPE1 / Nadig    ∩ 官方 300 = 0

四條線的轉移矩陣與共識實驗都是在**別的**擾動上做的 —— 真正要交的 272 個標的,
delta 值全部來自 K562 一條線, 從來沒被平均過。

GSE314342 蓋到 **297/300**:

    兩邊都有(可平均)  270
    只有 CD4 有(新增)  27   <- 目前這些一律預測「沒效應」

轉移 r≈0.10 表示單一來源很吵, 平均兩個獨立估計是最基本的變異縮減 ——
而且它不估任何東西, 跟前面七個失敗的形狀不同。

## 做法

284 個 10x h5, 合計 171 GB。**逐檔下載 → 指派 → 累加 → 刪檔**, 峰值只有一個檔。
只取 `_Rest_`(未刺激), 因為我們的 context 都是未處理的細胞。

guide 與基因在**同一個矩陣**裡(45,402 features = 18,130 基因 + 27,272 guide),
所以指派用每顆細胞的 guide count 最大值即可, 不需要額外檔案。

## 兩個資料地雷

- 對照 guide 叫 `NTC-001`…, 一般 guide 叫 `GENE-1`/`GENE-2`。**先判斷 NTC 再去後綴** ——
  否則 `NTC-001` 會被當成標的基因 "NTC"。
- `1-Jun` / `2-Jun` 是 Excel 把 `JUN-1` / `JUN-2` 轉成日期的損壞。不處理會靜默掉基因。

    uv run python scripts/11_build_cd4_table.py --out /data/public/cd4_rest_bulk.h5ad
"""

from __future__ import annotations

import argparse
import re
import urllib.request
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd

FILELIST = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE314nnn/GSE314342/suppl/filelist.txt"
SAMPLE_URL = "https://ftp.ncbi.nlm.nih.gov/geo/samples/{prefix}nnn/{gsm}/suppl/{name}"
CONTROL = "non-targeting"

#: Excel 把 `JUN-1` 存成 `1-Jun`。月份縮寫對應回基因名。
MONTHS = {
    "jan": "JAN",
    "feb": "FEB",
    "mar": "MARCH",
    "apr": "APR",
    "may": "MAY",
    "jun": "JUN",
    "jul": "JUL",
    "aug": "AUG",
    "sep": "SEPT",
    "oct": "OCT",
    "nov": "NOV",
    "dec": "DEC",
}


def guide_target(name: str) -> str | None:
    """guide 名 -> 標的基因（大寫）。對照回傳 None。"""
    s = str(name).strip()
    if s.upper().startswith("NTC"):
        return None
    m = re.fullmatch(r"(\d+)-([A-Za-z]{3})", s)  # Excel 日期損壞
    if m and m.group(2).lower() in MONTHS:
        return MONTHS[m.group(2).lower()]
    return re.sub(r"[-_][A-Za-z]*\d+$", "", s).upper()


def rest_files() -> list[tuple[str, str]]:
    """(GSM, 檔名) —— 只取未刺激的 Rest。"""
    with urllib.request.urlopen(FILELIST, timeout=120) as handle:
        lines = handle.read().decode(errors="replace").splitlines()
    out = []
    for line in lines[1:]:
        parts = line.split("\t")
        if len(parts) < 2 or parts[0] != "File":
            continue
        name = parts[1]
        if "_Rest_" not in name:
            continue
        gsm = name.split("_")[0]
        out.append((gsm, name))
    return sorted(set(out))


def accumulate(
    path: Path,
    sums: dict[str, np.ndarray],
    cells: dict[str, int],
    genes: list[str] | None,
    *,
    min_umi: int,
    ratio: float,
    chunk: int,
) -> tuple[list[str], int, int]:
    """把一個 h5 的細胞指派到標的, 累加基因 counts。回傳 (基因名, 指派數, 總細胞數)。"""
    with h5py.File(path, "r") as f:
        m = f["matrix"]
        ftype = np.array([x.decode() for x in m["features/feature_type"][:]])
        fname = np.array([x.decode() for x in m["features/name"][:]])
        gene_rows = np.flatnonzero(ftype == "Gene Expression")
        guide_rows = np.flatnonzero(ftype == "CRISPR Guide Capture")
        names = [str(g) for g in fname[gene_rows]]
        if genes is None:
            genes = names
        elif genes != names:
            raise ValueError(f"{path.name} 的基因順序與先前的檔案不同 —— 不能直接累加")

        targets = np.array([guide_target(g) or CONTROL for g in fname[guide_rows]])
        indptr = m["indptr"][:]
        n_cells = len(indptr) - 1
        # CSC: 每個 column 是一顆細胞, indices 指向 feature
        is_gene = np.zeros(len(ftype), dtype=bool)
        is_gene[gene_rows] = True
        gene_pos = np.full(len(ftype), -1, dtype=np.int64)
        gene_pos[gene_rows] = np.arange(len(gene_rows))
        guide_pos = np.full(len(ftype), -1, dtype=np.int64)
        guide_pos[guide_rows] = np.arange(len(guide_rows))

        assigned = 0
        for start in range(0, n_cells, chunk):
            stop = min(start + chunk, n_cells)
            lo, hi = int(indptr[start]), int(indptr[stop])
            idx = m["indices"][lo:hi]
            dat = m["data"][lo:hi].astype(np.float64)
            col = np.repeat(np.arange(stop - start), np.diff(indptr[start : stop + 1]))

            gm = is_gene[idx]
            # guide: 每顆細胞取最大與次大
            gi, gd, gc = idx[~gm], dat[~gm], col[~gm]
            best = np.zeros(stop - start)
            second = np.zeros(stop - start)
            who = np.full(stop - start, -1, dtype=np.int64)
            order = np.argsort(gd)  # 由小到大, 後寫的覆蓋前面 -> 最後留下最大
            for p in order:
                c = gc[p]
                if gd[p] >= best[c]:
                    second[c] = best[c]
                    best[c] = gd[p]
                    who[c] = guide_pos[gi[p]]
                elif gd[p] > second[c]:
                    second[c] = gd[p]
            ok = (best >= min_umi) & (best >= ratio * np.maximum(second, 1e-9)) & (who >= 0)
            if not ok.any():
                continue

            lab = np.where(ok, targets[np.clip(who, 0, None)], "")
            gene_idx = gene_pos[idx[gm]]
            gene_col = col[gm]
            keep = ok[gene_col]
            for t in np.unique(lab[ok]):
                sel = keep & (lab[gene_col] == t)
                if not sel.any():
                    continue
                vec = sums.setdefault(t, np.zeros(len(gene_rows), dtype=np.float64))
                np.add.at(vec, gene_idx[sel], dat[gm][sel])
            for t, n in zip(*np.unique(lab[ok], return_counts=True), strict=True):
                cells[t] = cells.get(t, 0) + int(n)
            assigned += int(ok.sum())
    return genes, assigned, n_cells


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--tmp", type=Path, default=Path("/data/tmp_cd4"))
    ap.add_argument("--min-umi", type=int, default=3, help="主導 guide 的最低 UMI")
    ap.add_argument("--ratio", type=float, default=2.0, help="主導 guide 要是次高的幾倍")
    ap.add_argument("--chunk", type=int, default=20_000, help="一次處理幾顆細胞")
    ap.add_argument("--limit", type=int, default=0, help="只處理前 N 個檔（除錯用）")
    args = ap.parse_args()

    args.tmp.mkdir(parents=True, exist_ok=True)
    files = rest_files()
    if args.limit:
        files = files[: args.limit]
    print(f"{len(files)} 個 Rest 檔要處理")

    sums: dict[str, np.ndarray] = {}
    cells: dict[str, int] = {}
    genes: list[str] | None = None
    total_assigned = total_cells = 0

    for i, (gsm, name) in enumerate(files, 1):
        url = SAMPLE_URL.format(prefix=gsm[:-3], gsm=gsm, name=name)
        local = args.tmp / name
        try:
            urllib.request.urlretrieve(url, local)
            genes, a, n = accumulate(
                local,
                sums,
                cells,
                genes,
                min_umi=args.min_umi,
                ratio=args.ratio,
                chunk=args.chunk,
            )
            total_assigned += a
            total_cells += n
            print(
                f"  [{i}/{len(files)}] {name[:52]:52s} {a:>7,}/{n:>7,} 指派 "
                f"({a / max(n, 1):.0%})  累計 {len(sums):,} 個標的",
                flush=True,
            )
        finally:
            local.unlink(missing_ok=True)

    if CONTROL not in sums:
        raise SystemExit("沒有累積到任何對照細胞 —— guide 命名可能不是 NTC-*")

    # ── 寫成 build_delta_table 吃得下的格式 ───────────────
    order = [CONTROL] + sorted(t for t in sums if t != CONTROL)
    X = np.vstack([sums[t] for t in order]).astype(np.float32)
    cpm = X / np.clip(X.sum(axis=1, keepdims=True), 1e-9, None) * 1e6
    gpos = {g.upper(): j for j, g in enumerate(genes or [])}
    ctrl_cpm = cpm[0]
    fold = np.ones(len(order), dtype=np.float32)
    for r, t in enumerate(order):
        j = gpos.get(t)
        if j is not None and ctrl_cpm[j] > 0:
            fold[r] = cpm[r, j] / ctrl_cpm[j]
    fold[0] = 1.0

    obs = pd.DataFrame(
        {
            "num_cells_filtered": [cells.get(t, 0) for t in order],
            "fold_expr": fold,
        },
        index=[f"{i}_{t}_CD4_GSE314342" for i, t in enumerate(order)],
    )
    var = pd.DataFrame({"gene_name": genes}, index=[f"g{i:06d}" for i in range(len(genes or []))])
    out = ad.AnnData(X, obs=obs, var=var)
    out.obs.index = out.obs.index.astype(object)
    out.var.index = out.var.index.astype(object)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.write_h5ad(args.out)

    print(f"\n寫出 {args.out}  ({out.n_obs:,} 列 × {out.n_vars:,} 基因)")
    print(
        f"  指派率 {total_assigned:,}/{total_cells:,} ({total_assigned / max(total_cells, 1):.1%})"
    )
    print(f"  對照細胞 {cells.get(CONTROL, 0):,}")
    off = [
        line.strip()
        for line in Path("data/reference/pert_counts.csv").read_text().splitlines()[1:]
        if line.strip()
    ]
    have = {t.upper() for t in order}
    print(f"  官方 300 覆蓋: {sum(1 for g in off if g.upper() in have)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
