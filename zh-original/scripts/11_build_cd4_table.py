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
from scipy import sparse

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


def assign(
    guide_idx: np.ndarray,
    guide_val: np.ndarray,
    guide_col: np.ndarray,
    n_chunk: int,
    *,
    min_umi: int,
    ratio: float,
) -> tuple[np.ndarray, np.ndarray]:
    """每顆細胞的主導 guide。回傳 (是否指派, guide 的 feature 列號)。

    **全向量化。** 第一版寫成 Python 迴圈跑過數百萬個 guide 項目, 一個檔要跑
    十幾分鐘 —— 284 個檔就是好幾天。用 lexsort 取每個 column 的最後兩個元素
    (最大與次大) 才是對的做法。
    """
    best = np.zeros(n_chunk)
    second = np.zeros(n_chunk)
    who = np.full(n_chunk, -1, dtype=np.int64)
    if guide_val.size:
        order = np.lexsort((guide_val, guide_col))  # 先依 col、再依值遞增
        col_s, val_s, idx_s = guide_col[order], guide_val[order], guide_idx[order]
        last = np.flatnonzero(np.diff(col_s, append=col_s[-1] + 1) != 0)
        best[col_s[last]] = val_s[last]
        who[col_s[last]] = idx_s[last]
        prev = last - 1
        same = (prev >= 0) & (col_s[np.clip(prev, 0, None)] == col_s[last])
        second[col_s[last[same]]] = val_s[prev[same]]
    ok = (best >= min_umi) & (best >= ratio * np.maximum(second, 1e-9)) & (who >= 0)
    return ok, who


def accumulate(
    path: Path,
    acc: dict[str, object],
    *,
    min_umi: int,
    ratio: float,
    chunk: int,
) -> tuple[int, int]:
    """把一個 h5 的細胞指派到標的, 累加基因 counts。回傳 (指派數, 總細胞數)。"""
    with h5py.File(path, "r") as f:
        m = f["matrix"]
        ftype = np.array([x.decode() for x in m["features/feature_type"][:]])
        fname = np.array([x.decode() for x in m["features/name"][:]])
        fid = np.array([x.decode() for x in m["features/id"][:]])
        gene_rows = np.flatnonzero(ftype == "Gene Expression")
        guide_rows = np.flatnonzero(ftype == "CRISPR Guide Capture")
        names = [str(g) for g in fname[gene_rows]]
        ids = [str(g) for g in fid[gene_rows]]
        labels = [guide_target(g) or CONTROL for g in fname[guide_rows]]

        if acc.get("genes") is None:
            acc["genes"] = names
            acc["gene_ids"] = ids
            acc["id_pos"] = {g: i for i, g in enumerate(ids)}
            acc["targets"] = sorted(set(labels))
            acc["sums"] = np.zeros((len(acc["targets"]), len(gene_rows)), dtype=np.float64)
            acc["cells"] = np.zeros(len(acc["targets"]), dtype=np.int64)
        elif set(ids) != set(acc["gene_ids"]):
            raise ValueError(f"{path.name} 的基因**集合**與先前的檔案不同 —— 不能累加")

        tpos = {t: i for i, t in enumerate(acc["targets"])}
        guide_target_row = np.array([tpos[t] for t in labels], dtype=np.int64)

        is_gene = np.zeros(len(ftype), dtype=bool)
        is_gene[gene_rows] = True
        # **不能假設各檔案的基因順序一致。** GSE314342 裡 R1 是 Ensembl 註解序
        # (TSPAN6, TNMD, DPM1…), R2 的部分 lane 是基因組位置序 (SAMD11, NOC2L…)。
        # 同樣 18,130 個基因、同樣的 ID, 只是排法不同 —— 直接累加會把每個基因的
        # counts 加到錯的欄位, 而且不會報錯。用 gene ID 映射到固定順序。
        id_pos: dict[str, int] = acc["id_pos"]  # type: ignore[assignment]
        gene_pos = np.full(len(ftype), -1, dtype=np.int64)
        gene_pos[gene_rows] = np.array([id_pos[g] for g in ids], dtype=np.int64)
        guide_pos = np.full(len(ftype), -1, dtype=np.int64)
        guide_pos[guide_rows] = np.arange(len(guide_rows))

        indptr = m["indptr"][:]
        n_cells = len(indptr) - 1
        n_targets, n_genes = acc["sums"].shape
        assigned = 0

        for start in range(0, n_cells, chunk):
            stop = min(start + chunk, n_cells)
            lo, hi = int(indptr[start]), int(indptr[stop])
            idx = m["indices"][lo:hi]
            dat = m["data"][lo:hi].astype(np.float64)
            col = np.repeat(np.arange(stop - start), np.diff(indptr[start : stop + 1]))

            gm = is_gene[idx]
            ok, who = assign(
                guide_pos[idx[~gm]],
                dat[~gm],
                col[~gm],
                stop - start,
                min_umi=min_umi,
                ratio=ratio,
            )
            if not ok.any():
                continue
            row_of_cell = np.where(ok, guide_target_row[np.clip(who, 0, None)], -1)

            gcol = col[gm]
            sel = row_of_cell[gcol] >= 0
            if sel.any():
                # coo -> csr 會在 C 層把重複的 (target, gene) 加總, 比 np.add.at 快得多
                block = sparse.coo_matrix(
                    (dat[gm][sel], (row_of_cell[gcol][sel], gene_pos[idx[gm]][sel])),
                    shape=(n_targets, n_genes),
                ).tocsr()
                block.sum_duplicates()
                b = block.tocoo()
                acc["sums"][b.row, b.col] += b.data
            np.add.at(acc["cells"], row_of_cell[ok], 1)
            assigned += int(ok.sum())
    return assigned, n_cells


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
    print(f"{len(files)} 個 Rest 檔要處理", flush=True)

    acc: dict[str, object] = {"genes": None}
    total_assigned = total_cells = 0
    skipped: list[tuple[str, str]] = []

    for i, (gsm, name) in enumerate(files, 1):
        url = SAMPLE_URL.format(prefix=gsm[:-3], gsm=gsm, name=name)
        local = args.tmp / name
        try:
            urllib.request.urlretrieve(url, local)
            a, n = accumulate(local, acc, min_umi=args.min_umi, ratio=args.ratio, chunk=args.chunk)
            total_assigned += a
            total_cells += n
            print(
                f"  [{i}/{len(files)}] {name[:48]:48s} {a:>7,}/{n:>7,} 指派 ({a / max(n, 1):.0%})",
                flush=True,
            )
        except Exception as exc:  # noqa: BLE001
            # 單一檔案壞掉不該讓兩個多小時的 run 全部作廢。記下來繼續,
            # 最後印出跳過幾個 —— 跳太多就不該相信這份表。
            skipped.append((name, repr(exc)[:120]))
            print(f"  [{i}/{len(files)}] ⚠️ 跳過 {name[:48]}: {exc!r:.90}", flush=True)
        finally:
            local.unlink(missing_ok=True)

    targets: list[str] = acc["targets"]  # type: ignore[assignment]
    genes: list[str] = acc["genes"]  # type: ignore[assignment]
    sums: np.ndarray = acc["sums"]  # type: ignore[assignment]
    cells: np.ndarray = acc["cells"]  # type: ignore[assignment]
    if CONTROL not in targets:
        raise SystemExit("沒有累積到任何對照細胞 —— guide 命名可能不是 NTC-*")

    # ── 寫成 build_delta_table 吃得下的格式 ───────────────
    ci = targets.index(CONTROL)
    order = [ci] + [i for i in range(len(targets)) if i != ci]
    X = sums[order].astype(np.float32)
    labels = [targets[i] for i in order]
    counts = cells[order]

    cpm = X / np.clip(X.sum(axis=1, keepdims=True), 1e-9, None) * 1e6
    gpos = {g.upper(): j for j, g in enumerate(genes)}
    ctrl_cpm = cpm[0]
    fold = np.ones(len(labels), dtype=np.float32)
    for r, t in enumerate(labels):
        j = gpos.get(t)
        if j is not None and ctrl_cpm[j] > 0:
            fold[r] = cpm[r, j] / ctrl_cpm[j]
    fold[0] = 1.0

    obs = pd.DataFrame(
        {"num_cells_filtered": counts, "fold_expr": fold},
        index=[f"{i}_{t}_CD4_GSE314342" for i, t in enumerate(labels)],
    )
    var = pd.DataFrame({"gene_name": genes}, index=[f"g{i:06d}" for i in range(len(genes))])
    out = ad.AnnData(X, obs=obs, var=var)
    out.obs.index = out.obs.index.astype(object)
    out.var.index = out.var.index.astype(object)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    out.write_h5ad(args.out)

    print(f"\n寫出 {args.out}  ({out.n_obs:,} 列 × {out.n_vars:,} 基因)")
    print(
        f"  指派率 {total_assigned:,}/{total_cells:,} ({total_assigned / max(total_cells, 1):.1%})"
    )
    print(f"  對照細胞 {int(counts[0]):,}")
    off = [
        line.strip()
        for line in Path("data/reference/pert_counts.csv").read_text().splitlines()[1:]
        if line.strip()
    ]
    have = {t.upper() for t in labels}
    print(f"  官方 300 覆蓋: {sum(1 for g in off if g.upper() in have)}")
    if skipped:
        print(f"\n⚠️ 跳過 {len(skipped)}/{len(files)} 個檔:")
        for bad, err in skipped[:10]:
            print(f"    {bad[:60]}: {err}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
