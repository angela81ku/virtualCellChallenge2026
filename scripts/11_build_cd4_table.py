#!/usr/bin/env python3
"""Build a pseudo-bulk lookup table from GSE314342 (CD4+ T cell genome-scale CRISPRi).

## Why

Discovered 2026-09-20: **for the official 300 targets our lookup table is effectively a single cell
line.**

    K562 gwps       ∩ official 300 = 272
    RPE1 / Nadig    ∩ official 300 = 0

The four-line transfer matrix and the consensus experiments were all done on **other**
perturbations -- for the 272 targets we actually submit, every delta comes from K562 alone and has
never been averaged.

GSE314342 covers **297/300**:

    on both sides (averageable)  270
    CD4 only (new)                27   <- currently all predicted as "no effect"

Transfer r~0.10 means a single source is noisy, and averaging two independent estimates is the
most basic variance reduction there is -- and it estimates nothing, unlike the seven failures before
it.

## Method

284 10x h5 files, 171 GB in total. **Download -> assign -> accumulate -> delete, one file at a
time**, so the peak is one file.
Only `_Rest_` (unstimulated) is used, because all our contexts are untreated cells.

Guides and genes live in **the same matrix** (45,402 features = 18,130 genes + 27,272 guides), so
assignment just needs each cell's maximum guide count; no extra file is required.

## Two data landmines

- Control guides are called `NTC-001`...; ordinary guides `GENE-1`/`GENE-2`. **Check for NTC before
  stripping the suffix** -- otherwise `NTC-001` becomes a target gene called "NTC".
- `1-Jun` / `2-Jun` are Excel's date corruption of `JUN-1` / `JUN-2`. Unhandled, those genes
  vanish silently.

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

#: Excel saves `JUN-1` as `1-Jun`. Map the month abbreviations back to gene names.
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
    """Guide name -> target gene (upper case). Controls return None."""
    s = str(name).strip()
    if s.upper().startswith("NTC"):
        return None
    m = re.fullmatch(r"(\d+)-([A-Za-z]{3})", s)  # Excel date corruption
    if m and m.group(2).lower() in MONTHS:
        return MONTHS[m.group(2).lower()]
    return re.sub(r"[-_][A-Za-z]*\d+$", "", s).upper()


def rest_files() -> list[tuple[str, str]]:
    """(GSM, filename) -- unstimulated Rest only."""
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
    """Each cell's dominant guide. Returns (was it assigned, the guide's feature row index).

    **Fully vectorised.** The first version was a Python loop over millions of guide entries, taking
    over ten minutes per file -- several days for 284 files. Taking the last two elements of each
    column (largest and second largest) with lexsort is the right way to do it.
    """
    best = np.zeros(n_chunk)
    second = np.zeros(n_chunk)
    who = np.full(n_chunk, -1, dtype=np.int64)
    if guide_val.size:
        order = np.lexsort((guide_val, guide_col))  # by column first, then ascending by value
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
    """Assign one h5's cells to targets and accumulate gene counts. Returns (assigned, total)."""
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
            raise ValueError(
                f"the gene **set** in {path.name} differs from earlier files -- cannot accumulate"
            )

        tpos = {t: i for i, t in enumerate(acc["targets"])}
        guide_target_row = np.array([tpos[t] for t in labels], dtype=np.int64)

        is_gene = np.zeros(len(ftype), dtype=bool)
        is_gene[gene_rows] = True
        # **Never assume gene order is the same across files.** In GSE314342, R1 is in Ensembl
        # annotation order (TSPAN6, TNMD, DPM1, ...) while some R2 lanes are in genomic position
        # order (SAMD11, NOC2L, ...). Same 18,130 genes, same IDs, different arrangement -- adding
        # them directly puts each gene's counts in the wrong column, silently. Map by gene ID to a
        # fixed order.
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
                # coo -> csr sums duplicate (target, gene) pairs in the C layer, far faster than
                # np.add.at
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
    ap.add_argument("--min-umi", type=int, default=3, help="minimum UMI for the dominant guide")
    ap.add_argument(
        "--ratio",
        type=float,
        default=2.0,
        help="how many times the runner-up the dominant guide must be",
    )
    ap.add_argument("--chunk", type=int, default=20_000, help="how many cells to process at a time")
    ap.add_argument(
        "--limit", type=int, default=0, help="process only the first N files (for debugging)"
    )
    args = ap.parse_args()

    args.tmp.mkdir(parents=True, exist_ok=True)
    files = rest_files()
    if args.limit:
        files = files[: args.limit]
    print(f"{len(files)} Rest files to process", flush=True)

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
                f"  [{i}/{len(files)}] {name[:48]:48s} {a:>7,}/{n:>7,} ({a / max(n, 1):.0%})",
                flush=True,
            )
        except Exception as exc:  # noqa: BLE001
            # One broken file should not void a two-hour run. Note it, carry on, and print how many
            # were skipped at the end -- skipping too many means this table should not be trusted.
            skipped.append((name, repr(exc)[:120]))
            print(f"  [{i}/{len(files)}] ⚠️ skipped {name[:48]}: {exc!r:.90}", flush=True)
        finally:
            local.unlink(missing_ok=True)

    targets: list[str] = acc["targets"]  # type: ignore[assignment]
    genes: list[str] = acc["genes"]  # type: ignore[assignment]
    sums: np.ndarray = acc["sums"]  # type: ignore[assignment]
    cells: np.ndarray = acc["cells"]  # type: ignore[assignment]
    if CONTROL not in targets:
        raise SystemExit("no control cells accumulated -- the guide naming may not be NTC-*")

    # ── Write it in the format build_delta_table expects ──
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

    print(f"\nwrote {args.out}  ({out.n_obs:,} rows x {out.n_vars:,} genes)")
    print(
        f"  assigned {total_assigned:,}/{total_cells:,} "
        f"({total_assigned / max(total_cells, 1):.1%})"
    )
    print(f"  control cells {int(counts[0]):,}")
    off = [
        line.strip()
        for line in Path("data/reference/pert_counts.csv").read_text().splitlines()[1:]
        if line.strip()
    ]
    have = {t.upper() for t in labels}
    print(f"  official 300 coverage: {sum(1 for g in off if g.upper() in have)}")
    if skipped:
        print(f"\n⚠️ skipped {len(skipped)}/{len(files)} files:")
        for bad, err in skipped[:10]:
            print(f"    {bad[:60]}: {err}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
