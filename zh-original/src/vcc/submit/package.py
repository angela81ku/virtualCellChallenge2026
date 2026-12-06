"""把預測寫成可以餵給 `vcc prep` 的 h5ad。

## 為什麼要串流

一份提交是 360,000 × 18,533。真實細胞每顆約 6,000 個非零值, 所以整份約
**21.6 億個 stored entries ≈ 17 GB** (float32 資料 + int32 索引)。這符合官方
47.5 億的上限, 但在 8 GB 的機器上連單一 context (5.8 GB) 都放不進記憶體。

所以這裡不用 `ad.concat` —— 改成逐塊寫進 HDF5 的可增長資料集, 記憶體只需要
一塊的大小。indptr 與 obs 標籤留在記憶體裡, 那些很小 (360,001 個 int64 約 2.9 MB)。

## 絕不重排 context 標籤

官方 CLI 指南的原話: 標籤決定這顆細胞跟哪一份 held-out 資料比對, 弄反了
「每個指標都會退化到接近隨機, 看起來像模型很弱而不是有 bug」, 而且
**分數不會告訴你標籤搞錯了**。所以 `add()` 一律要求明講 context, 而且
context 是從對照檔的 `obs["context"]` 讀出來的, 不是我們自己編的字串。
"""

from __future__ import annotations

from pathlib import Path
from types import TracebackType

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from vcc.contracts import (
    CONTEXT_COL,
    CONTROL_LABEL,
    MAX_COUNTS_PER_CELL,
    MAX_STORED_ENTRIES,
    N_GENES,
    PERT_COL,
    GeneSpace,
)

#: 一次寫進 HDF5 的細胞數。20,000 顆 × 6,000 nnz × 8 bytes 約 960 MB。
BLOCK = 20_000


def context_label(control: ad.AnnData) -> str:
    """從對照檔讀出 context 標籤 —— 不要自己打字串。"""
    if CONTEXT_COL not in control.obs:
        raise ValueError(f"對照檔缺少 obs['{CONTEXT_COL}']")
    labels = set(control.obs[CONTEXT_COL].astype(str))
    if len(labels) != 1:
        raise ValueError(f"對照檔含多個 context: {sorted(labels)}")
    return labels.pop()


class SubmissionWriter:
    """逐塊把預測寫成 h5ad, 記憶體只需要一塊的大小。

    with SubmissionWriter(path, gene_space) as w:
        for ctx, pred in ...:
            w.add(pred, context=ctx)
    """

    def __init__(self, path: Path | str, gene_space: GeneSpace) -> None:
        self.path = Path(path)
        self.gene_space = gene_space
        self._indptr: list[int] = [0]
        self._perts: list[str] = []
        self._contexts: list[str] = []
        self._nnz = 0
        self._max_lib = 0.0

        self.path.parent.mkdir(parents=True, exist_ok=True)
        self._h5 = h5py.File(self.path, "w")
        grp = self._h5.create_group("X")
        grp.attrs["encoding-type"] = "csr_matrix"
        grp.attrs["encoding-version"] = "0.1.0"
        # 壓縮不是可有可無的。實測完整提交 (360,000 cells):
        #   無壓縮 17.1 GB / 10s    lzf 12.0 GB / 30s
        #   gzip-1  5.0 GB / 163s   gzip-4 4.3 GB / 274s
        # gzip-1 省下 12 GB 只花 2.7 分鐘; 再往上壓 CP 值就掉了。
        self._data = grp.create_dataset(
            "data",
            shape=(0,),
            maxshape=(None,),
            dtype="float32",
            chunks=(2**20,),
            compression="gzip",
            compression_opts=1,
        )
        self._indices = grp.create_dataset(
            "indices",
            shape=(0,),
            maxshape=(None,),
            dtype="int32",
            chunks=(2**20,),
            compression="gzip",
            compression_opts=1,
        )

    def add(self, pred: ad.AnnData, *, context: str) -> None:
        """加入一個 context 的預測。`context` 必須來自對照檔, 見模組說明。"""
        if list(pred.var_names) != list(self.gene_space.genes):
            raise ValueError("基因順序與 gene_space 不符")
        if pred.X is None:
            raise ValueError("pred.X 是 None")

        labels = pred.obs[PERT_COL].astype(str)
        if CONTROL_LABEL in set(labels):
            raise ValueError(f"提交檔不可含 {CONTROL_LABEL} 列")

        X = sparse.csr_matrix(pred.X)
        X.eliminate_zeros()
        for start in range(0, X.shape[0], BLOCK):
            block = X[start : start + BLOCK]
            lib = np.asarray(block.sum(axis=1)).ravel()
            self._max_lib = max(self._max_lib, float(lib.max(initial=0.0)))
            self._append(block)

        self._perts.extend(labels.tolist())
        self._contexts.extend([context] * pred.n_obs)

    def _append(self, block: sparse.csr_matrix) -> None:
        n = block.nnz
        self._data.resize((self._nnz + n,))
        self._indices.resize((self._nnz + n,))
        self._data[self._nnz :] = block.data.astype(np.float32)
        self._indices[self._nnz :] = block.indices.astype(np.int32)
        self._indptr.extend((self._indptr[-1] + block.indptr[1:]).tolist())
        self._nnz += n

    def close(self) -> dict[str, float]:
        n_obs = len(self._perts)
        if n_obs == 0:
            self._h5.close()
            raise ValueError("沒有加入任何預測")

        grp = self._h5["X"]
        grp.attrs["shape"] = np.array([n_obs, N_GENES], dtype="int64")
        grp.create_dataset("indptr", data=np.asarray(self._indptr, dtype="int64"))

        obs = pd.DataFrame(
            {PERT_COL: self._perts, CONTEXT_COL: self._contexts},
            index=[f"cell_{i:06d}" for i in range(n_obs)],
        )
        var = pd.DataFrame(index=list(self.gene_space.genes))
        ad.io.write_elem(self._h5, "obs", obs)
        ad.io.write_elem(self._h5, "var", var)
        for name in ("layers", "obsm", "obsp", "varm", "varp", "uns"):
            ad.io.write_elem(self._h5, name, {})
        self._h5.attrs["encoding-type"] = "anndata"
        self._h5.attrs["encoding-version"] = "0.1.0"
        self._h5.close()

        return {
            "n_obs": float(n_obs),
            "stored_entries": float(self._nnz),
            "per_cell": self._nnz / n_obs,
            "max_library_size": self._max_lib,
            "file_mb": self.path.stat().st_size / 1e6,
        }

    def __enter__(self) -> SubmissionWriter:
        return self

    def __exit__(
        self,
        exc_type: type[BaseException] | None,
        exc: BaseException | None,
        tb: TracebackType | None,
    ) -> None:
        if exc_type is not None:
            self._h5.close()
            self.path.unlink(missing_ok=True)
        else:
            self.stats = self.close()


def check_caps(stats: dict[str, float]) -> list[str]:
    """回傳違反官方上限的項目。空 list 代表通過。"""
    problems = []
    if stats["n_obs"] > 400_000:
        problems.append(f"總細胞數 {stats['n_obs']:,.0f} > 400,000")
    if stats["stored_entries"] > MAX_STORED_ENTRIES:
        problems.append(f"stored entries {stats['stored_entries']:,.0f} > {MAX_STORED_ENTRIES:,}")
    if stats["max_library_size"] > MAX_COUNTS_PER_CELL:
        problems.append(
            f"最大 library size {stats['max_library_size']:,.0f} > {MAX_COUNTS_PER_CELL:,}"
        )
    return problems
