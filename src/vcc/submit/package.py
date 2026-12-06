"""Write a prediction out as an h5ad that `vcc prep` can be fed.

## Why it has to stream

One submission is 360,000 x 18,533. Real cells carry about 6,000 non-zeros each, so the whole
thing is about **2.16 billion stored entries ~ 17 GB** (float32 data + int32 indices). That is
within the official cap of 4.75 billion, but on an 8 GB machine even a single context (5.8 GB) does
not fit in memory.

So this does not use `ad.concat` -- it writes block by block into growable HDF5 datasets, which
only needs one block's worth of memory. indptr and the obs labels stay in memory; they are tiny
(360,001 int64 values is about 2.9 MB).

## Never rearrange the context labels

Straight from the official CLI guide: the label decides which held-out dataset a cell is
compared against, and getting it wrong means "every metric degrades towards random, which looks
like a weak model rather than a bug" -- and **the score will not tell you the labels are wrong**.
So `add()` always requires the context to be stated explicitly, and that context is read out of
the control file's `obs["context"]` rather than being a string we invented.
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

#: Cells written to HDF5 at a time. 20,000 cells x 6,000 nnz x 8 bytes is about 960 MB.
BLOCK = 20_000


def context_label(control: ad.AnnData) -> str:
    """Read the context label out of the control file -- never type the string yourself."""
    if CONTEXT_COL not in control.obs:
        raise ValueError(f"the control file is missing obs['{CONTEXT_COL}']")
    labels = set(control.obs[CONTEXT_COL].astype(str))
    if len(labels) != 1:
        raise ValueError(f"the control file contains multiple contexts: {sorted(labels)}")
    return labels.pop()


class SubmissionWriter:
    """Write the prediction out block by block, needing only one block's worth of memory.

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
        # Compression is not optional. Measured on a full submission (360,000 cells):
        #   none    17.1 GB / 10s    lzf 12.0 GB / 30s
        #   gzip-1   5.0 GB / 163s   gzip-4 4.3 GB / 274s
        # gzip-1 saves 12 GB for 2.7 minutes; compressing harder stops being worth it.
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
        """Add one context's prediction. `context` must come from the control file; see the module
        docstring.
        """
        if list(pred.var_names) != list(self.gene_space.genes):
            raise ValueError("gene order does not match gene_space")
        if pred.X is None:
            raise ValueError("pred.X is None")

        labels = pred.obs[PERT_COL].astype(str)
        if CONTROL_LABEL in set(labels):
            raise ValueError(f"submissions must not contain {CONTROL_LABEL} rows")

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
            raise ValueError("no predictions were added")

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
    """Return the official caps that were violated. An empty list means it passed."""
    problems = []
    if stats["n_obs"] > 400_000:
        problems.append(f"total cells {stats['n_obs']:,.0f} > 400,000")
    if stats["stored_entries"] > MAX_STORED_ENTRIES:
        problems.append(f"stored entries {stats['stored_entries']:,.0f} > {MAX_STORED_ENTRIES:,}")
    if stats["max_library_size"] > MAX_COUNTS_PER_CELL:
        problems.append(
            f"max library size {stats['max_library_size']:,.0f} > {MAX_COUNTS_PER_CELL:,}"
        )
    return problems
