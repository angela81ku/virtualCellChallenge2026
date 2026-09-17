"""插補模組測試。用合成資料 —— 已覆蓋基因與待補基因之間有已知的關係。"""

from __future__ import annotations

import numpy as np
import pytest

from vcc.data.imputation import build_gene_imputer, impute_table

N_GENES = 200
N_COVERED = 120
N_PERTS = 80


@pytest.fixture(scope="module")
def synthetic():
    """待補基因 = 某個已覆蓋基因 × 固定倍率 + 少量噪音。插補應該學得出那個倍率。"""
    rng = np.random.default_rng(0)
    covered = np.zeros(N_GENES, dtype=bool)
    covered[:N_COVERED] = True

    base = rng.normal(0, 1.0, size=(N_PERTS, N_COVERED))
    # 第 i 個待補基因對應第 i 個已覆蓋基因，倍率 2.0
    n_missing = N_GENES - N_COVERED
    miss = base[:, :n_missing] * 2.0 + rng.normal(0, 0.05, size=(N_PERTS, n_missing))

    mat = np.hstack([base, miss]).astype(np.float32)
    teacher = {f"P{i:03d}": mat[i] for i in range(N_PERTS)}
    return teacher, covered, n_missing


def test_learns_known_relationship(synthetic) -> None:
    teacher, covered, n_missing = synthetic
    imp = build_gene_imputer(teacher, covered, k=5)
    assert len(imp) == n_missing

    # 補出來的值應該接近真值
    probe = teacher["P000"].copy()
    truth = probe[~covered].copy()
    probe[~covered] = 0.0
    filled = imp.apply(probe)[~covered]
    assert np.corrcoef(filled, truth)[0, 1] > 0.95


def test_does_not_touch_covered_genes(synthetic) -> None:
    teacher, covered, _ = synthetic
    imp = build_gene_imputer(teacher, covered, k=5)
    v = teacher["P001"]
    assert np.array_equal(imp.apply(v)[covered], v[covered])


def test_neighbours_are_all_covered(synthetic) -> None:
    """鄰居只能從已覆蓋的基因裡挑 —— 否則會用到自己沒有的資訊。"""
    teacher, covered, _ = synthetic
    imp = build_gene_imputer(teacher, covered, k=5)
    assert covered[imp.neighbours].all()


def test_fit_perturbations_limits_training(synthetic) -> None:
    """驗證時必須能限定只用一部分擾動來學, 否則測試擾動會洩漏。"""
    teacher, covered, _ = synthetic
    subset = sorted(teacher)[:40]
    imp = build_gene_imputer(teacher, covered, fit_perturbations=subset, k=5)
    assert imp.n_fit_perturbations == 40


def test_rejects_unknown_perturbation(synthetic) -> None:
    teacher, covered, _ = synthetic
    with pytest.raises(ValueError, match="缺少"):
        build_gene_imputer(teacher, covered, fit_perturbations=["NOPE"] * 20, k=5)


def test_rejects_too_few_perturbations(synthetic) -> None:
    teacher, covered, _ = synthetic
    with pytest.raises(ValueError, match="太少"):
        build_gene_imputer(teacher, covered, fit_perturbations=sorted(teacher)[:5], k=5)


def test_ridge_suppresses_spurious_neighbours(synthetic) -> None:
    """從幾千個候選挑前 k 名必然混進假鄰居（多重比較）。真鄰居的係數
    必須明顯大於那些假的, 否則噪音會被原封不動加進預測。"""
    teacher, covered, _ = synthetic
    imp = build_gene_imputer(teacher, covered, k=5)
    # 合成資料裡, 第 i 個待補基因的真鄰居就是第 i 個已覆蓋基因
    real = imp.neighbours[0] == 0
    assert real.any()
    assert np.abs(imp.weights[0][real]).max() > 3 * np.abs(imp.weights[0][~real]).max()


def test_stronger_ridge_shrinks_coefficients(synthetic) -> None:
    teacher, covered, _ = synthetic
    weak = build_gene_imputer(teacher, covered, k=20, ridge_alpha=0.1)
    strong = build_gene_imputer(teacher, covered, k=20, ridge_alpha=1000.0)
    assert np.abs(strong.weights).mean() < np.abs(weak.weights).mean()


def test_unmeasured_genes_are_left_alone(synthetic) -> None:
    """老師資料沒量到的基因不能被當成待補目標 —— 沒有根據可以學。"""
    teacher, covered, _ = synthetic
    teacher = {k: v.copy() for k, v in teacher.items()}
    for v in teacher.values():
        v[-10:] = np.nan
    imp = build_gene_imputer(teacher, covered, k=5)
    assert not np.isin(np.arange(N_GENES - 10, N_GENES), imp.targets).any()


def test_impute_table_covers_all_entries(synthetic) -> None:
    teacher, covered, _ = synthetic
    imp = build_gene_imputer(teacher, covered, k=5)
    table = {"A": np.zeros(N_GENES, np.float32), "B": np.ones(N_GENES, np.float32)}
    out = impute_table(table, imp)
    assert set(out) == {"A", "B"}
    assert out["A"].shape == (N_GENES,)
