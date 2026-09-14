# VCC 2026

Arc Institute [Virtual Cell Challenge 2026](https://virtualcellchallenge.org/)。

| 日期 | 事件 |
|---|---|
| 2026-08-20 | Validation set 釋出（context A/B/C）— 已下載 |
| 2026-10-22 | **Final test set 釋出（context D/E/F）— 最終排名只看這個** |

## 環境

```bash
uv venv && source .venv/bin/activate
uv pip install -e ".[dev]"
```

沒有 uv 就用 `python -m venv .venv && pip install -e ".[dev]"`。

## 資料

官方 validation 檔（631 MB）放 `data/controls/`，**不進版控**：

```
data/controls/
├── context_A.h5ad     18,400 cells × 18,533 genes, raw counts
├── context_B.h5ad
├── context_C.h5ad
├── gene_names.csv     18,533 個基因 = 官方基因空間
├── pert_counts.csv    300 個要預測的 target gene
└── manifest.json
```

三個小檔另外複製一份到 `data/reference/`（**有進版控**），這樣 clone 完不用下載
631 MB 就能跑 `pytest`。

盤點結果與所有數字: **[`docs/data_inventory.md`](docs/data_inventory.md)**

重跑盤點:

```bash
python scripts/00_inspect_controls.py
```

## 三件必須記住的事

1. **基因順序是 Ensembl 註解順序，不是字母序。** 任何地方都不要 `sorted()`。
   官方 `gene_names.csv` 就是凍結的 gene space，我們不自己造。
2. **提交是一個 h5ad 涵蓋三個 context，360,000 × 18,533，不含對照細胞。**
   混進 `non-targeting` 的列 → 整份退回。`.X` 是 raw counts，不可 log1p。
3. **每個擾動的 400 顆細胞不能長一樣。** 要預測的是分佈，不是平均譜。

## 介面契約

[`src/vcc/contracts.py`](src/vcc/contracts.py) 是這個 repo 最重要的檔案。
改它需要兩人 review。

```bash
pytest tests/ -q     # 9 tests, 不需要 h5ad
```

## 結構

```
configs/             # 資料來源、模型超參
data/reference/      # 小的官方參考檔（有版控）
data/controls/       # 官方 h5ad（無版控）
docs/                # 盤點、決策紀錄、指標定義
scripts/             # 可執行的 pipeline 步驟，編號排序
src/vcc/
├── contracts.py  ★  # 介面契約
├── data/            # loaders, harmonize, qc
├── models/          # baseline 與模型
├── eval/            # harness, mock_split, report
└── submit/          # cell-eval prep 打包
tests/
```

規則: `notebooks/` 不可被 `src/` import；`data/controls/` 絕不覆寫。

## 待辦

- [x] ~~六個官方指標~~ → `docs/data_inventory.md#評分六個指標`（pds/mse/nmae/fid/reach/jac，未加權平均）
- [ ] 裝 `vcc` CLI，跑 `vcc skill install`，用假資料實跑一次 `vcc prep`
- [ ] `docs/datasets.md`：盤點公開 Perturb-seq（注意 B/C 是上皮系，公開資料稀缺）
- [ ] `eval/mock_split.py`：用公開資料造本地模擬比賽
- [ ] 跑通第一次提交（每天只有 2 次額度，別浪費）
