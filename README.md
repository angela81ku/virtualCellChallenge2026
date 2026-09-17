# VCC 2026

Arc Institute [Virtual Cell Challenge 2026](https://virtualcellchallenge.org/)。

| 日期 | 事件 |
|---|---|
| 2026-08-20 | Validation set 釋出（context A/B/C）— 已下載 |
| 2026-10-22 | **Final test set 釋出（context D/E/F）— 最終排名只看這個** |

## 環境

用 [uv](https://docs.astral.sh/uv/)。Python 版本由 `.python-version` 決定（3.12），
本機與 CI 完全一致；`uv.lock` 鎖死 662 個套件的精確版本。

```bash
uv sync --all-extras
```

就這一行，不用手動 activate。之後所有指令都加 `uv run` 前綴：

```bash
uv run pytest tests/ -q
uv run python scripts/00_inspect_controls.py
```

還沒裝 uv 的話（不需要 Xcode / 系統管理員權限）：

```bash
curl -LsSf https://astral.sh/uv/install.sh | sh          # macOS / Linux
powershell -c "irm https://astral.sh/uv/install.ps1|iex"  # Windows
```

### VS Code

`Cmd/Ctrl+Shift+P` → `Python: Select Interpreter` → 選 `.venv`。

**探索用 `# %%` 格式的 .py，不要用 .ipynb** —— 見 `notebooks/01_explore_controls.py`。
每個 `# %%` 是一個 cell，可逐格執行、圖表顯示在旁邊，但檔案是純 Python，
git diff 乾淨、兩人改同一個檔也不會 conflict。

真的要用 .ipynb 的話，每台機器各跑一次讓 commit 時自動剝掉輸出：

```bash
uv run nbstripout --install
```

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

資料路徑寫在 `configs/data.yaml`，可用環境變數 `VCC_DATA_DIR` 覆寫 ——
兩台筆電的路徑不同不影響。

## 工作流程

**沒有任何東西是自動的，只有 CI 例外。** git 全部要手動。

```
┌─ 筆電 (編輯器) ─────────────────────┐
│  VS Code 改程式碼                    │
│  uv run pytest        本機快速驗證   │
│  git push ────────────────┐          │
└───────────────────────────│──────────┘
                            ↓
              ┌─ GitHub (唯一的真相) ─────────┐
              │  只有程式碼。沒有資料、沒有     │
              │  提交檔                        │
              │  push 後自動跑 CI ← 唯一自動的 │
              └────────────│──────────────────┘
                           │ git pull（手動！）
                           ↓
┌─ EC2 r6i.2xlarge (運算) ────────────────────┐
│  ~/virtualCellChallenge2026/   程式碼        │
│  /data/controls/    631 MB     官方資料      │
│  /data/submissions/            產出          │
│                                              │
│  從筆電 ssh 進來下指令。筆電只是螢幕鍵盤，    │
│  運算完全在這台                              │
└──────────────────────────│───────────────────┘
                           │ vcc submit
                           ↓
                   Arc 的伺服器 → 排行榜
```

### ⚠️ 在 EC2 上跑任何東西之前先 `git pull`

最容易出事的地方：你在筆電改好推上去，但 EC2 上還是舊版。
**跑出來的結果是舊程式碼的，而且不會有任何警告。**

### EC2 上不要改程式碼

那台用的是**唯讀 deploy key**，推不上去。在上面改的東西不會回到 GitHub，
`git pull` 或重開機就沒了。要改回筆電改。

（唯讀是刻意的：機器萬一被入侵，攻擊者改不了 repo。）

### 什麼東西存在哪裡

| | GitHub | 筆電 | EC2 |
|---|---|---|---|
| 程式碼 | ✅ | ✅ | ✅ |
| 官方資料 631 MB | ❌ | ✅ | ✅ |
| 提交檔（GB 級） | ❌ | — | ✅ |
| API token | ❌ | ❌ | ✅ |

資料不進 git：太大，而且 `vcc datasets download` 4 秒就能重抓。
**能重新產生的東西不需要版控。**

### 日常節奏

```bash
# 筆電
uv run pytest tests/ -q
git commit -am "..." && git push

# EC2
ssh -i ~/.ssh/vcc-team.pem ubuntu@<Public IPv4 DNS>
cd ~/virtualCellChallenge2026 && git pull        # ← 別忘了
uv run python scripts/30_make_submission.py --data-dir /data/controls --out-dir /data/submissions
vcc prep ... && vcc submit ...
exit
```

用完回 console 按 **Stop instance**（忘了關一週約 $84）。

## 文件

| 檔案 | 內容 |
|---|---|
| [`CLAUDE.md`](CLAUDE.md) | 專案脈絡、五條紅線、查證過的提交規格 —— **接手前先讀這份** |
| [`docs/aws_setup.md`](docs/aws_setup.md) | **建雲端機器的逐步操作** —— 從開帳號到跑完驗收 |
| [`docs/infra_requirements.md`](docs/infra_requirements.md) | 為什麼要這些規格：64 GB RAM 的實測依據、各階段需求 |
| [`docs/data_inventory.md`](docs/data_inventory.md) | 官方資料盤點、三個 context 的細胞系推定、六個指標 |
| [`docs/results.md`](docs/results.md) | **每次提交的分數與分析** |
| [`docs/negative_results.md`](docs/negative_results.md) | **七個被否決的建模想法**，每一個的機制診斷與方法論教訓 |
| [`docs/decisions.md`](docs/decisions.md) | 每個重大決定一行，附日期與理由 |
| [`docs/vcc2026_week1.md`](docs/vcc2026_week1.md) | 原始的第一週計畫 |

## 待辦

- [x] ~~六個官方指標~~ → `docs/data_inventory.md#評分六個指標`（pds/mse/nmae/fid/reach/jac，未加權平均）
- [ ] 裝 `vcc` CLI，跑 `vcc skill install`，用假資料實跑一次 `vcc prep`
- [ ] `docs/datasets.md`：盤點公開 Perturb-seq（注意 B/C 是上皮系，公開資料稀缺）
- [ ] `eval/mock_split.py`：用公開資料造本地模擬比賽
- [ ] 跑通第一次提交（每天只有 2 次額度，別浪費）
