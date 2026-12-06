# VCC 2026 — 給 Claude 的專案脈絡

任何機器、任何 session 開始工作前先讀這份。**對話會消失，這個檔案不會。**

## 這是什麼

Arc Institute [Virtual Cell Challenge 2026](https://virtualcellchallenge.org/)。
兩人團隊，七週，**兩人都沒有 DL 經驗**。參賽的主要目的是**求職**，
所以工程規範與可讀性的優先度等同於分數。

- 2026-08-20 validation set 釋出（context A/B/C）— 已下載
- **2026-10-22 final test set 釋出（D/E/F）— 最終排名只看這個**
- 2026-11-05 最終提交截止

## 絕對不要做的事

1. **不要 `sorted()` 基因。** 官方順序是 Ensembl 註解序（TSPAN6, TNMD, DPM1…），
   不是字母序。權威來源是 `data/reference/gene_names.csv`。
2. **不要把對照細胞放進提交檔。** 含 `non-targeting` 列 → 整份退回。
   下載的對照細胞**只是模型輸入**。
3. **不要 `log1p` / `normalize_total` 提交矩陣。** 計分在 counts space，
   `.X` 必須是非負整數 raw counts。
4. **不要動 `data/controls/`。** 631 MB 官方原始檔，唯讀，不進版控。
5. **不要浪費提交額度。** 每隊每天只有 2 次（UTC 換日）。

## 提交規格（2026-09-14 於官網 /evaluation 查證，非推測）

一個 h5ad 涵蓋三個 context，**360,000 × 18,533**（300 擾動 × 400 cells × 3 contexts）。

- `obs["target_gene"]`：gene symbol（`ADNP`），不是 construct id（`ADNP-1`）
- `obs["context"]`：A/B/C（最終階段 D/E/F）
- stored entries ≤ 4,750,000,000（約 13,194/cell）；explicit zero 也算
- 單顆細胞 count 總和 ≤ 1,000,000
- **總細胞數 ≤ 400,000**（panel 剛好 360,000）
- 產生提交檔用 `scripts/30_make_submission.py`。**必須串流寫檔** ——
  未壓縮約 17 GB，8 GB 的機器放不進記憶體。實測 gzip-1 降到 5 GB 只多花 2.7 分鐘

### ⚠️ 打包提交檔需要大記憶體機器（實測峰值 17.7 GiB）

2026-09-15 實測。產生 h5ad 沒問題（串流寫檔，峰值 0.63 GB），
`vcc prep --dry-run` 也全數通過。但 prep 真的要寫出 `.vcc` 時：

    This prediction has 2,086,123,310 stored entries (5,795 per cell);
    packaging it may need about 22 GiB of RAM, more than the ~8 GiB total
    on this machine. `vcc prep` may be killed by the OS with no error message.

`vcc prep` 沒有串流或低記憶體模式（`--help` 裡沒有）。

**不要靠降低密度來繞過。** 要塞進 8 GB 得把每顆細胞的表現基因數從 5,795 砍到
約 1,580 —— 那不是建模選擇，是把預測弄殘（看起來會像定序深度只有三分之一）。
官方的密度上限是 13,200/cell，等於 Arc 預期提交檔就是這麼密。

**2026-09-16 在 AWS `r6i.2xlarge`（61 GB RAM）上實測成功：**

| | dry-run | 真的打包 |
|---|---|---|
| 峰值 RSS | 17.7 GiB | **17.7 GiB** |
| 耗時 | 1:16 | **2:46** |
| 產出 | — | `.vcc` 3.1 GB |

官方警告估 22 GiB，實際 17.7 GiB —— **仍是 Mac 可用量（約 5 GiB）的 3.5 倍**。

整條管線在 EC2 上：下載 631 MB 4 秒 / 產生提交檔 4:24 / prep 2:46。
同一個 seed 在 Mac 與 EC2 產生的 h5ad 位元相同（都是 4,953 MB、
2,086,123,310 stored entries）。

→ 環境建置見 [`docs/aws_setup.md`](docs/aws_setup.md)。

### 最貴的錯誤：把 context 標籤弄反

官方 CLI 指南的原話 —— 標籤決定這顆細胞跟哪一份 held-out 資料比對，弄反了
「每個指標都會退化到接近隨機，**看起來像模型很弱而不是有 bug**」，而且
`vcc prep` 檢查得出三個 context 都在、卻**檢查不出 A 和 B 被交換**。

→ context 一律用 `submit.package.context_label(control)` 從對照檔讀出來，
絕不自己打字串。最終階段是 D/E/F，不要把 A/B/C 帶過去。

### CLI

套件名是 **`vcc-cli`**（PyPI 上的 `vcc` 是 Varnish Custom Counters，裝錯會很麻煩）：

```bash
uv tool install vcc-cli          # 指令仍叫 vcc
vcc login --token-stdin          # API key 從 portal → Account → Credentials
vcc prep pred.h5ad -g data/controls/gene_names.csv \
    --perts data/controls/pert_counts.csv --dry-run    # 只驗證不寫檔
vcc submit pred.vcc -m "model v3" --wait
```

`prep` 的 `-p` 是 `--pert-col`（欄位名），**不是** `--perts`（擾動清單）—— 這兩個很容易混。
基因順序 prep 會自動修正，但其餘不合規一律擋下。

## 本機評分 (`src/vcc/eval/harness.py`)

用官方 `cell-eval2` 的 `vcc2026` preset, 不自己重寫指標。三個實測發現的坑:

1. **preset 的 `pert_col` 預設是 `"target"`, 比賽用的是 `"target_gene"`。**
   不覆寫不會報錯, 只會靜默算出無意義的分數。用 `official_config()`。
2. **本機計分時預測必須帶對照列 —— 儘管提交檔嚴禁帶。**
   `cell_eval2.io.validate_pair` 要求兩邊擾動集合完全相同。用 `attach_controls()`。
3. **`pdex` 是必要的不是加速選項。** 沒有它 cell-eval2 退回 scanpy 算 DE,
   官方明說「DE numbers differ between engines」—— 本機分數會與線上對不上。
   **2026-09-19 起 `official_config()` 明確鎖 `de.backend="pdex"`**（有測試守著）。
   預設的 `"auto"` 會依機器有沒有 CUDA 換引擎 —— 在 GPU 機器上跑同一個模型
   會拿到不同分數, 所有既有基線就不可比。在 GPU 機器上被 cell-eval2 擋下來才發現。

mock challenge 的效應要夠強 (`n_downstream` 預設 300)。太弱時評分器會 raise
「this reference panel carries no measurable aggregate effect」—— 那是**題目不合格**,
不是模型的問題。

## 評分

`cell-eval2` 的 `vcc2026` profile，六個指標：`pds` `mse` `nmae` `fid` `reach` `jac`
（一個表現、一個辨別、**四個打 differential expression**）。
被擾動基因自己那列全部排除。

**Reference-scaled，這是今年最重要的設計：**

```
0 = 與該 context 的平均譜持平      1 = 與真實重複實驗持平
```

總分 = 6 指標 × 3 contexts = 18 個數字的**未加權平均**。

- **交平均譜在定義上就是 0 分** → `mean_baseline` 是座標原點，不是「差的 baseline」
- 負分正常，不是 bug。1.0 不是上限，五個指標上不封頂
- 絕不要把分數讀成「% 正確」
- 驗證與最終階段分數**不可比**（不同細胞系、不同 panel、`pds` 是 panel 內排名）

## 資料

程式碼進版控，資料不進。路徑用 `configs/data.yaml` 或 `VCC_DATA_DIR` 指定。

三個 context 的身分（2026-09-16 以 HPA 1,206 條細胞株全轉錄體比對確認，
非官方公告但證據很強）：

| Context | 身分 | rho |
|---|---|---|
| **A** | **Jurkat**（T 細胞白血病） | 0.888 |
| **B** | **HeLa**（子宮頸癌，HPV+） | 0.860 |
| **C** | **頭頸部鱗狀細胞癌**（最像 CAL-33） | 0.853 |

context 間 pseudobulk 相關性僅 0.75–0.84。詳見 `docs/context_identity.md`。
**D/E/F 釋出時立刻重跑 `scripts/02_identify_contexts.py`。**

完整盤點見 `docs/data_inventory.md`。重跑：`python scripts/00_inspect_controls.py`

## 開發

```bash
uv sync --all-extras
uv run pytest tests/ -q      # 不需要 631 MB 資料
uv run ruff check .
```

- `src/vcc/contracts.py` 是最重要的檔案。改它的 PR **兩人都要 review**（見 CODEOWNERS）
- `notebooks/` 不可被 `src/` import。探索完就搬進 `src/`
- 兩台筆電（macOS + Windows）都會發 PR → **路徑一律用 `pathlib`**，不要寫死分隔符號
- 重大決定寫進 `docs/decisions.md`，附日期與理由

## 工具選型（求職導向）

優先採用同時是「比賽需要」與「業界職缺會寫」的：
**scanpy / anndata / pertpy / scvi-tools / decoupler**。
不堆砌講不出所以然的 foundation model 關鍵字。
