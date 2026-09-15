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

工具是 **`vcc` CLI**（不是去年的 cell-eval）：

```bash
vcc prep prediction.h5ad -g gene_names.csv --perts pert_counts.csv -o prediction.vcc
vcc submit prediction.vcc -m "model v3" --wait
vcc skill install     # 裝給 coding agent 的官方 skill，升級 CLI 後要重跑
```

## 本機評分 (`src/vcc/eval/harness.py`)

用官方 `cell-eval2` 的 `vcc2026` preset, 不自己重寫指標。三個實測發現的坑:

1. **preset 的 `pert_col` 預設是 `"target"`, 比賽用的是 `"target_gene"`。**
   不覆寫不會報錯, 只會靜默算出無意義的分數。用 `official_config()`。
2. **本機計分時預測必須帶對照列 —— 儘管提交檔嚴禁帶。**
   `cell_eval2.io.validate_pair` 要求兩邊擾動集合完全相同。用 `attach_controls()`。
3. **`pdex` 是必要的不是加速選項。** 沒有它 cell-eval2 退回 scanpy 算 DE,
   官方明說「DE numbers differ between engines」—— 本機分數會與線上對不上。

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

三個 context 的細胞系推定（由 marker 表現推論，非官方公告）：
**A** = T 細胞株、男性（像 Jurkat）／ **B** = 上皮、女性（像 HeLa）／
**C** = 鱗狀上皮、男性。context 間 pseudobulk 相關性僅 0.75–0.84。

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
