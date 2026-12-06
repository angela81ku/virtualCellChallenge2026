# Validation 資料盤點 (2026-09-13 檢查)

來源: virtualcellchallenge.org validation set, 2026-08-20 釋出。
原始檔放 `data/controls/`（**不進版控**，631 MB）。小的參考檔複製到 `data/reference/` 並納管。

## 檔案

| 檔案 | 大小 | 內容 |
|---|---|---|
| `context_A.h5ad` | 225 MB | 18,400 cells × 18,533 genes |
| `context_B.h5ad` | 211 MB | 同上 |
| `context_C.h5ad` | 226 MB | 同上 |
| `gene_names.csv` | 119 KB | 18,533 個 gene symbol = **官方基因空間** |
| `pert_counts.csv` | 1.9 KB | 300 個要預測的 target gene（**只有一欄，無 n_cells**） |
| `manifest.json` | 715 B | 官方 metadata |

## h5ad 結構

- `X` = **raw counts**（float32 但全為整數，min=1），不是 normalized
- `obs`: `context`(單值)、`target_gene`(全為 `non-targeting`)、`ntc_id`(46 個 guide × 各 400 cells)
- `var_names` 與 `gene_names.csv` **逐字逐序相同**（三個 context 皆是）
- `layers` / `obsm` / `uns` **全空**，沒有額外 metadata
- UMI/cell 中位數: A 20,109 / B 19,946 / C 20,034
- 稀疏度: A 0.678 / B 0.702 / C 0.683（→ 非零比例約 0.32）

## 基因空間

`gene_names.csv` 的順序是 **Ensembl ID 原始註解順序**（TSPAN6 → TNMD → DPM1 → SCYL3
= ENSG00000000003/5/419/457…），**不是字母序**。

→ 我們不需要自己造 gene space，直接用官方檔案凍結。任何地方都**不要 `sorted()`**。

## 三個 context 是什麼細胞

pseudobulk log1p(CPM) 的 context 間 Pearson: **A–B 0.78 / A–C 0.75 / B–C 0.84**
→ 三條線差距很大，跨 context 遷移是實質問題。

以 marker 表現推測（CPM，非官方公告）:

| Context | 判斷 | 證據 |
|---|---|---|
| **A** | T 細胞株，男性（像 Jurkat） | CD3D 943, CD3E 759, LCK 429, ZAP70, TRBC1, DNTT, IKZF1；Y 基因在 |
| **B** | 上皮/間質，女性（像 HeLa） | KRT7 2554, KRT8 2533, KRT17 1536, VIM 6132, FOLR1, CDKN2A 高；**無任何 Y 基因** |
| **C** | 鱗狀上皮/基底角質，男性 | KRT5, KRT13, KRT15, TP63, COL17A1, IRF6, CSTA；VIM 僅 2 CPM（極上皮化） |

**對選公開訓練資料的影響**: Replogle 的 K562/RPE1 跟這三條都不像。
上皮系（B/C）在公開 Perturb-seq 裡特別稀缺 —— 選資料集時要正視這件事。

## 300 個 target 的本底表現

全部 300 個都在 18,533 基因空間內（300/300）。

| Context | 中位 CPM | <1 CPM | <5 CPM | >100 CPM |
|---|---|---|---|---|
| A | 58.3 | 1 | 1 | 107 |
| B | 43.1 | 2 | 5 | 71 |
| C | 44.3 | 0 | 6 | 78 |

**在三個 context 都低於 1 CPM 的 target: 0 個** —— 沒有「本來就不表現、knockdown 無效」的免費題。

## 提交規格（2026-09-14 於官網 /evaluation 查證）

**先前根據 manifest 的推算是錯的。** `ground_truth_cells: 138400` 是 Arc 手上的
**答案**（含對照），不是我們要交的東西。

- **一個 h5ad 涵蓋三個 context**，不是一個 context 一個檔
- **不含對照細胞** —— 出現 `non-targeting` 的列，整份提交會被退回。
  下載的對照細胞**只是模型輸入**
- 形狀 = **360,000 × 18,533**（300 擾動 × 400 cells × 3 contexts）
- `obs["target_gene"]`：gene symbol（`ADNP`），不是 construct id（`ADNP-1`）
- `obs["context"]`：沿用下載檔的標籤，驗證階段 A/B/C，最終階段 D/E/F
- 擾動清單要**完全吻合** `pert_counts.csv`，多一個少一個都退回
- 每個擾動在每個 context **剛好 400 顆**
- `.X` 必須是 **raw counts**：非負、整數、有限。**不可 `normalize_total` / `log1p`**
  （計分在 counts space 進行）
- **stored entries ≤ 4,750,000,000**（約 13,194/cell）。這是密度上限不是檔案大小上限，
  explicit zero 也算。稠密陣列 = 6,671,880,000 = 上限的 1.40 倍，本身就超標
- **單顆細胞 count 總和 ≤ 1,000,000**（`max_counts_per_cell`）

工具是 **`vcc` CLI**（不是去年的 cell-eval）：

```bash
vcc prep prediction.h5ad -g gene_names.csv --perts pert_counts.csv -o prediction.vcc
vcc submit prediction.vcc -m "my model v3" --wait
vcc skill install       # 裝給 Claude Code 用的 skill，每次升級 CLI 後要重跑
```

`.vcc` 是包住 h5ad 的外層格式。`vcc prep` 會在本機驗證，問題幾秒內就浮現，
不用等多 GB 的上傳。

**每隊每天 2 次提交**（UTC 午夜換日），同時只能有 1 次在處理中。
只有真正跑到計分的才算次數，格式錯誤被擋下來的不算。

### 一個要查證的不一致

官網 /evaluation 的 Var 示意圖寫 `[SAMD11, NOC2L, KLHL17, PLEKHN1, ...]`（基因組位置序），
但我們下載的 `gene_names.csv` 和三個 h5ad 的 `var_names` 都是
`[TSPAN6, TNMD, DPM1, SCYL3, ...]`（Ensembl ID 序）。

官網文字本身說「in the order given by gene_names.csv」→ **以檔案為準**，
示意圖應該只是舊的。但第一次跑 `vcc prep` 時要確認它不抱怨。

## 評分（六個指標）

由 **cell-eval2** 的 `vcc2026` profile 計算。**被擾動基因自己那一列從六個指標中全部排除**
（報告「被 knockdown 的基因真的降了」是實驗前提，不是預測）。

| 短名 | 指標 | 在懲罰什麼 |
|---|---|---|
| `pds` | Perturbation discrimination | 預測的效應是否比較接近它自己的真實效應，而不是別的擾動的。用 cosine distance 對全 panel 排名，看真值排第幾 |
| `mse` | Expression accuracy | 預測與真實表現譜的平方距離，先扣掉「細胞數有限」造成的抽樣下限，再用真實效應大小正規化。**整個 panel 一個比值**，不是逐擾動 |
| `nmae` | DE log-FC accuracy | 在 reference 判為顯著的基因上，log2 fold change 的正規化 MAE。看**效應大小**對不對，不只是方向 |
| `fid` | DE direction fidelity | 預測判為顯著的基因中，方向與真實一致的比例（真實那邊不必顯著）。**用 yield 加權**，所以只叫出少數幾個叫得準是不夠的 |
| `reach` | DE direction reach | 把 reference 判顯著的基因依「預測自己的信心」排序，方向一致性能維持在閾值以上的最深切點，除以 reference 自己的顯著數 |
| `jac` | DE significance overlap | 兩邊判為 DE 的基因的 Jaccard。分母是聯集，所以**過度叫出會被罰** |

一個表現、一個辨別、**四個都在打 differential expression**。

### Reference scaling —— 這是今年最重要的設計

每個指標在**它自己的 context 裡**對兩個實測點做縮放：

```
0  = 與「該 context 的平均譜」持平（對每個擾動都預測同一條平均）
1  = 與真實重複實驗持平（真實資料五組不相交半分的平均）
>1 = 比真實重複實驗還好
<0 = 比 context 平均還差
```

**總分 = 6 指標 × 3 contexts = 18 個數字的未加權平均。** 不依擾動數或 cohort 大小加權。

實務含意：

- **1.0 不是上限，這也不是百分比。** 只有 `mse` 上下都有界（0–1），其餘五個上不封頂
- **負分是正常的**，不是錯誤。四個指標下方也不封底，深度各不相同
- 絕對不要把分數讀成「% 正確」
- **baseline 的意義變了**：交 context 平均譜 = 定義上得 0 分。所以
  `mean_baseline` 不是「一個差的 baseline」，而是**分數座標的原點**
- 驗證階段與最終階段的分數**不可比**（不同細胞系、不同 panel，而且 `pds` 是
  panel 內排名）。最終分數比驗證低不代表模型變差

## 本機效能實測（M1, 8 GB RAM）

| 操作 | 時間 | 記憶體峰值 |
|---|---|---|
| 載入一個 context 稀疏矩陣 | 2.6s | 0.49 GB |
| CPM normalize + log1p | 3.2s | 1.34 GB |
| 逐基因 mean + variance | 2.5s | — |
| 全程峰值 | | **1.94 GB / 8 GB** |

→ 古典統計 baseline 用 M1 綽綽有餘。**真正的瓶頸是硬碟**（剩 18 GB，91% 滿），
下載 Replogle genome-scale（50–100 GB）之前必須先處理。
