# 決策紀錄

每個重大決定一行，附日期與理由。改變主意時**不要刪舊的**，加一行新的並註明取代哪一條。

| 日期 | 決定 | 理由 |
|---|---|---|
| 2026-09-13 | 基因空間直接沿用官方 `gene_names.csv`，不自己造 | 官方已給定 18,533 個且順序凍結；三個 h5ad 的 `var_names` 逐字逐序相同。自己造只會製造對不齊的風險。省下計畫書 Day 4–5 的一半工作 |
| 2026-09-13 | 小的官方參考檔複製到 `data/reference/` 並進版控 | 121 KB。隊友 clone 完不用下載 631 MB 就能跑 `pytest`，CI 也才跑得動 |
| 2026-09-13 | 第一階段走 B 路線（古典統計）而非 A（DL fine-tune） | 兩人都無 DL 經驗、僅七週。scRNA-seq 專業能直接發揮。A 路線並行試探但不當主力 |
| 2026-09-14 | 算力：Week 1–3 用本機 M1，之後 Kaggle，最後租 RunPod | 官方**不提供參賽者 compute credits**（Brev credits 只給前三名，且一年到期）。實測 M1 跑古典 baseline 綽綽有餘（峰值 1.94 GB / 8 GB） |
| 2026-09-14 | 修正提交格式認知：**不含對照細胞**，一個 h5ad 涵蓋三個 context | 先前根據 `manifest.json` 推算「138,400/context 含對照」是**錯的**。官網 /evaluation 明載含 `non-targeting` 列會被整份退回。正確形狀 360,000 × 18,533 |
| 2026-09-14 | 工具鏈選型以「業界常用」為第二準則（求職導向） | 參賽主要目的是找工作。scanpy / pertpy / scvi-tools / decoupler 同時是比賽需要的與職缺會寫的，優先採用；不堆砌講不出所以然的 foundation model 關鍵字 |

| 2026-09-14 | 本機評估直接用官方 `cell-eval2`, 不自己實作六個指標 | 它在 PyPI 上 (0.16.0), 與 Arc 線上計分同一套程式碼。自作的近似版會在關鍵時刻誤導決策。代價是多一個相依套件, 值得 |
| 2026-09-14 | 一併鎖定 `pdex` | 沒有它 cell-eval2 退回 scanpy 算 DE, 官方明說兩個引擎的 DE 數字不同 —— 本機分數會與線上對不上 |
| 2026-09-14 | 做兩個 baseline 而非一個 | `MeanBaseline`(multinomial 重抽樣) 對應官方 0 分的定義; `ControlSampleModel`(直接抽真實對照細胞) 保留真實的細胞間異質性。哪個分數高是經驗問題, 用 harness 量 |

## 待決

- [ ] 兩人各自的求職方向（comp-bio scientist vs ML engineer）→ 影響是否要投資 R/Nextflow
- [ ] 公開訓練資料選哪幾個（注意 context B/C 是上皮系，公開 Perturb-seq 稀缺）
- [ ] 要不要試 Arc 的 State（官方明載它「不足以贏得比賽」，但可當 benchmark）
