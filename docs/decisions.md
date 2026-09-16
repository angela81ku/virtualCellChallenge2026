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

| 2026-09-15 | 提交檔用串流寫 HDF5 + gzip-1，不用 `ad.concat` | 完整提交 360,000 × 18,533 未壓縮 17 GB，8 GB 機器連單一 context 都放不下。串流後峰值記憶體 0.63 GB。gzip-1 把檔案壓到 5 GB 只多花 2.7 分鐘 |
| 2026-09-15 | **打包與上傳必須在大記憶體機器上做** | `vcc prep` 實測需要約 22 GiB RAM 且無串流模式。降低密度不是選項（要砍到 1,580 基因/cell，等於把預測弄殘）。本機負責產生 h5ad，prep/submit 上雲 |

| 2026-09-15 | ~~雲端先用最簡單能動的方案，Terraform/AWS 之後再說~~ | **已由下一條取代**。原本的前提是「AWS 很難」 |
| 2026-09-15 | **選 AWS，這週用 console 手動建**（`r6i.2xlarge` 64 GB + EBS 250 GB gp3） | 「AWS 很難」的前提是錯的 —— 難的是 IAM policy / VPC 設計 / ECS，那些一樣都不需要。要的只有 1 台 EC2 + 1 顆磁碟 + 1 條 SSH 規則，是一個下午的事。時間點才是關鍵：AWS 若是最終目的地，現在還有六週餘裕時搬，比十月搬好。步驟見 `aws_setup.md` |
| 2026-09-15 | Terraform 在機器跑起來**之後**才寫，不是之前 | 對著一個已經理解的目標重寫，比對著文件猜快得多，而且過程中專案不會被擋住。`cloud_setup.sh` 與 `aws_setup.md` 就是規格書 |
| 2026-09-15 | 提交相關的工作一律用 on-demand，不用 spot | spot 適合可重跑的資料處理。`vcc prep` 要跑十幾分鐘又吃 22 GiB，跑到一半被回收很痛 |

| 2026-09-15 | AWS 帳號選 **Paid** 方案而非 Free | 兩邊都給 $200 credits。Free 沒有「access to all services」（`r6i` / `g5` 很可能不在其中，`t` 系列沒有 64 GB 選項），而且跨過 credit 門檻會停止服務甚至自動關帳號 —— 11/5 前被鎖是無法挽回的 |
| 2026-09-15 | 帳單提醒用 **AWS Budgets** 而非 CloudWatch billing alarm | Budgets 不需要先開啟 billing preferences、不綁區域，而且能對**預測金額**示警（花掉之前就提醒） |

| 2026-09-16 | 整條管線改在 EC2 上跑，Mac 只當編輯器 | 實測 `vcc prep` 峰值 17.7 GiB，Mac 可用約 5 GiB。而且 EC2 上產生提交檔 4:24 vs Mac 15:53、下載 631 MB 只要 4 秒。5 GB 的 h5ad 不必在兩邊搬 |
| 2026-09-16 | 機器用 deploy key（唯讀）拉 repo，不放可寫憑證 | 機器只需要拉程式碼下來跑。萬一被入侵，攻擊者改不了 repo。人要推就從自己筆電推 |

| 2026-09-16 | 第二週主攻 **`pds`** 而非 `fid` | 排行榜前 10 名：`pds` 佔第 1 名總分的 49%，而 `fid`/`jac` 連他們也拿不到分（第 2 名 `fid` 是 -0.022）。修好 `fid` 只把 Overall 從 -0.314 拉到 -0.028，仍低於 baseline；`pds` 才是得分來源。推導見 `results.md` |
| 2026-09-16 | **不提交 `MeanBaseline`** | 外部公開分析顯示「對所有擾動預測同一平均反應」得 **-0.81**，比我們現在的 -0.31 更差。原因：DE 統計檢定需要細胞間變異，細胞太像會讓三個 DE 指標一起垮。省下一次額度 |
| 2026-09-16 | 公開資料集規劃**多個來源**，不只 Replogle | 同一份分析：單一 cell line 查表 → rank 167；六個螢幕加權平均 → rank 45。資料集數量是主要槓桿 |

| 2026-09-16 | **下載 Replogle K562 genome-wide，不要下載 essential 子集** | 實測重疊率：genome-wide **214/300（71%）**，essential 面板 **0/300**。Arc 顯然刻意避開了 essential 基因。這推翻了先前「essential 小 6 倍又效應強、不需要 genome-wide」的判斷 —— 那會浪費 11 GB 下載而且完全無用。詳見 `datasets.md` |
| 2026-09-16 | 重疊率用 Harmonizome API 查，不下載原始資料 | 只需要基因清單就能回答「值不值得下載」。幾十 KB 的 JSON 取代 30–50 GB 的下載決策風險 |

| 2026-09-16 | 用 HPA 全轉錄體比對指認 A/B/C，不靠 marker 基因 | marker 只看幾十個基因，全轉錄體看 3,000 個高變異基因。結果：A=Jurkat(0.888)、B=HeLa(0.860)、C=頭頸鱗癌(0.853)，且 HPA 的兩筆 Jurkat 紀錄包辦 A 的前兩名，方法本身有內部驗證。**D/E/F 釋出時立刻重跑** |
| 2026-09-16 | 預期 context C 最難 | C 是頭頸鱗癌，這個組織幾乎沒有大規模 Perturb-seq。A 是 Jurkat，有 `datlinger_2017` 可配對。合併多個螢幕時權重應按組織相似度調整 |

| 2026-09-16 | 下載 Replogle 的 **pseudo-bulk（357 MB）**，不是單細胞（65.8 GB） | delta 查表只需要每個擾動的平均表現譜。細胞間異質性從目標 context 自己的對照細胞來。178 倍的差距，而且這一步不用開 EC2 |
| 2026-09-16 | 不用 Harmonizome 的 signature 當 delta 表 | 只有閾值化的 ±1 不是連續 logFC，中位僅 210 個基因且變異極大（MTM1 只有 1 個）。但先試它是對的 —— 20 分鐘排除了一個 30–50 GB 的下載決策 |

## 待決

- [ ] 兩人各自的求職方向（comp-bio scientist vs ML engineer）→ 影響是否要投資 R/Nextflow
- [ ] 公開訓練資料選哪幾個（注意 context B/C 是上皮系，公開 Perturb-seq 稀缺）
- [x] ~~AWS 兩個配額申請~~ 2026-09-15 送出，Standard→16、G and VT→8，等審核
- [x] ~~第一次提交~~ 2026-09-16 完成，Overall -0.3143、Rank 884，見 `results.md`
- [ ] **第二週主攻 `pds`** —— delta 查表模型（會連帶改善 reach / nmae / fid）
- [ ] 盤點可用的公開 Perturb-seq 來源（目標 ≥3 個，不只 Replogle）
- [x] ~~算 Replogle 的重疊率~~ genome-wide 71%、essential 0%，見 `datasets.md`
- [ ] 算其餘候選資料集的重疊率（`datlinger_2017` Jurkat 等）
- [ ] 寫 delta 查表模型：271/300 可查表，7,590/18,533 個基因有 delta，其餘預測不變
- [ ] 剩下 29 個沒被涵蓋的 target 怎麼處理
- [ ] 要不要試 Arc 的 State（官方明載它「不足以贏得比賽」，但可當 benchmark）
