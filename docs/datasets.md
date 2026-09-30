# 公開 Perturb-seq 資料集盤點

> 2026-09-16 初版，**2026-09-21 大幅修訂**。目的是回答一個問題：
> **我們要預測的 300 個 target，在哪些公開資料裡被量過？**
>
> ⚠️ 初版的兩個結論後來被我們自己的量測推翻，見
> [「後來實際量到的」](#後來實際量到的2026-09-20)與
> [「資料集數量不是主要槓桿」](#資料集數量不是主要槓桿)。

## 結論先講

| 資料集 | 擾動基因數 | 與 300 個 target 的重疊 |
|---|---|---|
| Replogle **K562 genome-wide** | ~6,800（論文寫 ~9,866） | **214 / 300（71%）** ✅ |
| Replogle K562 **essential** | 1,907 | **0 / 300（0%）** ❌ |
| Replogle RPE1 **essential** | 2,021 | **0 / 300（0%）** ❌ |

**Arc 顯然刻意避開了 essential 面板。** 雙向檢查都是 0 ——
我們的 target 沒有一個在裡面，Replogle essential 的基因也沒有一個在我們的清單裡。

這很合理：如果 target 都落在最常用的公開資料集裡，這個比賽就退化成查表了。

> Harmonizome 顯示 genome-wide 有 6,793 個基因，論文寫 ~9,866 ——
> 它可能過濾掉了不顯著的 signature。所以**真實重疊率只會 ≥ 71%**。

**更正（2026-09-20，直接量測）**：下載 pseudo-bulk 之後實際對過，
K562 genome-wide 是 **272 / 300（91%）**，不是 214。上表那個數字來自
Harmonizome 的閾值化 signature，低估了。

### 對下載計畫的影響

- ❌ **不要下載 essential 子集**（K562 + RPE1 約 11 GB）—— 對查表完全無用
- ✅ **要下載 K562 genome-wide**（30–50 GB）—— 250 GB 的 EBS 放得下

這推翻了 `infra_requirements.md` 早期「不需要 genome-wide」的說法。

## 怎麼查的

不用下載原始資料。Harmonizome 有處理好的 perturbation signature，
每個 gene set 的名稱格式是 `<id>_<GENE>_<guides>`：

```bash
curl -s "https://maayanlab.cloud/Harmonizome/api/1.0/dataset/<dataset-name>" \
  | python3 -c "import json,sys; ..."
```

Signature 本身（每個 knockdown 的 logFC 向量）也在 Harmonizome 上，
**那正是 delta 查表需要的東西** —— 值得評估能否直接用，省下 30–50 GB 的下載。

## 候選資料集（`pertpy` 有內建載入器）

`pertpy.data` 共 56 個載入器。與本比賽相關的（人類、基因擾動）：

| 載入器 | 細胞株 | 機制 | 備註 |
|---|---|---|---|
| `replogle_2022_k562_gwps` | K562 | **CRISPRi** | **主力**，71% 重疊 |
| `replogle_2022_k562_essential` | K562 | CRISPRi | 0% 重疊，跳過 |
| `replogle_2022_rpe1` | RPE1 | CRISPRi | 0% 重疊，跳過 |
| `datlinger_2017` | **Jurkat** | CRISPR KO | context A 很可能就是 Jurkat |
| `shifrut_2018` | CD8 T cells | CRISPR KO | 同為 T 細胞系 |
| `frangieh_2021` | 黑色素瘤 | Perturb-CITE-seq | 750 個擾動 |
| `papalexi_2021` | THP-1 | ECCITE-seq | 髓系 |
| `tian_2021_crispri` | 神經元 | CRISPRi | 374 gRNA |
| `norman_2019` | K562 | CRISPRa | 機制相反，但有雙擾動 |
| `adamson_2016_*` | K562 | CRISPRi | UPR 相關，規模小 |
| `dixit_2016` | K562 | CRISPR KO | 早期資料，規模小 |

另有 2025 VCC 的 H1 hESC 資料集（官方明說可用）。

---

## Replogle 要下載哪一份：**pseudo-bulk，不是單細胞**

Figshare 上同一篇論文有 12 個檔案。關鍵差異：

| 檔案 | 大小 |
|---|---|
| `K562_gwps_raw_bulk_01.h5ad` | **0.37 GB** ← 我們要的 |
| `K562_gwps_raw_singlecell_01.h5ad` | 65.83 GB |
| `K562_essential_*_bulk` | 0.08 GB（但重疊 0%，不要） |
| `rpe1_*_bulk` | 0.10 GB（但重疊 0%，不要） |

**178 倍的差距。** delta 查表只需要「每個擾動的平均表現譜」，那就是 pseudo-bulk。
單細胞的異質性我們用不到 —— 那可以從**目標 context 自己的對照細胞**來
（`ControlSampleModel` 已經在做）。

→ **這一步不用開 EC2。** 357 MB 在 Mac 上就處理得完。

```bash
curl -sL -o data/public/K562_gwps_raw_bulk.h5ad   https://ndownloader.figshare.com/files/35774443
```

### 內容

```
AnnData  11,258 擾動 × 8,246 基因
obs: fold_expr (knockdown 效率), num_cells_filtered, control_expr, ...
var: gene_name (symbol), 以 Ensembl ID 為 index
```

| 量測 | 數值 | 意義 |
|---|---|---|
| **擾動重疊** | **271 / 300（90%）** | 九成的 target 可以直接查表 |
| **基因重疊** | **7,590 / 18,533（41%）** | 輸出向量只有四成能填 delta，其餘預測「不變」 |
| knockdown 效率 | 中位 `fold_expr` **0.155** | 目標基因被打到剩 15.5%，84% 的擾動至少砍一半 |

**41% 的基因覆蓋是主要限制**，但對 `pds` 影響可能不大 —— 它算的是方向，
四成有真實訊號就足以讓 300 個擾動彼此區分。對 `nmae`/`mse` 影響較大。

Replogle 只量 K562 裡有表現的基因，所以沒涵蓋的那 10,943 個多半是低表現基因，
在我們的 context 裡大概率也不太動。

## Harmonizome 的 signature 不夠用（已排除）

試過用 Harmonizome API 當 delta 表，省下原始資料下載。結論是不行：

- 只有**閾值化的 ±1**，不是連續 logFC → `nmae`/`mse` 完全用不到
- 中位數約 210 個基因（佔 18,533 的 1.1%），但變異極大 ——
  `MTM1` 只有 1 個、`PAPOLA` 有 555 個
- 上調/下調比例約 85:15，對 CRISPRi knockdown 而言不尋常，來源不明

但這 20 分鐘不算白花：它給出了第一版的重疊率估計，而且**這是在決定
要不要下載 30–50 GB 之前做的**。

## scPerturb（一站式的統一整理）

[scPerturb](https://scperturb.org)（Zenodo `13350497`，54 個檔案、43 GB）把 44+ 個單細胞擾動資料集
整理成統一格式。用 Zenodo API 列檔案清單即可看到全部，不用下載。

其中對我們有用的：

| 檔案 | 細胞株 | 大小 | 與 300 target 重疊 | 用途 |
|---|---|---|---|---|
| `NadigOConner2024_jurkat` | **Jurkat**（= context A） | 1.29 GB | **0%**（essential 面板） | 量轉移、學守恆 |
| `NadigOConner2024_hepg2` | HepG2 | 0.85 GB | 0% | 同上，第四條線 |
| `ReplogleWeissman2022_K562_gwps` | K562 | 8.81 GB | 89% | 同 Figshare 那份 |
| `JoungZhang2023_atlas` | hESC，TF **過表現** | 5.80 GB | 未查 | 方向相反，暫不用 |

四條線的轉移矩陣見 `transfer.md`。

## 待辦

- [ ] 對上表每個候選算 300 個 target 的重疊率（同樣用 Harmonizome 或 metadata，不必下載）
- [x] ~~評估 Harmonizome 的 signature~~ 不夠用（閾值化的 ±1，中位僅 210 基因）
- [x] ~~Replogle 要下載哪一份~~ **pseudo-bulk 357 MB**，不是單細胞 65.8 GB
- [x] ~~確認 context A 是否真的是 Jurkat~~ **是**（rho 0.888）。B=HeLa、C=頭頸鱗癌。見 `context_identity.md`
- [x] ~~Jurkat 配對資料~~ Nadig 2024 Jurkat：0% target 重疊，但可量 K562→Jurkat 轉移 = +0.089（與 RPE1 相當）
- [ ] 找 HeLa 的 CRISPR 螢幕 —— B 的配對資料
- [ ] 頭頸鱗癌幾乎確定沒有大規模 Perturb-seq → C 只能靠跨類型轉移
- [x] ~~剩下的 86 個沒被 genome-wide 涵蓋的 target~~ 實際只有 28 個。CD4 蓋掉其中 27 個，
      但加進去分數沒改善（見下）
- [x] ~~找 HeLa 的 CRISPR 螢幕~~ 沒有公開的 genome-scale CRISPRi
- [ ] 若拿得到 KOLF2.1J iPSC atlas 的 accession，再評估一次（先驗比 CD4 好，但不高）

## 後來實際量到的（2026-09-20）

### 我們的查表對官方 300 個標的其實是「單一細胞株」

這件事到 9/20 才發現，而且它讓前面所有「多來源」的實驗失去意義：

| 資料 | ∩ 官方 300 |
|---|---|
| K562 gwps | **272** |
| RPE1 / Nadig Jurkat / Nadig HepG2 | **0** |

四條線的轉移矩陣、四條線共識實驗 —— 全部是在**別的**擾動上做的。
真正要交的那 272 個標的，delta 值一直只來自 K562 一條線。

### 找到並處理了 GSE314342（CD4+ T 細胞 genome-scale CRISPRi）

| | |
|---|---|
| 規模 | 12,748 個基因 / 33.4M 細胞 / CRISPRi |
| **∩ 官方 300** | **297**（270 個可與 K562 平均，27 個是新增覆蓋） |
| 處理 | 94 個 Rest 檔全數成功，指派 9.29M/11.49M（80.9%） |
| 腳本 | `scripts/11_build_cd4_table.py` |

### 但加進去之後兩個變體都被否決

|  | H1 | RPE1 |
|---|---|---|
| K562 only | **+0.1707** | **+0.0974** |
| + CD4（全量合併） | +0.1626 | +0.1021 |
| + CD4（鎖住覆蓋） | +0.1411 | +0.0898 |

判準是「兩個 holdout 都要改善」。第一個一升一降，第二個兩邊都降。
詳細機制見 `decisions.md` 與 `negative_results.md`。

## 資料集數量不是主要槓桿

**初版結尾引用外部分析說「六個螢幕加權平均 → rank 45，資料集數量是主要槓桿」。
我們自己的量測推翻了這個說法。**

加入一個覆蓋率更高（297 vs 272）、規模更大的獨立來源之後，分數**沒有改善**。
原因是 `pds` 是 **panel 內排名** —— 它獎勵的是「300 個預測彼此夠不夠有區別」，
不是「每個預測有多準」。多加一個來源讓每個估計更準，但不保證更有區別。

這跟我們在 context 適應、弱效應下限兩個實驗看到的是同一個機制
（三次都是 `pds` 主導結果）。

→ **要再投入資料之前，先問「這會增加擾動之間的區別度嗎」，而不是「這會讓估計更準嗎」。**

## 還查過但不適用的（2026-09-20 ~ 21）

| 來源 | 為什麼不行 |
|---|---|
| `arcinstitute/Perturb-Sapiens` | 細胞激素／藥物擾動，不是 CRISPR knockdown |
| `arcinstitute/State-Parse-Filtered` | PBMC，367 GB，擾動類型不對 |
| **VIPerturb-seq**（bioRxiv 2026.02.12.705613） | 又是 **K562** + 10x Flex —— 不是新細胞株。我們已有 K562 gwps，再加只降技術噪音，而瓶頸是生物上的跨細胞株轉移 |
| **KOLF2.1J iPSC atlas**（Nat Biotech 2026, `10.1038/s41587-026-03199-w`） | **最好的候選**（細胞株 + 標準 10x HT 3' 化學 + 11,739 基因），但**找不到公開下載位置**：preprint 的 Data Availability 只寫「available via P.M.」，PMID 42386990 沒有 GEO 連結，CZ CELLxGENE 393 個 collection 裡也沒有 |
| hPSC 跨背景 CRISPRi map（Cell Genomics 2025） | 沒找到 accession |
| trans-eQTL / GWAS / JAX QTL Viewer | 見 `negative_results.md`「新工具的過濾器」 |

**結論：目前沒有第二個「癌細胞株 + genome-scale CRISPRi + 公開可下載」的資料集。**
iPSC atlas 是唯一在細胞類型與定序化學上都匹配的候選，但拿不到檔案
（要嘛向作者索取，要嘛從有訂閱的機構讀正式版的 Data Availability）。
