# A / B / C 是哪三條細胞株

> 2026-09-16。官方只給匿名代號，但**對照細胞的表現譜就是那條細胞株的身分**。
> 拿它去比對 Human Protein Atlas 的 1,206 條細胞株即可。
>
> 重跑：`uv run python scripts/02_identify_contexts.py --hpa rna_celline.tsv`
> **最終測試集（D/E/F）釋出時立刻重跑這支。**

## 結果

| Context | 身分 | rho | 領先第二名 |
|---|---|---|---|
| **A** | **Jurkat**（T 細胞白血病） | 0.888 | +0.014 → 第二名也是 Jurkat |
| **B** | **HeLa**（子宮頸癌，HPV+） | 0.860 | **+0.188** |
| **C** | **CAL-33**（頭頸部鱗狀細胞癌） | 0.853 | +0.067 |

### context A = Jurkat

```
 1. Jurkat E6.1      0.8883  ←
 2. JURKAT           0.8746
 3. PF-382           0.7344
```

HPA 裡有**兩筆獨立的 Jurkat 紀錄**，包辦第一、二名 —— 這是方法本身的內部驗證。
第三名 PF-382（另一條 T-ALL 細胞株）掉到 0.734。

### context B = HeLa

```
 1. HeLa             0.8604  ←
 2. SiHa             0.6727
```

領先幅度 0.19，三者中最乾淨。第二名 SiHa 同為 HPV 陽性子宮頸癌，生物學上合理。

### context C = 頭頸部鱗狀細胞癌

```
 1. CAL-33           0.8525  ←     頭頸鱗癌
 2. CAL-27           0.7853        頭頸鱗癌
 3. PE/CA-PJ15       0.7655        口腔鱗癌
 4. PE/CA-PJ34       0.7590        口腔鱗癌
 5. KYSE-510         0.7430        食道鱗癌
 6. BICR 56          0.7412        頭頸鱗癌
 7. BICR 22          0.7409        頭頸鱗癌
 8. HSC-4            0.7385        口腔鱗癌
```

**前八名全部是鱗狀細胞癌。** 就算不確定是否恰好 CAL-33，組織類型是確定的。

## 方法

- 資料：[HPA `rna_celline.tsv`](https://www.proteinatlas.org/download/tsv/rna_celline.tsv.zip)（196 MB，免註冊）
- 只用**在細胞株之間變異最大的 3,000 個基因** —— 全轉錄體會被 housekeeping 基因灌水，
  每一對細胞株看起來都像
- **Spearman** 而非 Pearson：HPA 是 bulk RNA-seq，我們是 10x 單細胞 pseudobulk，
  跨平台有系統性偏差，只比排序比較安全
- 執行時間約 1 分鐘（Mac M1）

## 對策略的意義

| Context | 配對的公開擾動資料 |
|---|---|
| **A** Jurkat | ✅ `datlinger_2017` 就是 Jurkat；`shifrut_2018` 是 CD8 T 細胞 |
| **B** HeLa | ⚠️ 有一些 CRISPR 螢幕，規模較小 |
| **C** HNSCC | ❌ **幾乎確定沒有大規模 Perturb-seq** |

**C 會是最難的 context**，而這件事現在就知道，不用等分數出來。

外部分析指出跨細胞類型的效應一致性只有 0.016–0.037，同類型則是 0.25–0.33
（見 `results.md`）。所以：

- A 有機會用 Jurkat 的資料拿到**十倍**的訊號強度
- C 只能靠跨類型轉移，預期最弱
- 合併多個公開螢幕時，權重應該按「與目標 context 的組織相似度」調整

## 先前的推測 vs 現在的確認

早期用 marker 基因推測（見 `data_inventory.md`）：

| | 推測 | 確認 |
|---|---|---|
| A | T 細胞株、男性、「像 Jurkat」 | ✅ **就是 Jurkat** |
| B | 上皮、女性、「像 HeLa」 | ✅ **就是 HeLa** |
| C | 鱗狀上皮、男性 | ➕ **頭頸部鱗癌**（marker 看不出組織來源） |

marker 推測 A、B 都對，但 C 只能說「鱗狀上皮」。全轉錄體比對多給出了**組織來源**，
而那正是決定「有沒有配對資料」的關鍵。
