# 運算環境需求

> 給接手建雲端環境的人。**你不需要讀完整段對話** —— 這裡有規格、實測數字，
> 以及為什麼是這些數字。
>
> 最後更新 2026-09-15。所有數字都是在 Apple M1 / 8 GB RAM 上實測的。

> **2026-09-16 更新**：AWS `r6i.2xlarge`（8 vCPU / 61 GB RAM）已實測跑通整條管線，
> `vcc prep` 峰值 17.7 GiB、耗時 2:46，產出 3.1 GB 的 `.vcc`。
> 建置步驟見 [`aws_setup.md`](aws_setup.md)。

## TL;DR

| | 規格 | 什麼時候需要 |
|---|---|---|
| **RAM** | **64 GB**（最低 32 GB） | **現在就需要** — `vcc prep` 要 22 GiB |
| 磁碟 | 250–500 GB，**要持久** | 現在 |
| CPU | 8 vCPU 以上 | 現在 |
| GPU | 24–48 GB VRAM | 也許第 5 週；**配額現在就要申請** |

**一句話**：先解決 RAM 和持久磁碟，GPU 可能永遠用不到，但它的**配額申請要現在送**。

---

## 為什麼要 64 GB RAM（這是硬限制，不是「比較好」）

提交檔是 **360,000 cells × 18,533 genes**，真實細胞每顆約 5,795 個非零值
→ 約 **20.9 億個 stored entries**。

2026-09-15 實測，官方工具的原話：

```
This prediction has 2,086,123,310 stored entries (5,795 per cell);
packaging it may need about 22 GiB of RAM, more than the ~8 GiB total
on this machine. `vcc prep` may be killed by the OS with no error message.
```

`vcc prep` **沒有串流或低記憶體模式**（`--help` 全部看過）。

實測峰值是 **17.7 GiB**（比官方估的 22 GiB 略低，但仍是 Mac 可用量的 3.5 倍）。
61 GB 的機器用掉 29%，很寬裕；32 GB 也夠，但沒有太多餘裕同時做別的事。

### 不要試圖用降低密度繞過

要塞進 8 GB，得把每顆細胞的表現基因數從 5,795 砍到約 **1,580**。
那不是建模選擇，是把預測弄殘 —— 看起來會像定序深度只剩三分之一。
官方的密度上限是 13,200/cell，代表 Arc **預期**提交檔就是這麼密。

### 目前的分工

```
本機 M1 8 GB   →  產生 h5ad（串流寫檔，峰值 0.63 GB，16 分鐘，4.95 GB 檔案）
需要的機器      →  vcc prep（22 GiB RAM）+ vcc submit
```

**但更好的做法是整條管線都在雲端跑**：那個 h5ad 有 5 GB，最終衝刺期
一天要傳兩次。程式碼留在 git，只有 `.vcc` 往 Arc 走。

---

## 各階段的需求

| 階段 | 工作 | RAM | 磁碟 | GPU |
|---|---|---|---|---|
| 現在 | 產生提交檔、`vcc prep`、`vcc submit` | **32–64 GB** | 50 GB | ✗ |
| 第 3–5 週 | 下載處理公開 Perturb-seq、pseudobulk、DE | **64 GB** | **250–500 GB** | ✗ |
| 第 5–7 週（也許） | fine-tune Arc 的 State | 64 GB | 500 GB | **24–48 GB VRAM** |
| 10/22–11/5 | 最終衝刺，每天最多 2 次提交 | 64 GB | 500 GB | 視上面而定 |

公開資料的量（**2026-09-16 修正**）：

原本寫「用 essential 子集就好，不需要 genome-wide」—— **那是錯的**。
實測重疊率：Replogle **genome-wide 214/300（71%）**，
**essential 面板 0/300**（Arc 刻意避開了 essential 基因）。

→ 需要 **K562 genome-wide，約 200 萬顆細胞、30–50 GB**。250 GB 的磁碟放得下，
但別再加其他大型資料集時忘了算空間。詳見 [`datasets.md`](datasets.md)。

---

## 建議的規格

以 AWS 為例（其他家找對應規格即可）：

| 用途 | 機型 | 規格 | 約略價格 |
|---|---|---|---|
| 主力（資料處理、prep、submit） | `r6i.2xlarge` | 8 vCPU / **64 GB RAM** | ~$0.50/h（spot ~$0.15） |
| 省錢版 | `r6i.xlarge` | 4 vCPU / 32 GB RAM | ~$0.25/h |
| GPU（真的要 fine-tune 才開） | `g5.2xlarge` | A10G **24 GB VRAM** | ~$1.2/h |
| 持久磁碟 | EBS gp3 | 250 GB | ~$20/月 |

六週約 100 小時 CPU + 30 小時 GPU：**$150–250**。

> 價格是 2026-05 的資料，**開之前上定價頁確認**。

### 關鍵架構：磁碟與機器分離

持久磁碟（EBS / RunPod network volume）**獨立於機器存在**。
環境、資料、提交檔都住在磁碟上；換機型時只換機器，檔案完全不動。

這是「不用搬平台」的實作方式 —— 也讓「關掉機器」變成零風險的決定，
不會因為怕重建麻煩而讓機器空轉燒錢。

---

## 現在就要做的一件事：申請 GPU 配額

**新的 AWS / GCP 帳號，GPU 配額預設是 0，要另外申請，可能要等好幾天甚至被拒。**

如果十月底才想「來試試 fine-tune State」然後卡在配額審核 —— 那時離 11/5 截止只剩一週。

→ 有任何機率會用 GPU，**今天就送申請**。不用就不用，成本是零。

AWS：Service Quotas → EC2 → `Running On-Demand G and VT instances`（單位是 vCPU，
`g5.2xlarge` 需要 8）。

---

## 三個一定要設的護欄

1. **Billing alarm**：$100 和 $300 各設一個。忘記關 GPU 機器是最常見的意外
2. **資料處理用 spot instance**：便宜約 3 倍，被中斷重跑就好
3. **停機器不刪磁碟**：EBS / volume 保留，換機型時檔案不動

---

## 實作路徑

**決定：AWS，這週用 console 手動建。** 完整步驟見 **[`aws_setup.md`](aws_setup.md)**。

「兩人都不熟 AWS 所以先用簡單的」這個顧慮，在想清楚之後不成立 ——
難的是 IAM policy、VPC 設計、ECS/EKS，**那些一樣都不需要**。
你們要的只有 1 台 EC2 + 1 顆 EBS + 1 條 SSH 規則，是一個下午的事，不是三天。

順序（細節都在 `aws_setup.md`）：

1. 開帳號 → **先設 billing alarm**（$100 / $300 各一個）
2. **送兩個配額申請**（標準機型 + GPU）—— 要等，所以最先做
3. Console 建：key pair → security group → EBS 250 GB → EC2 `r6i.2xlarge`
4. SSH 進去跑 `bash scripts/cloud_setup.sh`
5. 跑驗收清單，確認 `vcc prep` 不再出現 RAM 警告

### Terraform 在之後，不在之前

等機器確定能跑，再用 Terraform 重寫一遍，然後 `destroy` + `apply`
驗證能重建出一模一樣的結果。

**對著一個已經理解的目標寫，比對著文件猜快得多**，而且過程中專案沒有被擋住。
`scripts/cloud_setup.sh` 和 `aws_setup.md` 就是規格書。

### 履歷上算數的是什麼

| 寫法 | 訊號 |
|---|---|
| 「在 EC2 上跑了分析」 | 幾乎沒有。開一台 VM 是十分鐘的事 |
| 「用 Terraform 管理基礎設施、Docker 保證可重現、GitHub Actions 自動化」 | **這才是** |

差別是 infrastructure as code，不是用了哪一家雲。
**沒有 Terraform 也能完成比賽；有了是履歷加分。不要讓它擋住 11/5。**

---

## 不需要做的事

避免過度建設 —— 這是六週的專案，不是產品：

- ✗ Kubernetes
- ✗ 多環境（dev / staging / prod）
- ✗ 自建 CI runner（GitHub Actions 的免費額度夠用）
- ✗ 自己架監控（billing alarm 就夠）
- ✗ 把 631 MB 的官方資料放進版控（已由 `.gitignore` 擋掉）

---

## 驗收：環境建好之後

在新機器上照這個順序跑，全過就代表環境正確：

```bash
git clone https://github.com/angela81ku/virtualCellChallenge2026.git
cd virtualCellChallenge2026
uv sync --all-extras
uv run pytest tests/ -q                    # 應為 58 passed，不需要官方資料

# 下載官方資料（約 631 MB）
uv tool install vcc-cli                    # 注意是 vcc-cli，不是 vcc
vcc login --token-stdin
vcc datasets download controls -d data/controls

uv run python scripts/00_inspect_controls.py    # 盤點，驗證資料完整
uv run python scripts/30_make_submission.py     # 產生提交檔，約 16 分鐘

vcc prep submissions/control_sample.h5ad \
    -g data/controls/gene_names.csv \
    --perts data/controls/pert_counts.csv \
    --dry-run                                    # 這步在 8 GB 機器上會警告
```

最後一步不再出現 RAM 警告，就代表這台機器夠用了。

相關文件：[`../CLAUDE.md`](../CLAUDE.md)（專案脈絡與紅線）、
[`decisions.md`](decisions.md)（決策紀錄）、
[`data_inventory.md`](data_inventory.md)（資料盤點）
