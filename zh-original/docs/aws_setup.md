# AWS 環境建置（第一週）

> 目標：一台 64 GB RAM 的機器 + 一顆不會消失的磁碟，能跑完 `vcc prep` 並送出提交。
>
> **先用 console 手動建，不要先寫 Terraform。** 理由見
> [`decisions.md`](decisions.md)（2026-09-15 那條）。
>
> AWS console 的畫面配置偶爾會改，所以下面用**功能名稱**描述而不是「點左上角第三個」。

---

## 0. 開始之前

需要：信用卡、一個 email、大約兩小時。

**兩個人不要各開一個帳號。** 開一個，另一人用 IAM user 登入
（Console → IAM → Users → Create user，給 `AdministratorAccess`）。
兩個帳號會變成兩份磁碟、兩份資料、兩張帳單。

---

## 1. 帳號與 billing alarm ⏱️ 20 分鐘

### 1.1 開帳號

[aws.amazon.com](https://aws.amazon.com) → Create an AWS Account。

**方案選 Paid，不要選 Free。** 兩邊都給 $200 credits，差別在 Free 方案
「Access to all AWS services and features」是 ✗ —— `r6i`（記憶體最佳化）與
`g5`（GPU）很可能不在它的 select services 裡，而 `t` 系列沒有 64 GB 的選項。
而且六週預估 $150–250 本來就會超過 $200 credits，Free 方案跨過門檻會停止服務
**甚至自動關閉帳號**。11 月 3 日跑最後一次提交時被鎖是無法挽回的。

選 Paid 不代表多花錢 —— credits 照拿，實際自付大概 $0–50。
成本控制靠的是下一步的預算提醒，不是方案。

### 1.2 建預算與提醒

左側 **Budgets and Planning → Budgets** → Create budget。

> 不要用 CloudWatch billing alarm（舊做法）。AWS Budgets 不需要先去
> Billing preferences 開啟什麼、不用管區域，而且能對**預測金額**示警 ——
> 在真的花掉之前就提醒。

| 欄位 | 值 |
|---|---|
| Budget type | **Cost budget** |
| Period | Monthly |
| Budget amount | **300** USD |

在 **Alert thresholds** 加兩條（同一個 budget 可以設多個門檻，不用建兩個）：

| 條件 | 等於 | 意思 |
|---|---|---|
| Actual cost > **33%** | $100 | 注意：花得比預期快 |
| Actual cost > **100%** | $300 | 警告：現在就去關機器 |

有興趣再加第三條 `Forecasted cost > 100%` —— 照目前速度**將會**超過時就提醒，
比事後才知道有用。

⚠️ **記得去收信箱點確認連結** —— 沒確認的訂閱不會發信，等於沒設。

## 2. 送配額申請 ⏱️ 10 分鐘（然後等）

**這步跟建機器無關，但要最先做，因為要等審核。**

最上方搜尋框打 `Service Quotas` → 左側 **AWS services** → 搜尋 `EC2`
→ **Amazon Elastic Compute Cloud (Amazon EC2)**。

⚠️ **EC2 配額是分區域的。** Billing 頁面右上角顯示的是 `Global`，但進到
Service Quotas 之後**要先把區域切到 `us-east-1`（N. Virginia）再送申請** ——
在別的區域申請，到 `us-east-1` 開機器時一樣會被擋。之後建 EBS、開 EC2 也都要同一區。

### 2.1 標準機型配額（`r6i.2xlarge` 需要）

搜尋 **`Running On-Demand Standard (A, C, D, H, I, M, R, T, Z) instances`**。

⚠️ **新帳號的預設常常只有 5 vCPU。`r6i.2xlarge` 是 8 vCPU，會直接開不起來。**

看目前的 Applied quota value，**小於 16 就按 Request increase**，申請 **16**。
（16 = 一台 8 vCPU 還有餘裕，不用一次要太多，要太多反而容易被退。）

這個通常幾小時到一天，核准會寄 email，不用一直盯著。

### 2.2 GPU 配額（就算還不確定要不要用）

搜尋 **`Running On-Demand G and VT instances`**，申請 **8 vCPU**（`g5.2xlarge` 的大小）。

> 就算最後不用 GPU，申請的成本是零。但新帳號預設是 **0**，審核可能好幾天甚至被拒 ——
> 十月底才發現卡住，離 11/5 截止只剩一週。
>
> **從 0 開始申請 GPU 有時會被退或要求說明用途。** 被退的話直接在那個 support case
> 回覆，說明是單細胞擾動預測的機器學習研究（Arc Institute Virtual Cell Challenge），
> 通常就會過。記得把 case 編號留著。

**兩個都送完就可以繼續下一步，不用等。** 標準配額下來之前機器開不起來，
但前置設定可以先做完。

---

## 3. Key pair ⏱️ 5 分鐘

EC2 → Network & Security → **Key Pairs** → Create key pair

- Name：`vcc-team`
- Type：**ED25519**
- Format：**.pem**

瀏覽器會下載 `vcc-team.pem`，**只會下載這一次**。

```bash
mkdir -p ~/.ssh
mv ~/Downloads/vcc-team.pem ~/.ssh/
chmod 400 ~/.ssh/vcc-team.pem
```

`chmod 400` 不做的話 SSH 會拒絕使用這把金鑰。

把這個檔案安全地給隊友（**不要用 email 或 Slack，也絕對不要進 git**）。

---

## 4. Security group ⏱️ 5 分鐘

EC2 → Network & Security → **Security Groups** → Create security group

- Name：`vcc-ssh`
- VPC：**留預設的那個**（不要自己建 VPC）

Inbound rules → Add rule：

| Type | Source | 說明 |
|---|---|---|
| SSH (22) | **My IP** | 只開給你目前的 IP |

⚠️ **不要選 `0.0.0.0/0`（Anywhere）。** 那等於把 SSH 開給全世界，
幾分鐘內就會開始被掃描嘗試登入。

> 家裡的 IP 會變（重開數據機、換咖啡廳）。連不上時回來把 My IP 重按一次即可。
> 隊友在不同地點，就再加一條他的 IP。

Outbound 留預設（全開）—— 機器要能下載套件和資料。

---

## 5. EBS 資料磁碟 ⏱️ 5 分鐘

EC2 → Elastic Block Store → **Volumes** → Create volume

| 欄位 | 值 |
|---|---|
| Type | **gp3** |
| Size | **250 GiB** |
| Availability Zone | **記下這個值**，例如 `us-east-1a` |
| Tags | Name = `vcc-data` |

⚠️ **Availability Zone 要記下來。** 下一步開 EC2 時必須選**同一個 AZ**，
不同 AZ 的磁碟接不上機器，而且事後不能改。

> 這顆是**資料磁碟**，跟機器的系統碟分開。機器可以砍掉重建，這顆留著。
> 這就是「換機型不用搬檔案」的實作方式。

---

## 6. EC2 機器 ⏱️ 10 分鐘

EC2 → Instances → **Launch instances**

| 欄位 | 值 |
|---|---|
| Name | `vcc-workstation` |
| AMI | **Ubuntu Server 24.04 LTS**（64-bit x86） |
| Instance type | **`r6i.2xlarge`**（8 vCPU / 64 GiB） |
| Key pair | `vcc-team` |
| Security group | 選既有的 **`vcc-ssh`** |
| Root volume | **60 GiB** gp3（預設 8 GiB 太小，套件和快取會塞爆） |
| Subnet | **選在 `vcc-data` 的同一個 AZ** |

⚠️ **不要**在這裡順手加第二顆磁碟 —— 那樣建出來的磁碟預設會跟著機器一起被刪。
我們要的是獨立存在的那顆，下一步手動接。

Launch。

### 6.1 接上資料磁碟

EC2 → Volumes → 選 `vcc-data` → Actions → **Attach volume**
→ Instance 選 `vcc-workstation` → Device name 填 `/dev/sdf`。

### 6.2 SSH 進去

Instances → 選機器 → 複製 **Public IPv4 DNS**：

```bash
ssh -i ~/.ssh/vcc-team.pem ubuntu@<貼上 Public IPv4 DNS>
```

⚠️ **每次 stop/start，public IP 都會變。** 每次連線前回 console 看一次。
（覺得煩可以配 Elastic IP，但機器停著時那個 IP 要收費，先不用。）

---

## 7. 機器上的設定 ⏱️ 15 分鐘

repo 裡有腳本，照跑即可：

```bash
sudo apt-get update && sudo apt-get install -y git
git clone https://github.com/angela81ku/virtualCellChallenge2026.git
cd virtualCellChallenge2026
bash scripts/cloud_setup.sh
```

透過 `ssh host '...'` 非互動執行時沒有 tty，格式化前的確認會卡住。
先自己用 `lsblk` 確認過是哪一顆之後，用 `VCC_ASSUME_YES=1 bash scripts/cloud_setup.sh` 跳過。

> ⚠️ `r6i` 是 Nitro 機型，磁碟實際會叫 **`/dev/nvme1n1`**，跟 attach 時填的
> `/dev/sdf` 完全不同。腳本是自動偵測的，不受影響。

腳本做的事：格式化並掛載資料磁碟（**只在第一次，已有檔案系統時絕不重格**）、
寫進 `/etc/fstab` 讓重開機自動掛載、裝 `uv`、建環境、裝 `vcc-cli`。

跑完照著它印出的下一步走。

---

## 8. 驗收 ⏱️ 30 分鐘（多數是等）

```bash
uv run pytest tests/ -q                          # 應為 58 passed
vcc login --token-stdin                          # API key 從 portal → Account → Credentials
vcc datasets download controls -d $VCC_DATA_DIR  # 約 631 MB
uv run python scripts/00_inspect_controls.py     # 盤點，驗證資料完整
uv run python scripts/30_make_submission.py      # 約 16 分鐘
vcc prep submissions/control_sample.h5ad \
    -g $VCC_DATA_DIR/gene_names.csv \
    --perts $VCC_DATA_DIR/pert_counts.csv --dry-run
```

**最後一步不再出現 RAM 警告，就代表這台機器合格。**

在 M1 上它會說 `may need about 22 GiB of RAM, more than the ~8 GiB on this machine`；
在 64 GB 的機器上這段應該消失。

---

## 9. 日常使用

### 不用的時候一定要停

EC2 → Instances → Instance state → **Stop instance**

- **Stop**：停止計算費用，磁碟保留，資料都在 ✅
- **Terminate**：機器和系統碟都刪掉。`vcc-data` 是獨立的所以會留著，但**不要養成習慣**

一台 `r6i.2xlarge` 忘了關一週 ≈ **$84**。停掉之後只付 EBS 的錢（250 GB 約 $20/月）。

### 換機型（之後要 GPU 時）

1. Stop instance
2. Actions → Instance settings → **Change instance type** → 選 `g5.2xlarge`
3. Start

**磁碟不動、環境不動、資料不動。** 這就是這套架構的重點。

---

## 10. 之後：改寫成 Terraform

等這台機器確定能跑，再把它用 Terraform 重寫一遍，然後 `destroy` + `apply`
驗證能重建出一模一樣的結果。

**對著一個你已經理解的目標寫，比對著文件猜快得多**，而且過程中專案沒有被擋住。

`scripts/cloud_setup.sh` 和這份文件就是規格書。

---

## 常見卡點

| 症狀 | 原因 |
|---|---|
| 開機時說 vCPU limit exceeded | 標準機型配額還沒下來（步驟 2.1） |
| SSH 逾時沒反應 | IP 變了，或 security group 的 My IP 過期 |
| `Permission denied (publickey)` | `.pem` 沒 `chmod 400`，或使用者打錯（Ubuntu AMI 是 `ubuntu` 不是 `ec2-user`） |
| 磁碟接不上 | AZ 不一樣（步驟 5 的警告） |
| 重開機後 `/data` 不見了 | `/etc/fstab` 沒寫（`cloud_setup.sh` 會處理） |
| 預算提醒沒發信 | 確認信沒點 |
| 配額申請了還是開不起來 | 申請時的區域跟開機器的區域不同（步驟 2 的警告） |
