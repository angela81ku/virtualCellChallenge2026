#!/usr/bin/env bash
# 在 GPU 機器上裝 arc-state（Arc 官方的 STATE 模型）。
#
#     bash scripts/gpu_setup.sh
#
# 可重複執行。前提是這台機器已經跑過 cloud_setup.sh（有 uv、掛好 /data）。
#
# ## 為什麼是獨立的一支
#
# `arc-state` 要 **Python 3.11**，我們的 repo 是 ≥3.12（pertpy 1.3 的需求）。
# 用 `uv tool install` 裝成隔離的工具就不衝突 —— 它自帶 venv，
# 跟 `uv sync` 建的專案環境互不干擾。
#
# ## 配額
#
# 2026-09-19 核准的是「All G and VT instances」Instance Limit = 8。
# AWS 對 G 家族是**按 vCPU 計**，所以上限是單台 8 vCPU：
#
#     g6.2xlarge   8 vCPU / L4 24 GB VRAM / 32 GB RAM   ~$0.98/hr   ← 建議
#     g5.2xlarge   8 vCPU / A10G 24 GB    / 32 GB RAM   ~$1.21/hr
#     g5.4xlarge  16 vCPU                                ❌ 超過配額
#
# 32 GB RAM 跑 mock challenge 夠用。**打包提交檔要 17.7 GB 峰值，也還在範圍內**，
# 但那一步目前的流程是在 r6i.2xlarge（61 GB）上做的。

set -euo pipefail

say() { printf '\n\033[1;36m==> %s\033[0m\n' "$*"; }
warn() { printf '\033[1;33m!!  %s\033[0m\n' "$*"; }
die() { printf '\033[1;31mXX  %s\033[0m\n' "$*" >&2; exit 1; }

export PATH="$HOME/.local/bin:$PATH"

# ─────────────────────────────────────────────
# 1. GPU 在不在
# ─────────────────────────────────────────────

say "檢查 GPU"
if ! command -v nvidia-smi >/dev/null 2>&1; then
    warn "找不到 nvidia-smi —— GPU 驅動沒裝。"
    cat <<'DRV'

我們的 vcc-workstation 是 Ubuntu Server 24.04, **不含 NVIDIA 驅動** ——
用「Change instance type」換成 GPU 機型之後 GPU 會在那裡但用不了。

裝法（會重開機, 約 1 分鐘）:

    sudo apt-get update
    sudo apt-get install -y ubuntu-drivers-common
    sudo ubuntu-drivers install --gpgpu
    sudo reboot

回來之後 nvidia-smi 就看得到卡, 再跑一次這支腳本。

（開全新機器的話可以選 'Deep Learning Base OSS Nvidia Driver GPU AMI'
 直接免掉這步, 但那樣 /data 要重新 attach、環境要重建、vcc 要重新登入 ——
 換機型保留一切, 比較划算。）
DRV
    die "先裝驅動再跑"
fi
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv

VRAM_MB=$(nvidia-smi --query-gpu=memory.total --format=csv,noheader,nounits | head -1)
if [ "$VRAM_MB" -lt 20000 ]; then
    warn "VRAM 只有 ${VRAM_MB} MB。STATE 微調預期需要 24 GB, batch size 要調小。"
fi

# ─────────────────────────────────────────────
# 2. uv
# ─────────────────────────────────────────────

if ! command -v uv >/dev/null 2>&1; then
    die "找不到 uv —— 先跑 scripts/cloud_setup.sh"
fi

# ─────────────────────────────────────────────
# 3. arc-state
#
# PyPI 上的套件名是 arc-state, 指令叫 state。
# ─────────────────────────────────────────────

say "安裝 arc-state (Python 3.11 的隔離環境)"
if command -v state >/dev/null 2>&1; then
    warn "state 已安裝, 跳過。要更新: uv tool upgrade arc-state"
else
    uv tool install --python 3.11 arc-state
fi

say "驗證"
state --help >/dev/null || die "state 裝好了但跑不起來"
echo "  state: $(command -v state)"

# torch 看得到 GPU 嗎 —— 這是最常見的靜默失敗。
# 要檢查的是 **state 自己那個 venv** 裡的 torch, 不是專案環境的 ——
# 在 repo 目錄下跑 `uv run --python 3.11` 會撞到專案的 >=3.12 要求而失敗。
say "確認 torch 看得到 GPU"
"$(uv tool dir)/arc-state/bin/python" - <<'PY' || warn "torch 的 CUDA 檢查失敗, 訓練會退回 CPU (慢到不可用)"
import torch
print(f"  torch {torch.__version__}  cuda={torch.cuda.is_available()}")
if torch.cuda.is_available():
    print(f"  device: {torch.cuda.get_device_name(0)}")
    print(f"  VRAM:   {torch.cuda.get_device_properties(0).total_memory / 1e9:.1f} GB")
PY

say "完成"
cat <<'NEXT'

下一步（第一步的量測）:

  1. 造 mock 題目（跟 delta_lookup 用同一個 panel、同一個 seed）
  2. 轉成 STATE 要的格式: obs 要 target_gene + cell_type
  3. state tx infer --checkpoint <預訓練> --embed-key X_hvg --output pred.h5ad
  4. 用我們的 harness 評分, 對 delta_lookup 的 H1 +0.1857 / RPE1 +0.1148

⚠️ output_space 是**訓練時**決定的 (_infer.py:445 先從 model 讀)。
   預訓練 checkpoint 若是 output_space="gene", 推論只會給 2000 個 HVG ——
   其餘基因用對照值填, 量到的是**保守下界**。

NEXT
