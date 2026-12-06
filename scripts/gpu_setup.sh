#!/usr/bin/env bash
# Install arc-state (Arc's official STATE model) on a GPU machine.
#
#     bash scripts/gpu_setup.sh
#
# Idempotent. Assumes this machine has already run cloud_setup.sh (uv present, /data mounted).
#
# ## Why this is a separate script
#
# `arc-state` needs **Python 3.11**, while our repo is >=3.12 (a pertpy 1.3 requirement).
# Installing it as an isolated tool with `uv tool install` avoids the conflict -- it brings its own
# venv and does not interfere with the project environment built by `uv sync`.
#
# ## Quota
#
# What was approved on 2026-09-19 was "All G and VT instances" Instance Limit = 8.
# AWS counts the G family **by vCPU**, so the ceiling is 8 vCPUs on a single machine:
#
#     g6.2xlarge   8 vCPU / L4 24 GB VRAM / 32 GB RAM   ~$0.98/hr   <- recommended
#     g5.2xlarge   8 vCPU / A10G 24 GB    / 32 GB RAM   ~$1.21/hr
#     g5.4xlarge  16 vCPU                                X over quota
#
# 32 GB of RAM is enough for the mock challenge. **Packaging a submission peaks at 17.7 GB, which
# also fits**, but that step is currently done on r6i.2xlarge (61 GB).

set -euo pipefail

say() { printf '\n\033[1;36m==> %s\033[0m\n' "$*"; }
warn() { printf '\033[1;33m!!  %s\033[0m\n' "$*"; }
die() { printf '\033[1;31mXX  %s\033[0m\n' "$*" >&2; exit 1; }

export PATH="$HOME/.local/bin:$PATH"

# ─────────────────────────────────────────────
# 1. Is there a GPU
# ─────────────────────────────────────────────

say "checking for a GPU"
if ! command -v nvidia-smi >/dev/null 2>&1; then
    warn "nvidia-smi not found -- the GPU driver is not installed."
    cat <<'DRV'

Our vcc-workstation is Ubuntu Server 24.04, which does **not** include the NVIDIA driver --
after switching to a GPU instance type with "Change instance type" the GPU is there but unusable.

How to install it (reboots, about a minute):

    sudo apt-get update
    sudo apt-get install -y ubuntu-drivers-common
    sudo ubuntu-drivers install --gpgpu
    sudo reboot

Once you are back, nvidia-smi will see the card; then run this script again.

(For a brand-new machine you can pick 'Deep Learning Base OSS Nvidia Driver GPU AMI' and skip
 this step, but then /data has to be re-attached, the environment rebuilt and vcc logged in again
 -- changing instance type keeps everything and is the better deal.)
DRV
    die "install the driver first, then run this"
fi
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv

VRAM_MB=$(nvidia-smi --query-gpu=memory.total --format=csv,noheader,nounits | head -1)
if [ "$VRAM_MB" -lt 20000 ]; then
    warn "only ${VRAM_MB} MB of VRAM. STATE fine-tuning expects 24 GB; reduce the batch size."
fi

# ─────────────────────────────────────────────
# 2. uv
# ─────────────────────────────────────────────

if ! command -v uv >/dev/null 2>&1; then
    die "uv not found -- run scripts/cloud_setup.sh first"
fi

# ─────────────────────────────────────────────
# 3. arc-state
#
# The package on PyPI is called arc-state; the command is state.
# ─────────────────────────────────────────────

say "installing arc-state (isolated Python 3.11 environment)"
if command -v state >/dev/null 2>&1; then
    warn "state is already installed, skipping. To update: uv tool upgrade arc-state"
else
    uv tool install --python 3.11 arc-state
fi

say "verifying"
state --help >/dev/null || die "state installed but will not run"
echo "  state: $(command -v state)"

# Can torch see the GPU -- this is the most common silent failure.
# What matters is the torch inside **state's own venv**, not the project environment --
# running `uv run --python 3.11` from the repo directory hits the project's >=3.12 requirement and fails.
say "checking that torch can see the GPU"
"$(uv tool dir)/arc-state/bin/python" - <<'PY' || warn "torch's CUDA check failed; training would fall back to CPU (unusably slow)"
import torch
print(f"  torch {torch.__version__}  cuda={torch.cuda.is_available()}")
if torch.cuda.is_available():
    print(f"  device: {torch.cuda.get_device_name(0)}")
    print(f"  VRAM:   {torch.cuda.get_device_properties(0).total_memory / 1e9:.1f} GB")
PY

say "done"
cat <<'NEXT'

Next steps (the first measurement):

  1. Build the mock task (same panel and same seed as delta_lookup)
  2. Convert to the format STATE wants: obs needs target_gene + cell_type
  3. state tx infer --checkpoint <pretrained> --embed-key X_hvg --output pred.h5ad
  4. Score it with our harness against delta_lookup's H1 +0.1857 / RPE1 +0.1148

⚠️ output_space is decided **at training time** (_infer.py:445 reads it from the model first).
   If the pretrained checkpoint has output_space="gene", inference only gives 2000 HVGs --
   the rest are filled with control values, so what you measure is a **conservative lower bound**.

NEXT
