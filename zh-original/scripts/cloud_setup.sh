#!/usr/bin/env bash
# 在新的雲端機器上建好環境。Ubuntu 24.04 / AWS EC2 測試過。
#
#     bash scripts/cloud_setup.sh
#
# 可重複執行 —— 已經做過的步驟會跳過。
# 建置步驟與 console 操作見 docs/aws_setup.md。

set -euo pipefail

MOUNT_POINT="${MOUNT_POINT:-/data}"
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

say() { printf '\n\033[1;36m==> %s\033[0m\n' "$*"; }
warn() { printf '\033[1;33m!!  %s\033[0m\n' "$*"; }
die() { printf '\033[1;31mXX  %s\033[0m\n' "$*" >&2; exit 1; }

# ─────────────────────────────────────────────
# 1. 系統套件
# ─────────────────────────────────────────────

say "安裝系統套件"
sudo apt-get update -qq
sudo apt-get install -y -qq build-essential curl git unzip

# ─────────────────────────────────────────────
# 2. 掛載資料磁碟
#
# 這是整支腳本唯一有破壞性的部分, 所以層層設防:
#   - 已經掛好就直接跳過
#   - 只考慮「沒有分割區、沒有掛載點、不是根碟」的裝置
#   - 找到多於一個候選就停下來讓人決定, 不自己猜
#   - 已經有檔案系統就**絕不**重新格式化
# ─────────────────────────────────────────────

say "資料磁碟"

if mountpoint -q "$MOUNT_POINT"; then
    echo "$MOUNT_POINT 已掛載, 跳過"
else
    ROOT_DISK="$(lsblk -no PKNAME "$(findmnt -no SOURCE /)" 2>/dev/null | tr -d ' ' || true)"
    CANDIDATES=()
    # -P 輸出 KEY="value", 空欄位不會讓 read 錯位 (-r 的空 MOUNTPOINT 會)
    while read -r line; do
        NAME=""; TYPE=""; MOUNTPOINT=""; FSTYPE=""
        eval "$line"
        [[ "$TYPE" == "disk" ]] || continue
        [[ -z "$MOUNTPOINT" ]] || continue
        [[ "$NAME" != "$ROOT_DISK" ]] || continue
        # 有子分割區的不是我們要的裸磁碟
        [[ "$(lsblk -no NAME "/dev/$NAME" | wc -l)" -eq 1 ]] || continue
        CANDIDATES+=("/dev/$NAME|$FSTYPE")
    done < <(lsblk -Pno NAME,TYPE,MOUNTPOINT,FSTYPE)

    if [[ ${#CANDIDATES[@]} -eq 0 ]]; then
        die "找不到未掛載的資料磁碟。確認 EBS volume 已 attach (docs/aws_setup.md 步驟 6.1)"
    fi
    if [[ ${#CANDIDATES[@]} -gt 1 ]]; then
        printf '  %s\n' "${CANDIDATES[@]}"
        die "找到多顆候選磁碟, 不自己猜。用 MOUNT_DEVICE=/dev/xxx 明確指定後重跑"
    fi

    DEVICE="${MOUNT_DEVICE:-${CANDIDATES[0]%%|*}}"
    FSTYPE="${CANDIDATES[0]##*|}"

    if [[ -n "$FSTYPE" ]]; then
        echo "$DEVICE 已有 $FSTYPE 檔案系統 —— 不重新格式化 (那會清掉資料)"
    else
        warn "$DEVICE 沒有檔案系統, 將格式化為 ext4"
        lsblk -o NAME,SIZE,TYPE,MOUNTPOINT,FSTYPE "$DEVICE"
        # 非互動執行時 (ssh host 'bash script') 沒有 tty, read 會卡住或直接失敗。
        # VCC_ASSUME_YES=1 跳過確認 —— 只在你已經看過上面那份 lsblk 時才用。
        if [[ "${VCC_ASSUME_YES:-}" == "1" ]]; then
            warn "VCC_ASSUME_YES=1, 跳過確認"
        else
            read -rp "    確認要格式化 $DEVICE ? 打 yes 繼續: " reply
            [[ "$reply" == "yes" ]] || die "已取消"
        fi
        sudo mkfs.ext4 -F "$DEVICE"
    fi

    sudo mkdir -p "$MOUNT_POINT"
    sudo mount "$DEVICE" "$MOUNT_POINT"
    sudo chown "$USER:$USER" "$MOUNT_POINT"

    # 用 UUID 而不是裝置名 —— 裝置名會隨 attach 順序改變。
    # nofail: 磁碟沒接上時仍然開得了機, 不然會卡在開機畫面而且 SSH 不進去。
    UUID="$(sudo blkid -s UUID -o value "$DEVICE")"
    if ! grep -q "$UUID" /etc/fstab; then
        echo "UUID=$UUID $MOUNT_POINT ext4 defaults,nofail 0 2" | sudo tee -a /etc/fstab >/dev/null
        echo "已寫入 /etc/fstab, 重開機會自動掛載"
    fi
fi

mkdir -p "$MOUNT_POINT/controls" "$MOUNT_POINT/public" "$MOUNT_POINT/submissions"
df -h "$MOUNT_POINT" | tail -1

# ─────────────────────────────────────────────
# 3. uv
# ─────────────────────────────────────────────

say "uv"
if command -v uv >/dev/null 2>&1; then
    echo "已安裝: $(uv --version)"
else
    curl -LsSf https://astral.sh/uv/install.sh | sh
    export PATH="$HOME/.local/bin:$PATH"
    grep -qF 'HOME/.local/bin' "$HOME/.bashrc" \
        || echo 'export PATH="$HOME/.local/bin:$PATH"' >> "$HOME/.bashrc"
fi
export PATH="$HOME/.local/bin:$PATH"

# ─────────────────────────────────────────────
# 4. 專案環境
# ─────────────────────────────────────────────

say "專案環境 (照 uv.lock, 與 CI 及本機完全一致)"
cd "$REPO_DIR"
uv sync --all-extras

say "跑測試"
uv run pytest tests/ -q

# ─────────────────────────────────────────────
# 5. vcc CLI
#
# 套件名是 vcc-cli。PyPI 上的 `vcc` 是 Varnish Custom Counters, 裝錯很麻煩。
# ─────────────────────────────────────────────

say "vcc CLI"
if command -v vcc >/dev/null 2>&1; then
    echo "已安裝: $(vcc --version | head -1)"
else
    uv tool install vcc-cli
    uv tool update-shell || true
fi

# ─────────────────────────────────────────────
# 6. 資料路徑
# ─────────────────────────────────────────────

say "資料路徑"
if ! grep -q VCC_DATA_DIR "$HOME/.bashrc"; then
    echo "export VCC_DATA_DIR=$MOUNT_POINT/controls" >> "$HOME/.bashrc"
fi
export VCC_DATA_DIR="$MOUNT_POINT/controls"
echo "VCC_DATA_DIR=$VCC_DATA_DIR"

# ─────────────────────────────────────────────
# 完成
# ─────────────────────────────────────────────

TOTAL_RAM_GB=$(( $(grep MemTotal /proc/meminfo | awk '{print $2}') / 1024 / 1024 ))
say "完成"
echo "  RAM      ${TOTAL_RAM_GB} GB   (vcc prep 需要 22 GiB)"
echo "  資料磁碟  $MOUNT_POINT"
echo "  repo     $REPO_DIR"
if [[ "$TOTAL_RAM_GB" -lt 32 ]]; then
    warn "RAM 不足 32 GB —— vcc prep 會被 OS 砍掉且沒有錯誤訊息。換大一點的機型。"
fi
cat <<NEXT

下一步 (先跑 source ~/.bashrc 或重新 SSH 一次):

  vcc login --token-stdin                          # API key 從 portal → Account → Credentials
  vcc datasets download controls -d \$VCC_DATA_DIR  # 約 631 MB
  uv run python scripts/00_inspect_controls.py --data-dir \$VCC_DATA_DIR
  uv run python scripts/30_make_submission.py --data-dir \$VCC_DATA_DIR
  vcc prep submissions/control_sample.h5ad \\
      -g \$VCC_DATA_DIR/gene_names.csv \\
      --perts \$VCC_DATA_DIR/pert_counts.csv --dry-run

最後一步不再出現 RAM 警告, 就代表這台機器合格。
不用的時候記得 Stop instance —— 忘了關一週約 \$84。
NEXT
