#!/usr/bin/env bash
# Set up the environment on a fresh cloud machine. Tested on Ubuntu 24.04 / AWS EC2.
#
#     bash scripts/cloud_setup.sh
#
# Idempotent -- steps that are already done are skipped.
# For the provisioning steps and console actions see docs/aws_setup.md.

set -euo pipefail

MOUNT_POINT="${MOUNT_POINT:-/data}"
REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

say() { printf '\n\033[1;36m==> %s\033[0m\n' "$*"; }
warn() { printf '\033[1;33m!!  %s\033[0m\n' "$*"; }
die() { printf '\033[1;31mXX  %s\033[0m\n' "$*" >&2; exit 1; }

# ─────────────────────────────────────────────
# 1. System packages
# ─────────────────────────────────────────────

say "installing system packages"
sudo apt-get update -qq
sudo apt-get install -y -qq build-essential curl git unzip

# ─────────────────────────────────────────────
# 2. Mount the data disk
#
# This is the only destructive part of the script, so it is guarded in layers:
#   - already mounted -> skip outright
#   - only consider devices with no partitions, no mountpoint, and not the root disk
#   - more than one candidate -> stop and let a human decide, never guess
#   - already has a filesystem -> **never** reformat
# ─────────────────────────────────────────────

say "data disk"

if mountpoint -q "$MOUNT_POINT"; then
    echo "$MOUNT_POINT already mounted, skipping"
else
    ROOT_DISK="$(lsblk -no PKNAME "$(findmnt -no SOURCE /)" 2>/dev/null | tr -d ' ' || true)"
    CANDIDATES=()
    # -P prints KEY="value"; empty fields do not misalign read (an empty MOUNTPOINT does with -r)
    while read -r line; do
        NAME=""; TYPE=""; MOUNTPOINT=""; FSTYPE=""
        eval "$line"
        [[ "$TYPE" == "disk" ]] || continue
        [[ -z "$MOUNTPOINT" ]] || continue
        [[ "$NAME" != "$ROOT_DISK" ]] || continue
        # A disk with child partitions is not the bare disk we want
        [[ "$(lsblk -no NAME "/dev/$NAME" | wc -l)" -eq 1 ]] || continue
        CANDIDATES+=("/dev/$NAME|$FSTYPE")
    done < <(lsblk -Pno NAME,TYPE,MOUNTPOINT,FSTYPE)

    if [[ ${#CANDIDATES[@]} -eq 0 ]]; then
        die "no unmounted data disk found. Check the EBS volume is attached (docs/aws_setup.md step 6.1)"
    fi
    if [[ ${#CANDIDATES[@]} -gt 1 ]]; then
        printf '  %s\n' "${CANDIDATES[@]}"
        die "several candidate disks found; not guessing. Set MOUNT_DEVICE=/dev/xxx explicitly and re-run"
    fi

    DEVICE="${MOUNT_DEVICE:-${CANDIDATES[0]%%|*}}"
    FSTYPE="${CANDIDATES[0]##*|}"

    if [[ -n "$FSTYPE" ]]; then
        echo "$DEVICE already has a $FSTYPE filesystem -- not reformatting (that would wipe the data)"
    else
        warn "$DEVICE has no filesystem; it will be formatted as ext4"
        lsblk -o NAME,SIZE,TYPE,MOUNTPOINT,FSTYPE "$DEVICE"
        # Run non-interactively (ssh host 'bash script') there is no tty, so read hangs or fails.
        # VCC_ASSUME_YES=1 skips the confirmation -- only use it once you have read the lsblk above.
        if [[ "${VCC_ASSUME_YES:-}" == "1" ]]; then
            warn "VCC_ASSUME_YES=1, skipping confirmation"
        else
            read -rp "    Really format $DEVICE ? Type yes to continue: " reply
            [[ "$reply" == "yes" ]] || die "cancelled"
        fi
        sudo mkfs.ext4 -F "$DEVICE"
    fi

    sudo mkdir -p "$MOUNT_POINT"
    sudo mount "$DEVICE" "$MOUNT_POINT"
    sudo chown "$USER:$USER" "$MOUNT_POINT"

    # Use the UUID rather than the device name -- device names change with attach order.
    # nofail: still boots when the disk is absent; otherwise it hangs at boot with no SSH.
    UUID="$(sudo blkid -s UUID -o value "$DEVICE")"
    if ! grep -q "$UUID" /etc/fstab; then
        echo "UUID=$UUID $MOUNT_POINT ext4 defaults,nofail 0 2" | sudo tee -a /etc/fstab >/dev/null
        echo "written to /etc/fstab; it will mount automatically on reboot"
    fi
fi

mkdir -p "$MOUNT_POINT/controls" "$MOUNT_POINT/public" "$MOUNT_POINT/submissions"
df -h "$MOUNT_POINT" | tail -1

# ─────────────────────────────────────────────
# 3. uv
# ─────────────────────────────────────────────

say "uv"
if command -v uv >/dev/null 2>&1; then
    echo "installed: $(uv --version)"
else
    curl -LsSf https://astral.sh/uv/install.sh | sh
    export PATH="$HOME/.local/bin:$PATH"
    grep -qF 'HOME/.local/bin' "$HOME/.bashrc" \
        || echo 'export PATH="$HOME/.local/bin:$PATH"' >> "$HOME/.bashrc"
fi
export PATH="$HOME/.local/bin:$PATH"

# ─────────────────────────────────────────────
# 4. Project environment
# ─────────────────────────────────────────────

say "project environment (from uv.lock, identical to CI and to local)"
cd "$REPO_DIR"
uv sync --all-extras

say "running the tests"
uv run pytest tests/ -q

# ─────────────────────────────────────────────
# 5. vcc CLI
#
# The package is called vcc-cli. `vcc` on PyPI is Varnish Custom Counters and is a nuisance to undo.
# ─────────────────────────────────────────────

say "vcc CLI"
if command -v vcc >/dev/null 2>&1; then
    echo "installed: $(vcc --version | head -1)"
else
    uv tool install vcc-cli
    uv tool update-shell || true
fi

# ─────────────────────────────────────────────
# 6. Data paths
# ─────────────────────────────────────────────

say "data paths"
if ! grep -q VCC_DATA_DIR "$HOME/.bashrc"; then
    echo "export VCC_DATA_DIR=$MOUNT_POINT/controls" >> "$HOME/.bashrc"
fi
export VCC_DATA_DIR="$MOUNT_POINT/controls"
echo "VCC_DATA_DIR=$VCC_DATA_DIR"

# ─────────────────────────────────────────────
# Done
# ─────────────────────────────────────────────

TOTAL_RAM_GB=$(( $(grep MemTotal /proc/meminfo | awk '{print $2}') / 1024 / 1024 ))
say "done"
echo "  RAM       ${TOTAL_RAM_GB} GB   (vcc prep needs 22 GiB)"
echo "  data disk $MOUNT_POINT"
echo "  repo     $REPO_DIR"
if [[ "$TOTAL_RAM_GB" -lt 32 ]]; then
    warn "less than 32 GB of RAM -- vcc prep will be killed by the OS with no error message. Use a larger instance type."
fi
cat <<NEXT

Next steps (run source ~/.bashrc first, or SSH in again):

  vcc login --token-stdin                          # API key from portal -> Account -> Credentials
  vcc datasets download controls -d \$VCC_DATA_DIR  # about 631 MB
  uv run python scripts/00_inspect_controls.py --data-dir \$VCC_DATA_DIR
  uv run python scripts/30_make_submission.py --data-dir \$VCC_DATA_DIR
  vcc prep submissions/control_sample.h5ad \\
      -g \$VCC_DATA_DIR/gene_names.csv \\
      --perts \$VCC_DATA_DIR/pert_counts.csv --dry-run

When the last step stops printing the RAM warning, this machine is good to go.
Remember to Stop the instance when you are not using it -- forgetting for a week costs about \$84.
NEXT
