#!/usr/bin/env bash
set -euo pipefail

# 复制 scripts/sites_bootstrap 下的 env 文件，
# 到 scripts/sites_bootstrap_try，并追加限制项。

ROOT="${ROOT:-$HOME/Ene-filtering}"
# 支持指定源目录，默认使用 sites_bootstrap
SRC_DIR="${SRC_DIR:-$ROOT/scripts/sites_bootstrap}"
DEST_DIR="$ROOT/scripts/sites_bootstrap_try"

mkdir -p "$DEST_DIR"

for src in "$SRC_DIR"/*.env; do
  [ -e "$src" ] || continue
  base=$(basename "$src")
  dest="$DEST_DIR/$base"
  {
    cat "$src"
    printf 'export RESULT_ROOT="/home/canglanzai/Ene-filtering/result_try"\n'
    printf 'export GRID_NPTS="36 36 36"\n'
    printf 'export GRID_SPACING="0.30"\n'
    printf 'export ADGPU_EXTRA_FLAGS="--nrun 12 --psize 80 --dmov 3 --dang 45"\n'
  } >"$dest"
  echo "[OK] $base -> $dest"
done

echo "[DONE] 所有 env 已生成到 $DEST_DIR"

