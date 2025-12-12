#!/usr/bin/env bash
set -euo pipefail

# 循环执行 Hex–GlcNAc2 round1 对接与 d1 评分若干次（默认 5 轮）
# 命名规则：每次对接完成后，结果会移动到
#   results/<受体>/<受体>_roundN/
#   results/Hex_GlcNAc2/<受体>_roundN/
# 若目录已存在，将自动递增 N 以避免覆盖。
#
# 用法：
#   bash scripts/run_round1_fixed_cycles.sh [CYCLES]
# 其中 CYCLES 默认为 5。

ROOT="${ROOT:-$HOME/Ene-filtering}"
ENV_DIR="$ROOT/scripts/sites_bootstrap"
RESULT_BASE="$ROOT/results/Hex_GlcNAc2"
RAW_RESULT_ROOT="$ROOT/results"
CYCLES="${1:-5}"

mkdir -p "$RESULT_BASE"

get_next_index() {
  local receptor="$1"
  local idx=1
  while [ -d "$RESULT_BASE/${receptor}_round${idx}" ] || [ -d "$RAW_RESULT_ROOT/$receptor/${receptor}_round${idx}" ]; do
    idx=$((idx + 1))
  done
  echo "$idx"
}

ensure_round1_clean() {
  local receptor="$1"
  local src="$RAW_RESULT_ROOT/$receptor/round1"
  if [ -d "$src" ]; then
    local idx
    idx="$(get_next_index "$receptor")"
    local dest="$RAW_RESULT_ROOT/$receptor/${receptor}_round${idx}"
    echo "[WARN] 检测到已有 $src，暂存为 $dest"
    mkdir -p "$(dirname "$dest")"
    mv "$src" "$dest"
  fi
}

aggregate_attempt() {
  local attempt="$1"
  shift
  local tags=("$@")
  local all_dir="$RESULT_BASE/all"
  mkdir -p "$all_dir"

  local tags_str
  if [ "${#tags[@]}" -gt 0 ]; then
    tags_str="$(printf "%s\n" "${tags[@]}")"
  else
    tags_str=""
  fi

  RESULT_BASE="$RESULT_BASE" \
  ATTEMPT="$attempt" \
  TAGS="$tags_str" \
    python3 - <<'PY'
import csv
import os
from pathlib import Path

import pandas as pd

result_base = Path(os.environ["RESULT_BASE"])
attempt = os.environ["ATTEMPT"]
tags = [tag for tag in os.environ["TAGS"].splitlines() if tag]

rows = []
header = None
for tag in tags:
    csv_path = result_base / tag / "first_dock_metrics.csv"
    if not csv_path.is_file():
        print(f"[WARN] 缺少评分文件：{csv_path}")
        continue
    with csv_path.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        if header is None:
            header = reader.fieldnames
        rows.extend(reader)

if header is None:
    header = ["id", "pose", "d1"]

all_dir = result_base / "all"
all_dir.mkdir(parents=True, exist_ok=True)

def next_unique(base: Path) -> Path:
    if not base.exists():
        return base
    stem = base.stem
    suffix = base.suffix
    counter = 2
    while True:
        candidate = base.with_name(f"{stem}_v{counter}{suffix}")
        if not candidate.exists():
            return candidate
        counter += 1

out_all = next_unique(all_dir / f"attempt{attempt}_metrics_all.csv")
out_filtered = next_unique(all_dir / f"attempt{attempt}_metrics_filtered.csv")

with out_all.open("w", newline="", encoding="utf-8") as fh:
    writer = csv.DictWriter(fh, fieldnames=header)
    writer.writeheader()
    writer.writerows(rows)

if rows:
    df = pd.DataFrame(rows)
    df["d1"] = pd.to_numeric(df["d1"], errors="coerce")
    filtered = df[df["d1"] < 3.5].sort_values("d1", ascending=True)
else:
    filtered = pd.DataFrame(columns=header)

filtered.to_csv(out_filtered, index=False)

print(f"[AGG] Attempt {attempt}: 合并 {len(rows)} 条 -> {out_all}")
print(f"[AGG] Attempt {attempt}: 筛选 {len(filtered)} 条 -> {out_filtered}")
PY
}

echo "[INFO] 将执行 ${CYCLES} 轮，每轮覆盖全部 env 列表。"

for attempt in $(seq 1 "$CYCLES"); do
  echo "========== 固定循环 Attempt ${attempt}/${CYCLES} =========="
  attempt_tags=()
  for env in "$ENV_DIR"/*.env; do
    name="$(basename "$env" .env)"

    ensure_round1_clean "$name"

    echo "[INFO] Attempt ${attempt}: 运行对接 $name"
    bash "$ROOT/scripts/run_glcnac2_for_receptor.sh" "$env"

    idx="$(get_next_index "$name")"
    tag="${name}_round${idx}"
    pose_src="$RAW_RESULT_ROOT/$name/round1"
    pose_dest="$RAW_RESULT_ROOT/$name/$tag"
    metrics_dir="$RESULT_BASE/$tag"

    if [ ! -d "$pose_src/first_dock" ]; then
      echo "[WARN] 未找到生成的对接目录：$pose_src/first_dock，跳过评分"
      continue
    fi

    mkdir -p "$(dirname "$pose_dest")"
    rm -rf "$pose_dest"
    mv "$pose_src" "$pose_dest"

    mkdir -p "$metrics_dir"

    echo "[INFO] Attempt ${attempt}: 评分 $tag"
    python3 "$ROOT/tools/filter_glcnac2.py" \
      --env "$env" \
      --indir "$pose_dest/first_dock" \
      --out "$metrics_dir/first_dock_metrics.csv"

    attempt_tags+=("$tag")
  done

  if [ "${#attempt_tags[@]}" -gt 0 ]; then
    aggregate_attempt "$attempt" "${attempt_tags[@]}"
  else
    echo "[WARN] Attempt ${attempt}: 未生成任何评分文件，跳过汇总。"
  fi
done

echo "[DONE] 固定循环流程完成。"


