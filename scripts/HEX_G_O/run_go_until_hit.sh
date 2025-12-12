#!/usr/bin/env bash
set -euo pipefail

# Second-stage docking loop for GlcNAc-oxazoline (G_O).
# 默认：遍历 receptor/d1＜3.5 下的受体，按轮次循环对接，累计命中数 ≥ TARGET_HITS (默认10) 时退出。
# 可使用 --max-attempts N 改为固定跑 N 轮（忽略命中数）。
#
# 运行前请确保：
#   - ligand/G_O.pdbqt 已准备好；
#   - scripts/sites_bootstrap 下存在与受体同名的 env；
#   - tools/filter_go.py 已就绪。
#
# 使用示例（在 WSL）：
#   cd ~/Ene-filtering
#   chmod +x scripts/HEX_G_O/run_go_until_hit.sh
#   scripts/HEX_G_O/run_go_until_hit.sh                # 命中≥10 即停
#   scripts/HEX_G_O/run_go_until_hit.sh --max-attempts 5  # 固定 5 轮
#

ROOT="${ROOT:-$HOME/Ene-filtering}"
RECEPTOR_DIR="${RECEPTOR_DIR:-$ROOT/receptor/d1＜3.5}"
ENV_DIR="${ENV_DIR:-$ROOT/scripts/sites_bootstrap}"
SCRIPT_DIR="$ROOT/scripts"
RESULT_ROOT="${RESULT_ROOT:-$ROOT/results/HEX_G_O}"
SUMMARY_DIR="$RESULT_ROOT/all"

LIGAND_FILE="${LIGAND_FILE:-$ROOT/ligand/G_O.pdbqt}"
RUNS="${RUNS:-100}"
NRUN="${NRUN:-24}"

TARGET_HITS="${TARGET_HITS:-10}"
MAX_ATTEMPTS=0

ASP_MAX="${ASP_MAX:-4.0}"
GLU_O3_MIN="${GLU_O3_MIN:-2.3}"
GLU_O3_MAX="${GLU_O3_MAX:-3.5}"
GLU_RING_MAX="${GLU_RING_MAX:-4.5}"
ANGLE_MIN="${ANGLE_MIN:-150}"

usage() {
  cat <<'EOF'
用法: run_go_until_hit.sh [--max-attempts N]

选项：
  --max-attempts N   固定循环 N 轮（忽略命中数停止条件）
  -h, --help         查看帮助
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --max-attempts)
      MAX_ATTEMPTS="$2"
      shift 2
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "[ERR] 未知参数: $1" >&2
      usage
      exit 1
      ;;
  esac
done

ensure_receptor_files() {
  shopt -s nullglob
  local files=("$RECEPTOR_DIR"/*.pdbqt)
  shopt -u nullglob
  if [[ ${#files[@]} -eq 0 ]]; then
    echo "[ERR] 在 $RECEPTOR_DIR 未找到任何受体 .pdbqt 文件" >&2
    exit 1
  fi
}

get_next_round_index() {
  local receptor_root="$1"
  local idx=1
  while [[ -d "$receptor_root/round${idx}" ]]; do
    idx=$((idx + 1))
  done
  echo "$idx"
}

ensure_clean_round1() {
  local receptor_root="$1"
  local round1="$receptor_root/round1"
  if [[ -d "$round1" ]]; then
    local idx
    idx=$(get_next_round_index "$receptor_root")
    local backup="$receptor_root/round${idx}_prev"
    echo "[WARN] 检测到残留 $round1，已暂存为 $backup"
    mv "$round1" "$backup"
  fi
}

write_params_json() {
  local path="$1"
  local receptor="$2"
  local round="$3"
  cat >"$path" <<EOF
{
  "timestamp": "$(date --iso-8601=seconds)",
  "receptor": "$receptor",
  "round": "$round",
  "ligand_file": "$LIGAND_FILE",
  "runs": $RUNS,
  "nrun": $NRUN,
  "asp_max": $ASP_MAX,
  "glu_o3_min": $GLU_O3_MIN,
  "glu_o3_max": $GLU_O3_MAX,
  "glu_ring_max": $GLU_RING_MAX,
  "angle_min": $ANGLE_MIN
}
EOF
}

aggregate_attempt() {
  local attempt="$1"
  shift
  local tags=("$@")
  mkdir -p "$SUMMARY_DIR"

  RESULT_ROOT="$RESULT_ROOT" \
  SUMMARY_DIR="$SUMMARY_DIR" \
  ATTEMPT="$attempt" \
  TAGS="$(printf "%s\n" "${tags[@]}")" \
  python3 - <<'PY'
import csv
import os
from pathlib import Path

import pandas as pd

result_root = Path(os.environ["RESULT_ROOT"])
summary_dir = Path(os.environ["SUMMARY_DIR"])
attempt = os.environ["ATTEMPT"]
tags = [t for t in os.environ["TAGS"].splitlines() if t]

metrics_rows = []
filtered_rows = []
metrics_header = None

def read_csv(path: Path) -> tuple[list[dict], list[str]]:
    if not path.is_file():
        print(f"[WARN] 缺少文件: {path}")
        return [], []
    with path.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        rows = list(reader)
        return rows, reader.fieldnames

for tag in tags:
    round_dir = result_root / tag
    round_name = round_dir.name
    metrics_path = round_dir / f"{round_name}_metrics.csv"
    filtered_path = round_dir / f"{round_name}_filtered.csv"

    rows, header = read_csv(metrics_path)
    if header and metrics_header is None:
        metrics_header = header
    metrics_rows.extend(rows)

    rows_f, _ = read_csv(filtered_path)
    filtered_rows.extend(rows_f)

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

if metrics_header is None:
    metrics_header = ["id", "pose", "d_AspCenter", "d_GluO3", "d_GluRing", "angle_Glu",
                      "occupy_flag", "asp_close_flag", "pass_flag",
                      "ring_center_x", "ring_center_y", "ring_center_z"]

summary_dir.mkdir(parents=True, exist_ok=True)

all_path = next_unique(summary_dir / f"attempt{attempt}_metrics_all.csv")
with all_path.open("w", newline="", encoding="utf-8") as fh:
    writer = csv.DictWriter(fh, fieldnames=metrics_header)
    writer.writeheader()
    writer.writerows(metrics_rows)

filtered_path = next_unique(summary_dir / f"attempt{attempt}_metrics_filtered.csv")
with filtered_path.open("w", newline="", encoding="utf-8") as fh:
    writer = csv.DictWriter(fh, fieldnames=metrics_header)
    writer.writeheader()
    writer.writerows(filtered_rows)

print(f"[AGG] Attempt {attempt}: 合并 {len(metrics_rows)} 条 -> {all_path}")
print(f"[AGG] Attempt {attempt}: 筛选 {len(filtered_rows)} 条 -> {filtered_path}")
PY
}

ensure_receptor_files
mkdir -p "$RESULT_ROOT"

hits_total=0
attempt=1

while :; do
  echo "========== G_O Attempt ${attempt} =========="
  attempt_tags=()
  attempt_hits=0
  stop_after_attempt=false

  shopt -s nullglob
  receptor_files=("$RECEPTOR_DIR"/*.pdbqt)
  shopt -u nullglob

  for receptor_file in "${receptor_files[@]}"; do
    receptor_name="$(basename "$receptor_file" .pdbqt)"
    env_file="$ENV_DIR/${receptor_name}.env"
    if [[ ! -f "$env_file" ]]; then
      echo "[WARN] 缺少 env: $env_file，跳过 $receptor_name"
      continue
    fi

    receptor_root="$RESULT_ROOT/$receptor_name"
    mkdir -p "$receptor_root"
    ensure_clean_round1 "$receptor_root"

    echo "[INFO] Attempt ${attempt}: 对接 $receptor_name"
    RESULT_ROOT="$RESULT_ROOT" \
    LIGAND_FILE="$LIGAND_FILE" \
    RUNS="$RUNS" \
    NRUN="$NRUN" \
      bash "$SCRIPT_DIR/run_glcnac2_for_receptor.sh" "$env_file"

    round_src="$RESULT_ROOT/$receptor_name/round1"
    if [[ ! -d "$round_src/first_dock" ]]; then
      echo "[WARN] 未发现 round1/first_dock：$round_src，跳过评分"
      continue
    fi

    next_idx=$(get_next_round_index "$receptor_root")
    round_tag="round${next_idx}"
    round_dest="$receptor_root/$round_tag"
    mv "$round_src" "$round_dest"

    metrics_path="$round_dest/${round_tag}_metrics.csv"
    filtered_path="$round_dest/${round_tag}_filtered.csv"
    filtered_dir="$round_dest/filtered_structures"

    echo "[INFO] Attempt ${attempt}: 评分 $receptor_name -> $round_tag"
    python3 "$ROOT/tools/filter_go.py" \
      --env "$env_file" \
      --indir "$round_dest/first_dock" \
      --out "$metrics_path" \
      --filtered "$filtered_path" \
      --filtered-dir "$filtered_dir" \
      --asp-max "$ASP_MAX" \
      --glu-o3-min "$GLU_O3_MIN" \
      --glu-o3-max "$GLU_O3_MAX" \
      --glu-ring-max "$GLU_RING_MAX" \
      --angle-min "$ANGLE_MIN"

    write_params_json "$round_dest/params.json" "$receptor_name" "$round_tag"

    if [[ -f "$filtered_path" ]]; then
      filtered_count=$(tail -n +2 "$filtered_path" | grep -c '^' || true)
    else
      filtered_count=0
    fi

    echo "[INFO] Attempt ${attempt}: $receptor_name 命中 ${filtered_count} 条"
    attempt_hits=$((attempt_hits + filtered_count))
    hits_total=$((hits_total + filtered_count))

    attempt_tags+=("$receptor_name/$round_tag")

    if [[ $MAX_ATTEMPTS -eq 0 && $hits_total -ge $TARGET_HITS ]]; then
      echo "[INFO] 全局命中数已达 ${hits_total} (目标 ${TARGET_HITS})，准备停止。"
      stop_after_attempt=true
      break
    fi
  done

  if [[ ${#attempt_tags[@]} -gt 0 ]]; then
    aggregate_attempt "$attempt" "${attempt_tags[@]}"
  else
    echo "[WARN] Attempt ${attempt}: 未产生任何评分结果。"
  fi

  if [[ $stop_after_attempt == true ]]; then
    break
  fi

  if [[ $MAX_ATTEMPTS -gt 0 && $attempt -ge $MAX_ATTEMPTS ]]; then
    echo "[INFO] 已达到最大循环次数 ${MAX_ATTEMPTS}，流程结束。"
    break
  fi

  attempt=$((attempt + 1))
done

echo "[DONE] 第二阶段对接完成。累计命中：${hits_total}"


