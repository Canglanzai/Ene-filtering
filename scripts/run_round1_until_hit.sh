#!/usr/bin/env bash
set -euo pipefail

# 自动循环 round1 对接 + 评分 + 汇总筛选
# 用法： ./scripts/run_round1_until_hit.sh [MAX_ATTEMPTS]
# 若 MAX_ATTEMPTS 未提供，则直到筛选出至少 1 条候选才停止

ROOT="$HOME/Ene-filtering"
RESULT_BASE="$ROOT/results/Hex_GlcNAc2"
ROUND="round1"
ATTEMPT=1
MAX_ATTEMPTS=${1:-0}
TARGET_HITS=${TARGET_HITS:-10}
SITE_DIR="$ROOT/scripts/sites_bootstrap"
ENV_LIST_FILE=${ENV_LIST_FILE:-}
ENV_LIST=${ENV_LIST:-}
STEP1_RUNS=${STEP1_RUNS:-}

ENV_LIST_FILE_DEFAULT="$SITE_DIR/first_cycle_shortlist.txt"

trim() {
  local s="${1//$'\r'/}"
  s="${s#"${s%%[![:space:]]*}"}"
  s="${s%"${s##*[![:space:]]}"}"
  printf '%s' "$s"
}

declare -a env_files=()
declare -a selected_names=()

if [ -z "$ENV_LIST_FILE" ] && [ -z "${ENV_LIST:-}" ] && [ -f "$ENV_LIST_FILE_DEFAULT" ]; then
  ENV_LIST_FILE="$ENV_LIST_FILE_DEFAULT"
fi

if [ -n "$ENV_LIST_FILE" ]; then
  list_path="$ENV_LIST_FILE"
  if [ ! -f "$list_path" ] && [[ "$list_path" != /* ]]; then
    if [ -f "$ROOT/$ENV_LIST_FILE" ]; then
      list_path="$ROOT/$ENV_LIST_FILE"
    elif [ -f "$SITE_DIR/$ENV_LIST_FILE" ]; then
      list_path="$SITE_DIR/$ENV_LIST_FILE"
    fi
  fi

  if [ ! -f "$list_path" ]; then
    echo "[ERR] 指定的 ENV_LIST_FILE 不存在：$ENV_LIST_FILE" >&2
    exit 1
  fi

  while IFS= read -r raw || [ -n "$raw" ]; do
    line=$(trim "${raw%%#*}")
    [ -z "$line" ] && continue
    selected_names+=("$line")
  done <"$list_path"
elif [ -n "$ENV_LIST" ]; then
  sanitized=${ENV_LIST//,/ }
  for token in $sanitized; do
    line=$(trim "$token")
    [ -z "$line" ] && continue
    selected_names+=("$line")
  done
fi

if [ ${#selected_names[@]} -gt 0 ]; then
  for name in "${selected_names[@]}"; do
    if [[ "$name" == /* ]] && [ -f "$name" ]; then
      env_files+=("$name")
      continue
    fi
    candidate="$SITE_DIR/$name"
    if [ -f "$candidate" ]; then
      env_files+=("$candidate")
      continue
    fi
    candidate="$SITE_DIR/${name}.env"
    if [ -f "$candidate" ]; then
      env_files+=("$candidate")
      continue
    fi
    echo "[WARN] 未找到受体 env：$name" >&2
  done
else
  shopt -s nullglob
  env_files=("$SITE_DIR"/*.env)
  shopt -u nullglob
fi

if [ ${#env_files[@]} -eq 0 ]; then
  echo "[ERR] 未找到任何可用的 site env，终止。" >&2
  exit 1
fi

echo "[INFO] 共有 ${#env_files[@]} 条受体进入本轮流程："
for env in "${env_files[@]}"; do
  echo "  - $(basename "$env")"
done

if [ -n "$STEP1_RUNS" ]; then
  echo "[INFO] 将把 run_glcnac2_for_receptor.sh 的 RUNS 覆盖为 $STEP1_RUNS"
fi

while true; do
  echo "========== Round ${ROUND} Attempt ${ATTEMPT} =========="

  for env in "${env_files[@]}"; do
    name=$(basename "$env" .env)
    metrics_dir="$RESULT_BASE/${name}/${ROUND}"
    metrics_out="$metrics_dir/first_dock_metrics.csv"

    mkdir -p "$metrics_dir"

    if [ -n "$STEP1_RUNS" ]; then
      RUNS="$STEP1_RUNS" bash "$ROOT/scripts/run_glcnac2_for_receptor.sh" "$env"
    else
    bash "$ROOT/scripts/run_glcnac2_for_receptor.sh" "$env"
    fi

    python3 "$ROOT/tools/filter_glcnac2.py" \
      --env "$env" \
      --indir "$ROOT/results/${name}/${ROUND}/first_dock" \
      --out "$metrics_out"
  done

  python_output=$(
    ROOT_DIR="$ROOT" \
    RESULT_BASE="$RESULT_BASE" \
    CURRENT_ATTEMPT="$ATTEMPT" \
    ROUND_NAME="$ROUND" \
    TARGET_HITS="$TARGET_HITS" \
    python3 - <<'PY'
from pathlib import Path
import csv
import pandas as pd
import os

root = Path(os.environ["ROOT_DIR"])
result_base = Path(os.environ["RESULT_BASE"])
attempt = int(os.environ["CURRENT_ATTEMPT"])
round_name = os.environ["ROUND_NAME"]
target_hits = int(os.environ["TARGET_HITS"])

csv_paths = sorted(result_base.glob(f"*/{round_name}/first_dock_metrics.csv"))

all_dir = result_base / "all"
all_dir.mkdir(parents=True, exist_ok=True)

rows = []
field_order = []

def register_fields(candidates):
    if not candidates:
        return
    for name in candidates:
        if name and name not in field_order:
            field_order.append(name)

for path in csv_paths:
    with path.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        register_fields(reader.fieldnames)
        for row in reader:
            register_fields(row.keys())
            rows.append(row)

if not field_order:
    field_order = [
        "id",
        "pose",
        "d1",
        "angle_Glu",
        "angle_HB",
        "d_C2O_C1",
        "d_HB",
        "flag_d1",
        "flag_c2o_c1",
        "flag_angle_Glu",
        "hb_flag",
        "binding_energy",
        "energy_flag",
    ]

def sanitize(row):
    return {name: row.get(name, "") for name in field_order}

out_all = all_dir / f"{round_name}_iter{attempt}_metrics_all.csv"
with out_all.open("w", newline="", encoding="utf-8") as fh:
    writer = csv.DictWriter(fh, fieldnames=field_order)
    writer.writeheader()
    writer.writerows(sanitize(row) for row in rows)

if rows:
    df = pd.DataFrame([sanitize(row) for row in rows])
    df["d1"] = pd.to_numeric(df["d1"], errors="coerce")

    for flag_col in ("flag_d1", "flag_c2o_c1", "flag_angle_Glu"):
        if flag_col in df:
            df[flag_col] = pd.to_numeric(df[flag_col], errors="coerce").fillna(0)

    if "hb_flag" in df:
        hb_ok = pd.to_numeric(df["hb_flag"], errors="coerce").fillna(0)
    else:
        hb_ok = pd.Series([1] * len(df), index=df.index)

    if "energy_flag" in df:
        energy_ok = pd.to_numeric(df["energy_flag"], errors="coerce").fillna(0)
    else:
        energy_ok = pd.Series([1] * len(df), index=df.index)

    filtered = df[
        (df["d1"] < 3.5)
        & (hb_ok >= 1)
        & (energy_ok >= 1)
    ].sort_values("d1", ascending=True)
else:
    filtered = pd.DataFrame(columns=field_order)

out_filtered = all_dir / f"{round_name}_iter{attempt}_metrics_filtered.csv"
filtered.to_csv(out_filtered, index=False)

print(f"合并 {len(rows)} 条 -> {out_all}")
print(f"筛选后 {len(filtered)} 条 (目标 {target_hits}) -> {out_filtered}")
print(len(filtered))
print(target_hits)
PY)

  echo "$python_output"
  hits=$(echo "$python_output" | tail -n2 | head -n1)
  goal=$(echo "$python_output" | tail -n1)
  hits=${hits:-0}
  goal=${goal:-$TARGET_HITS}

  filtered_csv="$RESULT_BASE/all/${ROUND}_iter${ATTEMPT}_metrics_filtered.csv"
  if [ -s "$filtered_csv" ]; then
    complex_root="$ROOT/results/HEX_G_O/all/complex"
    complex_out_dir="${complex_root}/${ROUND}_attempt${ATTEMPT}"
    python3 "$ROOT/tools/export_firstdock_complexes.py" \
      --filtered-csv "$filtered_csv" \
      --output-dir "$complex_out_dir"
  else
    echo "[INFO] 本轮未生成满足条件的复合物，跳过导出。"
  fi

  if [ "$hits" -ge "$goal" ]; then
    echo ">>> 本轮筛选获得 ${hits}/${goal} 条候选，流程结束。"
    break
  fi

  if [ "$MAX_ATTEMPTS" -gt 0 ] && [ "$ATTEMPT" -ge "$MAX_ATTEMPTS" ]; then
    echo ">>> 已达到最大循环次数 ${MAX_ATTEMPTS}，流程结束。"
    break
  fi

  ATTEMPT=$((ATTEMPT + 1))
  echo ">>> 本轮无候选，准备进入下一轮 Attempt ${ATTEMPT} ..."
done

