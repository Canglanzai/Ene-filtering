#!/usr/bin/env bash
set -euo pipefail

# Run restricted Hex·GlcNAc2 docking for all receptors (trial configuration)
# Usage: ./scripts/run_round1_try.sh [MAX_ATTEMPTS]
# MAX_ATTEMPTS omitted -> loop until >= TARGET_HITS (default 10) are found.

ROOT="$HOME/Ene-filtering"
SITE_DIR="$ROOT/scripts/sites_bootstrap_try"
RESULT_BASE="$ROOT/result_try/Hex_GlcNAc2"
ATTEMPT=1
MAX_ATTEMPTS=${1:-0}
TARGET_HITS=${TARGET_HITS:-10}

if [ -z "${ROUND:-}" ]; then
  ROUND_PREFIX=${ROUND_PREFIX:-round}
  idx=1
  while true; do
    candidate="${ROUND_PREFIX}${idx}"
    exists=0
    for env in "$SITE_DIR"/*.env; do
      [ -e "$env" ] || continue
      name=$(basename "$env" .env)
      if [ -d "$ROOT/result_try/${name}/${candidate}" ]; then
        exists=1
        break
      fi
    done
    if [ "$exists" -eq 0 ]; then
      ROUND="$candidate"
      break
    fi
    idx=$((idx + 1))
  done
fi

echo "[TRY] 使用轮次: $ROUND"

mkdir -p "$RESULT_BASE"

while true; do
  echo "========== [TRY] Round ${ROUND} Attempt ${ATTEMPT} =========="

  for env in "$SITE_DIR"/*.env; do
    [ -e "$env" ] || continue
    name=$(basename "$env" .env)
    metrics_dir="$RESULT_BASE/${name}/${ROUND}"
    metrics_out="$metrics_dir/first_dock_metrics.csv"
    mkdir -p "$metrics_dir"

    bash "$ROOT/scripts/run_glcnac2_for_receptor_try.sh" "$env" "ROUND=$ROUND"

    python3 "$ROOT/tools/filter_glcnac2.py" \
      --env "$env" \
      --indir "$ROOT/result_try/${name}/${ROUND}/first_dock" \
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
header = None
for path in csv_paths:
    with path.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        if header is None:
            header = reader.fieldnames
        rows.extend(reader)

if header is None:
    header = ["id", "pose", "d1"]

out_all = all_dir / f"{round_name}_iter{attempt}_metrics_all.csv"
with out_all.open("w", newline="", encoding="utf-8") as fh:
    writer = csv.DictWriter(fh, fieldnames=header)
    writer.writeheader()
    writer.writerows(rows)

if rows:
    df = pd.DataFrame(rows)
    if "d1" in df.columns:
        df["d1"] = pd.to_numeric(df["d1"], errors="coerce")
    if "angle_Glu" in df.columns:
        df["angle_Glu"] = pd.to_numeric(df["angle_Glu"], errors="coerce")
    mask_acet = pd.Series(True, index=df.index)
    if "d_acet_c1" in df.columns:
        df["d_acet_c1"] = pd.to_numeric(df["d_acet_c1"], errors="coerce")
        mask_acet = df["d_acet_c1"].between(2.5, 3.0, inclusive="both")
    mask_d1 = pd.Series(True, index=df.index)
    if "d1" in df.columns:
        mask_d1 = df["d1"] < 3.5
    if "hb_flag" in df.columns:
        df["hb_flag"] = df["hb_flag"].astype(str).str.lower().isin({"true", "1", "yes", "y"})
        filtered_df = df[df["hb_flag"] & mask_acet]
        if filtered_df.empty:
            filtered = df[mask_d1 & mask_acet]
        else:
            filtered = filtered_df
    else:
        filtered = df[mask_d1 & mask_acet]
    filtered = filtered.sort_values("d1", ascending=True, na_position="last")
else:
    filtered = pd.DataFrame(columns=header)

out_filtered = all_dir / f"{round_name}_iter{attempt}_metrics_filtered.csv"
filtered.to_csv(out_filtered, index=False)

print(f"合并 {len(rows)} 条 -> {out_all}")
print(f"筛选后 {len(filtered)} 条 (目标 {target_hits}) -> {out_filtered}")
print(len(filtered))
print(target_hits)
PY
  )

  echo "$python_output"
  hits=$(echo "$python_output" | tail -n2 | head -n1)
  goal=$(echo "$python_output" | tail -n1)
  hits=${hits:-0}
  goal=${goal:-$TARGET_HITS}

  filtered_csv="$RESULT_BASE/all/${ROUND}_iter${ATTEMPT}_metrics_filtered.csv"
  if [ -s "$filtered_csv" ]; then
    complex_root="$RESULT_BASE/all/complex"
    complex_out_dir="${complex_root}/${ROUND}_attempt${ATTEMPT}"
    python3 "$ROOT/tools/export_firstdock_complexes.py" \
      --filtered-csv "$filtered_csv" \
      --output-dir "$complex_out_dir"
  else
    echo "[INFO] 本轮未生成满足条件的复合物，跳过导出。"
  fi

  if [ "$MAX_ATTEMPTS" -gt 0 ] && [ "$ATTEMPT" -ge "$MAX_ATTEMPTS" ]; then
    echo ">>> [TRY] 已达到最大循环次数 ${MAX_ATTEMPTS}，流程结束。"
    break
  fi

  if [ "$MAX_ATTEMPTS" -eq 0 ] && [ "$hits" -ge "$goal" ]; then
    echo ">>> [TRY] 本轮筛选获得 ${hits}/${goal} 条候选，流程结束。"
    break
  fi

  ATTEMPT=$((ATTEMPT + 1))
  echo ">>> [TRY] 本轮未满足目标，准备进入 Attempt ${ATTEMPT} ..."
done

