#!/usr/bin/env bash
set -euo pipefail

# 批量运行 iterative_optimize_single.py，并在结束后生成汇总 CSV + 趋势图。

usage() {
  cat <<'EOF'
用法:
  bash scripts/run_iterative_batch.sh [选项]

参数:
  --receptor-dir DIR   受体 pdbqt 所在目录，默认 receptor。
  --env-dir DIR        对应 .env 文件目录，默认 scripts/sites_bootstrap。
  --list-file FILE     （可选）指定受体名列表（每行一个，支持 # 注释）。
  --round NAME         输出轮次目录名称，默认 round_iter80。
  --runs N             每轮 RUNS，默认 5。
  --nrun N             每轮 NRUN，默认 12。
  --max-attempts N     最大尝试次数，默认 80。
  --redock-retries N   AutoDock-GPU 失败时的重试次数，默认 2。
  --python BIN         Python 解释器，默认 python3。
  --post-analyze {0|1} 是否在批量调优后自动汇总+绘图（默认 1）。
  --per-receptor-plots {0|1}
                       post-analyze 开启时，是否额外输出受体级趋势图（默认 0）。
  --global-plots LIST  逗号分隔的总体图表清单（hist_kde,violin,ecdf,ridgeline 或 none）。

例子:
  bash scripts/run_iterative_batch.sh \
    --round round_iter80 \
    --runs 5 \
    --nrun 12 \
    --max-attempts 80
EOF
}

RECEPTOR_DIR="receptor"
ENV_DIR="scripts/sites_bootstrap"
LIST_FILE="receptor/List_Hex_GlcNAc2.txt"
ROUND_NAME="round_iter80"
RUNS=5
NRUN=12
MAX_ATTEMPTS=80
REDOCK_RETRIES=2
PYTHON_BIN="python3"
POST_ANALYZE=1
PER_RECEPTOR_PLOTS=0
GLOBAL_PLOTS="hist_kde,violin,ecdf,ridgeline"

is_truthy() {
  local val="${1:-0}"
  case "${val,,}" in
    1|true|yes|on) return 0 ;;
    *) return 1 ;;
  esac
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --receptor-dir)
      RECEPTOR_DIR="$2"
      shift 2
      ;;
    --env-dir)
      ENV_DIR="$2"
      shift 2
      ;;
    --list-file)
      LIST_FILE="$2"
      shift 2
      ;;
    --round)
      ROUND_NAME="$2"
      shift 2
      ;;
    --runs)
      RUNS="$2"
      shift 2
      ;;
    --nrun)
      NRUN="$2"
      shift 2
      ;;
    --max-attempts)
      MAX_ATTEMPTS="$2"
      shift 2
      ;;
    --redock-retries)
      REDOCK_RETRIES="$2"
      shift 2
      ;;
    --python)
      PYTHON_BIN="$2"
      shift 2
      ;;
    --post-analyze)
      POST_ANALYZE="$2"
      shift 2
      ;;
    --per-receptor-plots)
      PER_RECEPTOR_PLOTS="$2"
      shift 2
      ;;
    --global-plots)
      GLOBAL_PLOTS="$2"
      shift 2
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "[ERR] 未知参数: $1" >&2
      usage >&2
      exit 1
      ;;
  esac
done

if [[ ! -d "$RECEPTOR_DIR" ]]; then
  echo "[ERR] 受体目录不存在: $RECEPTOR_DIR" >&2
  exit 1
fi
if [[ ! -d "$ENV_DIR" ]]; then
  echo "[ERR] env 目录不存在: $ENV_DIR" >&2
  exit 1
fi

collect_receptors() {
  if [[ -n "$LIST_FILE" ]]; then
    if [[ ! -f "$LIST_FILE" ]]; then
      echo "[ERR] list 文件不存在: $LIST_FILE" >&2
      exit 1
    fi
    grep -v '^\s*#' "$LIST_FILE" | grep -v '^\s*$'
  else
    find "$RECEPTOR_DIR" -maxdepth 1 -type f -name "*.pdbqt" -printf "%f\n" 2>/dev/null | sed 's/\.pdbqt$//' | sort
  fi
}

mapfile -t RECEPTOR_NAMES < <(collect_receptors)
if [[ ${#RECEPTOR_NAMES[@]} -eq 0 ]]; then
  echo "[ERR] 未找到任何受体名称，请检查 receptor 目录或列表文件。" >&2
  exit 1
fi

RESULTS_ALL_DIR="results/Hex_GlcNAc2/all"
mkdir -p "$RESULTS_ALL_DIR"
ROUND_OUT_IDX=1
while [[ -d "${RESULTS_ALL_DIR}/round${ROUND_OUT_IDX}" ]]; do
  ROUND_OUT_IDX=$((ROUND_OUT_IDX + 1))
done
RUN_ROUND_NAME="${ROUND_NAME}_run${ROUND_OUT_IDX}"
ROUND_OUTPUT_DIR="${RESULTS_ALL_DIR}/round${ROUND_OUT_IDX}"
mkdir -p "$ROUND_OUTPUT_DIR"
echo "[INFO] 汇总输出目录：$ROUND_OUTPUT_DIR"

echo "[INFO] 计划处理 ${#RECEPTOR_NAMES[@]} 个受体，轮次目录=$ROUND_NAME"
for NAME in "${RECEPTOR_NAMES[@]}"; do
  NAME="${NAME%$'\r'}"
  NAME="${NAME%$'\n'}"
  if [[ -z "$NAME" ]]; then
    continue
  fi
  ENV_FILE="$ENV_DIR/$NAME.env"
  if [[ ! -f "$ENV_FILE" ]]; then
    echo "[WARN] 未找到 env: $ENV_FILE，跳过 $NAME" >&2
    continue
  fi
  echo ">>> 处理 $NAME"
  "$PYTHON_BIN" tools/iterative_optimize_single.py \
    --site-env "$ENV_FILE" \
    --round "$RUN_ROUND_NAME" \
    --runs "$RUNS" \
    --nrun "$NRUN" \
    --max-attempts "$MAX_ATTEMPTS" \
    --redock-retries "$REDOCK_RETRIES"
done

OUT_FILE="${ROUND_OUTPUT_DIR}/${RUN_ROUND_NAME}_metrics_all.csv"
echo "[INFO] 汇总指标至 $OUT_FILE"
"$PYTHON_BIN" tools/collect_iter_metrics.py \
  --round "$RUN_ROUND_NAME" \
  --output "$OUT_FILE"

if is_truthy "$POST_ANALYZE"; then
  LATEST_CSV=$(ls -t "${OUT_FILE%.*}"*.csv 2>/dev/null | head -n1 || true)
  if [[ -n "$LATEST_CSV" ]]; then
    echo "[INFO] 生成趋势分析 ($LATEST_CSV)"
    ANALYZE_CMD=(
      "$PYTHON_BIN" tools/analyze_iter_trends.py
      --input "$LATEST_CSV"
      --round "$RUN_ROUND_NAME"
      --output-dir "$ROUND_OUTPUT_DIR"
      --global-plots "$GLOBAL_PLOTS"
    )
    if is_truthy "$PER_RECEPTOR_PLOTS"; then
      ANALYZE_CMD+=( --per-receptor-plots )
    fi
    "${ANALYZE_CMD[@]}"
  else
    echo "[WARN] 未找到汇总 CSV，跳过趋势分析。" >&2
  fi
else
  echo "[INFO] 已禁用 post-analyze，跳过趋势图生成。"
fi

