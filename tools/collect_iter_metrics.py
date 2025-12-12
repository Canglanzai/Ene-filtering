#!/usr/bin/env python3
"""
聚合迭代优化阶段的 first_dock_metrics.csv。

默认遍历 results/Hex_GlcNAc2 下所有受体的 round_iterXX/attemptYY，
写出包含 receptor / attempt 两列的总表。
若输出文件已存在，则自动追加 _1, _2 ... 后缀，避免覆盖历史结果。
"""

from __future__ import annotations

import argparse
import csv
import sys
from math import isnan
from pathlib import Path
from typing import Dict, Iterable


PROJECT_ROOT = Path(__file__).resolve().parents[1]
RESULT_ROOT = PROJECT_ROOT / "results" / "Hex_GlcNAc2"
SCRIPT_ROOT = Path(__file__).resolve().parent

sys.path.append(str(SCRIPT_ROOT))
from filter_glcnac2 import (  # type: ignore  # pylint: disable=wrong-import-position
    BASE_SCORE_MAX,
    SCORE_SCALE,
    score_binding_energy,
)

TARGET_RANGES = {
    "d1": (2.8, 3.5),
    "d_C2O_C1": (2.5, 3.0),
    "angle_Glu": (110.0, 170.0),
}
METRIC_KEYS = ("d1", "d_C2O_C1", "angle_Glu", "binding_energy")
SCORE_MAX = BASE_SCORE_MAX * SCORE_SCALE
SCORE_LOCK_EPS = 5e-3 * SCORE_SCALE


def safe_float(value: object) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


def compute_metric_score(metric: str, raw_value: object) -> float:
    value = safe_float(raw_value)
    if isnan(value):
        return 0.0
    if metric == "binding_energy":
        return score_binding_energy(value)
    lo, hi = TARGET_RANGES[metric]
    if lo <= value <= hi:
        return SCORE_MAX
    nearest = lo if value < lo else hi
    diff = abs(value - nearest)
    width = (hi - lo) / 2.0
    scale = width if width > 0 else 1.0
    base = max(0.0, 1.0 - diff / scale)
    return base * SCORE_SCALE


def annotate_scores(row: Dict[str, object]) -> Dict[str, object]:
    scores = {}
    for metric in METRIC_KEYS:
        score = compute_metric_score(metric, row.get(metric))
        row[f"{metric}_score"] = f"{score:.6f}"
        scores[metric] = score
    hit_count = sum(1 for score in scores.values() if score >= SCORE_MAX - SCORE_LOCK_EPS)
    total_score = sum(scores.values())
    row["hit_count"] = str(int(hit_count))
    row["total_score"] = f"{total_score:.6f}"
    return row


def iter_metrics(round_name: str) -> Iterable[dict[str, str]]:
    round_rel = round_name.strip()
    if not round_rel:
        round_rel = "round_iter80"
    for receptor_dir in sorted(RESULT_ROOT.iterdir()):
        if not receptor_dir.is_dir():
            continue
        attempt_root = receptor_dir / round_rel
        if not attempt_root.is_dir():
            continue
        for attempt_dir in sorted(attempt_root.glob("attempt??")):
            metrics = attempt_dir / receptor_dir.name / "round1" / "first_dock_metrics.csv"
            if not metrics.is_file():
                continue
            with metrics.open("r", encoding="utf-8") as fh:
                reader = csv.DictReader(fh)
                for row in reader:
                    merged = {key: value for key, value in row.items() if key is not None}
                    merged["receptor"] = receptor_dir.name
                    merged["attempt"] = attempt_dir.name
                    merged = annotate_scores(merged)
                    yield merged


def next_available_path(path: Path) -> Path:
    if not path.exists():
        return path
    stem = path.stem
    suffix = path.suffix or ""
    idx = 1
    while True:
        candidate = path.with_name(f"{stem}_{idx}{suffix}")
        if not candidate.exists():
            return candidate
        idx += 1


def write_rows(rows: list[dict[str, str]], output: Path) -> Path:
    if not rows:
        raise SystemExit("未找到任何 first_dock_metrics.csv，未生成输出。")

    out_path = next_available_path(output)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    # 确保字段顺序稳定，receptor/attempt 放最前
    first_row = rows[0]
    extra_keys = [k for k in first_row.keys() if k not in {"receptor", "attempt"}]
    fieldnames = ["receptor", "attempt", *extra_keys]

    with out_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    return out_path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="汇总迭代优化产生的 first_dock_metrics.csv。")
    parser.add_argument(
        "--round",
        default="round_iter80",
        help="遍历的轮次目录名称（默认 round_iter80）。",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=RESULT_ROOT / "all" / "round_iter_metrics_all.csv",
        help="输出 CSV 路径（若已存在会自动加后缀保留旧文件）。",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    rows = list(iter_metrics(args.round))
    out_path = write_rows(rows, args.output)
    print(f"[INFO] 汇总 {len(rows)} 行 -> {out_path}")


if __name__ == "__main__":
    main()

