#!/usr/bin/env python3
"""
Repeatedly run `scripts/run_iterative_batch.sh` until a target total_score appears.

Usage example:
    python3 tools/run_until_score.py \
        --round round_iter80 \
        --list-file receptor/List_Hex_GlcNAc2.txt \
        --runs 5 \
        --nrun 12 \
        --max-attempts 50 \
        --target-score 100 \
        --target-count 10 \
        --global-plots hist_kde,ecdf \
        --max-rounds 15
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path
from typing import Iterable, List

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[1]
RESULTS_ALL_DIR = PROJECT_ROOT / "results" / "Hex_GlcNAc2" / "all"


def build_batch_command(args: argparse.Namespace) -> List[str]:
    cmd: List[str] = ["bash", "scripts/run_iterative_batch.sh"]
    if args.list_file:
        cmd.extend(["--list-file", args.list_file])
    if args.round:
        cmd.extend(["--round", args.round])
    if args.runs is not None:
        cmd.extend(["--runs", str(args.runs)])
    if args.nrun is not None:
        cmd.extend(["--nrun", str(args.nrun)])
    if args.max_attempts is not None:
        cmd.extend(["--max-attempts", str(args.max_attempts)])
    if args.redock_retries is not None:
        cmd.extend(["--redock-retries", str(args.redock_retries)])
    if args.python_bin:
        cmd.extend(["--python", args.python_bin])
    if args.post_analyze is not None:
        cmd.extend(["--post-analyze", "1" if args.post_analyze else "0"])
    if args.per_receptor_plots is not None:
        cmd.extend(["--per-receptor-plots", "1" if args.per_receptor_plots else "0"])
    if args.global_plots:
        cmd.extend(["--global-plots", args.global_plots])
    return cmd


def find_latest_top_hits(round_name: str) -> Path:
    pattern = f"{round_name}_run*_top_hits.csv"
    candidates: Iterable[Path] = RESULTS_ALL_DIR.glob(f"round*/{pattern}")
    try:
        latest = max(candidates, key=lambda p: p.stat().st_mtime)
    except ValueError as exc:
        raise FileNotFoundError(f"未找到匹配的 top_hits 文件（模式: {pattern}）") from exc
    return latest


def max_total_score(top_hits_path: Path) -> float:
    df = pd.read_csv(top_hits_path)
    if "total_score" not in df.columns:
        raise KeyError(f"{top_hits_path} 缺少 total_score 列")
    return float(df["total_score"].max())


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="循环运行 batch 脚本，直到出现指定 total_score。")
    parser.add_argument("--round", default="round_iter80", help="batch 脚本的 --round 参数（默认 round_iter80）。")
    parser.add_argument("--list-file", default=None, help="受体列表文件路径，传给 batch 脚本。")
    parser.add_argument("--runs", type=int, default=None, help="RUNS 传递给 batch 脚本。")
    parser.add_argument("--nrun", type=int, default=None, help="NRUN 传递给 batch 脚本。")
    parser.add_argument("--max-attempts", type=int, default=None, help="最大尝试次数传递给 batch 脚本。")
    parser.add_argument("--redock-retries", type=int, default=None, help="重对接重试次数。")
    parser.add_argument("--python-bin", default=None, help="使用的 Python 可执行文件。")
    parser.add_argument("--target-score", type=float, default=16.0, help="触发停止的 total_score 阈值（默认 16.0）。")
    parser.add_argument("--max-rounds", type=int, default=10, help="最多运行的 batch 轮数（默认 10，0 表示无限）。")
    parser.add_argument("--target-count", type=int, default=1, help="total_score ≥ target-score 的数量达到多少时停止（默认 1）。")
    parser.add_argument("--post-analyze", type=int, choices=[0, 1], default=1, help="传递给 batch 的 --post-analyze（默认 1）。")
    parser.add_argument("--per-receptor-plots", type=int, choices=[0, 1], default=0, help="传递给 batch 的 --per-receptor-plots（默认 0）。")
    parser.add_argument("--global-plots", default="hist_kde,violin,ecdf,ridgeline", help="传递给 batch 的 --global-plots 参数。")
    parser.add_argument("--dry-run", action="store_true", help="仅打印命令，不实际执行。")
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    RESULTS_ALL_DIR.mkdir(parents=True, exist_ok=True)
    target = float(args.target_score)
    target_count = max(1, int(args.target_count))
    rounds_limit = int(args.max_rounds)
    batch_cmd = build_batch_command(args)

    iteration = 0
    while True:
        iteration += 1
        if rounds_limit > 0 and iteration > rounds_limit:
            print(f"[WARN] 已运行 {iteration-1} 轮仍未达到 target_score={target}，停止。", file=sys.stderr)
            sys.exit(1)

        print(f"[INFO] === Batch 第 {iteration} 轮 ===")
        print(f"[INFO] 运行命令: {' '.join(batch_cmd)}")
        if args.dry_run:
            print("[INFO] dry-run 模式，仅打印命令。")
            sys.exit(0)

        result = subprocess.run(batch_cmd, cwd=PROJECT_ROOT, check=False)
        if result.returncode != 0:
            print(f"[ERR] batch 脚本执行失败 (returncode={result.returncode})", file=sys.stderr)
            sys.exit(result.returncode)

        top_hits_path = find_latest_top_hits(args.round)
        df = pd.read_csv(top_hits_path)
        if "total_score" not in df.columns:
            raise KeyError(f"{top_hits_path} 缺少 total_score 列")
        score = float(df["total_score"].max())
        count = int((df["total_score"] >= target).sum())
        print(f"[INFO] 最新 top_hits: {top_hits_path}")
        print(f"[INFO] 本轮最高 total_score = {score:.4f}")
        print(f"[INFO] total_score ≥ {target} 的姿势数量 = {count}")

        if score >= target and count >= target_count:
            print(f"[INFO] 达到目标 {target}，退出。")
            break


if __name__ == "__main__":
    main()

