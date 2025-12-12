#!/usr/bin/env python3
"""
根据迭代汇总 CSV 生成“每次尝试最优姿势”表以及四个指标的趋势曲线。

使用方法:
    python3 tools/analyze_iter_trends.py --input results/Hex_GlcNAc2/all/round_iter_metrics_all.csv
"""

from __future__ import annotations

import argparse
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

try:
    from scipy.stats import gaussian_kde
except ImportError:  # pragma: no cover - SciPy 可能未安装
    gaussian_kde = None

BASE_SCORE_MAX = 4.0
SCORE_SCALE = 6.25
SCORE_MAX = BASE_SCORE_MAX * SCORE_SCALE
SCORE_LOCK_EPS = 5e-3 * SCORE_SCALE
DEFAULT_GLOBAL_PLOTS = {"hist_kde", "violin", "ecdf", "ridgeline"}
DEFAULT_SERIES_LIMIT = 0  # 0 表示不限制 attempt 数量

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="分析迭代尝试的命中趋势并绘图。")
    parser.add_argument(
        "--input",
        type=Path,
        required=True,
        help="collect_iter_metrics.py 生成的总表路径。",
    )
    parser.add_argument(
        "--round",
        default="round_iter",
        help="轮次名称，用于输出文件名前缀（默认 round_iter）。",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=None,
        help="输出目录（默认与输入 CSV 相同）。",
    )
    parser.add_argument(
        "--per-receptor-plots",
        action="store_true",
        help="开启后为每个受体输出距离/角度/能量趋势图（默认关闭）。",
    )
    parser.add_argument(
        "--global-plots",
        default="hist_kde,violin,ecdf,ridgeline",
        help="逗号分隔的总体分布图关键字（hist_kde, violin, ecdf, ridgeline 或 none）。",
    )
    parser.add_argument(
        "--series-limit",
        type=int,
        default=DEFAULT_SERIES_LIMIT,
        help="总分分布图中最多展示的 attempt 数量，0 表示不限制（默认 0）。",
    )
    return parser.parse_args()


def next_available_path(path: Path) -> Path:
    if not path.exists():
        return path
    stem = path.stem
    suffix = path.suffix
    idx = 1
    while True:
        candidate = path.with_name(f"{stem}_{idx}{suffix}")
        if not candidate.exists():
            return candidate
        idx += 1


def compute_total_diff(row: pd.Series) -> float:
    d1 = row.get("d1")
    d1_diff = distance_to_interval(d1, 2.8, 3.5)
    d_c2o = row.get("d_C2O_C1")
    d_c2o_diff = distance_to_interval(d_c2o, 2.5, 3.0)
    angle = row.get("angle_Glu")
    angle_diff = distance_to_interval(angle, 110.0, 170.0)
    energy = row.get("binding_energy")
    if pd.isna(energy) or energy <= -6.0:
        energy_diff = 0.0
    else:
        energy_diff = energy - (-6.0)
    return d1_diff + d_c2o_diff + angle_diff + energy_diff


def distance_to_interval(value: float, lo: float, hi: float) -> float:
    if value is None or pd.isna(value):
        return 99.0
    if value < lo:
        return lo - value
    if value > hi:
        return value - hi
    return 0.0


def ensure_score_columns(df: pd.DataFrame) -> pd.DataFrame:
    score_cols = [f"{metric}_score" for metric in ("d1", "d_C2O_C1", "angle_Glu", "binding_energy")]
    missing = [col for col in score_cols if col not in df.columns]
    if missing:
        raise SystemExit(f"输入表缺少评分列: {', '.join(missing)}")
    df_scores = df.copy()
    for col in score_cols:
        df_scores[col] = pd.to_numeric(df_scores[col], errors="coerce")
    df_scores["_hit_count"] = df_scores[score_cols].ge(SCORE_MAX - SCORE_LOCK_EPS).sum(axis=1)
    df_scores["_total_score"] = df_scores[score_cols].sum(axis=1)
    return df_scores


def pick_best_rows(df: pd.DataFrame) -> pd.DataFrame:
    records = []
    grouped = df.groupby(["receptor", "attempt"], sort=False)
    for (receptor, attempt), sub in grouped:
        sub = ensure_score_columns(sub)
        sub["total_diff"] = sub.apply(compute_total_diff, axis=1)
        sub = sub.sort_values(
            ["_hit_count", "_total_score", "total_diff"],
            ascending=[False, False, True],
        )
        best = sub.iloc[0]
        attempt_idx = parse_attempt_index(attempt)
        records.append(
            {
                "receptor": receptor,
                "attempt": attempt,
                "attempt_index": attempt_idx,
                "hit_count": int(best["_hit_count"]),
                "d1": float(best["d1"]) if not pd.isna(best["d1"]) else math.nan,
                "d_C2O_C1": float(best["d_C2O_C1"]) if not pd.isna(best["d_C2O_C1"]) else math.nan,
                "angle_Glu": float(best["angle_Glu"]) if not pd.isna(best["angle_Glu"]) else math.nan,
                "binding_energy": float(best["binding_energy"]) if not pd.isna(best["binding_energy"]) else math.nan,
                "d1_score": float(best["d1_score"]),
                "d_C2O_C1_score": float(best["d_C2O_C1_score"]),
                "angle_Glu_score": float(best["angle_Glu_score"]),
                "binding_energy_score": float(best["binding_energy_score"]),
                "total_score": float(best["_total_score"]),
            }
        )
    result = pd.DataFrame.from_records(records)
    if not result.empty:
        result = result.sort_values(["receptor", "attempt_index"]).reset_index(drop=True)
    return result


def parse_attempt_index(attempt: str) -> int:
    if isinstance(attempt, str) and attempt.startswith("attempt"):
        suffix = attempt[len("attempt") :]
        if suffix.isdigit():
            return int(suffix)
    try:
        return int(attempt)
    except (TypeError, ValueError):
        return -1


def plot_per_receptor_trends(df_best: pd.DataFrame, output_dir: Path, round_name: str) -> None:
    colors = {
        "d1": "#1f77b4",
        "d_C2O_C1": "#ff7f0e",
        "angle_Glu": "#2ca02c",
        "binding_energy": "#d62728",
    }
    for receptor, sub in df_best.groupby("receptor"):
        sub = sub.sort_values("attempt_index")
        if sub.empty:
            continue
        attempts = sub["attempt_index"]

        # Distances
        plt.figure(figsize=(7, 4.0))
        plt.plot(
            attempts,
            sub["d1"],
            marker="o",
            label="d1 (Å)",
            color=colors["d1"],
        )
        plt.plot(
            attempts,
            sub["d_C2O_C1"],
            marker="o",
            label="d_C2O_C1 (Å)",
            color=colors["d_C2O_C1"],
        )
        for ref in (2.8, 3.5):
            plt.axhline(ref, color=colors["d1"], linestyle="--", linewidth=1, alpha=0.4)
        for ref in (2.5, 3.0):
            plt.axhline(ref, color=colors["d_C2O_C1"], linestyle="--", linewidth=1, alpha=0.4)
        plt.xlabel("Attempt")
        plt.ylabel("Distance (Å)")
        plt.title(f"{receptor} ({round_name}) – Distances")
        plt.grid(True, alpha=0.3)
        plt.legend()
        plt.tight_layout()
        dist_path = output_dir / f"{round_name}_{receptor}_dist.png"
        plt.savefig(dist_path, dpi=200)
        plt.close()

        # Angle & Energy
        plt.figure(figsize=(7, 4.0))
        plt.plot(
            attempts,
            sub["angle_Glu"],
            marker="o",
            label="angle_Glu (°)",
            color=colors["angle_Glu"],
        )
        plt.plot(
            attempts,
            sub["binding_energy"],
            marker="o",
            label="binding_energy (kcal/mol)",
            color=colors["binding_energy"],
        )
        for ref in (110.0, 170.0):
            plt.axhline(ref, color=colors["angle_Glu"], linestyle="--", linewidth=1, alpha=0.4)
        plt.axhline(-6.0, color=colors["binding_energy"], linestyle="--", linewidth=1, alpha=0.4)
        plt.xlabel("Attempt")
        plt.ylabel("Angle / Energy")
        plt.title(f"{receptor} ({round_name}) – Angle & Energy")
        plt.grid(True, alpha=0.3)
        plt.legend()
        plt.tight_layout()
        ae_path = output_dir / f"{round_name}_{receptor}_angle_energy.png"
        plt.savefig(ae_path, dpi=200)
        plt.close()


def plot_global_distributions(
    df_scores: pd.DataFrame,
    output_dir: Path,
    round_name: str,
    enabled_plots: set[str],
    series_limit: int,
) -> None:
    """绘制全量姿势的分数分布图（直方/KDE、Violin、ECDF、Ridgeline）。"""
    if not enabled_plots:
        print("[INFO] 已禁用所有总体分布图，跳过绘制。")
        return
    if "_total_score" not in df_scores.columns:
        df_scores = ensure_score_columns(df_scores)

    scores = df_scores["_total_score"].dropna()
    if scores.empty:
        print("[WARN] 无 total_score 数据，跳过总体分布图。")
        return

    score_min = float(scores.min())
    score_max = float(scores.max())
    if math.isclose(score_min, score_max):
        score_min -= 1.0
        score_max += 1.0

    # 直方图 + KDE（Total Score Histogram & KDE）
    if "hist_kde" in enabled_plots:
        fig, ax = plt.subplots(figsize=(7.5, 4.2))
        ax.hist(
            scores,
            bins=30,
            density=True,
            color="#9ecae1",
            edgecolor="#f7fbff",
            alpha=0.7,
            label="Histogram",
        )
        if scores.nunique() > 1:
            scores.plot(kind="kde", ax=ax, color="#08519c", linewidth=2.0, label="KDE")
        ax.set_xlabel("Total score (0–100)")
        ax.set_ylabel("Density")
        ax.set_title(f"{round_name} – Total Score Histogram & KDE")
        ax.grid(True, alpha=0.2)
        ax.legend()
        fig.tight_layout()
        hist_path = output_dir / f"{round_name}_total_score_hist_kde.png"
        fig.savefig(hist_path, dpi=200)
        plt.close(fig)

    # 小提琴图（Total Score Violin Plots by Attempt）
    groups = []
    for attempt, sub in df_scores.groupby("attempt", sort=False):
        values = sub["_total_score"].dropna()
        if values.empty:
            continue
        attempt_idx = parse_attempt_index(attempt)
        groups.append((attempt_idx, attempt, values))
    groups.sort(key=lambda item: (item[0], item[1]))
    if not groups and ("violin" in enabled_plots or "ecdf" in enabled_plots or "ridgeline" in enabled_plots):
        print("[WARN] 无法生成小提琴图：按 attempt 分组后无有效数据。")
    elif groups and "violin" in enabled_plots:
        limited_groups = groups[:series_limit] if series_limit and series_limit > 0 else list(groups)
        data = [values.to_numpy() for _, _, values in limited_groups]
        labels = [label for _, label, _ in limited_groups]
        fig_width = max(7.5, 0.6 * len(data) + 3.0)
        fig, ax = plt.subplots(figsize=(fig_width, 4.2))
        parts = ax.violinplot(
            data,
            positions=np.arange(1, len(data) + 1),
            showmeans=True,
            showextrema=False,
            showmedians=False,
        )
        for pc in parts["bodies"]:
            pc.set_facecolor("#6baed6")
            pc.set_alpha(0.6)
        parts["cmeans"].set_color("#08519c")
        ax.set_xticks(np.arange(1, len(data) + 1))
        ax.set_xticklabels(labels, rotation=45, ha="right")
        ax.set_xlabel("Attempt")
        ax.set_ylabel("Total score (0–100)")
        ax.set_title(f"{round_name} – Total Score Violin Plot")
        ax.grid(True, alpha=0.2)
        fig.tight_layout()
        violin_path = output_dir / f"{round_name}_total_score_violin.png"
        fig.savefig(violin_path, dpi=200)
        plt.close(fig)

    # ECDF（Total Score ECDF by Attempt）
    if groups and "ecdf" in enabled_plots:
        limited_ecdf = groups[:series_limit] if series_limit and series_limit > 0 else list(groups)
        fig, ax = plt.subplots(figsize=(7.5, 4.2))
        cmap = plt.get_cmap("tab20")
        for idx, (_, label, values) in enumerate(limited_ecdf):
            sorted_vals = np.sort(values.to_numpy())
            if sorted_vals.size == 0:
                continue
            y = np.arange(1, sorted_vals.size + 1) / sorted_vals.size
            ax.step(sorted_vals, y, where="post", label=label, color=cmap(idx % cmap.N))
        ax.set_xlim(score_min, score_max)
        ax.set_ylim(0, 1.01)
        ax.set_xlabel("Total score (0–100)")
        ax.set_ylabel("Cumulative proportion")
        ax.set_title(f"{round_name} – Total Score ECDF")
        ax.grid(True, alpha=0.2)
        ax.legend(title="Attempt", fontsize=8, frameon=False)
        fig.tight_layout()
        ecdf_path = output_dir / f"{round_name}_total_score_ecdf.png"
        fig.savefig(ecdf_path, dpi=200)
        plt.close(fig)

    # Ridgeline 密度图（Total Score Ridgeline by Attempt）
    if groups and "ridgeline" in enabled_plots and gaussian_kde is not None:
        candidate_groups = groups[:series_limit] if series_limit and series_limit > 0 else list(groups)
        limited_ridge = [item for item in candidate_groups if item[2].size >= 2]
        if limited_ridge:
            x_grid = np.linspace(score_min, score_max, 200)
            fig_height = max(3.5, 0.6 * len(limited_ridge) + 1.5)
            fig, ax = plt.subplots(figsize=(7.5, fig_height))
            vertical_spacing = 1.0
            for idx, (_, label, values) in enumerate(reversed(limited_ridge)):
                series = values.to_numpy()
                kde = gaussian_kde(series)
                density = kde(x_grid)
                if density.max() > 0:
                    density = density / density.max()
                offset = idx * vertical_spacing
                ax.fill_between(
                    x_grid,
                    offset,
                    density * 0.8 + offset,
                    color="#9ecae1",
                    alpha=0.7,
                )
                ax.plot(
                    x_grid,
                    density * 0.8 + offset,
                    color="#08519c",
                    linewidth=1.2,
                    label=label if idx == 0 else None,
                )
                ax.text(
                    score_min,
                    offset + 0.05,
                    label,
                    va="bottom",
                    ha="left",
                    fontsize=8,
                    color="#084594",
                )
            ax.set_xlabel("Total score (0–100)")
            ax.set_yticks([])
            ax.set_title(f"{round_name} – Total Score Ridgeline")
            ax.grid(True, axis="x", alpha=0.2)
            fig.tight_layout()
            ridge_path = output_dir / f"{round_name}_total_score_ridgeline.png"
            fig.savefig(ridge_path, dpi=200)
            plt.close(fig)
        else:
            print("[WARN] Ridgeline 跳过：有效 attempt 数量不足或每组少于 2 个样本。")
    elif groups and "ridgeline" in enabled_plots and gaussian_kde is None:
        print("[WARN] 未安装 SciPy，跳过 ridgeline 密度图。")

def main() -> None:
    args = parse_args()
    input_path = args.input
    if not input_path.is_file():
        raise SystemExit(f"输入文件不存在: {input_path}")
    output_dir = args.output_dir or input_path.parent
    output_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(input_path)
    required_cols = {"receptor", "attempt", "d1", "d_C2O_C1", "angle_Glu", "binding_energy"}
    missing = required_cols - set(df.columns)
    if missing:
        raise SystemExit(f"输入表缺少列: {', '.join(sorted(missing))}")

    df_scores = ensure_score_columns(df)
    df_scores["attempt_index"] = df_scores["attempt"].apply(parse_attempt_index)

    global_arg = (args.global_plots or "").strip()
    if not global_arg:
        enabled_plots = set(DEFAULT_GLOBAL_PLOTS)
    else:
        lowered = global_arg.lower()
        if lowered in {"none", "0", "false"}:
            enabled_plots = set()
        else:
            alias_map = {
                "hist": "hist_kde",
                "histogram": "hist_kde",
                "kde": "hist_kde",
                "hist_kde": "hist_kde",
                "violin": "violin",
                "ecdf": "ecdf",
                "cdf": "ecdf",
                "ridgeline": "ridgeline",
                "ridge": "ridgeline",
            }
            enabled_plots = set()
            for token in lowered.split(","):
                token = token.strip()
                if not token:
                    continue
                key = alias_map.get(token)
                if key is None:
                    print(f"[WARN] 未识别的图表关键字: {token}，已忽略。")
                    continue
                enabled_plots.add(key)
            if not enabled_plots:
                print("[INFO] 未指定有效的总体图表关键字，默认关闭。")

    best_df = pick_best_rows(df_scores)
    if best_df.empty:
        print("[WARN] 未找到任何数据，跳过输出。")
        return

    if args.per_receptor_plots:
        plot_per_receptor_trends(best_df, output_dir, args.round)
    series_limit = args.series_limit if args.series_limit is not None else DEFAULT_SERIES_LIMIT
    plot_global_distributions(df_scores, output_dir, args.round, enabled_plots, series_limit)

    rename_map = {
        "attempt_index": "attempt_order",
        "hit_count": "hit_count",
        "d1": "d1 (Å)",
        "d_C2O_C1": "d_C2O_C1 (Å)",
        "angle_Glu": "angle_Glu (°)",
        "binding_energy": "binding_energy (kcal/mol)",
        "d1_score": "d1_score",
        "d_C2O_C1_score": "d_C2O_C1_score",
        "angle_Glu_score": "angle_Glu_score",
        "binding_energy_score": "binding_energy_score",
        "total_score": "total_score",
    }
    best_df_renamed = best_df.rename(columns=rename_map)
    csv_path = next_available_path(output_dir / f"{args.round}_top_hits.csv")
    best_df_renamed.to_csv(csv_path, index=False)
    print(f"[INFO] 已写出最优姿势表: {csv_path}")

    print(f"[INFO] 指标趋势图已输出至 {output_dir}")


if __name__ == "__main__":
    main()

