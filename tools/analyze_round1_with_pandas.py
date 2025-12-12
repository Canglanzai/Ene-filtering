#!/usr/bin/env python3
"""
汇总 round1_iter*_metrics_all.csv 中的受体命中情况与关键指标。

输出文件：
1. results/Hex_GlcNAc2/analysis_round1_hits.csv
   - 每条受体的总 pose 数
   - 四项硬性指标（flag_d1、flag_c2o_c1、flag_angle_Glu、energy_flag）命中次数
   - 指定组合（12、13、14、23、24、123、124、234、1234）命中次数

2. results/Hex_GlcNAc2/analysis_round1_focus_HaHex74_mHaHex74.csv
   - 仅包含 HaHex74 和 mHaHex74
   - 给出每个 pose 的原始数值与“距目标区间”的差值，便于挑选最接近的姿势
"""

from __future__ import annotations

from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path("/home/canglanzai/Ene-filtering")
ALL_DIR = ROOT / "results" / "Hex_GlcNAc2" / "all"
OUT_HITS = ROOT / "results" / "Hex_GlcNAc2" / "analysis_round1_hits.csv"
OUT_FOCUS = ROOT / "results" / "Hex_GlcNAc2" / "analysis_round1_focus_HaHex74_mHaHex74.csv"

VALUE_COLS = ["binding_energy", "d1", "d_C2O_C1", "angle_Glu"]
FLAG_COLS = ["flag_d1", "flag_c2o_c1", "flag_angle_Glu", "energy_flag"]
FLAG_LABELS = {"1": "flag_d1", "2": "flag_c2o_c1", "3": "flag_angle_Glu", "4": "energy_flag"}
COMBO_LABELS = [
    "12",
    "13",
    "14",
    "23",
    "24",
    "123",
    "124",
    "234",
    "1234",
]

# 目标区间设置
RANGES = {
    "d1": (2.8, 3.5),
    "d_C2O_C1": (2.5, 3.0),
    "angle_Glu": (110.0, 170.0),
}
ENERGY_THRESHOLD = -6.0


def load_dataframe() -> pd.DataFrame:
    csv_paths = sorted(ALL_DIR.glob("round1_iter*_metrics_all.csv"))
    if not csv_paths:
        raise SystemExit(f"未找到 CSV 文件：{ALL_DIR}/round1_iter*_metrics_all.csv")
    frames = []
    for path in csv_paths:
        df = pd.read_csv(path)
        df["__source__"] = path.name
        frames.append(df)
    combined = pd.concat(frames, ignore_index=True)

    # 转换数值列
    for col in VALUE_COLS + FLAG_COLS:
        if col not in combined:
            combined[col] = np.nan
        combined[col] = pd.to_numeric(combined[col], errors="coerce")

    # 处理 flag：只要 >=1 就视为命中
    for col in FLAG_COLS:
        combined[f"{col}_hit"] = (combined[col] >= 1).astype(int)

    return combined


def compute_hits(df: pd.DataFrame) -> pd.DataFrame:
    total = df.groupby("id").size().rename("total")
    hits = (
        df.groupby("id")[[f"{col}_hit" for col in FLAG_COLS]]
        .sum()
        .rename(columns=lambda c: c.replace("_hit", "_hits"))
    )

    result = pd.concat([total, hits], axis=1)

    # 组合命中次数
    bool_df = df.set_index("id")[[f"{col}_hit" for col in FLAG_COLS]]
    for combo in COMBO_LABELS:
        cols = [f"{FLAG_LABELS[c]}_hit" for c in combo]
        combo_hits = bool_df[cols].all(axis=1).groupby(level=0).sum()
        result[f"combo_{combo}_hits"] = combo_hits

    result = result.fillna(0).astype(int)
    result = result.reset_index().sort_values("id")
    return result


def add_range_diff(df: pd.DataFrame) -> pd.DataFrame:
    df = df.copy()
    for metric, (lo, hi) in RANGES.items():
        values = df[metric]
        diff = np.where(values < lo, lo - values, np.where(values > hi, values - hi, 0.0))
        df[f"{metric}_diff"] = diff
    energy_diff = df["binding_energy"] - ENERGY_THRESHOLD
    energy_diff = np.where(np.isnan(energy_diff), np.nan, np.clip(energy_diff, 0, None))
    df["binding_energy_diff"] = energy_diff
    df["total_diff"] = (
        df[["d1_diff", "d_C2O_C1_diff", "angle_Glu_diff", "binding_energy_diff"]]
        .fillna(0)
        .sum(axis=1)
    )
    return df


def focus_analysis(df: pd.DataFrame, receptors: list[str]) -> pd.DataFrame:
    subset = df[df["id"].isin(receptors)].copy()
    subset = add_range_diff(subset)
    focus_cols = [
        "id",
        "pose",
        "__source__",
        "binding_energy",
        "binding_energy_diff",
        "d1",
        "d1_diff",
        "d_C2O_C1",
        "d_C2O_C1_diff",
        "angle_Glu",
        "angle_Glu_diff",
        "total_diff",
        "flag_d1_hit",
        "flag_c2o_c1_hit",
        "flag_angle_Glu_hit",
        "energy_flag_hit",
    ]
    subset = subset[focus_cols].sort_values(["id", "total_diff", "binding_energy"])
    return subset


def main() -> None:
    df = load_dataframe()

    hits = compute_hits(df)
    OUT_HITS.parent.mkdir(parents=True, exist_ok=True)
    hits.to_csv(OUT_HITS, index=False)
    print(f"[INFO] 受体命中统计已写入：{OUT_HITS}")

    focus_df = focus_analysis(df, ["HaHex74", "mHaHex74"])
    OUT_FOCUS.parent.mkdir(parents=True, exist_ok=True)
    focus_df.to_csv(OUT_FOCUS, index=False)
    print(f"[INFO] HaHex74 / mHaHex74 详表已写入：{OUT_FOCUS}")


if __name__ == "__main__":
    main()

