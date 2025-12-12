#!/usr/bin/env python3
"""
打印 round1 统计摘要，便于在终端快速浏览。
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd


ROOT = Path("/home/canglanzai/Ene-filtering")
BASE = ROOT / "results" / "Hex_GlcNAc2"


def main() -> None:
    hits = pd.read_csv(BASE / "analysis_round1_hits.csv")
    flag_cols = ["flag_d1_hits", "flag_c2o_c1_hits", "flag_angle_Glu_hits", "energy_flag_hits"]
    combo_cols = [c for c in hits.columns if c.startswith("combo_")]

    print("=== 每个受体命中统计（按 energy_flag_hits 降序 TOP10） ===")
    top_energy = hits.sort_values("energy_flag_hits", ascending=False).head(10)
    print(top_energy.to_string(index=False))

    print("\n=== 组合命中不为 0 的受体 ===")
    combo_nonzero = hits[(hits[combo_cols] > 0).any(axis=1)]
    if combo_nonzero.empty:
        print("所有组合命中次数均为 0")
    else:
        print(combo_nonzero[["id"] + combo_cols].to_string(index=False))

    focus = pd.read_csv(BASE / "analysis_round1_focus_HaHex74_mHaHex74.csv")
    ranges = {
        "d1": (2.8, 3.5),
        "d_C2O_C1": (2.5, 3.0),
        "angle_Glu": (110.0, 170.0),
    }
    threshold = -6.0

    for receptor in ["HaHex74", "mHaHex74"]:
        sub = focus[focus["id"] == receptor]
        print(f"\n=== {receptor} ===")
        print(f"总 pose 数：{len(sub)}；energy_flag 命中 {int(sub['energy_flag_hit'].sum())}")
        for metric, (lo, hi) in ranges.items():
            vals = sub[metric].dropna()
            if vals.empty:
                continue
            diff = sub[f"{metric}_diff"]
            within = int((diff == 0).sum())
            best_row = sub.loc[diff.idxmin()]
            print(
                f"  {metric}: min={vals.min():.3f}, median={vals.median():.3f}, "
                f"mean={vals.mean():.3f}, max={vals.max():.3f}"
            )
            print(f"    满足区间的 pose 数：{within}")
            print(
                f"    距区间最近：{best_row['pose']} (diff={best_row[f'{metric}_diff']:.3f}) "
                f"[来源: {best_row['__source__']}]"
            )
        energies = sub["binding_energy"].dropna()
        energy_diff = sub["binding_energy_diff"]
        best_energy_row = sub.loc[energy_diff.idxmin()]
        print(
            f"  binding_energy: min={energies.min():.3f}, median={energies.median():.3f}, "
            f"mean={energies.mean():.3f}, max={energies.max():.3f}"
        )
        print(f"    满足 ≤ {threshold} kcal/mol 的 pose 数：{int((energies <= threshold).sum())}")
        print(
            f"    最接近能量阈值：{best_energy_row['pose']} "
            f"(E={best_energy_row['binding_energy']:.2f}, diff={best_energy_row['binding_energy_diff']:.3f}) "
            f"[来源: {best_energy_row['__source__']}]"
        )
        print(
            f"  flag_d1 命中 {int(sub['flag_d1_hit'].sum())}，"
            f"flag_c2o {int(sub['flag_c2o_c1_hit'].sum())}，"
            f"flag_angle {int(sub['flag_angle_Glu_hit'].sum())}"
        )
        print("  total_diff 最小的前 5 个 pose：")
        cols = [
            "pose",
            "binding_energy",
            "binding_energy_diff",
            "d1",
            "d1_diff",
            "d_C2O_C1",
            "d_C2O_C1_diff",
            "angle_Glu",
            "angle_Glu_diff",
            "total_diff",
            "__source__",
        ]
        print(sub.nsmallest(5, "total_diff")[cols].to_string(index=False))


if __name__ == "__main__":
    main()

