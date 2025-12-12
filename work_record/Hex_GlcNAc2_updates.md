# Hex_GlcNAc2 迭代调优更新记录

> 用于记录 Hex_GlcNAc2 项目的脚本、流程与参数变化，方便后续查阅。

---

## 2025-11-30 —— 初版迭代脚本

- 核心流程确立：
  1. 运行 `run_glcnac2_for_receptor.sh` 批量对接；
  2. 解析 `first_dock_metrics.csv`，按单个条件逐步调优；
  3. 先后引入 `hit_summary.jsonl`、`drift_attempts.jsonl` 记录与回滚机制。
- 初始筛选阈值：`d1 2.8–3.5 Å`、`d_C2O_C1 2.5–3.0 Å`、`angle_Glu 110–170°`、 `binding_energy ≤ -6 kcal/mol`。

## 2025-11-30 —— 调优需求提出

- 正式提出“自动迭代调优参考姿势 + 网格中心”的需求，要求：
  - 每轮对接后按几何与能量指标筛选；
  - 自动更新 `.env` 中的 `REFERENCE_LIGAND` 和 `MAP_CENTER_*`；
  - 对 HaHex74 / mHaHex74 做重点分析，确认高能量问题；
  - 支持批量受体、自动化运行与统计导出。
- 在此基础上开始编写 `iterative_optimize_single.py` 与配套脚本。

## 2025-12-01 —— 历史姿势池与验证机制

- `iterative_optimize_single.py` 添加历史姿势池：
  - 自动保存每轮最优姿势，防止漂移导致好的候选被覆盖。
  - 引入验证重对接（短 RUNS/NRUN），验证失败则回滚环境与姿势。
- `filter_glcnac2.py` 修复缩进错误，确保角度、距离指标正常计算。

## 2025-12-03 —— 并行评分调优上线

- **核心脚本**：`tools/iterative_optimize_single.py`
  - 引入综合得分：`flag_sum`（命中指标数量）+ `total_diff`（四指标偏差之和）。
  - 历史姿势池改为按综合得分排序，优先保留命中多、偏差小的姿势。
  - `select_best_row` 不再按单条失败条件筛选，而是优先使用综合得分和历史池候选。
  - 验证阶段比较“验证后的综合得分 vs 原始姿势”来判断是否接受。
- **辅助脚本**：`tools/analyze_iter_trends.py`
  - 输出 CSV 表头改为带单位的格式，便于直接在 Excel 中浏览。
  - 生成的趋势图仍保存在 `results/Hex_GlcNAc2/all/`。
- **运行建议**：默认 `--max-attempts` 下调至 50，通常 30~40 次即可观察收敛情况。

## 2025-12-04 —— 规划中的迭代改进

- **调优逻辑**：加入“逐项锁定”机制与显式权重。某一指标显著改进或命中窗口时，将对应姿势存入历史池并优先保留，后续重点优化未达标指标。
- **趋势图改版**：距离与角度/能量拆分成两张图，并加上理想区间参考线（`d1`: 2.8/3.5 Å、`d_C2O_C1`: 2.5/3.0 Å、`angle_Glu`: 110/170°、`binding_energy`: -6 kcal/mol）。
- **输出目录**：在 `results/Hex_GlcNAc2/all/` 下按 `roundN/` 建立子目录，若 `roundN` 已存在则递增为 `roundN+1`，将当轮汇总 CSV 与趋势图集中保存。
- **env 校准/批量分析**：待新的 ColabFold 模型生成后，再统一解析 `.env` 并输出批量报告。
- **评分体系**：为四个指标计算 `0~4` 分；命中即满分并视为锁定，区间外按线性方式衰减至 ≈1 分。`collect_iter_metrics.py` 与 `analyze_iter_trends.py` 输出 `*_score`、`hit_count`、`total_score`，参考姿势按总分降序挑选，命中数量天然优先。
- **当前运行示例**：

  ```bash
  # 在项目根目录下执行批量迭代（限制 50 次尝试）
  cd ~/Ene-filtering
  bash scripts/run_iterative_batch.sh \
    --list-file receptor/List_Hex_GlcNAc2.txt \
    --round round_iter80 \
    --runs 5 \
    --nrun 12 \
    --max-attempts 50
  ```
- **自动监控**：新增 `tools/run_until_score.py`，可循环调用 batch 脚本并在 `total_score` ≥ 16 时自动停机（支持配置最大轮次、目标分值）。

  ```bash
  # 持续运行 batch 直到出现指定得分（这里目标 16 分，最多尝试 10 轮）
  cd ~/Ene-filtering
  python3 tools/run_until_score.py \
    --list-file receptor/List_Hex_GlcNAc2.txt \
    --round round_iter80 \
    --runs 5 \
    --nrun 12 \
    --max-attempts 50 \
    --target-score 16 \
    --max-rounds 10
  ```

  - `--target-score` 可自定义阈值，设为 0~16 间任意浮点数。
  - 若仅想查看执行命令，可追加 `--dry-run`。
  - 脚本每轮结束后仍会把 `*_top_hits.csv` 输出到 `results/Hex_GlcNAc2/all/round*/`，不会覆盖现有流程。

## 2025-12-08 —— 修正 GlcNAc2 配体 C1 索引

- 发现 `d_C2O_C1` 一直维持 1.17 Å，原因是 `filter_glcnac2.py` 默认把 `LIG_C1_INDEX` 指到了配体内部的共价键碳（模板索引 7）。
- 重新检查 `glcnac2_atom_index.csv` 与对接姿势后确认，糖苷键真正的 C1 对应模板索引 4；羰氧（索引 13）与其距离落在 2.5–3.0 Å，符合预期几何要求。
- 调整了默认索引：`LIG_C1_INDEX` → 4，并在模板里把索引 4 标记为“关键”原子，以保留兼容性；`LIG_O_LEAV_INDEX` 等保持不变。
- 影响：后续重新运行评分脚本会获得真实的 `d_C2O_C1` 数值（会随姿势变化而波动），旧数据仍保留 1.17 Å 的结果作为历史记录。

## 2025-12-11 —— 分数归一化、批量绘图与 run-until 加强

- 评分体系：所有 `*_score` 统一乘以 6.25，单项满分 25，总分上限 100；`filter_glcnac2.py`、`collect_iter_metrics.py`、`iterative_optimize_single.py` 一并调整锁定/改进阈值。
- 绘图脚本：`tools/analyze_iter_trends.py` 新增 `--per-receptor-plots`（默认关闭）、`--global-plots`（可指定 hist_kde / violin / ecdf / ridgeline）、`--series-limit`（默认 0，展示全部 attempt），图表说明集中于 `work_record/plot_catalog.txt`。
- 批量脚本：`scripts/run_iterative_batch.sh` 支持 `--post-analyze {0|1}`、`--per-receptor-plots {0|1}`、`--global-plots LIST`，一次命令即可完成调优+自定义绘图。
- 循环调优：`tools/run_until_score.py` 增加 `--target-count`（示例：需出现 ≥10 个 100 分姿势才停止）并透传绘图参数。
- 示例 1（单轮调优 + 指定全局图）：

  ```bash
  cd ~/Ene-filtering
  bash scripts/run_iterative_batch.sh \
    --list-file receptor/List_Hex_GlcNAc2.txt \
    --round round_iter80 \
    --runs 5 \
    --nrun 12 \
    --max-attempts 50 \
    --post-analyze 1 \
    --per-receptor-plots 0 \
    --global-plots hist_kde,ecdf,violin,ridgeline
  ```

- 示例 2（循环直到出现 10 个 100 分姿势，仅输出直方图+ECDF）：

  ```bash
  cd ~/Ene-filtering
  python3 tools/run_until_score.py \
    --round round_iter80 \
    --list-file receptor/List_Hex_GlcNAc2.txt \
    --runs 5 \
    --nrun 12 \
    --max-attempts 50 \
    --target-score 100 \
    --target-count 10 \
    --post-analyze 1 \
    --per-receptor-plots 0 \
    --global-plots hist_kde,ecdf
  ```

---

> 备注：时间节点按功能上线顺序记录，如需更精确的日期或提交详情，可查阅 Git 历史或运行日志。欢迎持续补充。
