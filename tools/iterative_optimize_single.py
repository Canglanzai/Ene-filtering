#!/usr/bin/env python3
"""
Iterative docking + reference pose refinement for a single receptor.

Workflow (per iteration):
1. Run `scripts/run_glcnac2_for_receptor.sh` with current working env.
2. Inspect `first_dock_metrics.csv` to see if any pose meets all four hard conditions.
3. If not, select the pose closest to the first failing condition, convert it to a reference pose,
   update the env (REFERENCE_LIGAND + MAP_CENTER_*), and repeat.

Notes
-----
- This script does not attempt to rotate/reshape the ligand; the chosen pose is promoted as the new
  reference pose (rigid-body move). Further geometric optimisation can be added later.
- Designed to be run receptor-by-receptor. A higher level wrapper can iterate over all receptors.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import subprocess
import uuid
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterable, Mapping, Optional, Tuple

import pandas as pd

# Allow importing helpers from filter_glcnac2.py
SCRIPT_ROOT = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_ROOT.parent
import sys

sys.path.append(str(SCRIPT_ROOT))
from filter_glcnac2 import (  # type: ignore  # pylint: disable=wrong-import-position
    BASE_SCORE_MAX,
    ENERGY_THRESHOLD,
    SCORE_SCALE,
    load_env,
    score_binding_energy,
)
from refine_reference_pose import refine_reference_pose  # type: ignore  # pylint: disable=wrong-import-position


# --------------------------------------------------------------------------- #
# Utility data structures

class DockingError(RuntimeError):
    """Raised when AutoDock-GPU fails even after retries."""

    def __init__(self, attempt_dir: Path, stage: str, stdout: str, stderr: str):
        self.attempt_dir = attempt_dir
        self.stage = stage
        self.stdout = stdout
        self.stderr = stderr
        super().__init__(
            f"Docking failed during {stage} for attempt directory {attempt_dir}."
        )


HARD_CONDITIONS = [
    ("flag_d1", "d1", 3.5, lambda row: row["flag_d1"] >= 1, lambda row: abs(row["d1"] - 3.0)),
    ("flag_c2o_c1", "d_C2O_C1", (2.5, 3.0), lambda row: row["flag_c2o_c1"] >= 1, lambda row: distance_to_interval(row["d_C2O_C1"], 2.5, 3.0)),
    ("flag_angle_Glu", "angle_Glu", (110.0, 170.0), lambda row: row["flag_angle_Glu"] >= 1, lambda row: distance_to_interval(row["angle_Glu"], 110.0, 170.0)),
    ("energy_flag", "binding_energy", -6.0, lambda row: row["energy_flag"] >= 1, lambda row: abs(row["binding_energy"] - (-7.0))),
]
FLAG_TO_METRIC = {
    "flag_d1": "d1",
    "flag_c2o_c1": "d_C2O_C1",
    "flag_angle_Glu": "angle_Glu",
    "energy_flag": "binding_energy",
}
DEFAULT_DRIFT_D1_THRESHOLD = 6.0
DEFAULT_REDOCK_RETRIES = 2
DRIFT_LOG_FILENAME = "drift_attempts.jsonl"
DOCKING_FAIL_LOG_FILENAME = "docking_failures.jsonl"
GEOM_D1_MAX = 6.0
GEOM_C2O_C1_MIN = 2.0
GEOM_ANGLE_GLU_MIN = 80.0
HIT_LOG_FILENAME = "hit_summary.jsonl"
HIT_FLAGS = ["flag_d1", "flag_c2o_c1", "flag_angle_Glu", "energy_flag", "hb_flag"]
TARGET_RANGES = {
    "d1": (2.8, 3.5),
    "d_C2O_C1": (2.5, 3.0),
    "angle_Glu": (110.0, 170.0),
}
METRIC_KEYS = ("d1", "d_C2O_C1", "angle_Glu", "binding_energy")
METRIC_WEIGHTS = {metric: 1.0 for metric in METRIC_KEYS}
SCORE_MAX = BASE_SCORE_MAX * SCORE_SCALE
SCORE_LOCK_EPS = 5e-3 * SCORE_SCALE
SCORE_IMPROVEMENT_EPS = 5e-2 * SCORE_SCALE
TOTAL_DIFF_IMPROVEMENT_EPS = 0.1
HISTORY_POOL_DIRNAME = "reference_pool"
HISTORY_POOL_JSON = "pool.json"
HISTORY_POOL_PER_ATTEMPT_LIMIT = 10
HISTORY_POOL_GLOBAL_LIMIT = 50
VALIDATION_RUNS = 2
VALIDATION_NRUN = 6
VALIDATION_IMPROVEMENT_EPS = 0.2  # legacy threshold, superseded by TOTAL_DIFF_IMPROVEMENT_EPS


def distance_to_interval(value: float, lo: float, hi: float) -> float:
    if value < lo:
        return lo - value
    if value > hi:
        return value - hi
    return 0.0


def value_or_nan(raw: object) -> float:
    try:
        return float(raw)
    except (TypeError, ValueError):
        return float("nan")


def compute_metric_score(metric: str, raw_value: object) -> float:
    value = value_or_nan(raw_value)
    if math.isnan(value):
        return 0.0
    if metric == "binding_energy":
        return score_binding_energy(value)
    lo, hi = TARGET_RANGES[metric]
    if lo <= value <= hi:
        return SCORE_MAX
    # 线性衰减：越靠近区间，分数越接近 1
    nearest = lo if value < lo else hi
    diff = abs(value - nearest)
    width = (hi - lo) / 2.0
    scale = width if width > 0 else 1.0
    base = max(0.0, 1.0 - diff / scale)
    return base * SCORE_SCALE


def compute_metric_scores(values: Mapping[str, Any]) -> Dict[str, float]:
    return {metric: compute_metric_score(metric, values.get(metric)) for metric in METRIC_KEYS}


def total_score_from_scores(scores: Mapping[str, float]) -> Tuple[float, int]:
    total = float(sum(scores.get(metric, 0.0) for metric in METRIC_KEYS))
    hit_count = sum(1 for metric in METRIC_KEYS if scores.get(metric, 0.0) >= SCORE_MAX - SCORE_LOCK_EPS)
    return total, hit_count


def annotate_scores(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        for metric in METRIC_KEYS:
            df[f"{metric}_score"] = pd.Series(dtype=float)
        df["_total_score"] = pd.Series(dtype=float)
        df["_hit_count"] = pd.Series(dtype=int)
        return df
    for metric in METRIC_KEYS:
        df[f"{metric}_score"] = df.apply(lambda row: compute_metric_score(metric, row.get(metric, float("nan"))), axis=1)
    score_cols = [f"{metric}_score" for metric in METRIC_KEYS]
    df["_total_score"] = df[score_cols].sum(axis=1)
    df["_hit_count"] = df[score_cols].ge(SCORE_MAX - SCORE_LOCK_EPS).sum(axis=1)
    return df


def row_passes_geometry(row: pd.Series) -> bool:
    d1 = value_or_nan(row.get("d1"))
    d_c2o = value_or_nan(row.get("d_C2O_C1"))
    angle = value_or_nan(row.get("angle_Glu"))
    if math.isnan(d1) or math.isnan(d_c2o) or math.isnan(angle):
        return False
    if d1 > GEOM_D1_MAX:
        return False
    if d_c2o < GEOM_C2O_C1_MIN:
        return False
    if angle < GEOM_ANGLE_GLU_MIN:
        return False
    return True


def within_target_range(value: float, metric: str) -> bool:
    if math.isnan(value):
        return False
    lo, hi = TARGET_RANGES[metric]
    return lo <= value <= hi


def safe_float(value: object) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return float("nan")


def passes_hard_filters(row: pd.Series) -> bool:
    d1 = safe_float(row.get("d1"))
    d_c2o = safe_float(row.get("d_C2O_C1"))
    angle = safe_float(row.get("angle_Glu"))
    if not math.isnan(d1) and d1 > GEOM_D1_MAX:
        return False
    if not math.isnan(d_c2o) and d_c2o < GEOM_C2O_C1_MIN:
        return False
    if not math.isnan(angle) and angle < GEOM_ANGLE_GLU_MIN:
        return False
    return True


def log_attempt_hits(log_path: Path, attempt: int, df: pd.DataFrame) -> None:
    hit_entry = {
        "attempt": attempt,
        "poses": int(len(df)),
        "flag_d1_hits": int((df.get("flag_d1", pd.Series(dtype=float)) >= 1).sum()),
        "flag_c2o_c1_hits": int((df.get("flag_c2o_c1", pd.Series(dtype=float)) >= 1).sum()),
        "flag_angle_Glu_hits": int((df.get("flag_angle_Glu", pd.Series(dtype=float)) >= 1).sum()),
        "energy_flag_hits": int((df.get("energy_flag", pd.Series(dtype=float)) >= 1).sum()),
        "hb_flag_hits": int((df.get("hb_flag", pd.Series(dtype=float)) >= 1).sum()),
    }
    with log_path.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(hit_entry, ensure_ascii=False) + "\n")


def compute_total_diff(row: pd.Series) -> float:
    total = 0.0
    for metric, weight in METRIC_WEIGHTS.items():
        value = value_or_nan(row.get(metric))
        diff = metric_diff_from_value(metric, value)
        if math.isnan(diff):
            diff = 99.0
        total += weight * diff
    return total


def metric_diff_from_value(metric: str, value: float) -> float:
    if math.isnan(value):
        return float("nan")
    if metric == "d1":
        lo, hi = TARGET_RANGES["d1"]
        return distance_to_interval(value, lo, hi)
    if metric == "d_C2O_C1":
        lo, hi = TARGET_RANGES["d_C2O_C1"]
        return distance_to_interval(value, lo, hi)
    if metric == "angle_Glu":
        lo, hi = TARGET_RANGES["angle_Glu"]
        return distance_to_interval(value, lo, hi)
    if metric == "binding_energy":
        return 0.0 if value <= ENERGY_THRESHOLD else value - ENERGY_THRESHOLD
    return float("nan")


# --------------------------------------------------------------------------- #
# 历史姿势池
# --------------------------------------------------------------------------- #


@dataclass
class PoolEntry:
    pool_id: str
    pose_name: str
    pdbqt_path: str
    metrics: Dict[str, float]
    flags: Dict[str, int]
    scores: Dict[str, float]
    hit_count: int
    total_score: float
    total_diff: float
    priority: int
    source_attempt: int
    source_pose: str


def pool_entry_to_dict(entry: PoolEntry) -> Dict[str, Any]:
    return {
        "pool_id": entry.pool_id,
        "pose_name": entry.pose_name,
        "pdbqt_path": entry.pdbqt_path,
        "metrics": entry.metrics,
        "flags": entry.flags,
        "scores": entry.scores,
        "hit_count": entry.hit_count,
        "total_score": entry.total_score,
        "total_diff": entry.total_diff,
        "priority": entry.priority,
        "source_attempt": entry.source_attempt,
        "source_pose": entry.source_pose,
    }


def pool_entry_from_dict(data: Dict[str, Any]) -> Optional[PoolEntry]:
    pdbqt_path = Path(data.get("pdbqt_path", ""))
    if not pdbqt_path.is_file():
        return None
    metrics = {k: float(v) for k, v in data.get("metrics", {}).items()}
    raw_scores = data.get("scores")
    if raw_scores:
        scores = {k: float(v) for k, v in raw_scores.items()}
    else:
        scores = compute_metric_scores(metrics)
    total_score = float(data.get("total_score", sum(scores.values())))
    hit_count = int(data.get("hit_count", sum(1 for v in scores.values() if v >= SCORE_MAX - SCORE_LOCK_EPS)))
    return PoolEntry(
        pool_id=str(data.get("pool_id")),
        pose_name=str(data.get("pose_name")),
        pdbqt_path=str(pdbqt_path),
        metrics=metrics,
        flags={k: int(v) for k, v in data.get("flags", {}).items()},
        scores=scores,
        hit_count=hit_count,
        total_score=total_score,
        total_diff=float(data.get("total_diff", float("inf"))),
        priority=int(data.get("priority", 1)),
        source_attempt=int(data.get("source_attempt", -1)),
        source_pose=str(data.get("source_pose", "")),
    )


def load_history_pool(pool_dir: Path) -> list[PoolEntry]:
    entries: list[PoolEntry] = []
    json_path = pool_dir / HISTORY_POOL_JSON
    if not json_path.is_file():
        return entries
    try:
        data = json.loads(json_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError:
        return entries
    for item in data:
        entry = pool_entry_from_dict(item)
        if entry is not None:
            entries.append(entry)
    return entries


def save_history_pool(pool_dir: Path, entries: list[PoolEntry]) -> None:
    pool_dir.mkdir(parents=True, exist_ok=True)
    json_path = pool_dir / HISTORY_POOL_JSON
    payload = [pool_entry_to_dict(entry) for entry in entries]
    json_path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")


def next_unique_path(base: Path, stem: str, suffix: str) -> Path:
    candidate = base / f"{stem}{suffix}"
    idx = 1
    while candidate.exists():
        candidate = base / f"{stem}_{idx}{suffix}"
        idx += 1
    return candidate


def resolve_pose_path(
    pose: str,
    first_dock_dir: Path,
    attempt_dir: Path,
    receptor_name: str,
) -> Optional[Path]:
    pose_path = Path(pose)
    if not pose_path.is_absolute():
        pose_path = first_dock_dir / pose_path
    alt_paths: list[Path] = [pose_path]
    stem = pose_path.stem
    if stem.endswith("_best"):
        alt_paths.append(pose_path.with_name(stem[:-5] + ".pdbqt"))
    if stem.endswith("-best"):
        alt_paths.append(pose_path.with_name(stem[:-5] + ".pdbqt"))
    if stem.endswith("_1"):
        alt_paths.append(pose_path.with_name(stem[:-2] + ".pdbqt"))
    alt_paths.extend(attempt_dir.glob("*.pdbqt"))
    alt_paths.extend((attempt_dir / receptor_name / "round1").glob("*.pdbqt"))
    for alt in alt_paths:
        if alt.is_file():
            return alt
    return None


def update_history_pool(
    pool_dir: Path,
    entries: list[PoolEntry],
    df: pd.DataFrame,
    first_dock_dir: Path,
    attempt_dir: Path,
    receptor_name: str,
    attempt_idx: int,
) -> list[PoolEntry]:
    pool_dir.mkdir(parents=True, exist_ok=True)
    df_candidates = df.copy()
    if "_total_score" not in df_candidates.columns or "_hit_count" not in df_candidates.columns:
        df_candidates = annotate_scores(df_candidates)
    df_candidates["_total_diff"] = df_candidates.apply(compute_total_diff, axis=1)
    df_candidates["_priority"] = df_candidates.apply(lambda row: 0 if passes_hard_filters(row) else 1, axis=1)
    if "_hit_count" not in df_candidates.columns:
        df_candidates["_hit_count"] = (
            df_candidates[["flag_d1", "flag_c2o_c1", "flag_angle_Glu", "energy_flag"]]
            .fillna(0)
            .astype(float)
            .ge(1)
            .sum(axis=1)
            .astype(int)
        )

    passing = df_candidates[df_candidates["_priority"] == 0].sort_values(
        ["_hit_count", "_total_score"], ascending=[False, False]
    )
    if not passing.empty:
        selected = passing.head(HISTORY_POOL_PER_ATTEMPT_LIMIT)
    else:
        selected = df_candidates.sort_values(["_hit_count", "_total_score"], ascending=[False, False]).head(1)

    new_entries: list[PoolEntry] = entries.copy()
    for _, row in selected.iterrows():
        pose_name = str(row.get("pose", ""))
        if not pose_name:
            continue
        pose_path = resolve_pose_path(pose_name, first_dock_dir, attempt_dir, receptor_name)
        if pose_path is None:
            continue
        pool_id = uuid.uuid4().hex
        dest_stem = f"{attempt_idx:02d}_{pose_path.stem}"
        dest = next_unique_path(pool_dir, dest_stem, ".pdbqt")
        shutil.copy2(pose_path, dest)
        metrics = {
            "d1": value_or_nan(row.get("d1")),
            "d_C2O_C1": value_or_nan(row.get("d_C2O_C1")),
            "angle_Glu": value_or_nan(row.get("angle_Glu")),
            "binding_energy": value_or_nan(row.get("binding_energy")),
        }
        scores = {
            "d1": value_or_nan(row.get("d1_score")),
            "d_C2O_C1": value_or_nan(row.get("d_C2O_C1_score")),
            "angle_Glu": value_or_nan(row.get("angle_Glu_score")),
            "binding_energy": value_or_nan(row.get("binding_energy_score")),
        }
        flags = {}
        for flag in HIT_FLAGS:
            if flag not in row:
                continue
            val = row.get(flag, 0)
            if pd.isna(val):
                val = 0
            try:
                flags[flag] = int(val)
            except (TypeError, ValueError):
                flags[flag] = 0
        total_diff = compute_total_diff(row)
        priority = int(row.get("_priority", 1))
        hit_count = int(row.get("_hit_count", 0))
        total_score = float(row.get("_total_score", 0.0))
        entry = PoolEntry(
            pool_id=pool_id,
            pose_name=pose_name,
            pdbqt_path=str(dest),
            metrics=metrics,
            flags=flags,
            scores=scores,
            hit_count=hit_count,
            total_score=total_score,
            total_diff=total_diff,
            priority=priority,
            source_attempt=attempt_idx,
            source_pose=pose_name,
        )
        new_entries.append(entry)

    # 全局裁剪，优先保留优先级低的（priority=0）
    new_entries.sort(key=lambda item: (item.priority, -item.hit_count, -item.total_score, item.total_diff))
    if len(new_entries) > HISTORY_POOL_GLOBAL_LIMIT:
        keep = new_entries[:HISTORY_POOL_GLOBAL_LIMIT]
        remove = new_entries[HISTORY_POOL_GLOBAL_LIMIT:]
        for entry in remove:
            try:
                Path(entry.pdbqt_path).unlink(missing_ok=True)
            except OSError:
                pass
        new_entries = keep

    save_history_pool(pool_dir, new_entries)
    return new_entries


def remove_pool_entry(pool_dir: Path, entries: list[PoolEntry], pool_id: str) -> list[PoolEntry]:
    remaining: list[PoolEntry] = []
    for entry in entries:
        if entry.pool_id == pool_id:
            try:
                Path(entry.pdbqt_path).unlink(missing_ok=True)
            except OSError:
                pass
            continue
        remaining.append(entry)
    save_history_pool(pool_dir, remaining)
    return remaining


def select_from_pool(
    pool_entries: list[PoolEntry],
    blocked_ids: set[str],
) -> Optional[PoolEntry]:
    sorted_entries = sorted(
        pool_entries,
        key=lambda item: (
            item.priority,
            -item.hit_count,
            -item.total_score,
            item.total_diff,
        ),
    )
    fallback: Optional[PoolEntry] = None
    for entry in sorted_entries:
        if entry.pool_id in blocked_ids:
            continue
        if entry.priority == 0:
            return entry
        if fallback is None:
            fallback = entry
    return fallback


def validate_reference_pose(
    env_file: Path,
    attempt_dir: Path,
    receptor_name: str,
    original_hit_count: int,
    original_total_score: float,
    max_retries: int,
) -> tuple[bool, Optional[pd.DataFrame], Optional[Path]]:
    validate_dir = attempt_dir / "validate"
    try:
        metrics_path = run_docking(
            env_file=env_file,
            attempt_dir=validate_dir,
            receptor_name=receptor_name,
            runs=VALIDATION_RUNS,
            nrun=VALIDATION_NRUN,
            max_retries=max_retries,
        )
    except DockingError:
        return False, None, None
    df_val_raw = pd.read_csv(metrics_path)
    df_val = annotate_scores(df_val_raw.fillna(0))
    if df_val.empty:
        return False, df_val, metrics_path
    best_row = df_val.sort_values(["_hit_count", "_total_score"], ascending=[False, False]).iloc[0]
    best_hit_count = int(best_row["_hit_count"])
    best_total_score = float(best_row["_total_score"])
    if best_hit_count > original_hit_count:
        return True, df_val, metrics_path
    if best_total_score >= original_total_score + SCORE_IMPROVEMENT_EPS:
        return True, df_val, metrics_path
    return False, df_val, metrics_path

# --------------------------------------------------------------------------- #
# Lightweight PDBQT → PDB conversion
#

def pdbqt_to_pdb_lines(pdbqt_path: Path) -> Iterable[str]:
    """Yield PDB-format lines converted from a PDBQT file."""
    with pdbqt_path.open("r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith(("ATOM", "HETATM")):
                yield f"{line[:66]}          {line[77:].strip():>2}\n"


def write_reference_pose(src_pdbqt: Path, dest_pdb: Path) -> None:
    dest_pdb.parent.mkdir(parents=True, exist_ok=True)
    with dest_pdb.open("w", encoding="utf-8") as fh:
        for line in pdbqt_to_pdb_lines(src_pdbqt):
            fh.write(line)
        fh.write("END\n")


def compute_centroid_from_pdb(pdb_path: Path) -> tuple[float, float, float]:
    xs, ys, zs = [], [], []
    with pdb_path.open("r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            try:
                xs.append(float(line[30:38]))
                ys.append(float(line[38:46]))
                zs.append(float(line[46:54]))
            except ValueError:
                continue
    if not xs:
        return 0.0, 0.0, 0.0
    n = len(xs)
    return sum(xs) / n, sum(ys) / n, sum(zs) / n


# --------------------------------------------------------------------------- #
# Env manipulation helpers


def update_env_file(env_path: Path, updates: Dict[str, str]) -> None:
    """Update key=value pairs in an env file (preserving other lines)."""
    env_path.parent.mkdir(parents=True, exist_ok=True)
    lines = []
    seen = set()
    with env_path.open("r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if line.startswith("export "):
                body = line[len("export ") :]
            else:
                lines.append(line)
                continue
            if "=" not in body:
                lines.append(line)
                continue
            key, _ = body.split("=", 1)
            key = key.strip()
            if key in updates:
                lines.append(f'export {key}="{updates[key]}"')
                seen.add(key)
            else:
                lines.append(line)
    for key, value in updates.items():
        if key not in seen:
            lines.append(f'export {key}="{value}"')
    with env_path.open("w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")


# --------------------------------------------------------------------------- #
# Iterative optimisation logic


@dataclass
class IterationResult:
    attempt: int
    selected_pose: Optional[str]
    condition_passed: bool
    failing_condition: Optional[str]
    notes: str


def record_result(summary: list[IterationResult], result: IterationResult) -> None:
    summary.append(result)
    status = "PASS" if result.condition_passed else "UPDATE"
    print(f"[{status}] attempt={result.attempt} {result.notes}", flush=True)


def run_docking(
    env_file: Path,
    attempt_dir: Path,
    receptor_name: str,
    runs: int,
    nrun: int,
    max_retries: int,
) -> Path:
    last_stdout = ""
    last_stderr = ""
    last_stage = "unknown"
    for retry in range(max_retries + 1):
        if attempt_dir.exists() and retry > 0:
            shutil.rmtree(attempt_dir)
        attempt_dir.mkdir(parents=True, exist_ok=True)
        cmd = [
            "bash",
            str(PROJECT_ROOT / "scripts" / "run_glcnac2_for_receptor.sh"),
            str(env_file),
        ]
        run_env = os.environ.copy()
        run_env["RESULT_ROOT"] = str(attempt_dir)
        run_env["RUNS"] = str(runs)
        run_env["NRUN"] = str(nrun)
        proc = subprocess.run(cmd, env=run_env, capture_output=True, text=True)
        if proc.returncode != 0:
            last_stage = "autodock_gpu"
            last_stdout = proc.stdout
            last_stderr = proc.stderr
            if retry < max_retries:
                continue
            raise DockingError(attempt_dir, last_stage, last_stdout, last_stderr)

        receptor_dir = attempt_dir / receptor_name
        round_dir = receptor_dir / "round1"
        first_dock_dir = round_dir / "first_dock"
        metrics_path = round_dir / "first_dock_metrics.csv"
        metrics_path.parent.mkdir(parents=True, exist_ok=True)
        filter_cmd = [
            "python3",
            str(PROJECT_ROOT / "tools" / "filter_glcnac2.py"),
            "--env",
            str(env_file),
            "--indir",
            str(first_dock_dir),
            "--out",
            str(metrics_path),
        ]
        proc_filter = subprocess.run(filter_cmd, capture_output=True, text=True)
        if proc_filter.returncode == 0:
            return metrics_path

        last_stage = "filter_glcnac2"
        last_stdout = proc_filter.stdout
        last_stderr = proc_filter.stderr
        if retry < max_retries:
            continue
        raise DockingError(attempt_dir, last_stage, last_stdout, last_stderr)

    raise DockingError(attempt_dir, last_stage, last_stdout, last_stderr)


def locate_metrics(attempt_dir: Path, receptor_name: str) -> Path:
    metrics = attempt_dir / receptor_name / "round1" / "first_dock_metrics.csv"
    if not metrics.is_file():
        raise FileNotFoundError(f"Expected metrics not found: {metrics}")
    return metrics


def any_pose_satisfies_all(df: pd.DataFrame) -> bool:
    required_flags = ["flag_d1", "flag_c2o_c1", "flag_angle_Glu", "energy_flag"]
    return ((df[required_flags] >= 1).all(axis=1)).any()


def select_best_row(df: pd.DataFrame, blocked_poses: set[str]) -> Optional[pd.Series]:
    df_sorted = df.copy()
    if "_hit_count" not in df_sorted.columns or "_total_score" not in df_sorted.columns:
        df_sorted = annotate_scores(df_sorted)
    if "_total_diff" not in df_sorted.columns:
        df_sorted["_total_diff"] = df_sorted.apply(compute_total_diff, axis=1)
    df_sorted = df_sorted.sort_values(
        ["_hit_count", "_total_score", "_total_diff"],
        ascending=[False, False, True],
        kind="mergesort",
    )

    for _, row in df_sorted.iterrows():
        pose_name = str(row.get("pose", ""))
        if pose_name in blocked_poses:
            continue
        if row_passes_geometry(row):
            return row

    for _, row in df_sorted.iterrows():
        pose_name = str(row.get("pose", ""))
        if pose_name in blocked_poses:
            continue
        return row

    return None


def prepare_reference_inputs(
    row: pd.Series,
    first_dock_dir: Path,
    attempt_dir: Path,
    receptor_name: str,
    ref_dir: Path,
    receptor_env_copy: Path,
) -> Tuple[Optional[Path], Optional[Path], Optional[str]]:
    pose_rel = str(row["pose"])
    pose_path = Path(pose_rel)
    if not pose_path.is_absolute():
        pose_path = resolve_pose_path(pose_rel, first_dock_dir, attempt_dir, receptor_name)
    else:
        pose_path = pose_path if pose_path.is_file() else None
    if pose_path is None:
        return None, None, None
    valid_path = pose_path
    if valid_path is None:
        return None, None, None
    ref_dir.mkdir(parents=True, exist_ok=True)
    copied_pdbqt = ref_dir / valid_path.name
    if valid_path != copied_pdbqt:
        shutil.copy2(valid_path, copied_pdbqt)
    raw_pdb = ref_dir / (valid_path.stem + "_raw.pdb")
    write_reference_pose(valid_path, raw_pdb)
    refined_pdb = ref_dir / (valid_path.stem + "_refined.pdb")
    return raw_pdb, refined_pdb, valid_path.name


def iterative_optimize(
    site_env: Path,
    receptor_name: str,
    output_round_dir: Path,
    max_attempts: int,
    runs: int,
    nrun: int,
    max_redock_retries: int,
) -> list[IterationResult]:
    work_env = output_round_dir / "working_site.env"
    work_env.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(site_env, work_env)

    summary: list[IterationResult] = []
    env_history = [work_env.read_text(encoding="utf-8")]
    blocked_pose_names: set[str] = set()
    last_promoted_pose: Optional[str] = None
    drift_log_path = output_round_dir / DRIFT_LOG_FILENAME
    drift_log_path.parent.mkdir(parents=True, exist_ok=True)
    docking_fail_log_path = output_round_dir / DOCKING_FAIL_LOG_FILENAME
    docking_fail_log_path.parent.mkdir(parents=True, exist_ok=True)
    hit_log_path = output_round_dir / HIT_LOG_FILENAME
    if hit_log_path.exists():
        hit_log_path.unlink()
    hit_log_path.parent.mkdir(parents=True, exist_ok=True)

    pool_dir = output_round_dir / HISTORY_POOL_DIRNAME
    pool_entries = load_history_pool(pool_dir)
    blocked_pool_ids: set[str] = set()
    last_promoted_pool_id: Optional[str] = None
    best_metric_scores = {metric: 0.0 for metric in METRIC_KEYS}
    best_total_score = 0.0
    locked_metrics: set[str] = set()
    for entry in pool_entries:
        best_total_score = max(best_total_score, entry.total_score)
        for metric in METRIC_KEYS:
            best_metric_scores[metric] = max(best_metric_scores[metric], entry.scores.get(metric, 0.0))
    for metric, score in best_metric_scores.items():
        if score >= SCORE_MAX - SCORE_LOCK_EPS:
            locked_metrics.add(metric)

    for attempt in range(1, max_attempts + 1):
        attempt_dir = output_round_dir / f"attempt{attempt:02d}"
        try:
            metrics_path = run_docking(
                work_env,
                attempt_dir,
                receptor_name,
                runs=runs,
                nrun=nrun,
                max_retries=max_redock_retries,
            )
        except DockingError as exc:
            log_entry = {
                "attempt": attempt,
                "attempt_dir": str(exc.attempt_dir),
                "stage": exc.stage,
                "stdout": exc.stdout,
                "stderr": exc.stderr,
            }
            with docking_fail_log_path.open("a", encoding="utf-8") as fh:
                fh.write(json.dumps(log_entry, ensure_ascii=False) + "\n")
            record_result(
                summary,
                IterationResult(
                    attempt=attempt,
                    selected_pose=None,
                    condition_passed=False,
                    failing_condition="docking_failed",
                    notes=(
                        f"AutoDock-GPU 崩溃（阶段={exc.stage}），已写入 docking_failures.jsonl，跳过该轮。"
                    ),
                ),
            )
            continue

        round1_dir = metrics_path.parent
        first_dock_dir = round1_dir / "first_dock"
        ref_dir = output_round_dir / "ref_candidates" / f"attempt{attempt:02d}"

        df_raw = pd.read_csv(metrics_path)
        df_scored = annotate_scores(df_raw.copy())
        if "_flag_sum" not in df_scored.columns:
            df_scored["_flag_sum"] = df_scored["_hit_count"]
        else:
            df_scored["_flag_sum"] = df_scored["_flag_sum"].fillna(df_scored["_hit_count"]).astype(int)
        df_hits = df_scored.fillna(0)

        hit_entry = {"attempt": attempt, "poses": int(len(df_scored))}
        for flag in HIT_FLAGS:
            if flag in df_hits.columns:
                hit_entry[f"{flag}_hits"] = int((df_hits[flag] >= 1).sum())
            else:
                hit_entry[f"{flag}_hits"] = 0
        with hit_log_path.open("a", encoding="utf-8") as fh:
            fh.write(json.dumps(hit_entry, ensure_ascii=False) + "\n")

        pool_entries = update_history_pool(
            pool_dir=pool_dir,
            entries=pool_entries,
            df=df_scored,
            first_dock_dir=first_dock_dir,
            attempt_dir=attempt_dir,
            receptor_name=receptor_name,
            attempt_idx=attempt,
        )

        d1_series = pd.to_numeric(df_scored.get("d1"), errors="coerce")
        d1_min = float(d1_series.min(skipna=True)) if not d1_series.isna().all() else float("nan")
        if len(env_history) > 1 and (math.isnan(d1_min) or d1_min > DEFAULT_DRIFT_D1_THRESHOLD):
            d1_median = float(d1_series.median(skipna=True)) if not d1_series.isna().all() else float("nan")
            d1_max = float(d1_series.max(skipna=True)) if not d1_series.isna().all() else float("nan")
            blocked_pose = last_promoted_pose
            blocked_pool_id = last_promoted_pool_id
            if len(env_history) > 1:
                env_history.pop()
                work_env.write_text(env_history[-1], encoding="utf-8")
            if blocked_pose:
                blocked_pose_names.add(blocked_pose)
            if blocked_pool_id:
                blocked_pool_ids.add(blocked_pool_id)
                pool_entries = remove_pool_entry(pool_dir, pool_entries, blocked_pool_id)
            log_entry = {
                "attempt": attempt,
                "d1_min": d1_min,
                "d1_median": d1_median,
                "d1_max": d1_max,
                "blocked_pose": blocked_pose,
                "action": "reverted_env" if len(env_history) >= 1 else "no_revert",
            }
            with drift_log_path.open("a", encoding="utf-8") as fh:
                fh.write(json.dumps(log_entry, ensure_ascii=False) + "\n")
            record_result(
                summary,
                IterationResult(
                    attempt=attempt,
                    selected_pose=blocked_pose,
                    condition_passed=False,
                    failing_condition="drift_detected",
                    notes=f"DRIFT: d1_min={d1_min:.3f}Å，撤销上一参考姿势并屏蔽 pose {blocked_pose or blocked_pool_id or '(unknown)'}",
                ),
            )
            last_promoted_pose = None
            last_promoted_pool_id = None
            continue

        if any_pose_satisfies_all(df_hits):
            record_result(
                summary,
                IterationResult(
                    attempt=attempt,
                    selected_pose=None,
                    condition_passed=True,
                    failing_condition=None,
                    notes="成功满足全部条件",
                ),
            )
            break

        failing_index = None
        for idx, (flag_key, _, _, check_fn, _) in enumerate(HARD_CONDITIONS):
            if not check_fn(df_hits.iloc[0]):  # quick check on first row
                if (df_hits[flag_key] >= 1).any():
                    continue
                failing_index = idx
                break
        if failing_index is None:
            # fallback：若数据包含 NaN 或异常，让能量条件作为默认
            failing_index = len(HARD_CONDITIONS) - 1

        selected_pool_entry = select_from_pool(pool_entries, blocked_pool_ids)
        best_row: Optional[pd.Series]
        if selected_pool_entry is not None:
            best_row = pd.Series(
                {
                    **selected_pool_entry.metrics,
                    **selected_pool_entry.flags,
                    "pose": selected_pool_entry.pdbqt_path,
                    "_pool_id": selected_pool_entry.pool_id,
                    "_hit_count": selected_pool_entry.hit_count,
                    "_total_score": selected_pool_entry.total_score,
                    "_total_diff": selected_pool_entry.total_diff,
                }
            )
        else:
            best_row = select_best_row(df_scored, blocked_pose_names)
        if best_row is None:
            record_result(
                summary,
                IterationResult(
                    attempt=attempt,
                    selected_pose=None,
                    condition_passed=False,
                    failing_condition=HARD_CONDITIONS[failing_index][0],
                    notes="未找到符合基础几何筛选的姿势，跳过晋升",
                ),
            )
            continue

        cond_name = HARD_CONDITIONS[failing_index][0]
        raw_pool_id = best_row.get("_pool_id")
        selected_pool_id = str(raw_pool_id) if raw_pool_id else None
        original_hit_count = int(best_row.get("_hit_count", best_row.get("_flag_sum", 0)))
        original_total_score = float(best_row.get("_total_score", 0.0))
        original_total_diff = float(best_row.get("_total_diff", compute_total_diff(best_row)))
        raw_pdb, refined_pdb, pose_used = prepare_reference_inputs(best_row, first_dock_dir, attempt_dir, receptor_name, ref_dir, work_env)
        if raw_pdb is None or refined_pdb is None:
            record_result(
                summary,
                IterationResult(
                    attempt=attempt,
                    selected_pose=None,
                    condition_passed=False,
                    failing_condition=cond_name,
                    notes=f"未找到可用的 pose 文件（尝试 {best_row['pose']}），跳过更新",
                ),
            )
            continue
        env_vars = load_env(work_env)
        receptor_path = Path(env_vars["REC"]).expanduser()
        metrics_refined = refine_reference_pose(work_env, receptor_path, raw_pdb, refined_pdb)
        candidate_metrics = {
            "d1": value_or_nan(metrics_refined.get("d1")),
            "d_C2O_C1": value_or_nan(metrics_refined.get("d_C2O_C1")),
            "angle_Glu": value_or_nan(metrics_refined.get("angle_Glu")),
            "binding_energy": value_or_nan(best_row.get("binding_energy")),
        }
        candidate_scores = compute_metric_scores(candidate_metrics)
        candidate_total_score, candidate_hit_count = total_score_from_scores(candidate_scores)
        violates_lock = any(
            metric in locked_metrics and candidate_scores.get(metric, 0.0) < SCORE_MAX - SCORE_LOCK_EPS
            for metric in METRIC_KEYS
        )
        if violates_lock:
            block_name = pose_used or str(best_row.get("pose", ""))
            if block_name:
                blocked_pose_names.add(block_name)
            if selected_pool_id:
                blocked_pool_ids.add(str(selected_pool_id))
                pool_entries = remove_pool_entry(pool_dir, pool_entries, str(selected_pool_id))
            record_result(
                summary,
                IterationResult(
                    attempt=attempt,
                    selected_pose=str(best_row.get("pose", "")),
                    condition_passed=False,
                    failing_condition=cond_name,
                    notes="调优失败：锁定指标被破坏，跳过更新",
                ),
            )
            last_promoted_pose = None
            last_promoted_pool_id = None
            continue

        cx, cy, cz = compute_centroid_from_pdb(refined_pdb)
        update_env_file(
            work_env,
            {
                "REFERENCE_LIGAND": str(refined_pdb),
                "MAP_CENTER_X": f"{cx:.3f}",
                "MAP_CENTER_Y": f"{cy:.3f}",
                "MAP_CENTER_Z": f"{cz:.3f}",
            },
        )
        new_env_text = work_env.read_text(encoding="utf-8")

        is_valid, df_validate, _ = validate_reference_pose(
            env_file=work_env,
            attempt_dir=attempt_dir,
            receptor_name=receptor_name,
            original_hit_count=original_hit_count,
            original_total_score=original_total_score,
            max_retries=max_redock_retries,
        )
        if not is_valid:
            work_env.write_text(env_history[-1], encoding="utf-8")
            if selected_pool_id:
                blocked_pool_ids.add(selected_pool_id)
                pool_entries = remove_pool_entry(pool_dir, pool_entries, selected_pool_id)
            else:
                blocked_pose_names.add(str(best_row.get("pose", "")))
            record_result(
                summary,
                IterationResult(
                    attempt=attempt,
                    selected_pose=str(best_row.get("pose", "")),
                    condition_passed=False,
                    failing_condition=cond_name,
                    notes="验证重对接未见改善，回滚参考姿势。",
                ),
            )
            last_promoted_pose = None
            last_promoted_pool_id = None
            continue

        env_history.append(new_env_text)
        last_promoted_pose = str(pose_used or best_row.get("pose", ""))
        last_promoted_pool_id = selected_pool_id
        final_metrics = candidate_metrics
        if df_validate is not None and not df_validate.empty:
            validate_row = df_validate.sort_values(["_hit_count", "_total_score"], ascending=[False, False]).iloc[0]
            final_metrics = {
                "d1": value_or_nan(validate_row.get("d1")),
                "d_C2O_C1": value_or_nan(validate_row.get("d_C2O_C1")),
                "angle_Glu": value_or_nan(validate_row.get("angle_Glu")),
                "binding_energy": value_or_nan(validate_row.get("binding_energy")),
            }
        final_scores = compute_metric_scores(final_metrics)
        final_total_score, final_hit_count = total_score_from_scores(final_scores)
        violates_lock_final = any(
            metric in locked_metrics and final_scores.get(metric, 0.0) < SCORE_MAX - SCORE_LOCK_EPS
            for metric in METRIC_KEYS
        )
        improvement_metrics = [
            metric
            for metric in METRIC_KEYS
            if final_scores.get(metric, 0.0) > best_metric_scores.get(metric, 0.0) + SCORE_IMPROVEMENT_EPS
        ]
        improvement_detected = (
            final_hit_count > original_hit_count
            or final_total_score >= original_total_score + SCORE_IMPROVEMENT_EPS
            or bool(improvement_metrics)
        )
        if violates_lock_final or not improvement_detected:
            work_env.write_text(env_history[-1], encoding="utf-8")
            if selected_pool_id:
                blocked_pool_ids.add(selected_pool_id)
                pool_entries = remove_pool_entry(pool_dir, pool_entries, selected_pool_id)
            else:
                blocked_pose_names.add(str(best_row.get("pose", "")))
            reason = "锁定指标被破坏" if violates_lock_final else "评分未出现改进"
            record_result(
                summary,
                IterationResult(
                    attempt=attempt,
                    selected_pose=str(best_row.get("pose", "")),
                    condition_passed=False,
                    failing_condition=cond_name,
                    notes=f"调优失败：{reason}，回滚参考姿势。",
                ),
            )
            last_promoted_pose = None
            last_promoted_pool_id = None
            continue

        for metric in METRIC_KEYS:
            best_metric_scores[metric] = max(best_metric_scores[metric], final_scores.get(metric, 0.0))
            if best_metric_scores[metric] >= SCORE_MAX - SCORE_LOCK_EPS:
                locked_metrics.add(metric)

        best_total_score = max(best_total_score, final_total_score)
        improved_list = ", ".join(improvement_metrics) if improvement_metrics else "无"
        locked_list = ", ".join(sorted(locked_metrics)) if locked_metrics else "无"
        notes = (
            f"条件 {cond_name} 未满足，使用 pose={pose_used or best_row['pose']} "
            f"更新参考姿势 -> {refined_pdb.name}；改进指标: {improved_list}；锁定指标: {locked_list}；"
            f"新得分={final_total_score:.2f} (命中数={final_hit_count})"
        )
        record_result(
            summary,
            IterationResult(
                attempt=attempt,
                selected_pose=str(best_row.get("pose")),
                condition_passed=False,
                failing_condition=cond_name,
                notes=notes,
            ),
        )

    return summary


# --------------------------------------------------------------------------- #
# CLI


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Iteratively optimise docking for a single receptor.")
    parser.add_argument("--site-env", required=True, type=Path, help="Path to site .env file.")
    parser.add_argument("--receptor-name", required=False, help="Override receptor name (defaults to site env REC basename).")
    parser.add_argument("--output-root", type=Path, default=PROJECT_ROOT / "results" / "Hex_GlcNAc2", help="Root directory for outputs.")
    parser.add_argument("--round", type=str, default=None, help="Round identifier (e.g. round1). If omitted, auto-increment.")
    parser.add_argument("--max-attempts", type=int, default=20)
    parser.add_argument("--runs", type=int, default=5, help="RUNS value per attempt.")
    parser.add_argument("--nrun", type=int, default=12, help="NRUN value per attempt.")
    parser.add_argument("--summary-json", type=Path, default=None, help="Optional path to write summary JSON.")
    parser.add_argument(
        "--redock-retries",
        type=int,
        default=DEFAULT_REDOCK_RETRIES,
        help="AutoDock-GPU 出错后的最大重新尝试次数。",
    )
    return parser.parse_args()


def determine_receptor_name(env_path: Path, override: Optional[str]) -> str:
    if override:
        return override
    env_vars = load_env(env_path)
    rec = env_vars.get("REC")
    if rec:
        return Path(rec).stem
    raise SystemExit("无法从 env 中推断受体名称，请使用 --receptor-name 指定。")


def determine_round_dir(output_root: Path, receptor_name: str, round_name: Optional[str]) -> Path:
    receptor_dir = output_root / receptor_name
    receptor_dir.mkdir(parents=True, exist_ok=True)
    if round_name:
        round_dir = receptor_dir / round_name
        round_dir.mkdir(parents=True, exist_ok=True)
        return round_dir
    # auto-increment
    idx = 1
    while True:
        candidate = receptor_dir / f"round{idx}"
        if not candidate.exists():
            candidate.mkdir(parents=True, exist_ok=True)
            return candidate
        idx += 1


def main() -> None:
    args = parse_args()
    receptor_name = determine_receptor_name(args.site_env, args.receptor_name)
    round_dir = determine_round_dir(args.output_root, receptor_name, args.round)

    print(f"[INFO] 受体 {receptor_name} -> 输出目录 {round_dir}")
    summary = iterative_optimize(
        site_env=args.site_env,
        receptor_name=receptor_name,
        output_round_dir=round_dir,
        max_attempts=args.max_attempts,
        runs=args.runs,
        nrun=args.nrun,
        max_redock_retries=args.redock_retries,
    )

    if args.summary_json:
        data = [
            {
                "attempt": item.attempt,
                "selected_pose": item.selected_pose,
                "condition_passed": item.condition_passed,
                "failing_condition": item.failing_condition,
                "notes": item.notes,
            }
            for item in summary
        ]
        args.summary_json.parent.mkdir(parents=True, exist_ok=True)
        args.summary_json.write_text(json.dumps(data, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()

