#!/usr/bin/env python3
"""
Scoring utilities for the second-stage GlcNAc-oxazoline (G_O) docking.

This script parses AutoDock-GPU pose outputs, computes key geometrical metrics
required by the wet lab (ring-centre proximity, Asp/Glu distances, etc.), and
optionally filters the poses according to preset thresholds.
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import shutil
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Tuple


@dataclass
class Atom:
    idx: int
    name: str
    resn: str
    chain: str
    resi: str
    x: float
    y: float
    z: float


def load_env(env_path: Path) -> Dict[str, str]:
    result: Dict[str, str] = {}
    with env_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            if line.startswith("export "):
                line = line[len("export ") :]
            if "=" not in line:
                continue
            key, value = line.split("=", 1)
            result[key.strip()] = value.strip().strip('"').strip("'")
    return result


def load_pdbqt(path: Path) -> List[Atom]:
    atoms: List[Atom] = []
    with path.open("r", encoding="utf-8", errors="ignore") as fh:
        idx = 0
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            name = line[12:16].strip()
            resn = line[17:21].strip()
            chain = line[21:22]
            resi = line[22:26].strip()
            try:
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
            except ValueError:
                continue
            atoms.append(
                Atom(
                    idx=idx,
                    name=name,
                    resn=resn,
                    chain=chain,
                    resi=resi,
                    x=x,
                    y=y,
                    z=z,
                )
            )
            idx += 1
    return atoms


def distance(a: Atom, b: Atom | Tuple[float, float, float]) -> float:
    if isinstance(b, Atom):
        bx, by, bz = b.x, b.y, b.z
    else:
        bx, by, bz = b
    return math.sqrt((a.x - bx) ** 2 + (a.y - by) ** 2 + (a.z - bz) ** 2)


def angle(a: Atom, b: Tuple[float, float, float], c: Atom) -> float:
    bx, by, bz = b
    v1 = (a.x - bx, a.y - by, a.z - bz)
    v2 = (c.x - bx, c.y - by, c.z - bz)
    n1 = math.sqrt(sum(v * v for v in v1))
    n2 = math.sqrt(sum(v * v for v in v2))
    if n1 == 0 or n2 == 0:
        return float("nan")
    dot = max(-1.0, min(1.0, sum(v1[i] * v2[i] for i in range(3)) / (n1 * n2)))
    return math.degrees(math.acos(dot))


DEFAULT_RING_ATOMS = [1, 2, 3, 4, 6]  # indices in the G_O ligand (1-based)
DEFAULT_BRIDGE_O_INDEX = 3


CSV_FIELDS = [
    "id",
    "pose",
    "d_AspCenter",
    "d_GluO3",
    "d_GluRing",
    "angle_Glu",
    "occupy_flag",
    "asp_close_flag",
    "pass_flag",
    "ring_center_x",
    "ring_center_y",
    "ring_center_z",
]


def _get_atom_by_serial(atoms: Sequence[Atom], serial: int) -> Atom:
    idx = serial - 1
    if idx < 0 or idx >= len(atoms):
        raise ValueError(f"ligand index {serial} 超出范围 (1-{len(atoms)})")
    return atoms[idx]


def _collect_residue_atoms(
    receptor_atoms: Sequence[Atom],
    chain: str,
    resi: str,
    names: Sequence[str],
) -> List[Atom]:
    if not chain or not resi:
        return []
    selected = [
        atom for atom in receptor_atoms if atom.chain == chain and atom.resi == resi
    ]
    filtered = [atom for atom in selected if atom.name in names]
    return filtered or selected


def compute_ring_center(ligand_atoms: Sequence[Atom], serials: Sequence[int]) -> Tuple[float, float, float]:
    coords = []
    for serial in serials:
        atom = _get_atom_by_serial(ligand_atoms, serial)
        coords.append((atom.x, atom.y, atom.z))
    if not coords:
        raise ValueError("未能根据给定索引找到任何环原子")
    sx = sum(p[0] for p in coords)
    sy = sum(p[1] for p in coords)
    sz = sum(p[2] for p in coords)
    n = len(coords)
    return sx / n, sy / n, sz / n


def write_rows(rows: Iterable[Dict[str, object]], out_path: Path) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=CSV_FIELDS)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def main() -> None:
    parser = argparse.ArgumentParser(description="Score G_O docking poses (second-stage).")
    parser.add_argument("--env", required=True, help="路径：位点配置 env 文件")
    parser.add_argument("--indir", required=True, help="输入目录：包含 AutoDock 生成的 *.pdbqt")
    parser.add_argument("--out", required=True, help="输出 CSV（全量指标）")
    parser.add_argument("--filtered", help="输出 CSV（筛选后）")
    parser.add_argument("--filtered-dir", help="若提供，则复制筛选后的 PDBQT 到该目录")
    parser.add_argument("--asp-max", type=float, default=4.0, help="Asp-环中心距离阈值 (Å)")
    parser.add_argument("--glu-o3-min", type=float, default=2.3, help="Glu-O3 距离下限 (Å)")
    parser.add_argument("--glu-o3-max", type=float, default=3.5, help="Glu-O3 距离上限 (Å)")
    parser.add_argument("--glu-ring-max", type=float, default=4.5, help="Glu-环原子最小距离阈值 (Å)")
    parser.add_argument("--angle-min", type=float, default=150.0, help="Glu-O3-环中心夹角下限 (°)")
    args = parser.parse_args()

    env_path = Path(args.env).expanduser()
    indir = Path(args.indir).expanduser()
    if not env_path.is_file():
        raise SystemExit(f"[ERR] env 文件不存在: {env_path}")
    if not indir.is_dir():
        raise SystemExit(f"[ERR] 对接目录不存在: {indir}")

    env = load_env(env_path)
    rec_path = Path(env.get("REC", "")).expanduser()
    if not rec_path.is_file() and "ene_filtering" in str(rec_path):
        alt = Path(str(rec_path).replace("ene_filtering", "Ene-filtering"))
        if alt.is_file():
            rec_path = alt
    if not rec_path.is_file():
        raise SystemExit(f"[ERR] 受体文件不存在 (REC): {rec_path}")

    receptor_atoms = load_pdbqt(rec_path)
    pose_files = sorted(indir.glob("*.pdbqt"))
    if not pose_files:
        raise SystemExit(f"[WARN] 未在 {indir} 找到 .pdbqt 文件")

    cat_chain = env.get("CAT_CHAIN", "")
    cat_resi = env.get("CAT_GLU_RESI", "")
    asp_chain = env.get("ASP_CHAIN") or env.get("HB_CHAIN", "")
    asp_resi = env.get("ASP_RESI") or env.get("HB_RES_RESI", "")

    glu_atoms = _collect_residue_atoms(receptor_atoms, cat_chain, cat_resi, ("OE1", "OE2", "OD1", "OD2", "O"))
    asp_atoms = _collect_residue_atoms(receptor_atoms, asp_chain, asp_resi, ("OD1", "OD2", "OE1", "OE2", "O"))

    rows: List[Dict[str, object]] = []
    filtered_rows: List[Dict[str, object]] = []

    for pose_file in pose_files:
        ligand_atoms = load_pdbqt(pose_file)
        try:
            ring_center = compute_ring_center(ligand_atoms, DEFAULT_RING_ATOMS)
            bridge_o = _get_atom_by_serial(ligand_atoms, DEFAULT_BRIDGE_O_INDEX)
            ring_atoms = [_get_atom_by_serial(ligand_atoms, idx) for idx in (2, 4, 6)]
        except ValueError as exc:
            raise SystemExit(f"[ERR] {pose_file}: {exc}") from exc

        # Asp–ring centre distance
        if asp_atoms:
            d_asp_center = min(distance(atom, ring_center) for atom in asp_atoms)
        else:
            d_asp_center = float("nan")

        # Glu–O3 and Glu–ring distances
        if glu_atoms:
            d_glu_o3 = min(distance(atom, bridge_o) for atom in glu_atoms)
            d_glu_ring = min(distance(atom, ring_atom) for atom in glu_atoms for ring_atom in ring_atoms)
            nearest_glu = min(glu_atoms, key=lambda atom: distance(atom, bridge_o))
            ang_glu = angle(bridge_o, ring_center, nearest_glu)
        else:
            d_glu_o3 = float("nan")
            d_glu_ring = float("nan")
            ang_glu = float("nan")

        occupy_flag = (
            not math.isnan(d_glu_o3)
            and args.glu_o3_min <= d_glu_o3 <= args.glu_o3_max
            and not math.isnan(d_glu_ring)
            and d_glu_ring <= args.glu_ring_max
            and not math.isnan(ang_glu)
            and ang_glu >= args.angle_min
        )

        asp_close_flag = not math.isnan(d_asp_center) and d_asp_center <= args.asp_max
        pass_flag = occupy_flag and asp_close_flag

        row = {
            "id": env.get("RECEPTOR_NAME") or rec_path.stem,
            "pose": pose_file.name,
            "d_AspCenter": d_asp_center,
            "d_GluO3": d_glu_o3,
            "d_GluRing": d_glu_ring,
            "angle_Glu": ang_glu,
            "occupy_flag": int(occupy_flag),
            "asp_close_flag": int(asp_close_flag),
            "pass_flag": int(pass_flag),
            "ring_center_x": ring_center[0],
            "ring_center_y": ring_center[1],
            "ring_center_z": ring_center[2],
        }
        rows.append(row)
        if pass_flag:
            filtered_rows.append(row)

    write_rows(rows, Path(args.out).expanduser())

    if args.filtered:
        write_rows(filtered_rows, Path(args.filtered).expanduser())

    if args.filtered_dir:
        target_dir = Path(args.filtered_dir).expanduser()
        target_dir.mkdir(parents=True, exist_ok=True)
        passed_names = {row["pose"] for row in filtered_rows}
        for pose_file in pose_files:
            if pose_file.name in passed_names:
                shutil.copy2(pose_file, target_dir / pose_file.name)


if __name__ == "__main__":
    main()


