#!/usr/bin/env python3
"""
Compare existing .env definitions with new ColabFold structures.

It reads the current env files (default: scripts/sites_bootstrap/*.env),
parses the reference receptor path, catalytic / hydrogen-bond residues, and
map center coordinates; then compares them against user-specified new
PDB structures (typically ColabFold predictions).

Example:
    python3 tools/compare_env_structures.py \
        --env-dir scripts/sites_bootstrap \
        --new-structures ~/colabfold_outputs \
        --list-file receptor/List_Hex_GlcNAc2.txt \
        --report results/Hex_GlcNAc2/env_compare_report.csv
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path
from typing import Dict, Iterable, Optional, Tuple

import pandas as pd


ENV_VAR_PATTERN = re.compile(r"^\s*export\s+([A-Z0-9_]+)\s*=\s*\"?([^\"\n]+)\"?\s*$")
ATOM_PATTERN = re.compile(r"^(ATOM|HETATM)")
TARGET_ATOMS = {
    "CAT_GLU": ("CAT_CHAIN", "CAT_GLU_RESI", ("OE1", "OE2", "CD")),
    "HB_RES": ("HB_CHAIN", "HB_RES_RESI", ("O", "OD1", "OD2", "NE2", "OE1", "OE2", "OG", "OG1")),
}


def parse_env_file(env_path: Path) -> Dict[str, str]:
    env_vars: Dict[str, str] = {}
    with env_path.open("r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            m = ENV_VAR_PATTERN.match(line.strip())
            if not m:
                continue
            key, value = m.groups()
            env_vars[key] = value
    return env_vars


def parse_pdb_atoms(pdb_path: Path) -> pd.DataFrame:
    records = []
    with pdb_path.open("r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if not ATOM_PATTERN.match(line):
                continue
            record = {
                "record": line[0:6].strip(),
                "atom": line[12:16].strip(),
                "resname": line[17:20].strip(),
                "chain": line[21].strip(),
                "resi": line[22:26].strip(),
                "x": float(line[30:38]),
                "y": float(line[38:46]),
                "z": float(line[46:54]),
            }
            records.append(record)
    return pd.DataFrame(records)


def centroid(coords: Iterable[Tuple[float, float, float]]) -> Optional[Tuple[float, float, float]]:
    coords = list(coords)
    if not coords:
        return None
    xs, ys, zs = zip(*coords)
    n = len(coords)
    return sum(xs) / n, sum(ys) / n, sum(zs) / n


def extract_residue_centroid(
    atoms: pd.DataFrame,
    chain: str,
    resi: str,
    atom_candidates: Tuple[str, ...],
) -> Optional[Tuple[float, float, float]]:
    subset = atoms[(atoms["chain"] == chain) & (atoms["resi"] == resi)]
    if subset.empty:
        return None
    coords = []
    for atom in atom_candidates:
        match = subset[subset["atom"] == atom]
        if not match.empty:
            coords.append((float(match.iloc[0]["x"]), float(match.iloc[0]["y"]), float(match.iloc[0]["z"])))
    if not coords:
        coords = list(zip(subset["x"].astype(float), subset["y"].astype(float), subset["z"].astype(float)))
    return centroid(coords)


def compute_ligand_centroid(ligand_path: Optional[Path]) -> Optional[Tuple[float, float, float]]:
    if ligand_path is None or not ligand_path.is_file():
        return None
    atoms = parse_pdb_atoms(ligand_path)
    if atoms.empty:
        return None
    return centroid(zip(atoms["x"], atoms["y"], atoms["z"]))


def resolve_structure_path(base_dir: Path, receptor_name: str, ext: str = ".pdb") -> Optional[Path]:
    candidates = list(base_dir.glob(f"{receptor_name}{ext}"))
    if not candidates:
        return None
    return candidates[0]


def compare_env(
    env_path: Path,
    env_vars: Dict[str, str],
    new_struct_dir: Path,
    ligand_dir: Optional[Path],
) -> Dict[str, object]:
    receptor_name = env_path.stem
    rec_path_old = Path(env_vars.get("REC", ""))
    rec_path_new = (
        Path(env_vars["REC"]) if rec_path_old.is_file() else resolve_structure_path(new_struct_dir, receptor_name)
    )
    result: Dict[str, object] = {
        "receptor": receptor_name,
        "env_path": str(env_path),
        "rec_old": str(rec_path_old) if rec_path_old else "",
        "rec_old_exists": rec_path_old.is_file(),
        "rec_new": str(rec_path_new) if rec_path_new else "",
        "rec_new_exists": rec_path_new.is_file() if rec_path_new else False,
    }
    map_x = env_vars.get("MAP_CENTER_X")
    map_y = env_vars.get("MAP_CENTER_Y")
    map_z = env_vars.get("MAP_CENTER_Z")
    result["env_center"] = (
        float(map_x) if map_x else None,
        float(map_y) if map_y else None,
        float(map_z) if map_z else None,
    )

    if not rec_path_new or not rec_path_new.is_file():
        return result
    atoms = parse_pdb_atoms(rec_path_new)

    for tag, (chain_key, resi_key, atom_candidates) in TARGET_ATOMS.items():
        chain = env_vars.get(chain_key)
        resi = env_vars.get(resi_key)
        if not chain or not resi:
            result[f"{tag}_centroid"] = None
            result[f"{tag}_status"] = "missing_env"
            continue
        centroid_coords = extract_residue_centroid(atoms, chain, resi, atom_candidates)
        if centroid_coords is None:
            result[f"{tag}_centroid"] = None
            result[f"{tag}_status"] = "not_found_in_pdb"
        else:
            result[f"{tag}_centroid"] = centroid_coords
            result[f"{tag}_status"] = "ok"

    if ligand_dir:
        ligand_path = resolve_structure_path(ligand_dir, receptor_name, ext=".pdb")
    else:
        ligand_path = None
    result["ligand_centroid"] = compute_ligand_centroid(ligand_path)
    if ligand_path:
        result["ligand_path"] = str(ligand_path)
        result["ligand_exists"] = ligand_path.is_file()
    else:
        result["ligand_path"] = ""
        result["ligand_exists"] = False

    if result["ligand_centroid"] is not None:
        cx, cy, cz = result["ligand_centroid"]
        result["center_diff"] = (
            (cx - result["env_center"][0]) if result["env_center"][0] is not None else None,
            (cy - result["env_center"][1]) if result["env_center"][1] is not None else None,
            (cz - result["env_center"][2]) if result["env_center"][2] is not None else None,
        )
    else:
        result["center_diff"] = (None, None, None)

    return result


def load_receptor_list(list_file: Optional[Path]) -> Optional[set[str]]:
    if list_file is None:
        return None
    names = set()
    with list_file.open("r", encoding="utf-8") as fh:
        for line in fh:
            name = line.strip()
            if not name or name.startswith("#"):
                continue
            names.add(name)
    return names


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="对比旧 env 与新 PDB 的差异，生成报告。")
    parser.add_argument(
        "--env-dir",
        type=Path,
        default=Path("scripts/sites_bootstrap"),
        help="当前 env 文件所在目录（默认 scripts/sites_bootstrap）。",
    )
    parser.add_argument(
        "--new-structures",
        type=Path,
        required=True,
        help="ColabFold 输出的 PDB 结构目录（各 receptor.pdb）。",
    )
    parser.add_argument(
        "--ligand-dir",
        type=Path,
        default=None,
        help="若有新的参考配体 PDB，可指定目录用于比较中心。",
    )
    parser.add_argument(
        "--list-file",
        type=Path,
        default=None,
        help="受体列表文件，只比较其中的受体（默认比较 env_dir 下所有 env）。",
    )
    parser.add_argument(
        "--report",
        type=Path,
        default=Path("env_compare_report.csv"),
        help="输出报告 CSV 路径（默认 env_compare_report.csv）。",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    env_dir: Path = args.env_dir
    new_struct_dir: Path = args.new_structures
    ligand_dir: Optional[Path] = args.ligand_dir
    receptor_filters = load_receptor_list(args.list_file)

    rows = []
    for env_path in sorted(env_dir.glob("*.env")):
        receptor_name = env_path.stem
        if receptor_filters and receptor_name not in receptor_filters:
            continue
        env_vars = parse_env_file(env_path)
        row = compare_env(env_path, env_vars, new_struct_dir, ligand_dir)
        rows.append(row)

    df = pd.DataFrame(rows)
    df.to_csv(args.report, index=False)
    print(f"[INFO] 差异报告已输出：{args.report}（{len(df)} 条目）")


if __name__ == "__main__":
    main()

