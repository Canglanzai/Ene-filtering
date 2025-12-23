#!/usr/bin/env python3
"""
Skeleton scorer for Hex–GlcNAc2 docking poses.

与旧仓根目录 scripts/tools 中的同名文件一致，便于在 ~/Ene-filtering 工作目录
直接调用。compute_metrics() 仍需依据《Hex分子对接流程 v1.pdf》补充具体逻辑。
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Sequence, Tuple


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


CATALYTIC_SITES_CSV = (
    Path(__file__).resolve().parents[1]
    / "data"
    / "MAFFT"
    / "GH20_nr_rep_seq_GH20only.catalytic_sites.csv"
)
_CATALYTIC_CACHE: Dict[str, Tuple[Optional[str], Optional[str]]] = {}
_CATALYTIC_CACHE_LOADED = False


def _load_catalytic_cache() -> None:
    global _CATALYTIC_CACHE_LOADED
    if _CATALYTIC_CACHE_LOADED:
        return
    _CATALYTIC_CACHE_LOADED = True
    if not CATALYTIC_SITES_CSV.is_file():
        return
    with CATALYTIC_SITES_CSV.open("r", encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        for row in reader:
            identifier = (row.get("id") or "").strip()
            if not identifier:
                continue
            asp_pos_raw = (row.get("Asp_position") or "").strip()
            glu_pos_raw = (row.get("Glu_position") or "").strip()
            asp_pos = asp_pos_raw if asp_pos_raw and asp_pos_raw != "-" else None
            glu_pos = glu_pos_raw if glu_pos_raw and glu_pos_raw != "-" else None
            _CATALYTIC_CACHE[identifier] = (asp_pos, glu_pos)


def _lookup_catalytic_positions(identifier: str) -> Tuple[Optional[str], Optional[str]]:
    if not identifier:
        return None, None
    _load_catalytic_cache()
    return _CATALYTIC_CACHE.get(identifier, (None, None))


def _apply_catalytic_defaults(env: Dict[str, str]) -> Dict[str, str]:
    receptor_name = env.get("RECEPTOR_NAME", "").strip()
    if not receptor_name:
        rec_path = env.get("REC", "").strip()
        if rec_path:
            receptor_name = Path(rec_path).stem
            env.setdefault("RECEPTOR_NAME", receptor_name)
    asp_pos, glu_pos = _lookup_catalytic_positions(receptor_name)

    cat_chain = env.get("CAT_CHAIN", "").strip()
    if not cat_chain or cat_chain == "TODO":
        cat_chain = "A"
        env["CAT_CHAIN"] = cat_chain

    hb_chain = env.get("HB_CHAIN", "").strip()
    if not hb_chain or hb_chain == "TODO":
        env["HB_CHAIN"] = cat_chain
    aro_chain = env.get("ARO_CHAIN", "").strip()
    if not aro_chain or aro_chain == "TODO":
        env["ARO_CHAIN"] = cat_chain

    hb_res = env.get("HB_RES_RESI", "").strip()
    if asp_pos and (not hb_res or hb_res == "TODO"):
        env["HB_RES_RESI"] = asp_pos
    cat_res = env.get("CAT_GLU_RESI", "").strip()
    if glu_pos and (not cat_res or cat_res == "TODO"):
        env["CAT_GLU_RESI"] = glu_pos

    return env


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
    rec_path = result.get("REC")
    if rec_path and "RECEPTOR_NAME" not in result:
        result["RECEPTOR_NAME"] = Path(rec_path).stem
    return _apply_catalytic_defaults(result)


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
            atoms.append(Atom(idx=idx, name=name, resn=resn, chain=chain, resi=resi, x=x, y=y, z=z))
            idx += 1
    return atoms


def distance(a: Atom, b: Atom) -> float:
    return math.sqrt((a.x - b.x) ** 2 + (a.y - b.y) ** 2 + (a.z - b.z) ** 2)


def angle(a: Atom, b: Atom, c: Atom) -> float:
    """返回 ∠abc（单位：度）"""
    v1 = (a.x - b.x, a.y - b.y, a.z - b.z)
    v2 = (c.x - b.x, c.y - b.y, c.z - b.z)
    dot = sum(x * y for x, y in zip(v1, v2))
    n1 = math.sqrt(sum(x * x for x in v1))
    n2 = math.sqrt(sum(x * x for x in v2))
    if n1 == 0.0 or n2 == 0.0:
        return float("nan")
    cosv = max(-1.0, min(1.0, dot / (n1 * n2)))
    return math.degrees(math.acos(cosv))

DEFAULT_LIGAND_INDICES = {
    "LIG_C1_INDEX": 4,
    "LIG_O_LEAV_INDEX": 13,
    "LIG_GAL_O3_INDEX": 20,
    "LIG_N_POS_INDEX": 6,
    "LIG_ACETAMIDO_O_INDEX": 13,
}

BASE_SCORE_MAX = 4.0
SCORE_SCALE = 6.25
SCORE_MAX = BASE_SCORE_MAX * SCORE_SCALE

ENERGY_THRESHOLD = -6.0
ENERGY_SCORE_SEGMENTS = [
    (ENERGY_THRESHOLD, -5.0, 1.0, 0.6),
    (-5.0, -3.0, 0.6, 0.4),
    (-3.0, 10.0, 0.4, 0.2),
    (10.0, 100.0, 0.2, 0.1),
]


def _lerp(x: float, x0: float, x1: float, y0: float, y1: float) -> float:
    if x1 == x0:
        return y1
    t = (x - x0) / (x1 - x0)
    return y0 + t * (y1 - y0)


def score_binding_energy(energy: float) -> float:
    """Return scaled score: 25 for hits (≤ threshold), 0–6.25 for non-hits."""
    if math.isnan(energy):
        return 0.0
    if energy <= ENERGY_THRESHOLD:
        return BASE_SCORE_MAX * SCORE_SCALE
    for lo, hi, score_lo, score_hi in ENERGY_SCORE_SEGMENTS:
        if energy <= hi:
            score = _lerp(energy, lo, hi, score_lo, score_hi)
            clamped = max(0.0, min(1.0, score))
            return clamped * SCORE_SCALE
    return 0.0


def _get_ligand_atom(ligand_atoms: Sequence[Atom], serial: int) -> Atom:
    idx = serial - 1
    if idx < 0 or idx >= len(ligand_atoms):
        raise ValueError(f"ligand index {serial} 超出范围 (1-{len(ligand_atoms)})")
    return ligand_atoms[idx]


def _collect_residue_atoms(
    receptor_atoms: Sequence[Atom],
    chain: str,
    resi: str,
    candidates: Sequence[str] | None = None,
) -> List[Atom]:
    if not chain or not resi:
        return []
    res_atoms = [
        atom for atom in receptor_atoms if atom.chain == chain and atom.resi == resi
    ]
    if candidates:
        filtered = [atom for atom in res_atoms if atom.name in candidates]
        if filtered:
            return filtered
    return res_atoms

def compute_metrics(
    receptor_atoms: Sequence[Atom],
    ligand_atoms: Sequence[Atom],
    env: Dict[str, str],
) -> Dict[str, float]:
    lig_indices: Dict[str, int] = {}
    for key, default_val in DEFAULT_LIGAND_INDICES.items():
        val = env.get(key, default_val)
        try:
            lig_indices[key] = int(val)
        except ValueError as exc:
            raise ValueError(f"{key} 必须为整数，当前值 {val}") from exc

    def safe_get(name: str) -> Atom | None:
        try:
            return _get_ligand_atom(ligand_atoms, lig_indices[name])
        except ValueError:
            return None

    lig_c1 = safe_get("LIG_C1_INDEX")
    lig_gal_o3 = safe_get("LIG_GAL_O3_INDEX")
    lig_acetamido_o = safe_get("LIG_ACETAMIDO_O_INDEX")

    if lig_gal_o3 is None:
        raise SystemExit("[ERR] 无法找到 LIG_GAL_O3 原子，请检查配体索引设置。")

    cat_chain = env.get("CAT_CHAIN", "")
    cat_resi = env.get("CAT_GLU_RESI", "")
    hb_chain = env.get("HB_CHAIN", cat_chain)
    hb_resi = env.get("HB_RES_RESI", cat_resi)

    cat_atoms = _collect_residue_atoms(
        receptor_atoms, cat_chain, cat_resi, candidates=("OE1", "OE2", "OD1", "OD2", "O")
    )
    hb_atoms = _collect_residue_atoms(
        receptor_atoms,
        hb_chain,
        hb_resi,
        candidates=("OE1", "OE2", "OD1", "OD2", "OH", "OG", "OG1", "NE", "ND", "O"),
    )

    d1 = (
        min(distance(lig_gal_o3, atom) for atom in cat_atoms)
        if cat_atoms
        else float("nan")
    )
    nearest_cat = (
        min(cat_atoms, key=lambda atom: distance(lig_gal_o3, atom))
        if cat_atoms
        else None
    )

    d_hb = (
        min(distance(lig_gal_o3, atom) for atom in hb_atoms)
        if hb_atoms
        else float("nan")
    )
    nearest_hb = (
        min(hb_atoms, key=lambda atom: distance(lig_gal_o3, atom))
        if hb_atoms
        else None
    )

    d_c2o_c1 = (
        distance(lig_acetamido_o, lig_c1) if lig_acetamido_o and lig_c1 else float("nan")
    )

    angle_glu = (
        angle(nearest_cat, lig_gal_o3, lig_c1) if nearest_cat and lig_c1 else float("nan")
    )
    angle_hb = (
        angle(nearest_hb, lig_gal_o3, lig_c1) if nearest_hb and lig_c1 else float("nan")
    )

    flag_d1 = int(not math.isnan(d1) and 2.8 <= d1 <= 3.5)
    flag_c2o_c1 = int(not math.isnan(d_c2o_c1) and 2.5 <= d_c2o_c1 <= 3.0)
    flag_angle_glu = int(not math.isnan(angle_glu) and 110.0 <= angle_glu <= 170.0)
    hb_flag = int(flag_d1 and flag_c2o_c1 and flag_angle_glu)

    return {
        "d1": d1,
        "angle_Glu": angle_glu,
        "angle_HB": angle_hb,
        "d_C2O_C1": d_c2o_c1,
        "d_HB": d_hb,
        "flag_d1": flag_d1,
        "flag_c2o_c1": flag_c2o_c1,
        "flag_angle_glu": flag_angle_glu,
        "hb_flag": hb_flag,
    }


def extract_binding_energy(pose_path: Path) -> float:
    """尝试从 XML/DLG/PDBQT 中提取结合能（kcal/mol）。找不到时返回 NaN。"""
    # 1) XML（AutoDock-GPU 默认输出）
    xml_path = pose_path.with_suffix(".xml")
    if xml_path.is_file():
        pattern = re.compile(r'binding_energy="(-?\d+(?:\.\d+)?)"')
        with xml_path.open("r", encoding="utf-8", errors="ignore") as fh:
            for line in fh:
                match = pattern.search(line)
                if match:
                    try:
                        return float(match.group(1))
                    except ValueError:
                        pass

    # 2) DLG
    dlg_path = pose_path.with_suffix(".dlg")
    if dlg_path.is_file():
        pattern = re.compile(r"Estimated Free Energy of Binding\s*=\s*(-?\d+(?:\.\d+)?)")
        with dlg_path.open("r", encoding="utf-8", errors="ignore") as fh:
            for line in fh:
                match = pattern.search(line)
                if match:
                    try:
                        return float(match.group(1))
                    except ValueError:
                        pass

    # 3) PDBQT（部分版本会在 REMARK 中写出能量）
    with pose_path.open("r", encoding="utf-8", errors="ignore") as fh:
        pattern = re.compile(r"binding energy[:=]\s*(-?\d+(?:\.\d+)?)", re.IGNORECASE)
        for line in fh:
            match = pattern.search(line)
            if match:
                try:
                    return float(match.group(1))
                except ValueError:
                    pass

    return float("nan")


CSV_FIELDS = [
    "id",
    "pose",
    "d1",
    "angle_Glu",
    "angle_HB",
    "d_C2O_C1",
    "d_HB",
    "flag_d1",
    "flag_c2o_c1",
    "flag_angle_Glu",
    "hb_flag",
    "binding_energy",
    "binding_energy_score",
    "energy_flag",
]


def write_rows(rows: Iterable[Dict[str, object]], out_path: Path, append: bool = False) -> None:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    mode = "a" if append and out_path.exists() else "w"
    with out_path.open(mode, newline="", encoding="utf-8") as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=CSV_FIELDS)
        if mode == "w":
            writer.writeheader()
        for row in rows:
            sanitized = {key: row.get(key) for key in CSV_FIELDS}
            writer.writerow(sanitized)


def main() -> None:
    parser = argparse.ArgumentParser(description="Score GlcNAc2 docking poses.")
    parser.add_argument("--env", required=True)
    parser.add_argument("--indir", required=True)
    parser.add_argument("--out")
    parser.add_argument("--append")
    args = parser.parse_args()

    if args.out and args.append:
        raise SystemExit("不能同时指定 --out 与 --append")

    env_path = Path(args.env).expanduser()
    lig_dir = Path(args.indir).expanduser()
    if not env_path.is_file():
        raise SystemExit(f"[ERR] env 文件不存在: {env_path}")
    if not lig_dir.is_dir():
        raise SystemExit(f"[ERR] 对接目录不存在: {lig_dir}")

    env_vars = load_env(env_path)
    rec_path = Path(env_vars.get("REC", "")).expanduser()
    if not rec_path.is_file() and "ene_filtering" in str(rec_path):
        alt = Path(str(rec_path).replace("ene_filtering", "Ene-filtering"))
        if alt.is_file():
            rec_path = alt
    if not rec_path.is_file():
        raise SystemExit(f"[ERR] 受体文件不存在 (REC): {rec_path}")

    receptor_atoms = load_pdbqt(rec_path)
    pose_files = sorted(lig_dir.glob("*.pdbqt"))
    if not pose_files:
        raise SystemExit(f"[WARN] 未在 {lig_dir} 找到 .pdbqt 文件")

    rows = []
    for pose_file in pose_files:
        ligand_atoms = load_pdbqt(pose_file)
        metrics = compute_metrics(receptor_atoms, ligand_atoms, env_vars)
        binding_energy = extract_binding_energy(pose_file)
        energy_flag = (
            int(binding_energy <= ENERGY_THRESHOLD)
            if not math.isnan(binding_energy)
            else 0
        )
        energy_score = score_binding_energy(binding_energy)
        rows.append(
            {
                "id": env_vars.get("RECEPTOR_NAME") or rec_path.stem,
                "pose": pose_file.name,
                **metrics,
                "binding_energy": binding_energy,
                "binding_energy_score": energy_score,
                "energy_flag": energy_flag,
            }
        )

    if args.append:
        write_rows(rows, Path(args.append).expanduser(), append=True)
    elif args.out:
        write_rows(rows, Path(args.out).expanduser(), append=False)
    else:
        writer = csv.DictWriter(os.sys.stdout, fieldnames=CSV_FIELDS)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()

