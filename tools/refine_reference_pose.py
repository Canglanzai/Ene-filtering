#!/usr/bin/env python3
"""
Geometry refinement helper for reference ligand poses.

The goal is to start from an AutoDock pose, perform rigid-body adjustments
to approach target distances / angles relative to catalytic residues, and
save a refined PDB for use as REFERENCE_LIGAND.
"""

from __future__ import annotations

import json
import math
sys_tracebacklimit = 0
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

try:
    from scipy.optimize import minimize
    from scipy.spatial.transform import Rotation
except ImportError as exc:  # pragma: no cover - dependency check
    raise ImportError(
        "SciPy is required for rigid-body pose refinement."
        " 请运行 `conda install scipy` 或 `pip install scipy` 后再试。"
    ) from exc

SCRIPT_ROOT = Path(__file__).resolve().parent
PROJECT_ROOT = SCRIPT_ROOT.parent

from filter_glcnac2 import (  # type: ignore  # pylint: disable=wrong-import-position
    DEFAULT_LIGAND_INDICES,
    load_env,
    load_pdbqt,
)


# --------------------------------------------------------------------------- #
# Data classes


@dataclass
class RefinementTargets:
    target_d1: float = 3.1
    target_d1_tol: float = 0.2
    target_angle: float = 140.0
    target_angle_tol: float = 20.0
    target_c2o_c1: float = 2.7
    target_c2o_tol: float = 0.3


@dataclass
class AtomRecord:
    idx: int
    name: str
    chain: str
    resi: str
    xyz: np.ndarray


MAX_TRANSLATION = 3.0  # Å
MAX_ROTATION_DEG = 45.0  # degrees


# --------------------------------------------------------------------------- #
# PDB helpers


def load_pdb_atoms(path: Path) -> List[AtomRecord]:
    atoms: List[AtomRecord] = []
    with path.open("r", encoding="utf-8", errors="ignore") as fh:
        idx = 0
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            name = line[12:16].strip()
            chain = line[21:22].strip()
            resi = line[22:26].strip()
            try:
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
            except ValueError:
                continue
            atoms.append(AtomRecord(idx=idx, name=name, chain=chain, resi=resi, xyz=np.array([x, y, z], dtype=float)))
            idx += 1
    return atoms


def write_pdb(path: Path, atoms: Sequence[AtomRecord]) -> None:
    with path.open("w", encoding="utf-8") as fh:
        for atom in atoms:
            x, y, z = atom.xyz
            fh.write(f"HETATM{atom.idx+1:5d} {atom.name:<4s} LIG A   1    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           \n")
        fh.write("END\n")


# --------------------------------------------------------------------------- #
# Atom selection utilities


CAT_CANDIDATES = ("OE1", "OE2", "OD1", "OD2")
HB_CANDIDATES = ("OD1", "OD2", "OE1", "OE2", "OG", "OG1", "OH")
ARO_CANDIDATES = ("CZ2", "CZ3", "CE2", "CE3", "CZ", "CG")


def find_first_matching_atom(
    atoms: Sequence[AtomRecord],
    chain: str,
    resi: str,
    candidates: Sequence[str],
) -> Optional[AtomRecord]:
    for atom in atoms:
        if atom.chain == chain and atom.resi == resi and atom.name in candidates:
            return atom
    return None


def get_ligand_indices(env_vars: Dict[str, str]) -> Dict[str, int]:
    indices: Dict[str, int] = {}
    for key, default in DEFAULT_LIGAND_INDICES.items():
        value = env_vars.get(key, default)
        indices[key] = int(value)
    return indices


def extract_anchor_coordinates(
    ligand_atoms: Sequence[AtomRecord],
    indices: Dict[str, int],
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    def get(idx_key: str) -> np.ndarray:
        idx = indices[idx_key] - 1
        if idx < 0 or idx >= len(ligand_atoms):
            raise ValueError(f"Ligand index {idx_key} out of range ({indices[idx_key]})")
        return ligand_atoms[idx].xyz.copy()

    o3 = get("LIG_GAL_O3_INDEX")
    c1 = get("LIG_C1_INDEX")
    oac = get("LIG_ACETAMIDO_O_INDEX")
    return o3, c1, oac


# --------------------------------------------------------------------------- #
# Geometry functions


def normalise(vec: np.ndarray) -> np.ndarray:
    norm = np.linalg.norm(vec)
    if norm == 0.0:
        return vec
    return vec / norm


def build_target_positions(
    cat_atom: AtomRecord,
    hb_atom: AtomRecord,
    aro_atom: Optional[AtomRecord],
    targets: RefinementTargets,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    origin = cat_atom.xyz
    x_axis = normalise(hb_atom.xyz - origin)
    if np.linalg.norm(x_axis) < 1e-6:
        x_axis = np.array([1.0, 0.0, 0.0])
    if aro_atom is not None:
        temp = normalise(aro_atom.xyz - origin)
    else:
        temp = np.array([0.0, 0.0, 1.0])
    z_axis = normalise(np.cross(x_axis, temp))
    if np.linalg.norm(z_axis) < 1e-6:
        z_axis = np.array([0.0, 0.0, 1.0])
    y_axis = normalise(np.cross(z_axis, x_axis))

    target_o3 = origin + x_axis * targets.target_d1
    # Choose vector to yield angle ≈ target_angle.
    vec_len = 1.0
    angle_rad = math.radians(targets.target_angle)
    # cos(angle between -x and vector) = cos(angle)
    cos_theta = math.cos(angle_rad)
    # For vector v = ax + by, we need a / sqrt(a^2 + b^2) = -cos_theta
    a = 1.0
    b = math.sqrt(max(a * a / (cos_theta * cos_theta) - a * a, 1e-6))
    vector_c1 = x_axis * a + y_axis * b
    vector_c1 = vector_c1 / np.linalg.norm(vector_c1) * vec_len
    target_c1 = target_o3 + vector_c1
    target_oac = target_c1 + y_axis * targets.target_c2o_c1

    return target_o3, target_c1, target_oac


def kabsch_alignment(P: np.ndarray, Q: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """
    Return rotation matrix R and translation t such that R @ P + t ~ Q.
    P/Q shape: (N,3)
    """
    centroid_P = P.mean(axis=0)
    centroid_Q = Q.mean(axis=0)
    PP = P - centroid_P
    QQ = Q - centroid_Q
    H = PP.T @ QQ
    U, _, Vt = np.linalg.svd(H)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[2, :] *= -1
        R = Vt.T @ U.T
    t = centroid_Q - R @ centroid_P
    return R, t


def apply_transform(coords: np.ndarray, R: np.ndarray, t: np.ndarray) -> np.ndarray:
    return (R @ coords.T).T + t


def compute_metrics(
    ligand_atoms: Sequence[AtomRecord],
    indices: Dict[str, int],
    cat_atoms: Sequence[AtomRecord],
    hb_atoms: Sequence[AtomRecord],
) -> Dict[str, float]:
    idx_o3 = indices["LIG_GAL_O3_INDEX"] - 1
    idx_c1 = indices["LIG_C1_INDEX"] - 1
    idx_oac = indices["LIG_ACETAMIDO_O_INDEX"] - 1
    lig_o3 = ligand_atoms[idx_o3]
    lig_c1 = ligand_atoms[idx_c1]
    lig_oac = ligand_atoms[idx_oac]

    def compute_distance(a: AtomRecord, b: AtomRecord) -> float:
        return float(np.linalg.norm(a.xyz - b.xyz))

    def compute_angle(a: AtomRecord, b: AtomRecord, c: AtomRecord) -> float:
        v1 = a.xyz - b.xyz
        v2 = c.xyz - b.xyz
        norm1 = np.linalg.norm(v1)
        norm2 = np.linalg.norm(v2)
        if norm1 == 0.0 or norm2 == 0.0:
            return float("nan")
        cos_theta = np.clip(np.dot(v1, v2) / (norm1 * norm2), -1.0, 1.0)
        return float(np.degrees(np.arccos(cos_theta)))

    cat_distances = [compute_distance(lig_o3, atom) for atom in cat_atoms]
    if cat_distances:
        d1 = min(cat_distances)
        nearest_cat = cat_atoms[int(np.argmin(cat_distances))]
    else:
        d1 = float("nan")
        nearest_cat = None

    hb_distances = [compute_distance(lig_o3, atom) for atom in hb_atoms]
    if hb_distances:
        nearest_hb = hb_atoms[int(np.argmin(hb_distances))]
    else:
        nearest_hb = None

    d_c2o_c1 = compute_distance(lig_oac, lig_c1)
    if nearest_cat is not None:
        angle_glu = compute_angle(nearest_cat, lig_o3, lig_c1)
    else:
        angle_glu = float("nan")

    return {
        "d1": d1,
        "d_C2O_C1": d_c2o_c1,
        "angle_Glu": angle_glu,
    }


def distance_to_interval(value: float, lo: float, hi: float) -> float:
    if math.isnan(value):
        return float("inf")
    if value < lo:
        return lo - value
    if value > hi:
        return value - hi
    return 0.0


def penalty(metrics: Dict[str, float], targets: RefinementTargets) -> float:
    d1_range = (
        targets.target_d1 - targets.target_d1_tol,
        targets.target_d1 + targets.target_d1_tol,
    )
    c2_range = (
        targets.target_c2o_c1 - targets.target_c2o_tol,
        targets.target_c2o_c1 + targets.target_c2o_tol,
    )
    angle_range = (
        targets.target_angle - targets.target_angle_tol,
        targets.target_angle + targets.target_angle_tol,
    )

    d1_diff = distance_to_interval(metrics.get("d1", float("nan")), *d1_range)
    c2_diff = distance_to_interval(metrics.get("d_C2O_C1", float("nan")), *c2_range)
    angle_diff = distance_to_interval(metrics.get("angle_Glu", float("nan")), *angle_range)

    if math.isinf(d1_diff) or math.isinf(c2_diff) or math.isinf(angle_diff):
        return float("inf")

    score = 0.0
    score += (d1_diff / max(targets.target_d1_tol, 1e-3)) ** 2
    score += (c2_diff / max(targets.target_c2o_tol, 1e-3)) ** 2
    score += 0.1 * (angle_diff / max(targets.target_angle_tol, 1e-3)) ** 2
    return score


# --------------------------------------------------------------------------- #
# Refinement main routine


def refine_reference_pose(
    env_path: Path,
    receptor_pdbqt: Path,
    ligand_pdb: Path,
    output_pdb: Path,
    targets: Optional[RefinementTargets] = None,
) -> Dict[str, float]:
    targets = targets or RefinementTargets()
    env_vars = load_env(env_path)
    indices = get_ligand_indices(env_vars)

    receptor_atoms_raw = load_pdbqt(receptor_pdbqt)
    receptor_atoms = [
        AtomRecord(idx=a.idx, name=a.name, chain=a.chain, resi=a.resi, xyz=np.array([a.x, a.y, a.z], dtype=float))
        for a in receptor_atoms_raw
    ]
    ligand_atoms = load_pdb_atoms(ligand_pdb)

    cat_atom = find_first_matching_atom(
        receptor_atoms,
        env_vars.get("CAT_CHAIN", ""),
        env_vars.get("CAT_GLU_RESI", ""),
        CAT_CANDIDATES,
    )
    hb_atom = find_first_matching_atom(
        receptor_atoms,
        env_vars.get("HB_CHAIN", env_vars.get("CAT_CHAIN", "")),
        env_vars.get("HB_RES_RESI", env_vars.get("CAT_GLU_RESI", "")),
        HB_CANDIDATES,
    )
    aro_atom = find_first_matching_atom(
        receptor_atoms,
        env_vars.get("ARO_CHAIN", env_vars.get("CAT_CHAIN", "")),
        env_vars.get("ARO_RESI", env_vars.get("CAT_GLU_RESI", "")),
        ARO_CANDIDATES,
    )
    if cat_atom is None or hb_atom is None:
        raise RuntimeError("无法找到催化 Glu 或氢键残基的关键原子，无法进行几何调优。")

    o3, c1, oac = extract_anchor_coordinates(ligand_atoms, indices)
    target_o3, target_c1, target_oac = build_target_positions(cat_atom, hb_atom, aro_atom, targets)

    anchors_ligand = np.stack([o3, c1, oac], axis=0)
    anchors_target = np.stack([target_o3, target_c1, target_oac], axis=0)
    R, t = kabsch_alignment(anchors_ligand, anchors_target)

    coords = np.stack([atom.xyz for atom in ligand_atoms], axis=0)
    transformed = apply_transform(coords, R, t)

    cat_center = cat_atom.xyz
    candidates_cat = [cat_atom]
    candidates_hb = [hb_atom]

    def build_atoms_from_coords(coord_array: np.ndarray) -> List[AtomRecord]:
        return [
            AtomRecord(idx=a.idx, name=a.name, chain=a.chain, resi=a.resi, xyz=coord_array[i])
            for i, a in enumerate(ligand_atoms)
        ]

    def current_metrics_from_coords(coord_array: np.ndarray) -> Dict[str, float]:
        return compute_metrics(build_atoms_from_coords(coord_array), indices, candidates_cat, candidates_hb)

    max_rot_rad = math.radians(MAX_ROTATION_DEG)

    def apply_params(params: np.ndarray) -> np.ndarray:
        translation_vec = params[:3]
        angles = params[3:]
        rotation_mat = Rotation.from_euler("xyz", angles, degrees=False).as_matrix()
        shifted = transformed - cat_center
        rotated = (rotation_mat @ shifted.T).T
        return rotated + cat_center + translation_vec

    def evaluate(params: np.ndarray) -> Tuple[np.ndarray, Dict[str, float], float]:
        coords_trial = apply_params(params)
        metrics_trial = current_metrics_from_coords(coords_trial)
        score_trial = penalty(metrics_trial, targets)
        return coords_trial, metrics_trial, score_trial

    bounds = [(-MAX_TRANSLATION, MAX_TRANSLATION)] * 3 + [(-max_rot_rad, max_rot_rad)] * 3
    initial_params = np.zeros(6, dtype=float)
    best_coords, best_metrics, best_score = evaluate(initial_params)

    def objective(params: np.ndarray) -> float:
        _, _, score = evaluate(params)
        return score

    try:
        result = minimize(objective, initial_params, method="L-BFGS-B", bounds=bounds)
    except Exception:  # pragma: no cover - solver failure fallback
        result = None

    if result is not None and result.success:
        opt_coords, opt_metrics, opt_score = evaluate(result.x)
        if opt_score < best_score:
            best_coords, best_metrics, best_score = opt_coords, opt_metrics, opt_score

    refined_atoms = build_atoms_from_coords(best_coords)
    output_pdb.parent.mkdir(parents=True, exist_ok=True)
    write_pdb(output_pdb, refined_atoms)
    return best_metrics


def refine_entry_point(
    env_path: Path,
    receptor_pdbqt: Path,
    ligand_pdb: Path,
    output_pdb: Path,
    summary_json: Optional[Path] = None,
) -> Dict[str, float]:
    metrics = refine_reference_pose(env_path, receptor_pdbqt, ligand_pdb, output_pdb)
    if summary_json:
        summary_json.parent.mkdir(parents=True, exist_ok=True)
        summary_json.write_text(json.dumps(metrics, indent=2), encoding="utf-8")
    return metrics


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description="Refine reference pose geometry.")
    parser.add_argument("--env", required=True, type=Path)
    parser.add_argument("--receptor", required=True, type=Path)
    parser.add_argument("--pose", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-json", type=Path, default=None)
    args = parser.parse_args()

    metrics = refine_entry_point(args.env, args.receptor, args.pose, args.out, args.summary_json)
    print(json.dumps(metrics, indent=2))

