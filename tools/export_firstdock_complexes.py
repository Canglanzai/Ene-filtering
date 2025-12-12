#!/usr/bin/env python3
"""
Export receptor–ligand complexes for selected first-dock poses.

读取 `test/firstdock/selection_summary.txt`，根据其中记录的受体 ID 与对接构象，
从原始 PDBQT 中提取受体与配体的原子坐标，并将其合并成复合物 PDB。

输出文件默认放在 `test/firstdock/` 目录下，命名为 `<pose>_complex.pdb`。
"""

from __future__ import annotations

import re
import csv
from pathlib import Path
from typing import Iterable, List, Tuple

# Base paths
ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SELECTION = ROOT / "test/firstdock/selection_summary.txt"
DEFAULT_OUTPUT_DIR = ROOT / "test/firstdock"


def parse_selection(path: Path) -> List[Tuple[str, str]]:
    """Parse `selection_summary.txt`, extract (enzyme, pose) pairs."""
    pairs: List[Tuple[str, str]] = []
    if not path.is_file():
        raise FileNotFoundError(f"Selection file not found: {path}")
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        # 例：cai9392428: cai9392428_GlcNAc2_26.pdbqt (d1=2.6107 Å) -> ...
        try:
            enzyme_part, rest = line.split(":", 1)
        except ValueError:
            continue
        enzyme = enzyme_part.strip()
        pose_match = re.search(r"([A-Za-z0-9_]+\.pdbqt)", rest)
        if pose_match:
            pose = pose_match.group(1)
            pairs.append((enzyme, pose))
    return pairs


def locate_receptor_pdbqt(enzyme: str) -> Path:
    """Return path to receptor PDBQT file for given enzyme."""
    candidates = [
        ROOT / "receptor" / "d1＜3.5" / f"{enzyme}.pdbqt",
        ROOT / "receptor" / f"{enzyme}.pdbqt",
        ROOT / "results" / enzyme / "round1" / f"{enzyme}.pdbqt",
        ROOT / "results" / enzyme / f"{enzyme}_round1" / f"{enzyme}.pdbqt",
    ]
    for cand in candidates:
        if cand.is_file():
            return cand
    raise FileNotFoundError(f"无法找到受体 PDBQT: {enzyme}")


def locate_pose_pdbqt(enzyme: str, pose: str) -> Path:
    """Return path to pose PDBQT."""
    candidates = [
        ROOT / "results" / enzyme / f"{enzyme}_round1" / "first_dock" / pose,
        ROOT / "results" / f"{enzyme}_round1" / "first_dock" / pose,
        ROOT / "results" / enzyme / "round1" / "first_dock" / pose,
    ]
    for cand in candidates:
        if cand.is_file():
            return cand
    raise FileNotFoundError(f"无法找到对接构象 {pose} (enzyme {enzyme})")


def guess_element(atom_name: str) -> str:
    """Guess element symbol from atom name."""
    name = atom_name.strip()
    if not name:
        return "C"
    letters = "".join(ch for ch in name if ch.isalpha())
    if not letters:
        return "C"
    if letters[0] == "H" and len(letters) > 1 and letters[1].isdigit():
        return "H"
    if letters[:2].upper() in {"CL", "NA", "CA", "FE", "MG", "ZN", "MN"}:
        return letters[:2].title()
    return letters[0].upper()


def pdbqt_to_pdb_lines(path: Path, default_resn: str = "LIG", default_chain: str = "A") -> List[str]:
    """Convert PDBQT atoms to PDB lines."""
    lines: List[str] = []
    serial = 1
    with path.open() as fh:
        for raw in fh:
            if not raw.startswith(("ATOM", "HETATM")):
                continue
            record = raw[0:6]
            name = raw[12:16]
            altloc = raw[16:17]
            resn = raw[17:20].strip() or default_resn
            chain = raw[21:22].strip() or default_chain
            resi_txt = raw[22:26]
            icode = raw[26:27]
            try:
                resi = int(resi_txt)
            except ValueError:
                resi = 1
            # coordinates
            def parse_float(seg: str, default: float) -> float:
                try:
                    return float(seg)
                except ValueError:
                    return default
            x = parse_float(raw[30:38], 0.0)
            y = parse_float(raw[38:46], 0.0)
            z = parse_float(raw[46:54], 0.0)
            occ = parse_float(raw[54:60], 1.00)
            bval = parse_float(raw[60:66], 0.00)
            element = guess_element(name)
            lines.append(
                format_pdb_atom(
                    record=record,
                    serial=serial,
                    name=name,
                    altloc=altloc,
                    resn=resn,
                    chain=chain,
                    resi=resi,
                    icode=icode,
                    x=x,
                    y=y,
                    z=z,
                    occ=occ,
                    bval=bval,
                    element=element,
                )
            )
            serial += 1
    lines.append("TER\n")
    return lines


def parse_pdb_atom(line: str) -> Tuple[str, str, str, str, int, float, float, float, float, float, str]:
    """Parse PDB ATOM/HETATM line."""
    record = line[0:6]
    name = line[12:16]
    altloc = line[16:17]
    resn = line[17:20]
    chain = line[21:22]
    try:
        resi = int(line[22:26])
    except ValueError:
        resi = 0
    icode = line[26:27]
    x = float(line[30:38])
    y = float(line[38:46])
    z = float(line[46:54])
    occ = float(line[54:60])
    bval = float(line[60:66])
    element = line[76:78].strip() if len(line) >= 78 else guess_element(name)
    return record, name, altloc, resn, chain, resi, x, y, z, occ, bval, element


def format_pdb_atom(
    record: str,
    serial: int,
    name: str,
    altloc: str,
    resn: str,
    chain: str,
    resi: int,
    icode: str,
    x: float,
    y: float,
    z: float,
    occ: float,
    bval: float,
    element: str,
) -> str:
    """Format PDB atom line."""
    return (
        f"{record}{serial:5d} {name:<4}{altloc}{resn:>3} {chain}{resi:4d}{icode}"
        f"   {x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{bval:6.2f}          {element:>2}\n"
    )


def merge_complex(receptor_lines: Iterable[str], ligand_lines: Iterable[str]) -> List[str]:
    """Combine receptor and ligand PDB lines into a complex."""
    combined = ["REMARK Receptor-ligand complex generated from docking pose\n"]
    combined.extend(receptor_lines)
    serial_offset = sum(1 for l in receptor_lines if l.startswith(("ATOM", "HETATM")))
    ligand_adjusted: List[str] = []
    serial = serial_offset + 1
    resi_shift = 1000  # offset residue numbers to avoid clashes
    for line in ligand_lines:
        if line.startswith(("ATOM", "HETATM")):
            record, name, altloc, _resn, _chain, _resi, x, y, z, occ, bval, element = parse_pdb_atom(line)
            ligand_adjusted.append(
                format_pdb_atom(
                    record=record,
                    serial=serial,
                    name=name,
                    altloc=altloc,
                    resn="LIG",
                    chain="L",
                    resi=resi_shift,
                    icode=" ",
                    x=x,
                    y=y,
                    z=z,
                    occ=occ,
                    bval=bval,
                    element=element,
                )
            )
            serial += 1
        elif line.startswith("TER"):
            ligand_adjusted.append(line)
    combined.extend(ligand_adjusted)
    combined.append("END\n")
    return combined


def process_selection(selection_file: Path, output_dir: Path) -> None:
    """Process legacy selection summary."""
    pairs = parse_selection(selection_file)
    if not pairs:
        raise SystemExit(f"在 {selection_file} 中未找到任何记录。")
    output_dir.mkdir(parents=True, exist_ok=True)
    for enzyme, pose in pairs:
        receptor_path = locate_receptor_pdbqt(enzyme)
        pose_path = locate_pose_pdbqt(enzyme, pose)
        receptor_lines = pdbqt_to_pdb_lines(receptor_path, default_resn="PRO", default_chain="A")
        ligand_lines = pdbqt_to_pdb_lines(pose_path, default_resn="LIG", default_chain="L")
        complex_lines = merge_complex(receptor_lines, ligand_lines)
        out_path = output_dir / f"{pose.replace('.pdbqt', '')}_complex.pdb"
        out_path.write_text("".join(complex_lines))
        print(f"[OK] {enzyme} {pose} -> {out_path}")


def process_filtered(filtered_csv: Path, output_dir: Path) -> None:
    """Convert filtered CSV records into complex PDB files."""
    if not filtered_csv.is_file():
        raise FileNotFoundError(f"filtered csv 不存在: {filtered_csv}")
    output_dir.mkdir(parents=True, exist_ok=True)

    count = 0
    with filtered_csv.open(newline="") as fh:
        reader = csv.DictReader(fh)
        if "pose" not in reader.fieldnames or "id" not in reader.fieldnames:
            raise SystemExit(f"{filtered_csv} 缺少 pose 或 id 列。")
        for row in reader:
            pose = row["pose"].strip()
            enzyme = row["id"].strip()
            if not pose or not enzyme:
                continue
            try:
                pose_path = locate_pose_pdbqt(enzyme, pose)
            except FileNotFoundError as exc:
                print(f"[WARN] {exc}")
                continue
            receptor_path = locate_receptor_pdbqt(enzyme)
            receptor_lines = pdbqt_to_pdb_lines(receptor_path, default_resn="PRO", default_chain="A")
            ligand_lines = pdbqt_to_pdb_lines(pose_path, default_resn="LIG", default_chain="L")
            complex_lines = merge_complex(receptor_lines, ligand_lines)

            dest_dir = (output_dir / enzyme)
            dest_dir.mkdir(parents=True, exist_ok=True)
            stem = pose.replace(".pdbqt", "") + "_complex"
            dest_pdb = dest_dir / f"{stem}.pdb"
            dest_pdb.write_text("".join(complex_lines))
            print(f"[OK] {enzyme} {pose} -> {dest_pdb}")

            count += 1
    if count == 0:
        print(f"[INFO] {filtered_csv} 中无有效姿势，未生成复合物。")
    else:
        print(f"[DONE] 共生成 {count} 个复合物。")


def main() -> None:
    import argparse

    parser = argparse.ArgumentParser(description="Export receptor-ligand complexes.")
    parser.add_argument("--selection", type=Path, default=None, help="旧版 selection_summary.txt")
    parser.add_argument("--output-dir", type=Path, default=None, help="输出目录")
    parser.add_argument("--filtered-csv", type=Path, help="筛选后的 CSV")
    args = parser.parse_args()

    # filtered 模式优先
    if args.filtered_csv:
        out_dir = args.output_dir or (ROOT / "results" / "HEX_G_O" / "all" / "complex")
        process_filtered(args.filtered_csv.resolve(), out_dir.resolve())
        return

    # 兼容旧逻辑
    selection_file = args.selection or DEFAULT_SELECTION
    out_dir = args.output_dir or DEFAULT_OUTPUT_DIR
    process_selection(selection_file.resolve(), out_dir.resolve())



if __name__ == "__main__":
    main()

