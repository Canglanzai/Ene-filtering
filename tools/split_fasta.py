#!/usr/bin/env python3
"""
将多序列 FASTA 均匀拆分成指定份数，保存为 prefix_1.fasta、prefix_2.fasta ...
使用方法：
    python3 split_fasta.py --input GH20_with_Asp_and_Glu.fasta --parts 2 --prefix GH20_part
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import List, Tuple


def parse_fasta(path: Path) -> List[Tuple[str, str]]:
    records: List[Tuple[str, str]] = []
    current_header: str | None = None
    seq_lines: List[str] = []
    with path.open("r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current_header is not None:
                    records.append((current_header, "".join(seq_lines)))
                current_header = line
                seq_lines = []
            else:
                seq_lines.append(line)
        if current_header is not None:
            records.append((current_header, "".join(seq_lines)))
    return records


def write_chunk(records: List[Tuple[str, str]], path: Path) -> None:
    with path.open("w", encoding="utf-8") as fh:
        for header, seq in records:
            fh.write(f"{header}\n")
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i+60] + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description="将多序列 FASTA 按顺序平均分割。")
    parser.add_argument("--input", required=True, type=Path, help="输入 FASTA 路径")
    parser.add_argument("--parts", type=int, default=2, help="拆分份数（默认 2）")
    parser.add_argument("--prefix", type=str, default="part", help="输出文件前缀（默认 part）")
    args = parser.parse_args()

    records = parse_fasta(args.input)
    if not records:
        raise SystemExit("未在 FASTA 中读到任何序列。")
    if args.parts < 1:
        raise SystemExit("parts 必须 >=1。")

    total = len(records)
    base = total // args.parts
    extra = total % args.parts

    start = 0
    output_paths: List[Path] = []
    for idx in range(args.parts):
        chunk_size = base + (1 if idx < extra else 0)
        end = start + chunk_size
        chunk_records = records[start:end]
        if not chunk_records:
            break
        out_path = args.input.parent / f"{args.prefix}_{idx+1}.fasta"
        write_chunk(chunk_records, out_path)
        output_paths.append(out_path)
        start = end

    for path in output_paths:
        print(f"[INFO] 写出 {path}")
    print(f"[INFO] 共 {total} 条序列，拆成 {len(output_paths)} 份。")


if __name__ == "__main__":
    main()

