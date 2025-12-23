#!/usr/bin/env bash
set -euo pipefail

# Hex–GlcNAc2 单步对接脚本
# 用法：
#   bash run_glcnac2_for_receptor.sh path/to/site_config.env [RUNS=...] [NRUN=...]
# ，其中 site_config.env 至少包含：
#   export REC=...
#   export CAT_CHAIN=...; export CAT_GLU_RESI=...
#   export HB_CHAIN=...;  export HB_RES_RESI=...
#   export ARO_CHAIN=...; export ARO_RESI=...
# 可覆盖的环境变量：
#   RESULT_ROOT   默认 ~/Ene-filtering/results
#   MAPDIR_ROOT   默认 $RESULT_ROOT/maps
#   LIGAND_FILE   默认 ~/Ene-filtering/ligand/GlcNAc2.pdbqt
#   ADGPU_BIN     默认 ~/Ene-filtering/src/AutoDock-GPU/bin/autodock_gpu_128wi
#   RUNS          默认 60
#   NRUN          默认 24
#   GBEST         默认 1
#   NPDB          默认 1
#   REFERENCE_LIGAND 可选，若提供则用于计算 grid center

if [ $# -lt 1 ]; then
  echo "用法: $0 path/to/site_config.env [RUNS=...] [NRUN=...]" >&2
  exit 1
fi

CATALYTIC_SITES_CSV="${CATALYTIC_SITES_CSV:-$HOME/Ene-filtering/data/MAFFT/GH20_nr_rep_seq_GH20only.catalytic_sites.csv}"

autofill_site_defaults() {
  if [ ! -f "$CATALYTIC_SITES_CSV" ]; then
    return
  fi
  local rec_path="$1"
  if [ -z "$rec_path" ]; then
    return
  fi
  local receptor_basename
  receptor_basename=$(basename "$rec_path" .pdbqt)
  if [ -z "$receptor_basename" ]; then
    return
  fi
  local line
  line=$(grep -m1 "^${receptor_basename}," "$CATALYTIC_SITES_CSV" || true)
  if [ -z "$line" ]; then
    return
  fi
  local _id asp_letter asp_pos glu_letter glu_pos
  IFS=',' read -r _id asp_letter asp_pos glu_letter glu_pos <<<"$line"
  if [ -n "$glu_pos" ] && { [ -z "${CAT_GLU_RESI:-}" ] || [ "${CAT_GLU_RESI}" = "TODO" ]; }; then
    export CAT_GLU_RESI="$glu_pos"
  fi
  if [ -n "$asp_pos" ] && { [ -z "${HB_RES_RESI:-}" ] || [ "${HB_RES_RESI}" = "TODO" ]; }; then
    export HB_RES_RESI="$asp_pos"
  fi
  if [ -z "${CAT_CHAIN:-}" ] || [ "${CAT_CHAIN}" = "TODO" ]; then
    export CAT_CHAIN="A"
  fi
  if [ -z "${HB_CHAIN:-}" ] || [ "${HB_CHAIN}" = "TODO" ]; then
    export HB_CHAIN="$CAT_CHAIN"
  fi
  if [ -z "${ARO_CHAIN:-}" ] || [ "${ARO_CHAIN}" = "TODO" ]; then
    export ARO_CHAIN="$CAT_CHAIN"
  fi
}

SITE_ENV="$1"; shift || true
if [ ! -f "$SITE_ENV" ]; then
  echo "[ERR] 位点配置不存在: $SITE_ENV" >&2
  exit 1
fi

RESULT_ROOT_DEFAULT="$HOME/Ene-filtering/results"
MAPDIR_ROOT_DEFAULT="$RESULT_ROOT_DEFAULT/maps"
LIGAND_FILE_DEFAULT="$HOME/Ene-filtering/ligand/GlcNAc2.pdbqt"
ADGPU_BIN_DEFAULT="$HOME/Ene-filtering/src/AutoDock-GPU/bin/autodock_gpu_128wi"

export RESULT_ROOT="${RESULT_ROOT:-$RESULT_ROOT_DEFAULT}"
export MAPDIR_ROOT="${MAPDIR_ROOT:-$MAPDIR_ROOT_DEFAULT}"
export LIGAND_FILE="${LIGAND_FILE:-$LIGAND_FILE_DEFAULT}"
export ADGPU_BIN="${ADGPU_BIN:-$ADGPU_BIN_DEFAULT}"

# shellcheck disable=SC1090
source "$SITE_ENV"
autofill_site_defaults "${REC:-}"

for kv in "$@"; do
  export "$kv"
done

: "${REC:?缺少 REC}"
: "${CAT_CHAIN:?缺少 CAT_CHAIN}"
: "${CAT_GLU_RESI:?缺少 CAT_GLU_RESI}"
: "${HB_CHAIN:?缺少 HB_CHAIN}"
: "${HB_RES_RESI:?缺少 HB_RES_RESI}"
: "${ARO_CHAIN:?缺少 ARO_CHAIN}"
: "${ARO_RESI:?缺少 ARO_RESI}"

RUNS=${RUNS:-60}
NRUN=${NRUN:-24}
GBEST=${GBEST:-1}
NPDB=${NPDB:-1}

RECEPTOR_NAME=${RECEPTOR_NAME:-$(basename "$REC" .pdbqt)}
MAPSTEM=${MAPSTEM:-"${RECEPTOR_NAME}_GlcNAc2"}
PREFIX_DEFAULT="${RECEPTOR_NAME}_GlcNAc2"
PREFIX=${PREFIX:-$PREFIX_DEFAULT}

RESULT_BASE="$RESULT_ROOT/$RECEPTOR_NAME"
ROUND_DIR="$RESULT_BASE/round1"
WORK_DIR="$ROUND_DIR/first_dock"
MAPDIR="$MAPDIR_ROOT"
FFILE="$MAPDIR/$MAPSTEM.maps.fld"

mkdir -p "$WORK_DIR" "$MAPDIR"

echo "[GLCNAC2] receptor=$RECEPTOR_NAME RUNS=$RUNS NRUN=$NRUN"

# 生成 maps（优先使用参考配体；否则取催化 Glu 的 OE1/OE2）
if [ -n "${REFERENCE_LIGAND:-}" ] && [ -f "$REFERENCE_LIGAND" ]; then
  center=$(python3 <<'PY'
import os

lig_path = os.environ["REFERENCE_LIGAND"]

xs, ys, zs = [], [], []
with open(lig_path, "r", encoding="utf-8", errors="ignore") as fh:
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
    print("0.0 0.0 0.0")
else:
    n = len(xs)
    print(f"{sum(xs)/n:.3f} {sum(ys)/n:.3f} {sum(zs)/n:.3f}")
PY
)
else
  center=$(python3 <<'PY'
import os

rec = os.environ["REC"]
cat_chain = os.environ["CAT_CHAIN"]
cat_resi = os.environ["CAT_GLU_RESI"]
aro_chain = os.environ["ARO_CHAIN"]
aro_resi = os.environ["ARO_RESI"]

atoms = []
with open(rec, "r", encoding="utf-8", errors="ignore") as fh:
    for line in fh:
        if not line.startswith(("ATOM", "HETATM")):
            continue
        name = line[12:16].strip()
        chain = line[21:22]
        resi = line[22:26].strip()
        try:
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
        except ValueError:
            continue
        atoms.append((name, chain, resi, x, y, z))

cat_oe = [
    (x, y, z)
    for name, chain, resi, x, y, z in atoms
    if chain == cat_chain and resi == cat_resi and name in {"OE1", "OE2"}
]
selected = cat_oe

if not selected:
    cat_atoms = [
        (x, y, z)
        for name, chain, resi, x, y, z in atoms
        if chain == cat_chain and resi == cat_resi
    ]
    aro_atoms = [
        (x, y, z)
        for name, chain, resi, x, y, z in atoms
        if chain == aro_chain and resi == aro_resi
    ]
    selected = cat_atoms + aro_atoms

if not selected:
    selected = [(x, y, z) for _, _, _, x, y, z in atoms]

if not selected:
    print("0.0 0.0 0.0")
else:
    n = len(selected)
    sx = sum(p[0] for p in selected)
    sy = sum(p[1] for p in selected)
    sz = sum(p[2] for p in selected)
    print(f"{sx/n:.3f} {sy/n:.3f} {sz/n:.3f}")
PY
)
fi
read -r CX CY CZ <<<"$center"

read -r NPTS_X NPTS_Y NPTS_Z <<<"${GRID_NPTS:-60 60 60}"
GRID_SPACING_VAL=${GRID_SPACING:-0.375}

GPF="$MAPDIR/$MAPSTEM.gpf"
cat <<EOF >"$GPF"
parameter_file $HOME/ADFRsuite-1.0/CCSBpckgs/AutoDockTools/AD4_parameters.dat
gridfld $MAPSTEM.maps.fld
npts ${NPTS_X} ${NPTS_Y} ${NPTS_Z}
spacing ${GRID_SPACING_VAL}
gridcenter ${CX} ${CY} ${CZ}
receptor $REC
ligand_types C A N OA HD
map $MAPSTEM.C.map
map $MAPSTEM.A.map
map $MAPSTEM.N.map
map $MAPSTEM.OA.map
map $MAPSTEM.HD.map
elecmap $MAPSTEM.e.map
dsolvmap $MAPSTEM.d.map
dielectric -0.1465
smooth 0.5
EOF

(
  cd "$MAPDIR"
  env -u LD_PRELOAD -u DISPLAY -u WAYLAND_DISPLAY \
    LD_LIBRARY_PATH="$HOME/ADFRsuite-1.0/lib" \
    AUTOGRID_BIN=${AUTOGRID_BIN:-$HOME/ADFRsuite-1.0/bin/autogrid4}
if ! [ -x "$AUTOGRID_BIN" ]; then
  AUTOGRID_BIN="/root/ADFRsuite_x86_64Linux_1.0/bin/autogrid4"
fi
"$AUTOGRID_BIN" -p "$MAPSTEM.gpf" -l "$MAPSTEM.glg"
)

FLD="$FFILE" python3 <<'PY'
import os
fld = os.environ["FLD"]
if os.path.isfile(fld):
    lines = []
    changed = False
    with open(fld, "r", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if " file=" in line:
                head, tail = line.split("file=", 1)
                parts = tail.split()
                if parts:
                    fname = os.path.basename(parts[0])
                    if fname != parts[0]:
                        parts[0] = fname
                        line = head + "file=" + " ".join(parts) + "\n"
                        changed = True
            lines.append(line)
    if changed:
        with open(fld, "w", encoding="utf-8") as out:
            out.writelines(lines)
PY

if [ ! -s "$FFILE" ]; then
  echo "[ERR] 生成 maps 失败：$FFILE" >&2
  exit 2
fi

echo "[GLCNAC2] Grid center: $CX $CY $CZ"
echo "[GLCNAC2] 输出目录：$WORK_DIR"
cd "$WORK_DIR"

for i in $(seq -w 1 "$RUNS"); do
  SEED="$(od -An -N4 -tu4 < /dev/urandom | tr -d ' ')"
  TAG="${PREFIX}_${i}"
  echo "[GLCNAC2] run $i/$RUNS seed=$SEED"
  "$ADGPU_BIN" \
    --ffile "$FFILE" \
    --lfile "$LIGAND_FILE" \
    --nrun "$NRUN" --heuristics 1 --autostop 1 --seed "$SEED" \
    --gbest "$GBEST" --npdb "$NPDB" --resnam "$TAG"
  if [ -f "${TAG}-best.pdbqt" ]; then
    mv -f "${TAG}-best.pdbqt" "${TAG}.pdbqt"
  elif [ -f "${TAG}_best.pdbqt" ]; then
    mv -f "${TAG}_best.pdbqt" "${TAG}.pdbqt"
  elif [ -f "${TAG}_1.pdbqt" ]; then
    mv -f "${TAG}_1.pdbqt" "${TAG}.pdbqt"
  fi
done

echo "[GLCNAC2] 对接完成：$WORK_DIR"