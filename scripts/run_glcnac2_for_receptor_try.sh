#!/usr/bin/env bash
set -euo pipefail

# Hex–GlcNAc2 docking script (restricted search variant)
# Usage:
#   bash run_glcnac2_for_receptor_try.sh path/to/site.env [VAR=VALUE ...]
# where site.env defines base variables (REC, CAT_CHAIN, etc.).

if [ $# -lt 1 ]; then
  echo "用法: $0 path/to/site_config.env [VAR=VALUE ...]" >&2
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

RESULT_ROOT_DEFAULT="$HOME/Ene-filtering/result_try"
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
ADGPU_EXTRA_FLAGS=${ADGPU_EXTRA_FLAGS:-}
HB_ENABLE=${HB_ENABLE:-0}

# auto-generate tether for catalytic Glu···O3 hydrogen bond if requested
if [ "$HB_ENABLE" = "1" ]; then
  HB_TARGET=${HB_TARGET:-2.8}
  HB_FORCE=${HB_FORCE:-10.0}
  HB_LIG_INDEX=${LIG_GAL_O3_INDEX:-20}
  rec_atom=$(python3 <<'PY'
import os

rec = os.environ["REC"]
chain = os.environ.get("CAT_CHAIN", "")
resi = os.environ.get("CAT_GLU_RESI", "").strip()
prefer = {"OE1", "OE2", "OD1", "OD2", "O"}

def parse_serial(line: str) -> str:
    try:
        return str(int(line[6:11]))
    except ValueError:
        return ""

target_serial = ""
with open(rec, "r", encoding="utf-8", errors="ignore") as fh:
    for line in fh:
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[17:20].strip() != "GLU":
            continue
        if chain and line[21:22] != chain:
            continue
        if resi and line[22:26].strip() != resi:
            continue
        name = line[12:16].strip()
        if name in prefer:
            target_serial = parse_serial(line)
            break

if target_serial:
    print(target_serial)
PY
)
  if [ -n "$rec_atom" ]; then
    tether_line="tether ${rec_atom} ${HB_LIG_INDEX} ${HB_TARGET} ${HB_FORCE}"
    if [ -n "${GPF_EXTRA_BLOCK:-}" ]; then
      GPF_EXTRA_BLOCK="$(printf "%s\n%s" "$GPF_EXTRA_BLOCK" "$tether_line")"
    else
      GPF_EXTRA_BLOCK="$tether_line"
    fi
  fi
fi

RECEPTOR_NAME=${RECEPTOR_NAME:-$(basename "$REC" .pdbqt)}
MAPSTEM=${MAPSTEM:-"${RECEPTOR_NAME}_hex"}
PREFIX_DEFAULT="${RECEPTOR_NAME}_GlcNAc2"
PREFIX=${PREFIX:-$PREFIX_DEFAULT}

RESULT_BASE="$RESULT_ROOT/$RECEPTOR_NAME"
ROUND_NAME=${ROUND:-round1}
ROUND_DIR="$RESULT_BASE/$ROUND_NAME"
WORK_DIR="$ROUND_DIR/first_dock"
MAPDIR="$MAPDIR_ROOT"
FFILE="$MAPDIR/$MAPSTEM.maps.fld"

mkdir -p "$WORK_DIR" "$MAPDIR"

GRID_NPTS="${GRID_NPTS:-60 60 60}"
GRID_SPACING="${GRID_SPACING:-0.375}"

echo "[GLCNAC2-TRY] receptor=$RECEPTOR_NAME round=$ROUND_NAME RUNS=$RUNS NRUN=$NRUN RESULT_ROOT=$RESULT_ROOT"
echo "[GLCNAC2-TRY] GRID_NPTS=$GRID_NPTS GRID_SPACING=$GRID_SPACING"

# Determine grid center
if [ -n "${GRID_CENTER:-}" ]; then
  center="$GRID_CENTER"
elif [ -n "${GRID_CENTER_X:-}" ] && [ -n "${GRID_CENTER_Y:-}" ] && [ -n "${GRID_CENTER_Z:-}" ]; then
  center="$(printf "%s %s %s" "$GRID_CENTER_X" "$GRID_CENTER_Y" "$GRID_CENTER_Z")"
elif [ -n "${REFERENCE_LIGAND:-}" ] && [ -f "$REFERENCE_LIGAND" ]; then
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

GPF="$MAPDIR/$MAPSTEM.gpf"
cat <<EOF >"$GPF"
parameter_file $HOME/ADFRsuite-1.0/CCSBpckgs/AutoDockTools/AD4_parameters.dat
gridfld $MAPSTEM.maps.fld
npts $GRID_NPTS
spacing $GRID_SPACING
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

if [ -n "${GPF_EXTRA_BLOCK:-}" ]; then
  printf "%s\n" "$GPF_EXTRA_BLOCK" >>"$GPF"
fi

if [ -n "${GPF_EXTRA_FILE:-}" ] && [ -f "$GPF_EXTRA_FILE" ]; then
  cat "$GPF_EXTRA_FILE" >>"$GPF"
fi

(
  cd "$MAPDIR"
  env -u LD_PRELOAD -u DISPLAY -u WAYLAND_DISPLAY \
    LD_LIBRARY_PATH="$HOME/ADFRsuite-1.0/lib" \
    "$HOME/ADFRsuite-1.0/bin/autogrid4" -p "$MAPSTEM.gpf" -l "$MAPSTEM.glg"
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

echo "[GLCNAC2-TRY] Grid center: $CX $CY $CZ"
echo "[GLCNAC2-TRY] 输出目录：$WORK_DIR"
cd "$WORK_DIR"

for i in $(seq -w 1 "$RUNS"); do
  SEED="${SEED_OVERRIDE:-$(od -An -N4 -tu4 < /dev/urandom | tr -d ' ')}"
  TAG="${PREFIX}_${i}"
  echo "[GLCNAC2-TRY] run $i/$RUNS seed=$SEED"
  "$ADGPU_BIN" \
    --ffile "$FFILE" \
    --lfile "$LIGAND_FILE" \
    --nrun "$NRUN" --heuristics 1 --autostop 1 \
    --gbest "$GBEST" --npdb "$NPDB" --resnam "$TAG" \
    --seed "$SEED" $ADGPU_EXTRA_FLAGS
  if [ -f "${TAG}-best.pdbqt" ]; then
    mv -f "${TAG}-best.pdbqt" "${TAG}.pdbqt"
  elif [ -f "${TAG}_best.pdbqt" ]; then
    mv -f "${TAG}_best.pdbqt" "${TAG}.pdbqt"
  elif [ -f "${TAG}_1.pdbqt" ]; then
    mv -f "${TAG}_1.pdbqt" "${TAG}.pdbqt"
  fi
done

echo "[GLCNAC2-TRY] 对接完成：$WORK_DIR"

