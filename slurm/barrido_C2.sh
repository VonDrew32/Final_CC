#!/bin/bash
# barrido_C2.sh -- Tarea C.2: precision vs costo (VASP Fe bcc, 4 atomos)
#   enc: barrido de ENCUT con la malla del caso base (4x8x8). Referencia: el ENCUT mas alto.
#   kpt: barrido de la malla de k-points con ENCUT del caso base (400). Referencia: la malla mas fina.
# Todas las corridas con 8 rangos MPI (KPAR=1, NCORE=1, NBANDS=48), 1 repeticion por punto
# (en A el CV entre repeticiones fue <0.3 %). Error = |E - E_ref| por atomo; costo = tiempo.
#
# Uso (desde la carpeta con POSCAR KPOINTS INCAR POTCAR del caso base):
#   DRY=1 BASE=. bash barrido_C2.sh          # solo prepara y muestra
#   BASE=. bash barrido_C2.sh                # prepara y envia en cadena
#
# Variables (valor por defecto):
#   BASE=.  OUT=sweep_C2  NODE=granado-compute-17  MODES="enc kpt"  NP=8
#   ENCS="250 300 350 400 450 500 600 700 800"
#   KMESHES="1x2x2 2x4x4 3x6x6 4x8x8 5x10x10 6x12x12 8x16x16 10x20x20"
#   MEM=20000M  PART=phys_fast  MODULE=vasp/6.3.0-gnu9-openmpV2  TLIM=(limite unico)  DRY=0
# Nunca borra ni sobrescribe: salta carpetas existentes. Limite del examen: 50 jobs en cola.
# Si falla con $'\r': sed -i 's/\r$//' barrido_C2.sh
set -euo pipefail

BASE=${BASE:-.}
OUT=${OUT:-sweep_C2}
NODE=${NODE-granado-compute-17}
MODES=${MODES:-"enc kpt"}
NP=${NP:-8}
ENCS=${ENCS:-"250 300 350 400 450 500 600 700 800"}
KMESHES=${KMESHES:-"1x2x2 2x4x4 3x6x6 4x8x8 5x10x10 6x12x12 8x16x16 10x20x20"}
MEM=${MEM:-20000M}
PART=${PART:-phys_fast}
MODULE=${MODULE:-vasp/6.3.0-gnu9-openmpV2}
TLIM=${TLIM:-}
DRY=${DRY:-0}

for f in POSCAR KPOINTS INCAR POTCAR; do
  [ -f "$BASE/$f" ] || { echo "ERROR: falta $BASE/$f"; exit 1; }
done
grep -qE '^[[:space:]]*NBANDS[[:space:]]*=[[:space:]]*48' "$BASE/INCAR" || { echo "ERROR: INCAR sin NBANDS = 48"; exit 1; }
grep -qE '^[[:space:]]*ENCUT[[:space:]]*=' "$BASE/INCAR" || { echo "ERROR: INCAR sin ENCUT"; exit 1; }
BASEABS=$(cd "$BASE" && pwd)
mkdir -p "$OUT"
OUTABS=$(cd "$OUT" && pwd)
POTABS=$(readlink -f "$BASEABS/POTCAR")

cat > "$OUTABS/caso.sbatch" <<'EOF'
#!/bin/bash
# Un punto de C.2. MODE (enc|kpt), VAL (etiqueta), N (rangos) llegan por --export.
ulimit -s unlimited
VASP_MODULE=${VASP_MODULE:?}
module load "$VASP_MODULE" || { echo "FALLA module load $VASP_MODULE"; exit 1; }
MODE=${MODE:?}; VAL=${VAL:?}; N=${N:?}
export OPENBLAS_NUM_THREADS=1 OMP_NESTED=FALSE OMP_NUM_THREADS=1
{
  echo "caso: mode=$MODE val=$VAL N=$N job=${SLURM_JOB_ID:-NA}"
  echo "modulo: $VASP_MODULE"; echo "nodo: $(hostname)"; uptime; echo "fecha: $(date -Is)"
  echo "afinidad batch:"; taskset -cp $$
  scontrol show job -d "${SLURM_JOB_ID:-0}" 2>/dev/null | grep -E "CPU_IDs|NumCPUs"
  echo "procesos mas activos del nodo (inicio):"; ps -eo user:12,pcpu,comm --sort=-pcpu | head -6
} > env.txt 2>&1
CMD=(mpirun -np "$N" --bind-to core --map-by core --report-bindings vasp_std)
echo "CMD: ${CMD[*]}" >> env.txt
T0=$(date +%s.%N)
"${CMD[@]}" > vasp.out 2> vasp.err
RC=$?
T1=$(date +%s.%N)
{ echo "procesos mas activos del nodo (fin):"; ps -eo user:12,pcpu,comm --sort=-pcpu | head -4; } >> env.txt 2>&1

g() { grep "$1" OUTCAR 2>/dev/null | tail -n 1; }
T_WALL=$(awk -v a="$T0" -v b="$T1" 'BEGIN{printf "%.3f", b-a}')
T_LOOP=$(g "LOOP+" | sed -E 's/.*real time *([0-9.]+).*/\1/')
T_CPU=$(g "LOOP+" | sed -E 's/.*cpu time *([0-9.]+):.*/\1/')
T_ELA=$(g "Elapsed time" | awk '{print $NF}')
NLOOP=$(grep -c "LOOP:" OUTCAR 2>/dev/null || true)
NKPTS=$(grep -m1 "NKPTS" OUTCAR 2>/dev/null | sed -E 's/.*NKPTS *= *([0-9]+).*/\1/')
NBANDS=$(grep -m1 "NBANDS=" OUTCAR 2>/dev/null | sed -E 's/.*NBANDS= *([0-9]+).*/\1/')
MAG=$(tail -n 1 OSZICAR 2>/dev/null | sed -E 's/.*mag= *(-?[0-9.]+).*/\1/')
ETOT=$(grep "free  energy   TOTEN" OUTCAR 2>/dev/null | tail -n 1 | awk '{print $5}')
EN=$(grep -iE '^[[:space:]]*ENCUT' INCAR | head -1 | sed -E 's/.*= *([0-9.]+).*/\1/')
NPW=$(grep -m1 "maximum number of plane-waves" OUTCAR 2>/dev/null | awk '{print $NF}')
{
  echo "mode,val,n,job,node,t_loop,t_cpu,t_elapsed,t_wall,nloop,nkpts,nbands,mag,etot,rc,encut,npw,module"
  echo "$MODE,$VAL,$N,${SLURM_JOB_ID:-NA},$(hostname -s),$T_LOOP,$T_CPU,$T_ELA,$T_WALL,$NLOOP,$NKPTS,$NBANDS,$MAG,$ETOT,$RC,$EN,$NPW,$VASP_MODULE"
} > metrics.csv
echo "--- metricas ---"; cat metrics.csv
rm -f WAVECAR CHGCAR CHG PROCAR vaspout.h5
[ -f OUTCAR ] && gzip -f OUTCAR
exit 0
EOF
chmod +x "$OUTABS/caso.sbatch"

PREV=""; NCASOS=0
envia() {   # envia <mode> <val> <limite>
  local mode=$1 val=$2 lim=$3
  local D="$OUTABS/${mode}_${val}"
  if [ -e "$D" ]; then echo "salto ${mode}_${val}: ya existe"; return; fi
  mkdir -p "$D"; cp "$BASEABS/POSCAR" "$D/"; ln -s "$POTABS" "$D/POTCAR"
  if [ "$mode" = enc ]; then
    cp "$BASEABS/KPOINTS" "$D/"
    sed '$a\' "$BASEABS/INCAR" | sed -E "s/^[[:space:]]*ENCUT[[:space:]]*=.*/ENCUT   = $val/" \
      | grep -vE '^[[:space:]]*(KPAR|NCORE)[[:space:]]*=' > "$D/INCAR" || true
  else
    local nx=${val%%x*} rest=${val#*x}; local ny=${rest%x*} nz=${rest#*x}
    printf 'Gamma mesh %s (C.2)\n0\nGamma\n%s %s %s\n0 0 0\n' "$val" "$nx" "$ny" "$nz" > "$D/KPOINTS"
    sed '$a\' "$BASEABS/INCAR" | grep -vE '^[[:space:]]*(KPAR|NCORE)[[:space:]]*=' > "$D/INCAR" || true
  fi
  printf 'KPAR    = 1\nNCORE   = 1\n' >> "$D/INCAR"
  local ARGS=(--parsable -J "C2_${mode}_${val}" -p "$PART" -N 1 --ntasks="$NP" --cpus-per-task=1
              --hint=nomultithread --mem="$MEM" -t "${TLIM:-$lim}" -D "$D" -o "slurm_%j.out"
              --export="ALL,MODE=$mode,VAL=$val,N=$NP,VASP_MODULE=$MODULE")
  if [ -n "$NODE" ]; then ARGS+=(-w "$NODE"); fi
  if [ -n "$PREV" ]; then ARGS+=(--dependency="afterany:$PREV"); fi
  if [ "$DRY" = 1 ]; then echo "DRY: sbatch ${ARGS[*]} $OUTABS/caso.sbatch"; PREV=""
  else PREV=$(sbatch "${ARGS[@]}" "$OUTABS/caso.sbatch"); echo "C2_${mode}_${val} -> job $PREV"; fi
  NCASOS=$((NCASOS+1))
}

for mode in $MODES; do
  if [ "$mode" = enc ]; then for e in $ENCS; do envia enc "$e" 00:20:00; done
  else for m in $KMESHES; do envia kpt "$m" 00:50:00; done; fi
done
echo "casos preparados: $NCASOS   (carpeta: $OUTABS)"
[ "$NCASOS" -gt 45 ] && echo "AVISO: mas de 45 jobs; el limite es 50 en cola por particion."
[ "$DRY" = 1 ] && echo "DRY=1: no se envio nada."
exit 0
