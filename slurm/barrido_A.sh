#!/bin/bash
# barrido_A.sh -- Tarea A: escalado fuerte de VASP (Fe bcc, 4 atomos, malla 4x8x8, NBANDS=48)
#   Modo mpi: p rangos MPI, 1 hilo OpenMP cada uno
#   Modo omp: 1 rango MPI, p hilos OpenMP
#
# Uso (desde la carpeta que contiene base4/):
#   DRY=1 ./barrido_A.sh          # solo crea carpetas y muestra los sbatch, no envia nada
#   ./barrido_A.sh                # crea y envia TODO en cadena (un job a la vez en el nodo)
#   PLIST="4" REPS=1 OUT=smoke ./barrido_A.sh    # prueba corta: p=4, 1 repeticion, ambos modos
#
# Variables opcionales (valor por defecto):
#   BASE=base4  OUT=sweep_A  NODE=granado-compute-17  PLIST="1 2 4 8 12 16 24"  REPS=3
#   MODES="mpi omp"  KPAR=1  NCORE=1  MEM=8000M  PART=phys_fast  DRY=0
#   MODULE=vasp/6.3.0-gnu9-openmpV2   TLIM=00:10:00 (limite unico, util en pruebas)
#   XINCAR="INIWAV = 0;EDIFF = 1E-10;NELMIN = 20;NELM = 20"   (etiquetas INCAR extra, separadas por ';';
#        se eliminan antes las mismas etiquetas del INCAR base y se anaden al final)
#
# Orden de ejecucion: repeticion -> modo -> p. Asi cada repeticion queda completa antes de
# empezar la siguiente y la deriva del nodo no se acumula en un solo p.
# Nunca borra ni sobrescribe: si una carpeta de caso ya existe, la salta.
# Si el archivo viene de Windows y falla con $'\r': sed -i 's/\r$//' barrido_A.sh
set -euo pipefail

BASE=${BASE:-base4}
OUT=${OUT:-sweep_A}
NODE=${NODE-granado-compute-17}
PLIST=${PLIST:-"1 2 4 8 12 16 24"}
REPS=${REPS:-3}
MODES=${MODES:-"mpi omp"}
KPAR=${KPAR:-1}
NCORE=${NCORE:-1}
MEM=${MEM:-8000M}
PART=${PART:-phys_fast}
DRY=${DRY:-0}
XINCAR=${XINCAR:-}
MODULE=${MODULE:-vasp/6.3.0-gnu9-openmpV2}   # OpenBLAS recompilado (USE_OPENMP=1); un solo modulo para todo el estudio
TLIM=${TLIM:-}                                       # si se define (HH:MM:SS), sustituye el limite de tiempo de todos los casos

for f in POSCAR KPOINTS INCAR POTCAR; do
  [ -f "$BASE/$f" ] || { echo "ERROR: falta $BASE/$f (ejecuta desde la carpeta que contiene $BASE/)"; exit 1; }
done
grep -qE '^[[:space:]]*NBANDS[[:space:]]*=[[:space:]]*48' "$BASE/INCAR" \
  || { echo "ERROR: $BASE/INCAR no tiene NBANDS = 48"; exit 1; }

BASEABS=$(cd "$BASE" && pwd)
mkdir -p "$OUT"
OUTABS=$(cd "$OUT" && pwd)
POTABS=$(readlink -f "$BASEABS/POTCAR")

tl() { case $1 in 1) echo 00:25:00;; 2) echo 00:15:00;; *) echo 00:10:00;; esac; }

# ---- plantilla del job (un caso). MODE, P y REP llegan por --export ----
cat > "$OUTABS/caso.sbatch" <<'EOF'
#!/bin/bash
# Un caso del barrido. Corre en el directorio del caso (sbatch -D).
ulimit -s unlimited
VASP_MODULE=${VASP_MODULE:?}
module load "$VASP_MODULE" || { echo "FALLA module load $VASP_MODULE"; exit 1; }
MODE=${MODE:?}; P=${P:?}; REP=${REP:-1}
# Evita que OpenBLAS cree hilos dentro de cada hilo/rango (oversubscripcion) en AMBOS modos
export OPENBLAS_NUM_THREADS=1 OMP_NESTED=FALSE

{
  echo "caso: mode=$MODE p=$P rep=$REP job=${SLURM_JOB_ID:-NA}"
  echo "modulo: $VASP_MODULE"; echo "binario: $(which vasp_std)"
  echo "nodo: $(hostname)"; uptime; echo "fecha: $(date -Is)"
  echo "afinidad batch:"; taskset -cp $$
  scontrol show job -d "${SLURM_JOB_ID:-0}" 2>/dev/null | grep -E "CPU_IDs|NumCPUs"
  echo "procesos mas activos del nodo (inicio):"; ps -eo user:12,pcpu,comm --sort=-pcpu | head -6
} > env.txt 2>&1

if [ "$MODE" = mpi ]; then
  export OMP_NUM_THREADS=1
  CMD=(mpirun -np "$P" --bind-to core --map-by core --report-bindings vasp_std)
else
  export OMP_NUM_THREADS=$P OMP_PLACES=cores OMP_PROC_BIND=close OMP_STACKSIZE=512m
  CMD=(mpirun -np 1 --map-by slot:PE="$P" --bind-to core --report-bindings vasp_std)
fi
echo "CMD: ${CMD[*]}" >> env.txt
env | grep -E "^(OMP_|OPENBLAS_)" | sort >> env.txt

T0=$(date +%s.%N)
"${CMD[@]}" > vasp.out 2> vasp.err
RC=$?
T1=$(date +%s.%N)
{ echo "procesos mas activos del nodo (fin):"; ps -eo user:12,pcpu,comm --sort=-pcpu | head -4; } >> env.txt 2>&1

# ---- metricas (de OUTCAR/OSZICAR, no de OSZICAR solo: este queda en buffer si hay timeout) ----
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
KP=$(grep -iE '^[[:space:]]*KPAR' INCAR | head -1 | sed -E 's/.*= *([0-9]+).*/\1/')
NC=$(grep -iE '^[[:space:]]*NCORE' INCAR | head -1 | sed -E 's/.*= *([0-9]+).*/\1/')
{
  echo "mode,p,rep,job,node,t_loop,t_cpu,t_elapsed,t_wall,nloop,nkpts,nbands,mag,etot,rc,kpar,ncore,module"
  echo "$MODE,$P,$REP,${SLURM_JOB_ID:-NA},$(hostname -s),$T_LOOP,$T_CPU,$T_ELA,$T_WALL,$NLOOP,$NKPTS,$NBANDS,$MAG,$ETOT,$RC,$KP,$NC,$VASP_MODULE"
} > metrics.csv
echo "--- metricas ---"; cat metrics.csv

rm -f WAVECAR CHGCAR CHG PROCAR vaspout.h5
[ -f OUTCAR ] && gzip -f OUTCAR
exit 0
EOF
chmod +x "$OUTABS/caso.sbatch"

PREV=""
NCASOS=0
for rep in $(seq 1 "$REPS"); do
  for mode in $MODES; do
    for p in $PLIST; do
      P2=$(printf '%02d' "$p")
      NAME="A_${mode}_p${P2}_r${rep}"
      D="$OUTABS/${mode}_p${P2}_r${rep}"
      if [ -e "$D" ]; then
        echo "salto $NAME: la carpeta ya existe (borrala a mano si quieres repetirlo)"
        continue
      fi
      mkdir -p "$D"
      cp "$BASEABS/POSCAR" "$BASEABS/KPOINTS" "$D/"
      ln -s "$POTABS" "$D/POTCAR"
      sed '$a\' "$BASEABS/INCAR" | grep -vE '^[[:space:]]*(KPAR|NCORE)[[:space:]]*=' > "$D/INCAR" || true
      printf 'KPAR    = %s\nNCORE   = %s\n' "$KPAR" "$NCORE" >> "$D/INCAR"
      if [ -n "$XINCAR" ]; then
        IFS=';' read -ra ITEMS <<< "$XINCAR"
        for it in "${ITEMS[@]}"; do
          key=$(echo "$it" | sed -E 's/^[[:space:]]*([A-Za-z_0-9]+).*/\1/')
          grep -viE "^[[:space:]]*${key}[[:space:]]*=" "$D/INCAR" > "$D/INCAR.tmp" || true
          mv "$D/INCAR.tmp" "$D/INCAR"
          echo "$it" >> "$D/INCAR"
        done
      fi

      if [ "$mode" = mpi ]; then RES="--ntasks=$p --cpus-per-task=1"
      else                       RES="--ntasks=1 --cpus-per-task=$p"; fi
      ARGS=(--parsable -J "$NAME" -p "$PART" -N 1 $RES --hint=nomultithread
            --mem="$MEM" -t "${TLIM:-$(tl "$p")}" -D "$D" -o "slurm_%j.out"
            --export="ALL,MODE=$mode,P=$p,REP=$rep,VASP_MODULE=$MODULE")
      if [ -n "$NODE" ]; then ARGS+=(-w "$NODE"); fi
      if [ -n "$PREV" ]; then ARGS+=(--dependency="afterany:$PREV"); fi

      if [ "$DRY" = 1 ]; then
        echo "DRY: sbatch ${ARGS[*]} $OUTABS/caso.sbatch"
        PREV=""
      else
        PREV=$(sbatch "${ARGS[@]}" "$OUTABS/caso.sbatch")
        echo "$NAME -> job $PREV"
      fi
      NCASOS=$((NCASOS+1))
    done
  done
done
echo "casos preparados: $NCASOS   (carpeta: $OUTABS)"
[ "$DRY" = 1 ] && echo "DRY=1: no se envio nada."
exit 0
