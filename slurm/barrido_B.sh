#!/bin/bash
# barrido_B.sh -- Tarea B: escalamiento debil (B.1) e hibrido MPI x OpenMP (B.2), VASP Fe bcc 4 atomos
#
#  weak: el problema crece con p. Cada rango MPI procesa 16 k-points: p=1 -> 16, p=24 -> 384.
#        KPAR = p (cada rango un grupo de k-points), NCORE = 1, ISYM = -1 (malla completa,
#        sin simetria, para que NKPTS = 16*p exacto). NBANDS = 48 como en A.
#        E_w(p) = t(1)/t(p), con t = tiempo por iteracion SCF (t_loop / nloop).
#  hyb : 24 nucleos fijos, N rangos MPI x T hilos OpenMP, con el caso base de A (KPAR=1, NCORE=1).
#        Por defecto NO incluye 1x24 (ya medido en A.2 como OpenMP p=24, misma configuracion:
#        mpirun -np 1 --map-by slot:PE=24) ni se repite aqui; si lo quieres: HYB="... 1x24".
#
# Uso (desde la carpeta con POSCAR KPOINTS INCAR POTCAR del caso base, igual que barrido_A.sh):
#   DRY=1 BASE=. bash barrido_B.sh            # solo prepara y muestra, no envia
#   BASE=. bash barrido_B.sh                  # prepara y envia todo en cadena
#   MODES=weak PLIST... ver variables abajo
#
# Variables (valor por defecto):
#   BASE=.  OUT=sweep_B  NODE=granado-compute-17  MODES="weak hyb"  REPS=3  REPSTART=1
#   WPLIST="1 2 4 8 12 16 24"   HYB="24x1 12x2 8x3 6x4 4x6 2x12"
#   MEM=8000M  PART=phys_fast  MODULE=vasp/6.3.0-gnu9-openmpV2  TLIM=(limite unico)  DRY=0
#   TIMEBIN=/usr/bin/time   (se usa 'time -v' para la memoria maxima por proceso, si existe)
#
# Orden: repeticion -> modo -> caso. Nunca borra ni sobrescribe: salta carpetas existentes.
# Limite del examen: 50 jobs en cola por particion; este script avisa si prepara mas de 45.
# Si falla con $'\r': sed -i 's/\r$//' barrido_B.sh
set -euo pipefail

BASE=${BASE:-.}
OUT=${OUT:-sweep_B}
NODE=${NODE-granado-compute-17}
MODES=${MODES:-"weak hyb"}
REPS=${REPS:-3}
REPSTART=${REPSTART:-1}
WPLIST=${WPLIST:-"1 2 4 8 12 16 24"}
HYB=${HYB:-"24x1 12x2 8x3 6x4 4x6 2x12"}
MEM=${MEM:-8000M}
PART=${PART:-phys_fast}
MODULE=${MODULE:-vasp/6.3.0-gnu9-openmpV2}
TLIM=${TLIM:-}
DRY=${DRY:-0}
TIMEBIN=${TIMEBIN:-/usr/bin/time}

for f in POSCAR KPOINTS INCAR POTCAR; do
  [ -f "$BASE/$f" ] || { echo "ERROR: falta $BASE/$f"; exit 1; }
done
grep -qE '^[[:space:]]*NBANDS[[:space:]]*=[[:space:]]*48' "$BASE/INCAR" \
  || { echo "ERROR: $BASE/INCAR no tiene NBANDS = 48"; exit 1; }
BASEABS=$(cd "$BASE" && pwd)
mkdir -p "$OUT"
OUTABS=$(cd "$OUT" && pwd)
POTABS=$(readlink -f "$BASEABS/POTCAR")

# malla Gamma por p (16 k-points por rango; producto = 16*p)
mesh() { case $1 in 1) echo "2 4 2";; 2) echo "2 4 4";; 4) echo "4 4 4";; 8) echo "4 4 8";;
         12) echo "4 6 8";; 16) echo "4 8 8";; 24) echo "6 8 8";;
         *) echo "ERROR: p=$1 sin malla definida (usa 1 2 4 8 12 16 24)" >&2; return 1;; esac; }
tl_weak() { echo 00:20:00; }
tl_hyb()  { case $1 in 1|2|3) echo 00:15:00;; 4) echo 00:20:00;; 6) echo 00:30:00;; *) echo 01:00:00;; esac; }

cat > "$OUTABS/caso.sbatch" <<'EOF'
#!/bin/bash
# Un caso de B. MODE (weak|hyb), N (rangos), T (hilos), REP, VASP_MODULE llegan por --export.
ulimit -s unlimited
VASP_MODULE=${VASP_MODULE:?}
module load "$VASP_MODULE" || { echo "FALLA module load $VASP_MODULE"; exit 1; }
MODE=${MODE:?}; N=${N:?}; T=${T:?}; REP=${REP:-1}
export OPENBLAS_NUM_THREADS=1 OMP_NESTED=FALSE
{
  echo "caso: mode=$MODE N=$N T=$T rep=$REP job=${SLURM_JOB_ID:-NA}"
  echo "modulo: $VASP_MODULE"; echo "binario: $(which vasp_std)"
  echo "nodo: $(hostname)"; uptime; echo "fecha: $(date -Is)"
  echo "afinidad batch:"; taskset -cp $$
  scontrol show job -d "${SLURM_JOB_ID:-0}" 2>/dev/null | grep -E "CPU_IDs|NumCPUs"
  echo "procesos mas activos del nodo (inicio):"; ps -eo user:12,pcpu,comm --sort=-pcpu | head -6
} > env.txt 2>&1

if [ "$MODE" = hyb ]; then
  export OMP_NUM_THREADS=$T OMP_PLACES=cores OMP_PROC_BIND=close OMP_STACKSIZE=512m
  CMD=(mpirun -np "$N" --map-by slot:PE="$T" --bind-to core --report-bindings vasp_std)
else
  export OMP_NUM_THREADS=1
  CMD=(mpirun -np "$N" --bind-to core --map-by core --report-bindings vasp_std)
fi
PRE=()
if [ -x "${TIMEBIN:-/usr/bin/time}" ]; then PRE=("${TIMEBIN:-/usr/bin/time}" -v -o time.txt); fi
echo "CMD: ${PRE[*]:-} ${CMD[*]}" >> env.txt
env | grep -E "^(OMP_|OPENBLAS_)" | sort >> env.txt

T0=$(date +%s.%N)
"${PRE[@]}" "${CMD[@]}" > vasp.out 2> vasp.err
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
KP=$(grep -iE '^[[:space:]]*KPAR' INCAR | head -1 | sed -E 's/.*= *([0-9]+).*/\1/')
NC=$(grep -iE '^[[:space:]]*NCORE' INCAR | head -1 | sed -E 's/.*= *([0-9]+).*/\1/')
RSS=$(grep "Maximum resident set size" time.txt 2>/dev/null | awk '{print $NF}')
{
  echo "mode,n,t,rep,job,node,t_loop,t_cpu,t_elapsed,t_wall,nloop,nkpts,nbands,mag,etot,rc,kpar,ncore,maxrss_kb,module"
  echo "$MODE,$N,$T,$REP,${SLURM_JOB_ID:-NA},$(hostname -s),$T_LOOP,$T_CPU,$T_ELA,$T_WALL,$NLOOP,$NKPTS,$NBANDS,$MAG,$ETOT,$RC,$KP,$NC,$RSS,$VASP_MODULE"
} > metrics.csv
echo "--- metricas ---"; cat metrics.csv
rm -f WAVECAR CHGCAR CHG PROCAR vaspout.h5
[ -f OUTCAR ] && gzip -f OUTCAR
exit 0
EOF
chmod +x "$OUTABS/caso.sbatch"

PREV=""; NCASOS=0
prepara() {   # prepara <mode> <N> <T> <rep> <carpeta> <malla|"">
  local mode=$1 n=$2 t=$3 rep=$4 D=$5 mesh=$6
  mkdir -p "$D"
  cp "$BASEABS/POSCAR" "$D/"
  ln -s "$POTABS" "$D/POTCAR"
  if [ -n "$mesh" ]; then
    printf 'Gamma mesh weak scaling, 16 k-points por rango\n0\nGamma\n%s\n0 0 0\n' "$mesh" > "$D/KPOINTS"
    sed '$a\' "$BASEABS/INCAR" | grep -vE '^[[:space:]]*(KPAR|NCORE|ISYM)[[:space:]]*=' > "$D/INCAR" || true
    printf 'KPAR    = %s\nNCORE   = 1\nISYM    = -1\n' "$n" >> "$D/INCAR"
  else
    cp "$BASEABS/KPOINTS" "$D/"
    sed '$a\' "$BASEABS/INCAR" | grep -vE '^[[:space:]]*(KPAR|NCORE)[[:space:]]*=' > "$D/INCAR" || true
    printf 'KPAR    = 1\nNCORE   = 1\n' >> "$D/INCAR"
  fi
}
envia() {     # envia <nombre> <carpeta> <mode> <N> <T> <rep> <limite>
  local name=$1 D=$2 mode=$3 n=$4 t=$5 rep=$6 lim=$7
  local ARGS=(--parsable -J "$name" -p "$PART" -N 1 --ntasks="$n" --cpus-per-task="$t"
              --hint=nomultithread --mem="$MEM" -t "${TLIM:-$lim}" -D "$D" -o "slurm_%j.out"
              --export="ALL,MODE=$mode,N=$n,T=$t,REP=$rep,VASP_MODULE=$MODULE,TIMEBIN=$TIMEBIN")
  if [ -n "$NODE" ]; then ARGS+=(-w "$NODE"); fi
  if [ -n "$PREV" ]; then ARGS+=(--dependency="afterany:$PREV"); fi
  if [ "$DRY" = 1 ]; then echo "DRY: sbatch ${ARGS[*]} $OUTABS/caso.sbatch"; PREV=""
  else PREV=$(sbatch "${ARGS[@]}" "$OUTABS/caso.sbatch"); echo "$name -> job $PREV"; fi
  NCASOS=$((NCASOS+1))
}

for rep in $(seq "$REPSTART" "$REPS"); do
  for mode in $MODES; do
    if [ "$mode" = weak ]; then
      for p in $WPLIST; do
        P2=$(printf '%02d' "$p"); D="$OUTABS/weak_p${P2}_r${rep}"
        if [ -e "$D" ]; then echo "salto weak_p${P2}_r${rep}: ya existe"; continue; fi
        M=$(mesh "$p")
        prepara weak "$p" 1 "$rep" "$D" "$M"
        envia "B_weak_p${P2}_r${rep}" "$D" weak "$p" 1 "$rep" "$(tl_weak)"
      done
    else
      for c in $HYB; do
        n=${c%x*}; t=${c#*x}
        N2=$(printf '%02d' "$n"); T2=$(printf '%02d' "$t"); D="$OUTABS/hyb_N${N2}_T${T2}_r${rep}"
        if [ -e "$D" ]; then echo "salto hyb_N${N2}_T${T2}_r${rep}: ya existe"; continue; fi
        if [ $((n*t)) -ne 24 ]; then echo "ERROR: $c no suma 24 nucleos"; exit 1; fi
        prepara hyb "$n" "$t" "$rep" "$D" ""
        envia "B_hyb_N${N2}_T${T2}_r${rep}" "$D" hyb "$n" "$t" "$rep" "$(tl_hyb "$t")"
      done
    fi
  done
done
echo "casos preparados: $NCASOS   (carpeta: $OUTABS)"
[ "$NCASOS" -gt 45 ] && echo "AVISO: mas de 45 jobs; el limite es 50 en cola por particion."
[ "$DRY" = 1 ] && echo "DRY=1: no se envio nada."
exit 0
