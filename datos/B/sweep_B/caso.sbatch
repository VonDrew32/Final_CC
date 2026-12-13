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
