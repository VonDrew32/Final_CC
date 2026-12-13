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
