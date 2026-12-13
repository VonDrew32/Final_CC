# Entradas del caso base (Tarea 0)

Sistema: **Fe ferromagnético bcc**, celda de 4 átomos (2×1×1 de la celda cúbica convencional de
2 átomos, a = 2.83 Å), VASP 6.3.0 (`vasp_std`), PBE.

| Archivo | Contenido | md5 (en el cluster) |
|---|---|---|
| `INCAR` | ENCUT 400, PREC Accurate, ISPIN 2, MAGMOM 4*2.5, ISMEAR 1, SIGMA 0.2, EDIFF 1E-6, NELM 40, NBANDS 48, RANDOM_SEED 12345 0 0 | de3f4c01b953731618b3e2ca9787eb35 |
| `KPOINTS` | malla Gamma 4×8×8 (45 k-points irreducibles) | 36e4fc01f30a5c85609cae7e77e71d48 |
| `POSCAR` | Fe, 4 átomos, 5.66 × 2.83 × 2.83 Å | 76dbbf63d147f7d27c048794923cee47 |
| `POTCAR` | **no incluido** (archivo con licencia de VASP). `PAW_PBE Fe 06Sep2000`, `VRHFIN = Fe: d7 s1`, `ENMAX = 267.882 eV` | 2b0ff2d302c10ddf724f84ebeb694fd5 |

`NBANDS = 48` es múltiplo de 48, de modo que toda partición MPI de las pruebas (p = 1, 2, 4, 8, 12,
16, 24) resuelve exactamente el mismo problema sin que VASP reajuste el número de bandas.

Los scripts de `slurm/` añaden `KPAR` y `NCORE` al INCAR de cada caso (y, según la variante,
`XINCAR`), por lo que el INCAR de cada corrida queda guardado en su carpeta de `datos/`.

## Entorno

- Módulo: `vasp/6.3.0-gnu9-openmpV2` (GCC 9.3.0, OpenMPI 4.1.2, OpenBLAS 0.3.17, ScaLAPACK 2.1.0,
  FFTW 3.3.8 con OpenMP). Binario: `/opt/ohpc/pub/apps/vasp/vasp.6.3.0/bin-gnu9-openmpV2/vasp_std`.
- Las primeras pruebas con el módulo `vasp/6.3.0-gnu9-openmp` colgaron las corridas OpenMP
  (conflicto entre los hilos de OpenBLAS y los de OpenMP); el administrador publicó `...openmpV2`
  y todos los resultados de este repositorio usan esa versión.
- Variables: `OPENBLAS_NUM_THREADS=1`, `OMP_NESTED=FALSE`, `OMP_STACKSIZE=512m`,
  `OMP_PROC_BIND=close`, `OMP_PLACES=cores`; lanzador `mpirun` (con `srun` falla PMIx).
- Partición `phys_fast`, nodos de 2 × 18 núcleos (Xeon Gold 6140, 72 hilos de hardware).
