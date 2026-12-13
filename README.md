# examen_barrios — Benchmarking de paralelismo de VASP (Ruta A)

Ivan Barrios — Universidad del Norte — Introducción a la Computación Científica, examen final.
Sistema: **Fe bcc ferromagnético** (celda de 4 átomos), VASP 6.3.0 en Granado-HPC, partición `phys_fast`.
El informe es `reporte/reporte_barrios.pdf`; sus fuentes son `reporte/reporte_barrios.tex` (generado con `reporte/construir.py` a partir de `reporte/reporte.md`).

## Estructura

| Carpeta | Contenido |
|---|---|
| `entradas/` | INCAR, KPOINTS, POSCAR del caso base y `README.md` con *md5*, módulo y variables de entorno (el POTCAR no se incluye por su licencia) |
| `slurm/` | `barrido_A.sh` (A, C.1 y variantes), `barrido_B.sh` (débil e híbrido), `barrido_C2.sh` (ENCUT y k-points). Crean una carpeta por caso con su INCAR/KPOINTS, envían los trabajos con `sbatch` y guardan `env.txt` y `metrics.csv` |
| `datos/` | Datos crudos por experimento (`A/`, `B/`, `C1/`, `C2/`, `consumo/`): `metrics.csv`, `env.txt`, `OSZICAR`, INCAR/KPOINTS de cada caso, salidas de Slurm y los `resumen*.csv` |
| `analisis/` | `recolectar.py` (A), `recolectar_B.py` (B), `recolectar_C2.py` y `unir_C2.py` (C.2), `repro_C1.py` (C.1), `consumo.py`, `figuras.py` (todas las figuras y tablas), `parteI.py` |
| `teoria/` | Desarrollo de la Parte I (`parteI.md`) y su salida numérica |
| `reporte/` | Informe en PDF, su fuente en Markdown y las figuras/tablas generadas |

## Cómo se reproduce

```bash
# en el cluster (desde una carpeta con INCAR KPOINTS POSCAR POTCAR del caso base)
BASE=. bash slurm/barrido_A.sh                           # A.1 / A.2 (MODES="mpi omp", PLIST, REPS)
TLIM=05:00:00 MODES=omp PLIST="24" BASE=. bash slurm/barrido_A.sh   # OpenMP p=24 con límite largo
BASE=. bash slurm/barrido_B.sh                           # B.1 y B.2
BASE=. bash slurm/barrido_C2.sh                          # C.2
XINCAR="INIWAV = 0;EDIFF = 1E-10;NELMIN = 20;NELM = 20" PLIST="1 4 16 24" REPS=2 MODES=mpi OUT=sweep_C1 BASE=. bash slurm/barrido_A.sh   # C.1 (variante diagnóstica)
# análisis (en cualquier máquina con Python, numpy y matplotlib)
cd analisis && python3 figuras.py --datos ../datos --out ../reporte/figuras
cd ../reporte && python3 construir.py
```

## Notas

- Todos los resultados usan el módulo `vasp/6.3.0-gnu9-openmpV2` y `--hint=nomultithread` (cada CPU de Slurm es un núcleo físico).
- Las series no están todas en el mismo nodo (A y B en el nodo 17; OpenMP p = 24 en los nodos 16 y 17; C.1 variantes y C.2 en el 14); ver D.2 del informe.
- `datos/C2/sweep_C2/enc_*` es la primera tanda de ENCUT, medida mientras otro usuario cargaba el nodo; sus energías son válidas pero sus tiempos no. Los tiempos de `enc` usados en el informe vienen de `datos/C2/sweep_C2b/`.
- `datos/A/sweep_A_omp/omp_p24_r*` son las tres corridas que agotaron el tiempo (30 min); se conservan como evidencia y no se tienen en cuenta en los resúmenes.
- Consumo total: 204.0 núcleo-h (`datos/consumo/sacct_final.txt`, `consumo_resumen.md`).
