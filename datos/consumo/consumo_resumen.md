| bloque | núcleo-horas |
|---|---|
| A (MPI/OpenMP, escalamiento fuerte) | 140.0 |
| B (debil e hibrido) | 45.7 |
| C.1 variante NSIM = 1 | 0.5 |
| C.1 variante de diagnostico (INIWAV, EDIFF) | 3.0 |
| C.2 (ENCUT y k-points) | 12.3 |
| pruebas y calibracion | 2.6 |
| **total** | **204.0** |

| modo | p | n | tiempo facturado medio (s) | núcleo-horas por cálculo |
|---|---|---|---|---|
| mpi | 1 | 3 | 467 | 0.130 |
| mpi | 2 | 3 | 246 | 0.137 |
| mpi | 4 | 3 | 139 | 0.155 |
| mpi | 8 | 3 | 86 | 0.190 |
| mpi | 12 | 3 | 72 | 0.241 |
| mpi | 16 | 3 | 71 | 0.314 |
| mpi | 24 | 3 | 70 | 0.464 |
| omp | 1 | 3 | 467 | 0.130 |
| omp | 2 | 3 | 399 | 0.222 |
| omp | 4 | 3 | 490 | 0.545 |
| omp | 8 | 3 | 1033 | 2.296 |
| omp | 12 | 3 | 1451 | 4.836 |
| omp | 16 | 3 | 1738 | 7.726 |
| omp | 24 | 3 | 2838 | 18.918 |
