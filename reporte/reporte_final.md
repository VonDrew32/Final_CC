---
title: "Benchmarking de paralelismo de VASP 6.3.0 en Granado-HPC"
subtitle: "Examen final — Introducción a la Computación Científica — Ruta A (VASP) — Fe bcc ferromagnético"
author: "Ivan Barrios — Universidad del Norte"
date: "Diciembre de 2026"
lang: es
fontsize: 10pt
geometry: margin=1.9cm
header-includes:
  - \usepackage{booktabs}
  - \usepackage{float}
  - \floatplacement{figure}{H}
  - \setlength{\parskip}{3pt}
  - \renewcommand{\arraystretch}{1.08}
  - \usepackage{etoolbox}
  - \AtBeginEnvironment{longtable}{\footnotesize}
---

# Resumen

Se midió el escalamiento de VASP 6.3.0 (`vasp_std`, módulo `vasp/6.3.0-gnu9-openmpV2`) con **Fe bcc ferromagnético**
(celda de 4 átomos, malla Γ 4×8×8, ENCUT 400 eV, 48 bandas) en nodos de la partición `phys_fast`, con 24 núcleos físicos
como máximo. Resultados principales (datos, scripts y figuras en el repositorio `examen_barrios/`):

- **t(1) = 462.0 ± 0.9 s** (15 iteraciones SCF, 133 MB). Con MPI, S(16) = 7.11 (E = 0.44); la aceleración **satura en p ≈ 16** y
  baja a 6.71 en p = 24. Un ajuste de Amdahl puro (f ≈ 0.08–0.09) describe mal los datos; con un sobrecosto lineal c·(p−1)
  el error baja a ≤ 2.4 % (f ≈ 0.027, c ≈ 0.107 s por rango e iteración).
- **OpenMP no escala** para este sistema: S máximo = 1.17 (p = 2) y S < 1 desde p = 4; con 24 hilos tarda ≈ 40 veces más que 24 rangos MPI.
- **Débil (B.1):** E_w(24) = 0.68 sin ningún "acantilado"; la memoria total crece como p² (15.0 GB en p = 24) porque la memoria *por rango* crece linealmente con p.
- **Híbrido (B.2):** la mejor combinación es 24×1 (4.39 s/iter); 12×2 cuesta +5 % en tiempo y ahorra 44 % de memoria.
- **Reproducibilidad (C.1):** hasta p = 8 y en todos los casos OpenMP las energías coinciden con p = 1 dentro del ruido entre repeticiones
  (≈ 10⁵ ε·|E|, ≈ 10⁻⁹ eV); para p ≥ 12 las primeras iteraciones difieren decenas de eV y la energía final difiere 4×10⁻⁸ – 2×10⁻⁷ eV
  (5×10⁶ – 3×10⁷ ε·|E|). Con convergencia estricta todos los p coinciden dentro de la resolución del OUTCAR.
- **Recomendación (D.1):** `phys_fast`, MPI puro con **12 rangos** (67 s, 0.24 núcleo-h por cálculo); con 8 rangos se minimiza el costo (0.19 núcleo-h).

# 1. Parte I — Modelos y métricas de paralelismo

*(El desarrollo completo y el script de los cálculos están en `teoria/parteI.md` y `analisis/parteI.py`.)*

**Problema 1.** *(a)* Con T(p) = fT(1) + (1−f)T(1)/p resulta **S(p) = 1/[f + (1−f)/p]** y S(∞) = 1/f.
*(b)* Para f = 0.05: **S(24) = 1/(0.05 + 0.95/24) = 11.16** (E = 0.465) y **S(∞) = 20**.
*(c)* Gustafson: si s es la fracción serial *del tiempo en la máquina paralela*, S_G(p) = s + p(1−s) = p − s(p−1); con s = 0.05, S_G(24) = 22.85.
Es más optimista porque Amdahl fija el tamaño del problema y la parte serial acaba dominando; Gustafson supone que el problema crece con p, de modo que
la fracción serial del tiempo total disminuye. *(d)* Amdahl ↔ escalamiento **fuerte** (tamaño fijo); Gustafson ↔ escalamiento **débil** (trabajo por procesador fijo).

**Problema 2.** *(a)* OpenMP: los hilos de un proceso comparten un único espacio de direcciones (variables `shared`; cada hilo tiene pila y variables `private`);
la comunicación es implícita y se sincroniza con barreras, `critical`, `atomic` y reducciones (riesgos: carreras, falso compartir, ancho de banda de memoria).
MPI: cada proceso tiene su propia memoria; no se ve la de otro rango y los datos se copian con mensajes explícitos (`MPI_Send/Recv`, `MPI_Allreduce`);
los datos replicados se multiplican por el número de rangos. *(b)* El límite natural de OpenMP es **un nodo**: 2×18 = 36 núcleos físicos (72 hilos con hyperthreading,
de modo que más de 36 hilos solo aportan una ganancia pequeña en código limitado por cómputo y ancho de banda); en la práctica lo limitan antes el ancho de banda de memoria y el acceso NUMA entre los dos sockets.
*(c)* OpenMP necesita memoria coherente compartida, que solo existe dentro de un nodo; MPI no supone memoria común y comunica por la red, así que sus procesos pueden estar en cualquier nodo y se suma además la memoria de todos.

**Problema 3.** E(p) = S(p)/p = t(1)/(p·t(p)). Con t(1) = 100, t(4) = 30, t(16) = 11 y t(24) = 9 s:

| p | 4 | 16 | 24 |
|---|---|---|---|
| S(p) | 3.333 | 9.091 | 11.111 |
| E(p) | 0.833 | 0.568 | 0.463 |
| f de Karp–Flatt | 0.0667 | 0.0507 | 0.0504 |

La eficiencia cae por debajo de 50 % **entre 16 y 24 núcleos** (interpolación lineal: p ≈ 21.2); con f = 0.05, E(p) = 1/[1 + f(p−1)] < 0.5 ⇔ p > 21, es decir, **a partir de 22 núcleos**.
La fracción serial efectiva (ajuste de mínimos cuadrados ponderados de T = a + b/p: a = 4.99 s, b = 96.85 s) es **f = 0.049 ≈ 0.05** (S(∞) ≈ 20).

# 2. Tarea 0 — Sistema, caso base y metodología

**Sistema.** Fe bcc ferromagnético, PBE (`PAW_PBE Fe 06Sep2000`, ENMAX = 267.9 eV), celda 2×1×1 de la celda cúbica de 2 átomos
(a = 2.83 Å; 5.66×2.83×2.83 Å, 4 átomos). `entradas/` contiene INCAR, KPOINTS y POSCAR con sus *md5*; el POTCAR no se incluye por su licencia (solo su *md5*).
INCAR: ENCUT 400, PREC Accurate, ISPIN 2, `MAGMOM = 4*2.5`, ISMEAR 1, SIGMA 0.2, **EDIFF 1E-6**, NELM 40, LWAVE/LCHARG = .FALSE., `RANDOM_SEED = 12345 0 0`.
KPOINTS: Γ 4×8×8 (45 k-points irreducibles). **NBANDS = 48**, múltiplo de 48, para que *toda* partición p ∈ {1, 2, 4, 8, 12, 16, 24} resuelva exactamente el mismo problema.
Cada caso fija además `KPAR = 1` y `NCORE = 1` de forma explícita.

**Resultado del caso base** (p = 1): 15 iteraciones SCF, `LOOP+` = 462.0 s, E = −32.94751 eV, magnetización total 8.7569 μ_B (2.19 μ_B/átomo), MaxRSS 133 MB, tiempo facturado 7 min 46 s.

**Entorno controlado.** Módulo `vasp/6.3.0-gnu9-openmpV2` (GCC 9.3, OpenMPI 4.1.2, OpenBLAS 0.3.17, FFTW 3.3.8, ScaLAPACK 2.1.0); el módulo anterior (`...-openmp`) colgó las corridas OpenMP
(OpenBLAS con bucles OpenMP anidados) y se descartó. Variables: `OPENBLAS_NUM_THREADS=1`, `OMP_NESTED=FALSE`, `OMP_STACKSIZE=512m`, `OMP_PROC_BIND=close`, `OMP_PLACES=cores`.
Lanzador `mpirun` (con `srun` falla PMIx). Todos los trabajos usan `--hint=nomultithread`: **cada "CPU" de Slurm es un núcleo físico** (afinidad `0-23,36-59`, 24 CPU facturadas), sin hyperthreading.
MPI: `mpirun -np p --bind-to core --map-by core`; OpenMP e híbrido: `--map-by slot:PE=T --bind-to core`; los enlaces (`--report-bindings`) y la afinidad se guardan en cada caso.

**Métrica.** Tiempo `LOOP+ real time` del OUTCAR dividido por el número de iteraciones SCF (t/iter), porque MPI p = 24 converge en 14 iteraciones y el resto en 15; S y E se calculan con t/iter.
Cada punto de A tiene 3 repeticiones (media ± desviación estándar muestral). Cada experimento se programa con un script (`slurm/`) que crea una carpeta por caso con INCAR, `env.txt` (nodo, carga, afinidad, entorno), `metrics.csv` y la salida; los datos crudos están en `datos/`.

**Control de versiones y consumo.** El repositorio tiene el historial de `git log`. El consumo se documenta con `sacct` (`datos/consumo/`): el total facturado fue de **204.0 núcleo-horas** (`sacct`, `CPUTimeRAW`: A 140.0, B 45.7, C.1 3.5, C.2 12.3 y pruebas/calibración 2.6), dentro del presupuesto de 250. Incluye todo lo fallido o cancelado; las tres repeticiones iniciales de OpenMP p = 24 que agotaron el tiempo y su repetición con límite de 5 h suman 85.6 núcleo-h, es decir, el 42 % del total. Registro completo en `datos/consumo/sacct_final.txt` (`sacct -u $USER -S 2026-12-08 -X`).

# 3. Parte II-A — Escalamiento fuerte

## A.1 y A.2 Tiempos

MPI (`--ntasks=p --cpus-per-task=1`) y OpenMP (`--ntasks=1 --cpus-per-task=p`, 1 rango con p hilos), 3 repeticiones por punto, en un mismo nodo.

| modo | p | n | t_loop media ± sd (s) | iter | t/iter media ± sd (s) | S | E | RSS (MB) |
|---|---|---|---|---|---|---|---|---|
| mpi | 1 | 3 | 462.0 ± 0.9 | 15 | 30.799 ± 0.057 | 1.00 ± 0.00 | 1.00 ± 0.00 | 133 |
| mpi | 2 | 3 | 241.5 ± 0.6 | 15 | 16.103 ± 0.042 | 1.91 ± 0.01 | 0.96 ± 0.00 | 169 |
| mpi | 4 | 3 | 134.5 ± 0.3 | 15 | 8.966 ± 0.023 | 3.44 ± 0.01 | 0.86 ± 0.00 | 248 |
| mpi | 8 | 3 | 80.8 ± 0.2 | 15 | 5.387 ± 0.010 | 5.72 ± 0.02 | 0.71 ± 0.00 | 397 |
| mpi | 12 | 3 | 67.0 ± 0.1 | 15 | 4.470 ± 0.007 | 6.89 ± 0.02 | 0.57 ± 0.00 | 554 |
| mpi | 16 | 3 | 65.0 ± 0.1 | 15 | 4.330 ± 0.006 | 7.11 ± 0.02 | 0.44 ± 0.00 | 716 |
| mpi | 24 | 3 | 64.3 ± 0.6 | 14 | 4.591 ± 0.046 | 6.71 ± 0.07 | 0.28 ± 0.00 | 1055 |
| omp | 1 | 3 | 461.4 ± 1.9 | 15 | 30.758 ± 0.127 | 1.00 ± 0.01 | 1.00 ± 0.01 | 133 |
| omp | 2 | 3 | 392.5 ± 0.8 | 15 | 26.168 ± 0.051 | 1.17 ± 0.01 | 0.59 ± 0.00 | 138 |
| omp | 4 | 3 | 484.1 ± 2.2 | 15 | 32.274 ± 0.145 | 0.95 ± 0.01 | 0.24 ± 0.00 | 147 |
| omp | 8 | 3 | 1026.8 ± 19.2 | 15 | 68.455 ± 1.279 | 0.45 ± 0.01 | 0.06 ± 0.00 | 150 |
| omp | 12 | 3 | 1443.8 ± 16.8 | 15 | 96.251 ± 1.122 | 0.32 ± 0.00 | 0.03 ± 0.00 | 149 |
| omp | 16 | 3 | 1731.3 ± 46.6 | 15 | 115.421 ± 3.109 | 0.27 ± 0.01 | 0.02 ± 0.00 | 152 |
| omp | 24 | 3 | 2830.2 ± 226.7 | 15 | 188.683 ± 15.115 | 0.16 ± 0.01 | 0.01 ± 0.00 | 153 |


## A.3 Aceleración y eficiencia

![Aceleración S(p) y eficiencia E(p) (por iteración SCF) frente a p, con barras de ±1 s; ideal (discontinua), ajuste de Amdahl y Amdahl con sobrecosto.](figuras/figA3_speedup_eficiencia.png){width=96%}

**Ajustes** (sobre t/iter de MPI, mínimos cuadrados ponderados por 1/T con coeficientes ≥ 0, `analisis/figuras.py`):

| Modelo | f | S(∞) | error máx. en t |
|---|---|---|---|
| Amdahl, p ≤ 16 | 0.077 | 13.0 | 7.5 % |
| Amdahl, todos los p | 0.095 | 10.5 | 17.4 % |
| Amdahl + c·(p−1) | 0.027 | 37.1 (sin sobrecosto) | 2.4 % |

La métrica de Karp–Flatt e(p) = (1/S − 1/p)/(1 − 1/p) **crece** con p (0.046, 0.055, 0.057, 0.067, 0.083, 0.112 para p = 2, 4, 8, 12, 16, 24), lo que indica que el sobrecosto aumenta con p
y que un Amdahl puro (f constante) no basta. El modelo con c·(p−1) (c = 0.107 s por rango e iteración) predice el máximo de S en p* = √(β/c) ≈ 17, que coincide con la saturación observada (S(16) = 7.11 > S(24) = 6.71).
OpenMP (S < 1 salvo p = 2) no admite un ajuste de Amdahl con sentido (f → 1).

**Discusión de las desviaciones del caso ideal.**

- *Comunicación y granularidad (MPI).* Con NBANDS = 48 y `NCORE = 1`, cada rango tiene 12 bandas con p = 4, 6 con p = 8, 4 con p = 12, 3 con p = 16 y solo 2 con p = 24: el trabajo local por rango y por reducción colectiva (`MPI_Allreduce`, transposiciones de FFT) se vuelve muy pequeño y el costo colectivo, que crece con p, domina. Es la explicación más coherente con el término c·(p−1); no se separó experimentalmente de los demás efectos.
- *Balance de carga.* 48 bandas se reparten de forma exacta para todo p probado, de modo que no hay desbalance de bandas; las partes no paralelizadas (E/S, inicialización, la parte serial f) sí lo son.
- *Ancho de banda de memoria y sockets.* Los 24 núcleos asignados son 18 del socket 0 y 6 del socket 1 (cores 0–23); en p = 24 hay tráfico entre sockets y 24 rangos comparten los canales de memoria, lo que es compatible con la caída de p = 16 a 24 (hipótesis, no aislada: p = 24 también converge en una iteración menos y sus rangos tienen solo 2 bandas).
- *Hyperthreading.* No se usó (`--hint=nomultithread`): cada rango o hilo ocupa un núcleo físico completo, así que la eficiencia no está inflada por hilos de hardware.
- *OpenMP.* El tiempo de CPU es ≈ hilos × tiempo transcurrido, es decir, los hilos están ocupados pero no avanzan: la malla FFT de este sistema es muy pequeña y las regiones paralelas de VASP son cortas, de modo que domina la sincronización (barreras y espera activa) y la contención de memoria. Dos hechos adicionales: p = 24 tuvo tiempo agotado a los 30 min en las tres repeticiones iniciales (evidencia en `datos/A/sweep_A_omp/`) y se repitió con límite de 5 h (CV = 8 %, la mayor variabilidad de todo el estudio, con otro usuario compartiendo el nodo en una repetición).

# 4. Parte II-B — Escalamiento débil e híbrido

## B.1 Escalamiento débil

Se mantienen **16 k-points por rango** (mallas Γ 2×4×2, 2×4×4, 4×4×4, 4×4×8, 4×6×8, 4×8×8 y 6×8×8 para p = 1, 2, 4, 8, 12, 16, 24), `KPAR = p`, `NCORE = 1`, `ISYM = −1` (NKPTS = 16p exactamente) y la misma celda y ENCUT. E_w(p) = t(1)/t(p) con tiempo por iteración (17 iteraciones en p = 1, 4, 12 y 15 en el resto).

![B.1: eficiencia débil, memoria por rango y memoria total (con el ajuste lineal y el tope de 62 600 MB).](figuras/figB1_debil_memoria.png){width=100%}

| p | NKPTS | t/iter (s) | E_w | RSS total (MB) | RSS por rango (MB) |
|---|---|---|---|---|---|
| 1 | 16 | 11.53 | 1.000 | 89 | 89 |
| 2 | 32 | 12.09 | 0.954 | 208 | 104 |
| 4 | 64 | 12.45 | 0.926 | 593 | 148 |
| 8 | 128 | 13.82 | 0.834 | 1 937 | 242 |
| 12 | 192 | 14.33 | 0.805 | 4 058 | 338 |
| 16 | 256 | 16.10 | 0.716 | 6 933 | 433 |
| 24 | 384 | 17.02 | 0.678 | 15 029 | 626 |

**Problemas de memoria.** La memoria *por rango* crece linealmente con p (RSS/rango ≈ 58 + 23.5·p MB, ≈ 1.5 MB por k-point de la malla *completa*), de modo que la memoria *total* ≈ p·(58 + 23.5·p) MB crece como **p²**: 15.0 GB en p = 24 (frente a 8 GB solicitados con `--mem`, que Slurm no hace cumplir aquí), y la extrapolación alcanzaría el tope de 62 600 MB por trabajo hacia p ≈ 50.
Esto es lo contrario de un escalamiento débil ideal, donde la memoria por rango debería ser constante: en VASP cada rango conserva estructuras dimensionadas con el número total de k-points aunque solo calcule 16 (interpretación coherente con el ajuste; no se verificó en el código). Esa huella creciente añade presión de caché y de ancho de banda y probablemente explica en parte la caída suave de E_w (sin ningún salto asociado a la red o a los sockets); con estos datos no se puede separar de la comunicación. MaxRSS de `sacct` se muestrea cada ≈ 30 s y es una cota inferior para trabajos cortos.

## B.2 Escalamiento híbrido MPI × OpenMP (24 núcleos)

KPAR = 1, NCORE = 1, 3 repeticiones por combinación; tiempo por iteración y memoria total (MaxRSS de `sacct`, suma de todos los rangos).

![B.2: tiempo por iteración y memoria total para NMPI × NOMP = 24.](figuras/figB2_hibrido.png){width=96%}

| NMPI × NOMP | t/iter (s) | relativo al mejor | RSS total (MB) | iteraciones |
|---|---|---|---|---|
| **24 × 1** | **4.39** | 1.00 | 1 055 | 14 |
| 12 × 2 | 4.60 | 1.05 | 589 | 15 |
| 8 × 3 | 6.06 | 1.38 | 438 | 15 |
| 6 × 4 | 8.59 | 1.96 | 378 | 15 |
| 4 × 6 | 13.99 | 3.19 | 286 | 15 |
| 2 × 12 | 55.87 | 12.7 | 202 | 15 |
| 1 × 24 (A.2) | 180.17 | 41.1 | 153 | 15 |

**Óptimo:** 24×1 (puro MPI) es el más rápido y 12×2 es el compromiso si importa la memoria (−44 % de memoria por +5 % de tiempo). La memoria baja al aumentar los hilos porque hay menos copias replicadas por rango, pero ese ahorro es irrelevante a este tamaño (≤ 1.1 GB) y se paga con un tiempo que crece mucho más rápido que el ahorro (misma causa que en A.2).
**Verificación de afinidad:** en cada corrida `mpirun --report-bindings` imprime el enlace de cada rango (guardado en `vasp.err`), p. ej. 6×4: rango 0 → cores 0–3, rango 3 → cores 12–15, rango 5 → cores 20–23 (socket 1); `OMP_PLACES=cores` coloca un hilo por núcleo físico.

## B.3 Topología y NUMA

Cada nodo tiene 2 sockets × 18 núcleos (2 dominios NUMA, con su memoria local). Con 24 CPU asignadas, `mpirun` usa los cores 0–23: **18 en el socket 0 y 6 en el socket 1**.
Los rangos de 24×1, 12×2, 8×3 y 4×6 caben completos en un socket; los de **6×4 (rango 4: cores 16–17 del socket 0 y 18–19 del socket 1), 2×12 (rango 1: cores 12–17 y 18–23) y 1×24** cruzan ambos sockets (lo muestran los enlaces de `--report-bindings`).
Cuando un proceso MPI con hilos abarca dos sockets, sus hilos acceden a memoria que reside (por *first touch*) en un solo dominio NUMA: parte de los accesos son remotos, con mayor latencia y menor ancho de banda a través del enlace entre sockets, y la coherencia de caché entre sockets es más cara (falso compartir y reducciones de OpenMP lo sufren más). La buena práctica es que cada rango MPI quede dentro de un socket (o dominio NUMA) y que los hilos de un rango compartan caché L3/dominio.
En nuestros datos no se ve un salto atribuible al cruce: 6×4 (8.59 s) y 2×12 (55.9 s) siguen la misma tendencia creciente con los hilos que 4×6, que no cruza (13.99 s), porque el efecto dominante del número de hilos (sección A.3) tapa el de NUMA; aislarlo exigiría una variante alineada por socket (`--ntasks-per-socket`, 12 hilos por socket) que no se ejecutó.

# 5. Parte II-C — Precisión numérica y reproducibilidad

## C.1 Reproducibilidad en función de p

Magnitud física: la energía total de VASP, comparada con p = 1 (repetición 1 del mismo modo) **iteración por iteración** (líneas DAV/RMM del OSZICAR, 12 cifras significativas) y al final (OUTCAR, 8 decimales), en unidades de ε_mach·|E| con ε_mach = 2⁻⁵² = 2.22×10⁻¹⁶ (ε·|E| = 7.3×10⁻¹⁵ eV). Resolución: 10⁻¹⁰ eV ≈ 1.4×10⁴ ε·|E| en el OSZICAR y 10⁻⁸ eV ≈ 1.4×10⁶ ε·|E| en el OUTCAR; no se pueden resolver diferencias menores.

| caso | modo | p | dE iter. 1 (eV) | dE iter. 1 (ε·\|E\|) | máx. dE (ε·\|E\|) | dE final (eV) | dE final (ε·\|E\|) |
|---|---|---|---|---|---|---|---|
| base | MPI | 4 | 4.0e−9 | 8.7e4 | 1.5e5 | 0 | 0 |
| base | MPI | 8 | 3.0e−9 | 6.5e4 | 1.4e5 | 0 | 0 |
| base | MPI | 12 | −40.6 | 8.8e14 | 2.7e15 | 4.0e−8 | 5.5e6 |
| base | MPI | 16 | −75.9 | 1.7e15 | 4.1e15 | 5.0e−8 | 6.8e6 |
| base | MPI | 24 | −121.4 | 2.6e15 | 5.6e15 | 2.0e−7 | 2.7e7 |
| base | OpenMP | 4 / 16 / 24 | ≤ 1.0e−9 | 2.2e4 | ≤ 1.1e5 | 0 | 0 |
| diag. | MPI | 4 | 1.0e−9 | 2.2e4 | 1.7e5 | 0 | 0 |
| diag. | MPI | 16 | −75.9 | 1.7e15 | 2.8e15 | 0 | 0 |
| diag. | MPI | 24 | −121.4 | 2.6e15 | 4.0e15 | 0 | 0 |
| NSIM = 1 (5 it.) | MPI | 8 | — | 8.1e14 | 2.7e16 | −2.5e−4 (sin converger) | — |
| NSIM = 1 (5 it.) | MPI | 12 | — | 1.5e15 | 4.1e16 | −3.0e−4 (sin converger) | — |
| NSIM = 1 (5 it.) | MPI | 16 | — | 2.2e15 | 4.8e16 | −3.1e−4 (sin converger) | — |
| NSIM = 1 (5 it.) | MPI | 24 | — | 3.0e15 | 5.5e16 | −3.2e−4 (sin converger) | — |

*(Medianas de 3 repeticiones en el caso base y de 2 en la variante diagnóstica; "diag." = INIWAV = 0, EDIFF = 1E−10, 20 iteraciones fijas; "NSIM = 1" = prueba de 5 iteraciones fijas con una repetición, comparada con p = 1 con el mismo `NSIM`. Las diferencias se calculan siempre respecto a la repetición 1 de p = 1.)*

![C.1: |E_p − E_1|/(ε·|E|) por iteración SCF (MPI, repetición 1). La línea discontinua es el ruido entre repeticiones de p = 1; un 0 exacto se dibuja en 10³.](figuras/figC1_reproducibilidad.png){width=100%}

**Lectura de los resultados.**

1. **Hay un piso de ruido de ≈ 10⁵ ε·|E| incluso a p fijo.** Dos corridas de p = 1 (un solo rango, un solo hilo, sin ninguna reducción MPI ni OpenMP) difieren hasta 2×10⁻⁹ eV (≈ 3×10⁵ ε·|E|) desde la primera iteración y solo 1–2 de 15 iteraciones son idénticas; lo mismo ocurre al repetir p = 4, 8 o cualquier OpenMP. No es, por tanto, atribuible al orden de las reducciones de p: es no determinismo de otro origen (hipótesis sin verificar: algoritmos de FFT/BLAS o alineaciones de memoria que dependen del tiempo o del entorno de la corrida).
2. **p = 4, p = 8 y todo OpenMP (p ≤ 24) coinciden con p = 1 dentro de ese piso.** El efecto del orden de las sumas (reducciones de `MPI_Allreduce` y `!$omp reduction`), que produce diferencias de orden ε·√N relativas en una suma de N términos, queda por debajo de la resolución de este experimento: **cota superior ≈ 3×10⁵ ε·|E| (máximos individuales; medianas ≈ 1.5×10⁵; ≈ 10⁻⁹ eV)** en la energía.
3. **Para p ≥ 12 (MPI) la trayectoria SCF es distinta**, con diferencias de decenas de eV en las dos primeras iteraciones (≈ 10¹⁵ ε·|E|), idénticas en las tres repeticiones y con los mismos valores en la variante con `INIWAV = 0`, lo que descarta que sea la inicialización aleatoria. La diferencia no es un error de redondeo (un redondeo sería $\lesssim$ 10⁶ ε·|E|): es el camino de un diagonalizador iterativo distinto. Con EDIFF = 1E−6 la corrida se detiene en puntos distintos de esa trayectoria (p = 24 termina en 14 iteraciones), de ahí 4×10⁻⁸ – 2×10⁻⁷ eV (5×10⁶ – 3×10⁷ ε·|E|) en la energía final, ≈ 10⁻⁷ eV/átomo, mucho menor que cualquier tolerancia física. Con EDIFF = 1E−10 y 20 iteraciones, **todos los p dan la misma energía final** y las diferencias de p = 16 y 24 decaen de 10¹⁵ a ≈ 1.5×10⁵ ε·|E| en la iteración 20, es decir, hasta el piso de ruido.
4. **La causa del umbral queda sin determinar, pero `NSIM` interviene.** `NSIM` (= 4 por defecto) es el número de bandas que el Davidson optimiza a la vez en cada rango; con NBANDS = 48 hay 12, 6, 4, 3 y 2 bandas por rango para p = 4, 8, 12, 16 y 24. Mi hipótesis inicial (que bastaba "bandas por rango ≤ NSIM") **no se sostiene**: con `NSIM = 1` (5 iteraciones fijas) *todos* los p ≥ 8 difieren de p = 1 (p = 8, 12, 16 y 24: 45, 86, 121 y 167 eV como máximo), incluido p = 8, que con `NSIM = 4` coincidía con p = 1. Es decir, el umbral se mueve al cambiar `NSIM`, pero no desaparece. Quedan descartadas la inicialización aleatoria (`INIWAV = 0`) y, por su tamaño (10¹⁵ ε·|E|, diez órdenes sobre el piso de ruido), cualquier efecto de redondeo u orden de reducción. Lo compatible con los datos es que el camino del diagonalizador por bloques dependa de cómo se agrupan las bandas entre rangos, pero no se demostró (queda como pregunta abierta). No afecta al resultado final: con convergencia estricta todos los p coinciden.

**Relación con el orden de las reducciones.** En aritmética de punto flotante (a+b)+c ≠ a+(b+c): una reducción paralela suma parciales en un orden que depende de p, y el resultado puede cambiar en el último bit sin que el código sea incorrecto. Aquí ese efecto, si existe, es $\lesssim$ 3×10⁵ ε·|E| y no se distingue del no determinismo a p fijo; las diferencias grandes con p ≥ 12 no son un efecto de ese tipo.
Para comparar: ε_simple = 1.19×10⁻⁷ = 5.4×10⁸ ε_doble; las diferencias de energía final del caso base (≤ 2.7×10⁷ ε_doble) quedan por debajo de ε_simple relativo, y la variación entre algoritmos de diagonalización (10¹⁵ ε_doble en las primeras iteraciones) es varios órdenes mayor que cualquier redondeo.

## C.2 Error frente a costo (ENCUT y malla de k-points)

8 rangos MPI, una repetición por punto (la serie de ENCUT se repitió porque la primera tanda compartió nodo con otro usuario; ver D.2). Referencia: el punto más alto de cada serie (ENCUT = 800 eV; malla 10×20×20); el costo es el tiempo por iteración SCF (el número de iteraciones varía entre 13 y 16) y los núcleo-horas = 8·t_loop/3600.

![C.2: error de energía por átomo respecto a la referencia y tiempo por iteración, frente a ENCUT (izquierda) y a NKPTS (derecha). Líneas: 1 y 0.1 meV/átomo.](figuras/figC2_error_costo.png){width=96%}

| serie | valor | NKPTS | NPW | iter | t_loop (s) | t/iter (s) | h·núcleo | |ΔE| (meV/átomo) | |Δm| (μB) |
|---|---|---|---|---|---|---|---|---|---|
| enc | 250.0 | 45 | 422 | 14 | 36.5 | 2.61 | 0.081 | 24.863 | 0.0463 |
| enc | 300.0 | 45 | 552 | 15 | 33.2 | 2.22 | 0.074 | 8.694 | 0.0034 |
| enc | 350.0 | 45 | 692 | 15 | 75.0 | 5.00 | 0.167 | 4.872 | 0.001 |
| enc | 400.0 | 45 | 855 | 15 | 81.2 | 5.41 | 0.180 | 0.410 | 0.0008 |
| enc | 450.0 | 45 | 1004 | 15 | 63.4 | 4.23 | 0.141 | 0.032 | 0.0014 |
| enc | 500.0 | 45 | 1184 | 13 | 108.4 | 8.34 | 0.241 | 0.380 | 0.0 |
| enc | 600.0 | 45 | 1540 | 13 | 119.9 | 9.22 | 0.266 | 0.011 | 0.0001 |
| enc | 700.0 | 45 | 1936 | 13 | 127.6 | 9.82 | 0.284 | 0.074 | 0.0 |
| enc | 800.0 | 45 | 2361 | 13 | 179.6 | 13.82 | 0.399 | 0.000 | 0.0 |
| kpt | 1x2x2 | 3 | 855 | 16 | 7.3 | 0.46 | 0.016 | 1020.530 | 0.7084 |
| kpt | 2x4x4 | 12 | 855 | 15 | 22.2 | 1.48 | 0.049 | 38.660 | 0.8544 |
| kpt | 3x6x6 | 20 | 855 | 16 | 38.6 | 2.41 | 0.086 | 5.304 | 0.279 |
| kpt | 4x8x8 | 45 | 855 | 15 | 81.0 | 5.40 | 0.180 | 0.461 | 0.0429 |
| kpt | 5x10x10 | 63 | 855 | 15 | 115.5 | 7.70 | 0.257 | 2.429 | 0.008 |
| kpt | 6x12x12 | 112 | 855 | 13 | 182.0 | 14.00 | 0.405 | 1.250 | 0.0002 |
| kpt | 8x16x16 | 225 | 855 | 13 | 361.4 | 27.80 | 0.803 | 0.526 | 0.0024 |
| kpt | 10x20x20 | 396 | 855 | 16 | 739.4 | 46.21 | 1.643 | 0.000 | 0.0 |


- **ENCUT:** a partir de 400 eV el error está por debajo de 1 meV/átomo (0.41); 450 eV (0.03) es el primer punto bajo 0.1, pero 500 eV vuelve a 0.38: la convergencia **no es monótona** (ruido de ±0.4 meV/átomo, plausiblemente por los saltos de la malla FFT con `PREC = Accurate`; hipótesis sin verificar). El costo por iteración sube de 5.4 s (400 eV) a 13.8 s (800 eV, ×2.5) sin ganancia de error: el punto de rendimientos decrecientes está en ≈ 400 eV para una tolerancia de 1 meV/átomo.
- **Malla de k-points:** el costo es lineal en NKPTS (≈ 0.12 s por k-point y por iteración SCF, en 8 rangos); la energía converge lentamente y no de forma monótona: las diferencias entre mallas consecutivas son 2.9 (4×8×8→5×10×10), 1.2, 0.7 y 0.5 meV/átomo (hasta 10×20×20). Ninguna malla probada alcanza 0.1 meV/átomo entre pasos consecutivos y 8×16×16 es la primera por debajo de 1 meV/átomo respecto de la más fina; la referencia misma no está completamente convergida, de modo que el "0.46 meV/átomo" de 4×8×8 es coincidencia de la curva. La malla del caso base (4×8×8) es un compromiso de benchmark, no una malla convergida.
- **Precisión simple frente a doble:** el módulo disponible (VASP 6.3.0, `vasp_std`) no ofrece una versión en precisión simple, así que no se pudo comparar directamente. El error de truncamiento por ENCUT a 400 eV es ≈ 5×10⁻⁵ relativo a |E| (≈ 4×10² ε_simple): el redondeo de simple precisión de cada operación (1.2×10⁻⁷) quedaría por debajo del error de discretización, aunque no se evaluó su acumulación en las sumas.

# 6. Parte II-D — Análisis y recomendación

## D.1 Recomendación (una página)

**Para calcular este tipo de sistema (Fe bcc, 4 átomos, ≈ 50 bandas, 45 k-points, ENCUT 400 eV) en Granado:**

- **Partición y recursos:** `phys_fast`, un nodo, `#SBATCH --ntasks=12 --cpus-per-task=1 --hint=nomultithread`, `--mem=2000M` (memoria medida: 0.6 GB; Slurm no la hace cumplir, pero conviene pedir ≈ 3× lo medido), `-t 00:10:00`.
- **Lanzamiento:** módulo `vasp/6.3.0-gnu9-openmpV2`; `OMP_NUM_THREADS=1`; `mpirun -np 12 --bind-to core --map-by core vasp_std`; **MPI puro** (NMPI = 12, NOMP = 1), `NCORE = 1`, `KPAR = 1`, NBANDS múltiplo del número de rangos.
- **Parámetros:** ENCUT 400 eV es suficiente para < 1 meV/átomo; la malla 4×8×8 es un compromiso de rapidez (para energías con < 1 meV/átomo usar ≥ 8×16×16, ≈ 4.5× más caro). Si hay muchos k-points y los rangos pueden llevar uno o varios, `KPAR = p` (como en B.1) con la salvedad de que la memoria total crece como p².

**Costo por cálculo** (tiempo facturado, `sacct`) y rendimiento (3 repeticiones):

| NMPI | t_loop (s) | S | E | facturado (s) | **núcleo-h** | RSS total (MB) |
|---|---|---|---|---|---|---|
| 1 | 462 | 1.00 | 1.00 | 467 | 0.130 | 133 |
| 4 | 135 | 3.44 | 0.86 | 139 | 0.155 | 253 |
| 8 | 81 | 5.72 | 0.71 | 86 | 0.190 | 407 |
| **12** | **67** | **6.89** | **0.57** | **72** | **0.241** | **568** |
| 16 | 65 | 7.11 | 0.44 | 71 | 0.314 | 733 |
| 24 | 64 | 6.71 | 0.28 | 70 | 0.464 | 1 081 |
| OpenMP 24 | 2 830 | 0.16 | 0.01 | 2 838 | 18.9 | 153 |

**Regla de decisión.** Para una gran cantidad de cálculos independientes (rendimiento por núcleo-hora) conviene **NMPI = 8** (0.19 núcleo-h, E = 0.71); para minimizar el tiempo de un cálculo, **NMPI = 12**, que tarda solo 4 % más que con 24 rangos (67 frente a 64 s) con el 52 % del costo (0.24 frente a 0.46 núcleo-h); pasar de 12 a 24 rangos ahorra 4 % del tiempo y cuesta 1.9× en núcleo-h. **No usar OpenMP puro**: con los mismos núcleos tarda de 1.6 a 41 veces más que MPI y, con 24 hilos, cuesta 145 veces más núcleo-h que el mínimo (18.9 frente a 0.13); 12×2 solo si la memoria es el límite (−44 % de memoria, +5 % de tiempo).
**Tiempo de espera esperado:** en la semana de pruebas, con un nodo libre de `phys_fast`, **todos los trabajos enviados sueltos arrancaron en 0–2 s**; con el nodo ocupado por otros usuarios (nodo 17 asignado por completo) el trabajo quedó pendiente (`Resources`) sin que esta muestra permita estimar cuánto. Se debe contar con una espera de segundos cuando hay un nodo libre y con una espera no acotada cuando no lo hay.

## D.2 Limitaciones

- **Tamaño del sistema.** El sistema es muy pequeño (4 átomos, 48 bandas, mallas FFT pequeñas). La saturación en p ≈ 16 (2–3 bandas por rango) y el mal desempeño de OpenMP son consecuencia de esa granularidad, no una propiedad de VASP: para sistemas mayores el trabajo por rango crece y la fracción de comunicación disminuye (Gustafson), de modo que el óptimo se desplazaría a más rangos y OpenMP mejoraría.
- **Repeticiones y estadística.** 3 repeticiones en A y B (2 en la variante de C.1, 1 en C.2): las desviaciones muestrales con n = 3 son poco fiables; en MPI el CV es ≤ 0.3 %, pero en OpenMP p = 24 es 8 %.
- **Variabilidad entre nodos y carga del clúster.** Las series no están todas en el mismo nodo: A en el nodo 17 (OpenMP p = 24 en los nodos 16 y 17), B en el 17, C.1 diagnóstica y C.2 en el 14. Por iteración, p = 1 tarda 30.8 s en A y 33.5 s en la variante C.1 (+9 %, con otro protocolo y nodo, sin poder atribuirlo). Otro usuario (`jrivera`, varios `vasp_std` al 99.5 % de CPU) compartió el nodo 14 durante la primera tanda de C.2: **el mismo cálculo (ENCUT 400, 4×8×8, 8 rangos) tardó 555 s frente a 81 s** (6.9×); esa serie se repitió y se conservan ambas en `datos/C2/`. Los datos de A comparten nodo con otro usuario solo en una repetición de OpenMP (+0.7 % a +14.5 %).
- **Peticiones de memoria.** B.1 usó `--mem=8000M` y 15.4 GB reales: Slurm no hizo cumplir el límite (el trabajo terminó); en otro clúster habría sido cancelado.
- **Otros.** MaxRSS de `sacct` es una cota inferior (muestreo cada ≈ 30 s); el efecto NUMA (B.3) no se aisló; la causa del piso de ruido y del umbral de p ≥ 12 en C.1 es hipótesis; la referencia de la malla de k-points no está convergida.
- **Un sistema 10× mayor que no cabe en un nodo.** (i) **MPI entre nodos es obligatorio** (el límite de OpenMP y de memoria compartida es un nodo); (ii) la comunicación pasa a la red de interconexión (no medida aquí): las transposiciones de FFT y reducciones de las bandas serían mucho más sensibles que dentro del nodo; (iii) lo natural es **paralelizar por k-points entre nodos** (`KPAR` = número de nodos o grupos, comunicación casi nula) y por bandas dentro del nodo (`NCORE`), y usar **híbrido con pocos hilos (2–4) por rango** solo si la memoria obliga, ya que la memoria por rango y total crecen (B.1); (iv) la fracción serial efectiva f baja al crecer el problema, así que el escalamiento fuerte mejoraría (Gustafson) hasta que la comunicación entre nodos lo limite; (v) las conclusiones de este estudio —12 rangos MPI puros en un nodo— no se pueden extrapolar sin medir el escalamiento entre nodos con el nuevo tamaño y la memoria por rango.

# 7. Reproducibilidad y contenido del repositorio

`examen_barrios/`: `entradas/` (INCAR, KPOINTS, POSCAR, *md5* del POTCAR), `slurm/` (`barrido_A.sh`, `barrido_B.sh`, `barrido_C2.sh`), `datos/` (tiempos crudos `metrics.csv`, `env.txt`, INCAR de cada caso, `OSZICAR`, salidas de `slurm`, `resumen*.csv`, `sacct`), `analisis/` (`recolectar*.py`, `repro_C1.py`, `unir_C2.py`, `consumo.py`, `figuras.py`, `parteI.py`), `teoria/` y `reporte/`.
Cada figura y tabla de este reporte sale de `analisis/figuras.py` a partir de los CSV de `datos/`. Nota sobre la variante C.1: se añadió la opción `XINCAR` al script de barrido después de la Parte A (sin cambios en las corridas de A); las corridas fallidas (carpeta borrada con trabajos en cola) y los tiempos agotados de OpenMP p = 24 se conservan como evidencia en `datos/` y no entran en los resúmenes.
