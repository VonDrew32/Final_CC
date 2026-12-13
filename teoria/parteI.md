# Parte I — Paralelismo: modelos y métricas

Cálculos numéricos: `analisis/parteI.py` (salida en `teoria/parteI_calculos.txt`).

## Problema 1. Leyes de Amdahl y Gustafson

**(a) Deducción de Amdahl.** Sea T(1) el tiempo en un procesador. Una fracción f es intrínsecamente
serial y el resto, 1 − f, se reparte sin sobrecosto entre p procesadores:

T(p) = f·T(1) + (1 − f)·T(1)/p

S(p) = T(1)/T(p) = 1 / [ f + (1 − f)/p ].

Cuando p → ∞ el término paralelo desaparece y S(∞) = 1/f: la parte serial fija una cota
independiente del número de procesadores.

**(b) f = 0.05.**

- S(24) = 1 / (0.05 + 0.95/24) = 1 / 0.08958 = **11.16** (eficiencia 46.5 %).
- S(∞) = 1/0.05 = **20**.

**(c) Ley de Gustafson.** Se parte del tiempo en la máquina paralela con p procesadores, de
modo que una fracción s es serial y 1 − s es paralela. El mismo trabajo en un solo procesador
tardaría s + p(1 − s) (en unidades del tiempo paralelo), de donde

S_G(p) = s + p(1 − s) = p − s(p − 1).

Con s = 0.05 y p = 24: S_G(24) = 24 − 0.05·23 = **22.85**, frente a 11.16 de Amdahl.

Es más optimista porque Amdahl supone un problema de tamaño fijo: al crecer p, la parte
paralela se acorta y la serial acaba dominando. Gustafson observa que en la práctica, cuando
se dispone de más procesadores, se resuelve un problema mayor (más k-points, más átomos,
malla más fina), de modo que la parte paralela crece con p mientras que la serial casi no lo
hace. La fracción serial del *tiempo total* disminuye y la aceleración escalada crece casi
linealmente con p.

**(d) Tipo de escalamiento.** Amdahl corresponde al **escalamiento fuerte**: el tamaño del
problema es fijo y se mide cuánto baja el tiempo al aumentar p (Parte II-A). Gustafson
corresponde al **escalamiento débil**: el trabajo por procesador es fijo y el tamaño crece
con p; la métrica natural es la eficiencia débil E_w(p) = t(1)/t(p) (Parte II-B.1).

## Problema 2. Memoria compartida (OpenMP) frente a memoria distribuida (MPI)

**(a) Qué se comparte.**

| | OpenMP (memoria compartida) | MPI (memoria distribuida) |
|---|---|---|
| Unidad de ejecución | hilos de un mismo proceso | procesos independientes |
| Espacio de direcciones | **uno solo**: los hilos ven las mismas variables compartidas (`shared`); cada hilo tiene además su pila y variables `private` | **uno por proceso**: no se ve la memoria de otro rango |
| Comunicación | implícita, leyendo y escribiendo memoria común; se sincroniza con barreras, `critical`, `atomic`, reducciones | explícita, con mensajes (`MPI_Send/Recv`, `MPI_Allreduce`…); los datos se copian |
| Riesgos típicos | condiciones de carrera, falso compartir de líneas de caché, ancho de banda de memoria | latencia y ancho de banda de la red, desbalance de carga, duplicación de datos en cada rango |
| Memoria | se usa una sola copia de los datos globales | los datos replicados se multiplican por el número de rangos (en nuestro B.1, la memoria total crece ∝ p²) |

**(b) Límite natural de OpenMP en un nodo.** Un nodo de Granado tiene 2 × 18 = 36 núcleos
físicos (72 hilos de hardware con hyperthreading), de modo que OpenMP no puede usar más hilos
que los que caben en **un nodo** (36 núcleos útiles; los 72 hilos solo aportan una ganancia
pequeña en código limitado por cómputo y ancho de banda, porque comparten unidades de
ejecución y caché). En la práctica el límite útil suele ser menor: el ancho de banda de memoria
se satura antes, y los 2 sockets forman dos dominios NUMA, de modo que un acceso al socket
remoto es más lento (Tarea B.3). En el examen, además, el tope de la tarea es de 24 CPU.

**(c) Por qué MPI escala a varios nodos y OpenMP no.** OpenMP requiere que todos los hilos
vean *la misma memoria*: la ofrece el hardware de un nodo (memoria coherente entre sus
núcleos), pero no la red entre nodos. MPI no supone memoria común: cada proceso trabaja con la
suya y los datos viajan por mensajes a través de la red de interconexión, de modo que los
procesos pueden estar en cualquier nodo. Así se suma también la memoria de todos los nodos,
cosa que un solo proceso OpenMP no puede hacer. La solución habitual para sistemas grandes es
híbrida: MPI entre nodos (o sockets) y OpenMP dentro de ellos.

## Problema 3. Eficiencia paralela

Se define E(p) = S(p)/p = t(1)/(p·t(p)); mide qué fracción del tiempo ideal se aprovecha.
E = 1 es ideal; E < 1 indica sobrecostos (parte serial, comunicación, desbalance).

Con t(1) = 100 s, t(4) = 30 s, t(16) = 11 s y t(24) = 9 s:

| p | t(p) (s) | S(p) | E(p) | f de Karp–Flatt |
|---|---|---|---|---|
| 1 | 100 | 1.000 | 1.000 | — |
| 4 | 30 | 3.333 | 0.833 | 0.0667 |
| 16 | 11 | 9.091 | 0.568 | 0.0507 |
| 24 | 9 | 11.111 | 0.463 | 0.0504 |

**Eficiencia bajo 50 %.** E(16) = 56.8 % y E(24) = 46.3 %, por lo que el cruce está entre 16 y
24 núcleos. Por interpolación lineal ocurre en p ≈ 21.2. Con la fracción serial efectiva
f ≈ 0.05, E(p) = 1/[1 + f(p − 1)] < 0.5 equivale a p > 1 + 1/f = 21, es decir
**a partir de 22 núcleos**.

**Fracción serial efectiva.** La métrica de Karp–Flatt, e = (1/S − 1/p)/(1 − 1/p), da 0.067,
0.051 y 0.050. Un ajuste de mínimos cuadrados ponderados de T(p) = a + b/p da a = 4.99 s,
b = 96.85 s y f = a/(a + b) = **0.049 ≈ 0.05**, es decir S(∞) ≈ 20. Que e(p) casi no cambie
entre 16 y 24 indica que los datos se explican por una fracción serial constante; el valor
algo más alto en p = 4 sugiere un pequeño sobrecosto adicional a pocos núcleos (o ruido de una
sola medición).

## Nota sobre la Parte II

En los cálculos desarrollados se encontró que la e(p) de Karp–Flatt **crece** con p (0.044 → 0.111 entre
p = 2 y p = 24). A diferencia de este problema, el modelo de Amdahl puro es entonces
insuficiente y hace falta un término de sobrecosto que crece con p (ver A.3).
