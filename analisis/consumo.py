#!/usr/bin/env python3
"""Consumo de nucleo-horas a partir de un volcado de sacct.

Uso: python3 consumo.py ../datos/consumo/sacct_completo.txt [salida_dir]
Lee filas de trabajo (JobID numerico, sin .batch/.0) con columnas
JobID JobName Partition AllocCPUS Elapsed CPUTimeRAW ... State (formato de la consigna del examen).
CPUTimeRAW = nucleos asignados x segundos transcurridos: es lo que se factura.
"""
import re, sys, os, statistics as st

f = sys.argv[1]
out = sys.argv[2] if len(sys.argv) > 2 else "."
cat = {}
porp = {}
filas = 0
for l in open(f):
    a = l.split()
    if len(a) < 7 or not re.fullmatch(r"\d+", a[0]):
        continue
    jid, nom = int(a[0]), a[1]
    try:
        cpu, raw = int(a[3]), int(a[5])
    except ValueError:
        continue
    filas += 1
    if nom.startswith("A_"):
        c = "A (MPI/OpenMP, escalamiento fuerte)" if jid < 531147 else ("C.1 variante de diagnostico (INIWAV, EDIFF)" if jid < 531253 else "C.1 variante NSIM = 1")
        m = re.match(r"A_(mpi|omp)_p(\d+)", nom)
        if m and 530980 <= jid <= 531186 and a[-1].startswith("COMPLETED") and jid < 531147:
            porp.setdefault((m.group(1), int(m.group(2))), []).append(raw)
    elif nom.startswith("B_"):
        c = "B (debil e hibrido)"
    elif nom.startswith("C2_"):
        c = "C.2 (ENCUT y k-points)"
    elif nom.startswith("C1c") or nom.startswith("C1_"):
        c = "C.1 variante NSIM"
    else:
        c = "pruebas y calibracion"
    cat[c] = cat.get(c, 0) + raw
tot = sum(cat.values()) / 3600
lin = ["| bloque | núcleo-horas |", "|---|---|"]
for k, v in sorted(cat.items()):
    lin.append(f"| {k} | {v / 3600:.1f} |")
lin.append(f"| **total** | **{tot:.1f}** |")
lin += ["", "| modo | p | n | tiempo facturado medio (s) | núcleo-horas por cálculo |", "|---|---|---|---|---|"]
for (m, p), v in sorted(porp.items()):
    lin.append(f"| {m} | {p} | {len(v)} | {st.mean(v) / p:.0f} | {st.mean(v) / 3600:.3f} |")
open(os.path.join(out, "consumo.md"), "w").write("\n".join(lin) + "\n")
print("\n".join(lin))
print(f"\n{filas} trabajos leidos de {f}")
