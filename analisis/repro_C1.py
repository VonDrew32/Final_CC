#!/usr/bin/env python3
"""Tarea C.1: reproducibilidad numerica entre p (orden de las reducciones).

Compara la energia de cada iteracion SCF (lineas DAV/RMM de OSZICAR, 12 cifras
significativas) contra la corrida de referencia p=1 repeticion 1 del mismo modo, en unidades
de eps_mach*|E|. Tambien compara la energia final (OUTCAR, 8 decimales) y la repeticion
contra repeticion del mismo p (determinismo).

Uso:  python3 repro_C1.py [carpeta1 carpeta2 ...]       (por defecto sweep_A sweep_A_omp)
      PLIST="1 4 16 24" python3 repro_C1.py ...           (p a comparar)
Salida: tabla en pantalla + repro_C1_<etiqueta>.csv (una fila por corrida) y
        repro_C1_iter_<etiqueta>.csv (dE/(eps|E|) por iteracion), con <etiqueta> = nombre de la
        primera carpeta (p. ej. sweep_A o sweep_C1), en la carpeta actual.
Resolucion: OSZICAR da 12 cifras (E+01 -> 1e-10 eV). Una diferencia de 1 en la ultima cifra
equivale a ~1.4e4 eps_mach en energia relativa; lo que quede por debajo no se puede ver.
"""
import csv
import glob
import os
import re
import sys

EPS = 2.0 ** -52          # epsilon de doble precision, 2.22e-16 (enunciado)
EPS_S = 2.0 ** -23        # simple precision, 1.19e-7 (solo para comparar)
dirs = sys.argv[1:] or ["sweep_A", "sweep_A_omp"]
PS = [int(x) for x in os.environ.get("PLIST", "1 4 16 24").split()]

pat = re.compile(r"^\s*(?:DAV|RMM):\s+(\d+)\s+([-+0-9.]+E[-+][0-9]+)")


def leer(path):
    e = {}
    try:
        with open(os.path.join(path, "OSZICAR"), errors="replace") as fh:
            for ln in fh:
                m = pat.match(ln)
                if m:
                    e[int(m.group(1))] = float(m.group(2))
    except OSError:
        return None
    return e or None


def final_outcar(path):
    import gzip
    for name, op in (("OUTCAR.gz", gzip.open), ("OUTCAR", open)):
        fp = os.path.join(path, name)
        if os.path.exists(fp):
            last = None
            with op(fp, "rt", errors="replace") as fh:
                for ln in fh:
                    if "free  energy   TOTEN" in ln:
                        last = float(ln.split()[4])
            return last
    return None


runs = {}      # (modo, p, rep) -> (energias por iteracion, E final, carpeta)
# Solo corridas COMPLETAS (tienen metrics.csv: las que terminaron en timeout no lo tienen).
# Los nombres de caso pueden repetirse entre carpetas (p. ej. omp_p24_r1 en tres sitios), asi que
# la repeticion se renumera 1, 2, 3... por (modo, p) en el orden de las carpetas dadas.
cuenta = {}
for d in dirs:
    for path in sorted(glob.glob(os.path.join(d, "*_p[0-9][0-9]_r[0-9]*"))):
        m = re.match(r"^(mpi|omp)_p(\d+)_r(\d+)$", os.path.basename(path))
        if not m or int(m.group(2)) not in PS:
            continue
        if not os.path.exists(os.path.join(path, "metrics.csv")):
            print(f"  (omito {path}: sin metrics.csv, corrida incompleta)")
            continue
        e = leer(path)
        if e:
            clave = (m.group(1), int(m.group(2)))
            cuenta[clave] = cuenta.get(clave, 0) + 1
            runs[(clave[0], clave[1], cuenta[clave])] = (e, final_outcar(path), path)
            print(f"  {path} -> {clave[0]} p={clave[1]} rep {cuenta[clave]}")

if not runs:
    sys.exit("no encontre OSZICAR en " + " ".join(dirs))

filas = []
iter_rows = []
etiqueta = os.path.basename(os.path.normpath(dirs[0]))
print(f"referencia: p=1 rep 1 de cada modo.  eps_mach(doble) = {EPS:.3e}\n")
print(f"{'modo':<4} {'p':>3} {'rep':>3} {'iter':>4} {'1a dif.':>7} {'max|dE| (eV)':>13} "
      f"{'max dE/(eps|E|)':>16} {'dE_final (eV)':>14} {'dE_final/(eps|E|)':>18}")
for modo in ("mpi", "omp"):
    ref = runs.get((modo, 1, 1))
    if not ref:
        continue
    eref, fref, _ = ref
    for (mo, p, rep) in sorted(k for k in runs if k[0] == modo):
        e, ff, _ = runs[(mo, p, rep)]
        comunes = sorted(set(e) & set(eref))
        difs = {k: e[k] - eref[k] for k in comunes}
        primera = next((k for k in comunes if difs[k] != 0.0), None)
        mx = max((abs(v) for v in difs.values()), default=0.0)
        mx_eps = max((abs(difs[k]) / (EPS * abs(eref[k])) for k in comunes), default=0.0)
        dfin = (ff - fref) if (ff is not None and fref is not None) else None
        dfin_eps = abs(dfin) / (EPS * abs(fref)) if dfin is not None else None
        print(f"{mo:<4} {p:>3} {rep:>3} {len(e):>4} {str(primera or '-'):>7} {mx:>13.3e} "
              f"{mx_eps:>16.3e} "
              f"{(f'{dfin:.2e}' if dfin is not None else '-'):>14} "
              f"{(f'{dfin_eps:.3e}' if dfin_eps is not None else '-'):>18}")
        for k in comunes:
            iter_rows.append({"modo": mo, "p": p, "rep": rep, "iter": k,
                              "dE_eV": difs[k], "dE_eps": abs(difs[k]) / (EPS * abs(eref[k]))})
        filas.append({"modo": mo, "p": p, "rep": rep, "n_iter": len(e),
                      "primera_iter_distinta": primera or "", "max_dE_eV": mx,
                      "max_dE_eps": mx_eps, "dE_final_eV": dfin if dfin is not None else "",
                      "dE_final_eps": dfin_eps if dfin_eps is not None else ""})

# determinismo: misma configuracion, repeticiones distintas
print("\nDeterminismo (mismo modo y p, repeticion r vs repeticion 1): iteraciones con energia identica")
for (mo, p, rep), (e, _, _) in sorted(runs.items()):
    r1 = runs.get((mo, p, 1))
    if rep == 1 or not r1:
        continue
    com = sorted(set(e) & set(r1[0]))
    iguales = sum(1 for k in com if e[k] == r1[0][k])
    print(f"  {mo} p={p:>2} r{rep}: {iguales}/{len(com)} iteraciones identicas a r1")

# resumen por iteracion para el reporte (primera, intermedia, ultima comun) con p=24 mpi
print("\nEvolucion por iteracion de dE/(eps|E|) respecto a p=1 r1 (modo mpi, rep 1):")
ref = runs.get(("mpi", 1, 1))
if ref:
    ps = sorted({k[1] for k in runs if k[0] == "mpi" and k[1] != 1 and k[2] == 1})
    print("  iter " + "".join(f"{('p=' + str(p)):>12}" for p in ps))
    for k in sorted(ref[0]):
        celdas = []
        for p in ps:
            e = runs[("mpi", p, 1)][0]
            celdas.append(f"{abs(e[k] - ref[0][k]) / (EPS * abs(ref[0][k])):>12.2e}" if k in e else f"{'-':>12}")
        print(f"  {k:>4} " + "".join(celdas))
print(f"\nPara comparar: eps(simple) = {EPS_S:.2e} = {EPS_S / EPS:.2e} eps(doble).")
with open(f"repro_C1_{etiqueta}.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(filas[0]))
    w.writeheader()
    w.writerows(filas)
with open(f"repro_C1_iter_{etiqueta}.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["modo", "p", "rep", "iter", "dE_eV", "dE_eps"])
    w.writeheader()
    w.writerows(iter_rows)
print(f"escrito: repro_C1_{etiqueta}.csv y repro_C1_iter_{etiqueta}.csv")
