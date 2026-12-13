#!/usr/bin/env python3
"""Une los resultados de C.2: la serie kpt de sweep_C2 y la serie enc de sweep_C2b.

La serie enc de sweep_C2 se midio mientras otro usuario cargaba el nodo (ver README); sus energias
son identicas a las de sweep_C2b, pero sus tiempos no son validos, por eso se descarta.
Uso: python3 unir_C2.py datos/C2
"""
import csv, os, sys
d = sys.argv[1]
def leer(p):
    with open(p, newline="") as fh:
        return list(csv.DictReader(fh))
a = leer(os.path.join(d, "sweep_C2", "resumen_C2.csv"))
b = leer(os.path.join(d, "sweep_C2b", "resumen_C2.csv"))
filas = [r for r in b if r["serie"] == "enc"] + [r for r in a if r["serie"] == "kpt"]
with open(os.path.join(d, "resumen_C2.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(filas[0]))
    w.writeheader()
    w.writerows(filas)
print(f"escrito {d}/resumen_C2.csv ({len(filas)} filas)")
