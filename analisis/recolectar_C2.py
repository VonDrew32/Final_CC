#!/usr/bin/env python3
"""Resumen de C.2: error vs costo para ENCUT y malla de k-points.

Uso:  python3 recolectar_C2.py [carpeta]          (por defecto sweep_C2)
      NAT=4 TOL="1.0 0.1" python3 recolectar_C2.py   (atomos; umbrales en meV/atomo)
Error de energia = |E - E_ref| / NAT, con E_ref la del punto mas caro de cada serie
(ENCUT mas alto; malla con mas k-points). Error de magnetizacion = |m - m_ref| (muB, total de la celda).
Costo: t_loop (8 rangos) y h-nucleo = NP * t_loop / 3600. Escribe <carpeta>/resumen_C2.csv.
"Rendimientos decrecientes": el punto mas barato con error < umbral.
"""
import csv
import glob
import os
import sys

out = sys.argv[1] if len(sys.argv) > 1 else "sweep_C2"
NAT = float(os.environ.get("NAT", "4"))
TOLS = [float(x) for x in os.environ.get("TOL", "1.0 0.1").split()]
rows = []
for f in sorted(glob.glob(os.path.join(out, "*", "metrics.csv"))):
    with open(f, newline="") as fh:
        for r in csv.DictReader(fh):
            rows.append(r)
if not rows:
    sys.exit(f"no hay metrics.csv en {out}/*/")


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


for r in rows:
    for k in ("n", "t_loop", "t_wall", "nloop", "nkpts", "nbands", "mag", "etot", "rc", "encut", "npw"):
        r[k] = num(r.get(k))
    r["ok"] = bool(r["t_loop"]) and r["rc"] == 0 and r["etot"] is not None
    if not r["ok"]:
        print(f"AVISO {r['mode']}_{r['val']}: corrida no valida (rc={r['rc']}, t_loop={r['t_loop']})")


def clave(r):
    if r["mode"] == "enc":
        return float(r["val"])
    a, b, c = (int(x) for x in r["val"].split("x"))
    return a * b * c


resumen = []
for mode, titulo, ref_txt in (("enc", "ENCUT (malla del caso base)", "ENCUT mas alto"),
                              ("kpt", "malla de k-points (ENCUT del caso base)", "malla mas fina")):
    S = sorted([r for r in rows if r["mode"] == mode and r["ok"]], key=clave)
    if not S:
        continue
    ref = S[-1]
    print(f"\nC.2 {titulo}.  Referencia: {ref_txt} = {ref['val']}  (E_ref = {ref['etot']:.8f} eV)")
    print(f"{'valor':>10} {'NKPTS':>6} {'NPW':>7} {'it':>3} {'t_loop(s)':>9} {'h-nucleo':>9} "
          f"{'E (eV)':>15} {'|dE|/at (meV)':>14} {'|dm| (muB)':>11}")
    fil = []
    for r in S:
        de = abs(r["etot"] - ref["etot"]) / NAT * 1000
        dm = abs(r["mag"] - ref["mag"]) if (r["mag"] is not None and ref["mag"] is not None) else None
        hn = r["n"] * r["t_loop"] / 3600
        print(f"{r['val']:>10} {r['nkpts'] or 0:>6.0f} {r['npw'] or 0:>7.0f} {r['nloop'] or 0:>3.0f} "
              f"{r['t_loop']:>9.1f} {hn:>9.4f} {r['etot']:>15.8f} {de:>14.4f} "
              f"{(f'{dm:.4f}' if dm is not None else '-'):>11}")
        fil.append((r, de, dm, hn))
        resumen.append({"serie": mode, "valor": r["val"], "nkpts": r["nkpts"], "npw": r["npw"],
                        "nloop": r["nloop"], "t_loop_s": r["t_loop"], "h_nucleo": round(hn, 5),
                        "E_eV": r["etot"], "dE_meV_atomo": round(de, 5),
                        "dm_muB": round(dm, 5) if dm is not None else "", "referencia": int(r is ref)})
    for tol in TOLS:
        cand = [x for x in fil if x[1] < tol and x[0] is not ref]
        if cand:
            b = min(cand, key=lambda x: x[0]["t_loop"])
            print(f"  umbral {tol} meV/atomo -> el punto mas barato que lo cumple: {b[0]['val']} "
                  f"({b[0]['t_loop']:.1f} s; {b[3]:.4f} h-nucleo; error {b[1]:.4f} meV/atomo)")
        else:
            print(f"  umbral {tol} meV/atomo -> ningun punto (distinto de la referencia) lo cumple")
    if mode == "kpt":
        print("  aviso: en un metal con ISMEAR=1 el momento magnetico converge mas lento que la energia (ver |dm|).")

if resumen:
    with open(os.path.join(out, "resumen_C2.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(resumen[0]))
        w.writeheader()
        w.writerows(resumen)
    print(f"\nescrito: {out}/resumen_C2.csv")
