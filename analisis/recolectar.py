#!/usr/bin/env python3
"""Recolecta los metrics.csv del barrido y calcula S(p) y E(p).

Uso:  python3 recolectar.py [carpeta1 carpeta2 ...]     (por defecto sweep_A)
      p. ej.  python3 recolectar.py sweep_A sweep_A_omp
Salida: tabla en pantalla + <carpeta1>/resultados.csv (una fila por corrida)
        + <carpeta1>/resumen.csv (una fila por modo y p). Se escribe en la primera carpeta.
Metrica de tiempo: t_loop = 'LOOP+ real time' de VASP (sin arranque ni cierre).
t(1) = mediana de las corridas p=1 del mismo modo.
S y E se calculan con el tiempo POR ITERACION SCF (t_it = t_loop / nloop), porque un
numero distinto de iteraciones (p. ej. 14 en vez de 15 por el orden de las sumas en MPI)
no es el mismo trabajo. S_loop usa t_loop sin normalizar, solo en resumen.csv.
"""
import csv
import glob
import os
import re
import statistics as st
import sys

dirs = sys.argv[1:] or ["sweep_A"]
out = dirs[0]
rows = []
for d in dirs:
    for f in sorted(glob.glob(os.path.join(d, "*", "metrics.csv"))):
        with open(f, newline="") as fh:
            for r in csv.DictReader(fh):
                r["dir"] = os.path.basename(os.path.dirname(f))
                r["path"] = os.path.dirname(f)
                rows.append(r)
if not rows:
    sys.exit(f"no hay metrics.csv en {' '.join(dirs)} (esperaba <carpeta>/<caso>/metrics.csv)")


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


for r in rows:
    for k in ("p", "rep", "t_loop", "t_cpu", "t_elapsed", "t_wall", "nloop", "nkpts",
              "nbands", "mag", "etot", "rc"):
        r[k] = num(r.get(k))



def otros_usuarios(path):
    """Usuarios distintos de root/ibarrios con >5% de CPU en la lista de procesos de env.txt
    (inicio y fin de la corrida). Es una instantanea, no una medicion continua."""
    vistos = set()
    try:
        with open(os.path.join(path, "env.txt")) as fh:
            for ln in fh:
                m = re.match(r"^(\S+)\s+([0-9.]+)\s+(\S+)\s*$", ln)
                if m and m.group(1) not in ("root", "ibarrios") and float(m.group(2)) > 5:
                    vistos.add(f"{m.group(1)}:{m.group(3)}")
    except OSError:
        return None
    return sorted(vistos)


for r in rows:
    o = otros_usuarios(r["path"])
    r["otros"] = "?" if o is None else ";".join(o)
    r["con_otros"] = None if o is None else int(bool(o))

# referencia de fisica: mediana de magnetizacion y energia de todas las corridas validas
ok = [r for r in rows if r["t_loop"] is not None and r["rc"] == 0]
mag_ref = st.median([r["mag"] for r in ok if r["mag"] is not None]) if ok else None
e_ref = st.median([r["etot"] for r in ok if r["etot"] is not None]) if ok else None
nloop_ref = st.median([r["nloop"] for r in ok]) if ok else None

avisos, notas = [], []
for r in rows:
    mal = []
    if r["t_loop"] is None or r["rc"] != 0:
        mal.append("sin LOOP+ o rc!=0")
    if r["mag"] is not None and mag_ref is not None and abs(r["mag"] - mag_ref) > 0.01:
        mal.append(f"mag={r['mag']} (ref {mag_ref})")
    if r["etot"] is not None and e_ref is not None and abs(r["etot"] - e_ref) > 1e-3:
        mal.append(f"E={r['etot']} (ref {e_ref})")
    r["valida"] = 0 if mal else 1
    r["t_it"] = (r["t_loop"] / r["nloop"]) if (r["t_loop"] and r["nloop"]) else None
    if mal:
        avisos.append(f"  {r['dir']}: " + "; ".join(mal))
    elif r["nloop"] is not None and nloop_ref is not None and r["nloop"] != nloop_ref:
        notas.append(f"  {r['dir']}: nloop={r['nloop']:.0f} (mediana {nloop_ref:.0f}); "
                     f"E={r['etot']} (dE vs mediana {r['etot'] - e_ref:+.2e} eV)")

cols = ["dir", "mode", "p", "rep", "job", "node", "t_loop", "t_it", "t_cpu", "t_elapsed",
        "t_wall", "nloop", "nkpts", "nbands", "mag", "etot", "rc", "kpar", "ncore", "module",
        "otros", "valida"]
with open(os.path.join(out, "resultados.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)

resumen = []
print(f"{'modo':<4} {'p':>3} {'n':>2} {'t_loop(s)':>9} {'min':>8} {'max':>8} {'CV%':>5} "
      f"{'nit':>4} {'t_it(s)':>8} {'S':>6} {'E':>5}")
for mode in sorted({r["mode"] for r in rows}):
    base = [r for r in rows if r["mode"] == mode and r["p"] == 1 and r["valida"] and r["t_it"]]
    t1_it = st.median([r["t_it"] for r in base]) if base else None
    t1_lp = st.median([r["t_loop"] for r in base]) if base else None
    for p in sorted({r["p"] for r in rows if r["mode"] == mode}):
        rs = [r for r in rows if r["mode"] == mode and r["p"] == p and r["valida"] and r["t_it"]]
        if not rs:
            print(f"{mode:<4} {p:>3.0f} {0:>2}   (sin corridas validas)")
            continue
        ts = [r["t_loop"] for r in rs]
        tit = st.median([r["t_it"] for r in rs])
        nit = st.median([r["nloop"] for r in rs])
        tm = st.median(ts)
        cv = 100 * st.pstdev(ts) / st.mean(ts) if len(ts) > 1 else 0.0
        s = t1_it / tit if t1_it else None
        e = s / p if s else None
        s_lp = t1_lp / tm if t1_lp else None
        nan = float("nan")
        print(f"{mode:<4} {p:>3.0f} {len(ts):>2} {tm:>9.1f} {min(ts):>8.1f} {max(ts):>8.1f} "
              f"{cv:>5.1f} {nit:>4.0f} {tit:>8.2f} {s if s else nan:>6.2f} {e if e else nan:>5.2f}")
        resumen.append({"mode": mode, "p": int(p), "n": len(ts), "t_loop_med": round(tm, 3),
                        "t_min": min(ts), "t_max": max(ts), "cv_pct": round(cv, 2),
                        "nloop_med": nit, "t_it_med": round(tit, 4),
                        "S": round(s, 4) if s else "", "E": round(e, 4) if e else "",
                        "S_loop": round(s_lp, 4) if s_lp else ""})
with open(os.path.join(out, "resumen.csv"), "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["mode", "p", "n", "t_loop_med", "t_min", "t_max",
                                       "cv_pct", "nloop_med", "t_it_med", "S", "E", "S_loop"])
    w.writeheader()
    w.writerows(resumen)

# ruido: corridas con otros usuarios activos en el nodo vs sin ellos (mismo modo y p)
print("\nRUIDO (t_it mediano con / sin otros usuarios activos en el nodo):")
hay = False
for mode in sorted({r["mode"] for r in rows}):
    for p in sorted({r["p"] for r in rows if r["mode"] == mode}):
        a = [r["t_it"] for r in rows if r["mode"] == mode and r["p"] == p and r["valida"]
             and r["t_it"] and r["con_otros"] == 1]
        b = [r["t_it"] for r in rows if r["mode"] == mode and r["p"] == p and r["valida"]
             and r["t_it"] and r["con_otros"] == 0]
        if a:
            hay = True
            mb = f"{st.median(b):.2f}" if b else "  -  "
            rat = f"{st.median(a) / st.median(b):.3f}" if b else "  -  "
            print(f"  {mode} p={p:>2.0f}: con otros n={len(a)} t_it={st.median(a):.2f} s | "
                  f"sin otros n={len(b)} t_it={mb} s | cociente {rat}")
if not hay:
    print("  (ninguna corrida con otros usuarios activos)")
sin_env = sum(1 for r in rows if r["con_otros"] is None)
if sin_env:
    print(f"  ({sin_env} corridas sin env.txt legible)")

print(f"\ncorridas: {len(rows)}   validas: {sum(r['valida'] for r in rows)}")
if notas:
    print("NOTAS (incluidas, pero con distinto numero de iteraciones SCF; S y E ya normalizan por iteracion):")
    print("\n".join(notas))
if avisos:
    print("AVISOS (corridas excluidas del resumen):")
    print("\n".join(avisos))
print(f"escrito: {out}/resultados.csv y {out}/resumen.csv")
