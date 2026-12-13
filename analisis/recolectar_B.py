#!/usr/bin/env python3
"""Resumen de la Parte B: escalamiento debil (E_w) e hibrido (NMPI x NOMP).

Uso:  python3 recolectar_B.py [--sacct sacct_mem.txt] [carpeta1 carpeta2 ...]   (por defecto sweep_B)
      sacct_mem.txt se genera con:  sacct -n -P -S 2026-12-11 --format=JobID,MaxRSS > sacct_mem.txt
      (MaxRSS del paso .batch = memoria SUMADA de todos los rangos del job; sacct la muestrea
      cada ~30 s, asi que en jobs cortos es una cota inferior del pico real).
Lee <carpeta>/<caso>/metrics.csv. Escribe <carpeta1>/resumen_weak.csv y resumen_hyb.csv.
Tiempos: t_it = t_loop / nloop (tiempo por iteracion SCF), igual que en la Parte A.
"""
import csv
import glob
import gzip
import os
import re
import statistics as st
import sys

args = sys.argv[1:]
sacct_file = None
if "--sacct" in args:
    i = args.index("--sacct")
    sacct_file = args[i + 1]
    del args[i:i + 2]
dirs = args or ["sweep_B"]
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
    sys.exit(f"no hay metrics.csv en {' '.join(dirs)}")


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def a_kb(txt):
    m = re.match(r"^([0-9.]+)([KMGT]?)$", txt.strip())
    if not m:
        return None
    mult = {"": 1 / 1024, "K": 1, "M": 1024, "G": 1024 ** 2, "T": 1024 ** 3}[m.group(2)]
    return float(m.group(1)) * mult


sacct_rss = {}
if sacct_file:
    with open(sacct_file) as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("|")
            if len(f) >= 2 and f[0].endswith(".batch") and f[1].strip():
                v = a_kb(f[1])
                if v:
                    sacct_rss[f[0].split(".")[0]] = v


def vasp_rank0_kb(path):
    """Memoria estimada por VASP para el rango 0 (kB), leida del OUTCAR(.gz)."""
    for name, op in (("OUTCAR.gz", gzip.open), ("OUTCAR", open)):
        fp = os.path.join(path, name)
        if os.path.exists(fp):
            try:
                with op(fp, "rt", errors="replace") as fh:
                    for i, ln in enumerate(fh):
                        if "total amount of memory used by VASP MPI-rank0" in ln:
                            return float(ln.split()[-2].rstrip("."))
                        if i > 3000:
                            break
            except OSError:
                pass
    return None


for r in rows:
    for k in ("n", "t", "rep", "t_loop", "t_cpu", "t_wall", "nloop", "nkpts", "nbands",
              "mag", "etot", "rc", "maxrss_kb"):
        r[k] = num(r.get(k))
    r["rss_tot_kb"] = sacct_rss.get(r.get("job"))
    r["rss_rank0_kb"] = vasp_rank0_kb(r["path"])
    r["t_it"] = r["t_loop"] / r["nloop"] if (r["t_loop"] and r["nloop"]) else None
    r["valida"] = int(bool(r["t_it"]) and r["rc"] == 0)
    if r["mode"] == "weak" and r["nkpts"] is not None and r["nkpts"] != 16 * r["n"]:
        r["valida"] = 0
        print(f"AVISO {r['dir']}: nkpts={r['nkpts']:.0f}, esperaba {16 * r['n']:.0f}")
    if not r["valida"]:
        print(f"AVISO {r['dir']}: corrida no valida (rc={r['rc']}, t_loop={r['t_loop']})")


def mb(x):
    return f"{x / 1024:.0f}" if x else "  -"


def med(v):
    return st.median(v) if v else None


# ---------- B.1 debil ----------
W = [r for r in rows if r["mode"] == "weak" and r["valida"]]
if W:
    print("\nB.1 ESCALAMIENTO DEBIL  (16 k-points por rango, KPAR = p)")
    print(f"{'p':>3} {'NKPTS':>6} {'n':>2} {'t_loop(s)':>9} {'nit':>4} {'t_it(s)':>8} "
          f"{'sd_it':>6} {'Ew':>6} {'RSS tot(MB)':>11} {'RSS/rango':>9} {'VASP r0':>8}")
    t1 = med([r["t_it"] for r in W if r["n"] == 1])
    res = []
    for p in sorted({r["n"] for r in W}):
        rs = [r for r in W if r["n"] == p]
        ti = [r["t_it"] for r in rs]
        ew = t1 / med(ti) if t1 else None
        sd = st.pstdev(ti) if len(ti) > 1 else 0.0
        rss = med([r["rss_tot_kb"] for r in rs if r["rss_tot_kb"]])
        v0 = med([r["rss_rank0_kb"] for r in rs if r["rss_rank0_kb"]])
        print(f"{p:>3.0f} {rs[0]['nkpts']:>6.0f} {len(rs):>2} {med([r['t_loop'] for r in rs]):>9.1f} "
              f"{med([r['nloop'] for r in rs]):>4.0f} {med(ti):>8.2f} {sd:>6.2f} "
              f"{ew if ew else float('nan'):>6.3f} {mb(rss):>11} {mb(rss / p if rss else None):>9} {mb(v0):>8}")
        res.append({"p": int(p), "nkpts": rs[0]["nkpts"], "n": len(rs), "t_it_med": round(med(ti), 4),
                    "t_it_sd": round(sd, 4), "Ew": round(ew, 4) if ew else "",
                    "rss_total_mb": round(rss / 1024, 1) if rss else "",
                    "rss_por_rango_mb": round(rss / p / 1024, 1) if rss else "",
                    "vasp_rank0_mb": round(v0 / 1024, 1) if v0 else ""})
    with open(os.path.join(out, "resumen_weak.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(res[0]))
        w.writeheader()
        w.writerows(res)

# ---------- B.2 hibrido ----------
H = [r for r in rows if r["mode"] == "hyb" and r["valida"]]
if H:
    print("\nB.2 HIBRIDO MPI x OpenMP a 24 nucleos  (KPAR = 1, NCORE = 1)")
    print(f"{'NMPI':>4} x {'NOMP':<4} {'n':>2} {'t_loop(s)':>9} {'min':>8} {'max':>8} {'nit':>4} "
          f"{'t_it(s)':>8} {'RSS tot(MB)':>11} {'RSS/rango':>9} {'VASP r0':>8}")
    res = []
    for key in sorted({(r["n"], r["t"]) for r in H}, reverse=True):
        rs = [r for r in H if (r["n"], r["t"]) == key]
        tl = [r["t_loop"] for r in rs]
        tot = med([r["rss_tot_kb"] for r in rs if r["rss_tot_kb"]])
        rss = tot / key[0] if tot else None
        v0 = med([r["rss_rank0_kb"] for r in rs if r["rss_rank0_kb"]])
        print(f"{key[0]:>4.0f} x {key[1]:<4.0f} {len(rs):>2} {med(tl):>9.1f} {min(tl):>8.1f} {max(tl):>8.1f} "
              f"{med([r['nloop'] for r in rs]):>4.0f} {med([r['t_it'] for r in rs]):>8.2f} "
              f"{mb(tot):>11} {mb(rss):>9} {mb(v0):>8}")
        res.append({"nmpi": int(key[0]), "nomp": int(key[1]), "n": len(rs), "t_loop_med": round(med(tl), 3),
                    "t_it_med": round(med([r["t_it"] for r in rs]), 4),
                    "rss_total_mb": round(tot / 1024, 1) if tot else "",
                    "rss_por_rango_mb": round(rss / 1024, 1) if rss else "",
                    "vasp_rank0_mb": round(v0 / 1024, 1) if v0 else ""})
    best = min(res, key=lambda r: r["t_it_med"])
    print(f"\nmejor combinacion (menor t_it): {best['nmpi']} x {best['nomp']}")
    print("nota: la combinacion 1x24 es la de A.2 (OpenMP p=24); anadela a mano desde sweep_A_omp*.")
    print("RSS tot = MaxRSS de sacct (suma de todos los rangos); RSS/rango = RSS tot / NMPI; VASP r0 = estimacion de VASP para el rango 0.")
    with open(os.path.join(out, "resumen_hyb.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(res[0]))
        w.writeheader()
        w.writerows(res)
if not W and not H:
    print("sin corridas validas todavia")
