#!/usr/bin/env python3
"""Figuras y tablas del reporte (A.1, A.3, B.1, B.2, C.1, C.2) a partir de los CSV del repo.

Uso (desde analisis/):
    python3 figuras.py [--datos ../datos] [--out ../reporte/figuras]

Busca (recursivamente en --datos) estos archivos; los que falten se omiten con un aviso:
    resultados.csv, resumen.csv                       <- recolectar.py   (Parte A)
    resumen_weak.csv, resumen_hyb.csv                 <- recolectar_B.py (Parte B)
    repro_C1_iter_sweep_A.csv, repro_C1_iter_sweep_C1.csv  <- repro_C1.py (C.1)
    resumen_C2.csv                                    <- recolectar_C2.py (C.2)

Escribe en --out: figA3_speedup_eficiencia.png, figB1_debil_memoria.png, figB2_hibrido.png,
figC1_reproducibilidad.png, figC2_error_costo.png, tablaA1.csv/.md, tablaB2.csv,
tablaC1.csv, ajuste_amdahl.txt, ajuste_memoria.txt.
No usa scipy; solo numpy y matplotlib.
"""
import argparse
import csv
import glob
import itertools
import math
import os
import statistics as st

import matplotlib
import matplotlib.ticker
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# paleta Okabe-Ito (apta para daltonismo) + marcadores distintos para no depender solo del color
C_MPI, C_OMP = "#0072B2", "#E69F00"
C_EXTRA = ["#D55E00", "#009E73", "#56B4E9", "#CC79A7", "#444444"]
MARK = ["o", "s", "^", "D", "v", "P"]
GRIS = "#8a8a8a"
EPS = 2.0 ** -52

plt.rcParams.update({"font.size": 9, "axes.grid": True, "grid.alpha": 0.25, "axes.spines.top": False,
                     "axes.spines.right": False, "figure.dpi": 100, "legend.frameon": False})


def buscar(datos, nombre):
    m = sorted(glob.glob(os.path.join(datos, "**", nombre), recursive=True), key=lambda x: (x.count(os.sep), x))
    return m[0] if m else None


def leer(path):
    out = []
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            d = {}
            for k, v in r.items():
                try:
                    d[k] = float(v)
                except (TypeError, ValueError):
                    d[k] = v
            out.append(d)
    return out


def leer_mem(datos):
    """MaxRSS (MB) por trabajo desde sacct_mem.txt (formato JobID|MaxRSS; filas '.batch')."""
    f = buscar(datos, "sacct_mem.txt")
    out = {}
    if not f:
        return out
    for l in open(f):
        a = l.strip().split("|")
        if len(a) < 2 or not a[1] or not a[0].endswith(".batch"):
            continue
        v = a[1]
        k = {"K": 1 / 1024, "M": 1.0, "G": 1024.0}.get(v[-1])
        if k is None:
            continue
        out[a[0][:-6]] = float(v[:-1]) * k
    return out


def es_true(v):
    return str(v).strip().lower() in ("true", "1", "1.0")


def guardar(fig, out, nombre):
    p = os.path.join(out, nombre)
    fig.savefig(p, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("  escrito", p)


# ------------------------------------------------------------------ ajuste de Amdahl
def ajustar(p, T, base):
    """Minimos cuadrados ponderados (peso 1/T: error relativo) de T(p) = a + b/p [+ c(p-1)],
    con coeficientes >= 0 (se prueban todos los subconjuntos y se queda el factible de menor SSE)."""
    p = np.asarray(p, float)
    T = np.asarray(T, float)
    cols = [np.ones_like(p), 1.0 / p, p - 1.0][:base]
    A = np.column_stack(cols) / T[:, None]
    y = np.ones_like(T)
    mejor = None
    for k in range(1, base + 1):
        for sub in itertools.combinations(range(base), k):
            c, *_ = np.linalg.lstsq(A[:, sub], y, rcond=None)
            if (c < -1e-12).any():
                continue
            full = np.zeros(base)
            full[list(sub)] = np.maximum(c, 0)
            sse = float(np.sum((A @ full - y) ** 2))
            if mejor is None or sse < mejor[0] - 1e-15:
                mejor = (sse, full)
    return mejor[1]


def modelo(par, p):
    p = np.asarray(p, float)
    t = par[0] + par[1] / p
    if len(par) > 2:
        t = t + par[2] * (p - 1.0)
    return t


def fraccion_serie(par):
    t1 = par[0] + par[1]
    return par[0] / t1 if t1 > 0 else float("nan")


# ------------------------------------------------------------------ Parte A
def parte_A(datos, out):
    fres = buscar(datos, "resultados.csv")
    fsum = buscar(datos, "resumen.csv")
    if not (fres and fsum):
        print("A: faltan resultados.csv / resumen.csv -> se omite A.1/A.3")
        return None
    runs = [r for r in leer(fres) if es_true(r.get("valida")) and isinstance(r.get("t_it"), float)]
    modos = sorted({r["mode"] for r in runs})
    mem = leer_mem(datos)
    stats = {}
    for m in modos:
        base = [r["t_it"] for r in runs if r["mode"] == m and r["p"] == 1]
        t1 = st.median(base)
        for p in sorted({r["p"] for r in runs if r["mode"] == m}):
            rs = [r for r in runs if r["mode"] == m and r["p"] == p]
            ti = [r["t_it"] for r in rs]
            tl = [r["t_loop"] for r in rs]
            sd = lambda v: st.stdev(v) if len(v) > 1 else 0.0
            mt = st.mean(ti)
            s = t1 / mt
            ssd = s * math.sqrt((sd(ti) / mt) ** 2 + (sd(base) / t1) ** 2)
            mm = [mem[str(int(r["job"]))] for r in rs if r.get("job") not in (None, "") and str(int(r["job"])) in mem]
            stats[(m, int(p))] = dict(ti_med=st.median(ti), mem=st.median(mm) if mm else float("nan"), n=len(rs), tl=st.mean(tl), tl_sd=sd(tl), ti=mt, ti_sd=sd(ti),
                                      nit=st.median([r["nloop"] for r in rs]), S=s, S_sd=ssd, E=s / p,
                                      E_sd=ssd / p)
    # tabla A.1 / A.2
    with open(os.path.join(out, "tablaA1.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["modo", "p", "n", "t_loop_media_s", "t_loop_sd_s", "iter", "t_iter_media_s",
                    "t_iter_sd_s", "S", "S_sd", "E", "E_sd", "RSS_total_MB"])
        for (m, p), d in sorted(stats.items()):
            w.writerow([m, p, d["n"], f"{d['tl']:.1f}", f"{d['tl_sd']:.1f}", int(d["nit"]),
                        f"{d['ti']:.3f}", f"{d['ti_sd']:.3f}", f"{d['S']:.3f}", f"{d['S_sd']:.3f}",
                        f"{d['E']:.3f}", f"{d['E_sd']:.3f}", "" if d["mem"] != d["mem"] else f"{d['mem']:.0f}"])
    with open(os.path.join(out, "tablaA1.md"), "w") as fh:
        fh.write("| modo | p | n | t_loop media ± sd (s) | iter | t/iter media ± sd (s) | S | E | RSS (MB) |\n"
                 "|---|---|---|---|---|---|---|---|---|\n")
        for (m, p), d in sorted(stats.items()):
            fh.write(f"| {m} | {p} | {d['n']} | {d['tl']:.1f} ± {d['tl_sd']:.1f} | {int(d['nit'])} | "
                     f"{d['ti']:.3f} ± {d['ti_sd']:.3f} | {d['S']:.2f} ± {d['S_sd']:.2f} | "
                     f"{d['E']:.2f} ± {d['E_sd']:.2f} | {'' if d['mem'] != d['mem'] else format(d['mem'], '.0f')} |\n")
    print("  escrito tablaA1.csv / tablaA1.md")

    # ajustes de Amdahl sobre MPI (t por iteracion)
    txt = []
    mp = sorted(p for (m, p) in stats if m == "mpi")
    if len(mp) >= 4:
        T = [stats[("mpi", p)]["ti"] for p in mp]
        fits = {}
        for nombre, sel, base in (("Amdahl, todos los p", mp, 2),
                                  ("Amdahl, p <= 16", [p for p in mp if p <= 16], 2),
                                  ("Amdahl + sobrecosto lineal c(p-1), todos los p", mp, 3)):
            tt = [stats[("mpi", p)]["ti"] for p in sel]
            par = ajustar(sel, tt, base)
            fits[nombre] = par
            err = np.abs(modelo(par, sel) / np.asarray(tt) - 1) * 100
            f = fraccion_serie(par)
            linea = (f"{nombre}: f = {f:.4f}  (S_inf = {1 / f:.1f})" if f > 0 else f"{nombre}: f = 0")
            if base == 3:
                linea += f"; c = {par[2]:.4f} s por rango y por iteracion"
            linea += f"; error relativo maximo en t = {err.max():.1f} %"
            txt.append(linea)
        txt.append("")
        txt.append("Karp-Flatt e(p) = (1/S - 1/p) / (1 - 1/p), MPI:")
        for p in mp:
            if p > 1:
                s = stats[("mpi", p)]["S"]
                txt.append(f"  p = {p:2d}: S = {s:.2f}, E = {s / p:.2f}, e = {(1 / s - 1 / p) / (1 - 1 / p):.3f}")
        if any(m == "omp" for (m, _) in stats):
            so = [stats[("omp", p)]["S"] for p in sorted(p for (m, p) in stats if m == "omp")]
            if max(so) < 1.5:
                txt.append("")
                txt.append(f"OpenMP: S maximo = {max(so):.2f}; f -> 1, el ajuste de Amdahl no tiene sentido "
                           "(dominan la sincronizacion de hilos y la FFT pequena, no la fraccion serie).")
        open(os.path.join(out, "ajuste_amdahl.txt"), "w").write("\n".join(txt) + "\n")
        print("  escrito ajuste_amdahl.txt")
        print("   ", "\n    ".join(t for t in txt[:3]))
    else:
        fits = {}

    # figura A.3
    fig, ax = plt.subplots(1, 2, figsize=(9.6, 3.8))
    pp = np.linspace(1, 24, 200)
    ax[0].plot(pp, pp, "--", color=GRIS, lw=1, label="ideal")
    ax[1].axhline(1, ls="--", color=GRIS, lw=1, label="ideal")
    for m, col, mk, nom in (("mpi", C_MPI, "o", "MPI"), ("omp", C_OMP, "s", "OpenMP")):
        ks = sorted(p for (mm, p) in stats if mm == m)
        if not ks:
            continue
        S = [stats[(m, p)]["S"] for p in ks]
        Ssd = [stats[(m, p)]["S_sd"] for p in ks]
        E = [stats[(m, p)]["E"] for p in ks]
        Esd = [stats[(m, p)]["E_sd"] for p in ks]
        ax[0].errorbar(ks, S, yerr=Ssd, color=col, marker=mk, ms=5, lw=1.4, capsize=2, label=nom)
        ax[1].errorbar(ks, E, yerr=Esd, color=col, marker=mk, ms=5, lw=1.4, capsize=2, label=nom)
    if fits:
        for (nombre, par), ls, col in zip(fits.items(), ["-", ":", "-."], [C_EXTRA[0], C_EXTRA[1], C_EXTRA[3]]):
            if nombre.startswith("Amdahl, p <="):
                continue
            Sf = modelo(par, [1])[0] / modelo(par, pp)
            f = fraccion_serie(par)
            et = f"{nombre.split(',')[0]}" + (f" (f={f:.3f})" if nombre.startswith("Amdahl,") else
                                              f" (f={f:.3f}, c={par[2]:.3f}s)")
            ax[0].plot(pp, Sf, ls, color=col, lw=1.3, label=et)
            ax[1].plot(pp, Sf / pp, ls, color=col, lw=1.3, label=et)
    ax[0].set(xlabel="p (nucleos fisicos)", ylabel="S(p) = t(1)/t(p)", title="Aceleracion", xlim=(0, 25), ylim=(0, 25))
    ax[1].set(xlabel="p (nucleos fisicos)", ylabel="E(p) = S(p)/p", title="Eficiencia", xlim=(0, 25), ylim=(0, 1.1))
    ax[0].legend(fontsize=7.5, loc="upper left")
    fig.tight_layout()
    guardar(fig, out, "figA3_speedup_eficiencia.png")
    return stats


# ------------------------------------------------------------------ Parte B
def parte_B(datos, out, statsA):
    fw = buscar(datos, "resumen_weak.csv")
    fh_ = buscar(datos, "resumen_hyb.csv")
    if fw:
        W = leer(fw)
        p = np.array([r["p"] for r in W])
        ew = np.array([r["Ew"] for r in W])
        mem = [r for r in W if isinstance(r.get("rss_por_rango_mb"), float)]
        fig, ax = plt.subplots(1, 3, figsize=(11, 3.5))
        ax[0].axhline(1, ls="--", color=GRIS, lw=1, label="ideal")
        ax[0].plot(p, ew, "o-", color=C_MPI, label="Ew(p) = t(1)/t(p)")
        ax[0].set(xlabel="p (rangos MPI; 16 k-points por rango)", ylabel="Ew", title="Escalamiento debil",
                  ylim=(0, 1.1))
        ax[0].legend(loc="lower left", fontsize=8)
        txt = []
        if len(mem) >= 3:
            pm = np.array([r["p"] for r in mem])
            mr = np.array([r["rss_por_rango_mb"] for r in mem])
            b, a = np.polyfit(pm, mr, 1)
            ax[1].plot(pm, mr, "s", color=C_OMP, label="medido (sacct MaxRSS / p)")
            pg = np.linspace(1, 24, 100)
            ax[1].plot(pg, a + b * pg, "-", color=C_OMP, lw=1, label=f"ajuste: {a:.0f} + {b:.1f}·p MB")
            ax[1].set(xlabel="p", ylabel="memoria por rango (MB)", title="Memoria por rango", ylim=(0, None))
            ax[1].legend(fontsize=8, loc="upper left")
            tot = np.array([r["rss_total_mb"] for r in mem])
            ax[2].plot(pm, tot, "s", color=C_OMP, label="medido (suma de rangos)")
            pe = np.linspace(1, 55, 200)
            ax[2].plot(pe, pe * (a + b * pe), "-", color=C_OMP, lw=1, label="ajuste p·(a + b·p)")
            ax[2].axhline(62600, color=C_EXTRA[0], ls="--", lw=1, label="tope del trabajo: 62600 MB")
            pcap = (-a + math.sqrt(a * a + 4 * b * 62600)) / (2 * b) if b > 0 else float("nan")
            ax[2].set(xlabel="p", ylabel="memoria total (MB)", title="Memoria total ∝ p²", ylim=(0, 70000))
            ax[2].legend(fontsize=8, loc="upper left")
            txt = [f"memoria por rango (sacct MaxRSS / p) = {a:.1f} + {b:.2f} * p  MB",
                   f"memoria total = p * ({a:.1f} + {b:.2f} * p) MB; se alcanzaria 62600 MB en p ~ {pcap:.0f}",
                   "MaxRSS de sacct se muestrea cada ~30 s: es una cota inferior para trabajos cortos."]
            open(os.path.join(out, "ajuste_memoria.txt"), "w").write("\n".join(txt) + "\n")
            print("  escrito ajuste_memoria.txt:", txt[1])
        fig.tight_layout()
        guardar(fig, out, "figB1_debil_memoria.png")
    else:
        print("B.1: falta resumen_weak.csv -> se omite")
    if fh_:
        H = leer(fh_)
        filas = [dict(nmpi=int(r["nmpi"]), nomp=int(r["nomp"]), t=r["t_it_med"],
                      mem=r["rss_total_mb"] if isinstance(r.get("rss_total_mb"), float) else None) for r in H]
        if statsA and ("omp", 24) in statsA and not any(f["nmpi"] == 1 for f in filas):
            m24 = statsA[("omp", 24)]["mem"]
            filas.append(dict(nmpi=1, nomp=24, t=statsA[("omp", 24)]["ti_med"], mem=None if m24 != m24 else m24))
        filas.sort(key=lambda f: -f["nmpi"])
        lab = [f"{f['nmpi']}×{f['nomp']}" for f in filas]
        t = [f["t"] for f in filas]
        ib = int(np.argmin(t))
        with open(os.path.join(out, "tablaB2.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["NMPI", "NOMP", "t_iter_s", "mem_total_MB", "t_rel_al_mejor"])
            for f in filas:
                w.writerow([f["nmpi"], f["nomp"], f"{f['t']:.2f}", "" if f["mem"] is None else f"{f['mem']:.0f}",
                            f"{f['t'] / t[ib]:.2f}"])
        fig, ax = plt.subplots(1, 2, figsize=(9.6, 3.6))
        cols = [C_MPI if i == ib else "#9ec3de" for i in range(len(filas))]
        ax[0].bar(lab, t, color=cols)
        ax[0].set_yscale("log")
        for i, v in enumerate(t):
            ax[0].text(i, v * 1.08, f"{v:.1f}", ha="center", fontsize=7.5)
        ax[0].set(xlabel="NMPI × NOMP (24 nucleos)", ylabel="tiempo por iteracion SCF (s)", title="Tiempo")
        mm = [(l, f["mem"]) for l, f in zip(lab, filas) if f["mem"] is not None]
        ax[1].bar([a for a, _ in mm], [b for _, b in mm], color=C_OMP)
        for i, (_, v) in enumerate(mm):
            ax[1].text(i, v + 15, f"{v:.0f}", ha="center", fontsize=7.5)
        ax[1].set(xlabel="NMPI × NOMP (24 nucleos)", ylabel="memoria total, sacct MaxRSS (MB)", title="Memoria")
        fig.tight_layout()
        guardar(fig, out, "figB2_hibrido.png")
        print("  escrito tablaB2.csv; mejor combinacion:", lab[ib])
    else:
        print("B.2: falta resumen_hyb.csv -> se omite")


# ------------------------------------------------------------------ C.1
def parte_C1(datos, out):
    fa = buscar(datos, "repro_C1_iter_sweep_A.csv")
    fc = buscar(datos, "repro_C1_iter_sweep_C1.csv")
    if not (fa or fc):
        print("C.1: faltan repro_C1_iter_*.csv -> se omite")
        return
    paneles = []
    for f, titulo, ps in ((fa, "Caso base (EDIFF = 1E-6)", (4, 8, 12, 16, 24)),
                          (fc, "Variante de diagnostico (INIWAV = 0, EDIFF = 1E-10, 20 iteraciones)", (4, 16, 24))):
        if f:
            paneles.append((leer(f), titulo, ps))
    fig, ax = plt.subplots(1, len(paneles), figsize=(5.6 * len(paneles), 4), squeeze=False)
    ax = ax[0]
    filas_tab = []
    for a, (D, titulo, ps) in zip(ax, paneles):
        ruido = [r["dE_eps"] for r in D if r["modo"] == "mpi" and r["p"] == 1 and r["dE_eps"] > 0]
        if ruido:
            ruido_med = st.median(ruido)
            a.axhline(ruido_med, color=GRIS, ls="--", lw=1.2,
                      label=f"ruido p=1 (rep. 2,3 vs 1) ≈ {ruido_med:.0e}")
        for i, p in enumerate(ps):
            d = sorted([r for r in D if r["modo"] == "mpi" and r["p"] == p and r["rep"] == 1], key=lambda r: r["iter"])
            if not d:
                continue
            it = [r["iter"] for r in d]
            y = [max(r["dE_eps"], 1e3) for r in d]  # 0 exacto se dibuja en 1e3 (escala log)
            a.plot(it, y, marker=MARK[i % len(MARK)], ms=4, lw=1.2, color=C_EXTRA[i % len(C_EXTRA)],
                   label=f"MPI p={p}")
        omp = sorted([r for r in D if r["modo"] == "omp" and r["p"] == 24 and r["rep"] == 1], key=lambda r: r["iter"])
        if omp:
            a.plot([r["iter"] for r in omp], [max(r["dE_eps"], 1e3) for r in omp], ":", color=C_OMP, lw=1.5,
                   label="OpenMP p=24")
        a.set_yscale("log")
        a.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
        a.set(xlabel="iteracion SCF", ylabel=r"|E$_p$ − E$_1$| / (ε$_{mach}$·|E|)", title=titulo, ylim=(5e2, 1e17))
        a.title.set_fontsize(8.5)
        a.legend(fontsize=7, ncol=2, loc="upper right")
        for key in sorted({(r["modo"], r["p"], r["rep"]) for r in D}):
            d = sorted([r for r in D if (r["modo"], r["p"], r["rep"]) == key], key=lambda r: r["iter"])
            filas_tab.append([titulo.split(" (")[0], *key, d[0]["dE_eps"], max(r["dE_eps"] for r in d), d[-1]["dE_eps"],
                              d[-1]["dE_eV"]])
    fig.text(0.5, -0.02, "valores exactamente 0 (resolucion de 12 cifras del OSZICAR) se dibujan en 10^3",
             ha="center", fontsize=7.5, color=GRIS)
    fig.tight_layout()
    guardar(fig, out, "figC1_reproducibilidad.png")
    # tabla compacta (una fila por modo y p): resumen de repro_C1_sweep_<carpeta>.csv
    md = []
    for nom, etq in (("repro_C1_sweep_A.csv", "base"), ("repro_C1_sweep_C1.csv", "diag")):
        fs = buscar(datos, nom)
        fi = buscar(datos, nom.replace("sweep", "iter_sweep"))
        if not (fs and fi):
            continue
        S, I = leer(fs), leer(fi)
        for key in sorted({(r["modo"], r["p"]) for r in S}):
            if key[1] == 1:
                continue
            rs = [r for r in S if (r["modo"], r["p"]) == key]
            i1 = [r["dE_eV"] for r in I if (r["modo"], r["p"], r["rep"], r["iter"]) == (key[0], key[1], 1.0, 1.0)]
            i1e = [r["dE_eps"] for r in I if (r["modo"], r["p"], r["rep"], r["iter"]) == (key[0], key[1], 1.0, 1.0)]
            md.append((etq, key[0], int(key[1]), len(rs), i1[0] if i1 else float("nan"), i1e[0] if i1e else float("nan"),
                       st.median([r["max_dE_eps"] for r in rs]), st.median([r["dE_final_eV"] for r in rs]),
                       st.median([r["dE_final_eps"] for r in rs])))
    with open(os.path.join(out, "tablaC1.md"), "w") as fh:
        fh.write("| caso | modo | p | reps | dE it.1 (eV) | dE it.1 (ε·E) | max dE (ε·E) | dE final (eV) | dE final (ε·E) |\n|---|---|---|---|---|---|---|---|---|\n")
        for r in md:
            fh.write(f"| {r[0]} | {r[1]} | {r[2]} | {r[3]} | {r[4]:.2e} | {r[5]:.1e} | {r[6]:.1e} | {r[7]:.1e} | {r[8]:.1e} |\n")
    print("  escrito tablaC1.md")
    with open(os.path.join(out, "tablaC1.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["caso", "modo", "p", "rep", "dE_iter1_eps", "dE_max_eps", "dE_final_eps", "dE_final_eV"])
        for r in filas_tab:
            w.writerow([r[0], r[1], int(r[2]), int(r[3])] + [f"{x:.3e}" for x in r[4:]])
    print("  escrito tablaC1.csv")


# ------------------------------------------------------------------ C.2
def parte_C2(datos, out):
    f = buscar(datos, "resumen_C2.csv")
    if not f:
        print("C.2: falta resumen_C2.csv -> se omite")
        return
    R = leer(f)
    fig, ax = plt.subplots(2, 2, figsize=(9.8, 6.2))
    for j, (serie, titulo, col, mk, xl) in enumerate((
            ("enc", "ENCUT (malla 4×8×8)", C_MPI, "o", "ENCUT (eV)"),
            ("kpt", "malla de k-points (ENCUT 400)", C_OMP, "s", "k-points irreducibles (NKPTS)"))):
        S = [r for r in R if r["serie"] == serie]
        if not S:
            ax[0][j].set_title(titulo + " (sin datos)")
            continue
        S.sort(key=lambda r: r["nkpts"] if serie == "kpt" else float(r["valor"]))
        x = [r["nkpts"] if serie == "kpt" else float(r["valor"]) for r in S]
        err = [max(r["dE_meV_atomo"], 1e-3) for r in S]  # referencia (0 exacto) se dibuja en 1e-3
        a = ax[0][j]
        a.plot(x, err, marker=mk, color=col, lw=1.2)
        for r, xi, ei in zip(S, x, err):
            a.annotate(str(r["valor"]).replace(".0", "") + (" (ref.)" if r["referencia"] == 1 else ""),
                       (xi, ei), textcoords="offset points", xytext=(4, 4), fontsize=7)
        for tol, ls in ((1.0, "--"), (0.1, ":")):
            a.axhline(tol, color=GRIS, ls=ls, lw=1, label=f"{tol} meV/átomo")
        a.set(yscale="log", title=titulo, ylabel="|ΔE| frente a la referencia (meV/átomo)")
        if serie == "kpt":
            a.set_xscale("log")
        a.title.set_fontsize(9)
        if j == 0:
            a.legend(fontsize=8, loc="upper right")
        b = ax[1][j]
        tit = [r["t_loop_s"] / r["nloop"] for r in S]
        b.plot(x, tit, marker=mk, color=col, lw=1.2)
        b.set(xlabel=xl, ylabel="tiempo por iteración SCF (s), 8 rangos", yscale="log")
        if serie == "kpt":
            b.set_xscale("log")
    fig.tight_layout()
    guardar(fig, out, "figC2_error_costo.png")
    # tabla compacta para el reporte
    with open(os.path.join(out, "tablaC2.md"), "w") as fh:
        fh.write("| serie | valor | NKPTS | NPW | iter | t_loop (s) | t/iter (s) | h·núcleo | |ΔE| (meV/átomo) | |Δm| (μB) |\n"
                 "|---|---|---|---|---|---|---|---|---|---|\n")
        for r in R:
            fh.write(f"| {r['serie']} | {r['valor']} | {r['nkpts']:.0f} | {r['npw']:.0f} | {r['nloop']:.0f} | "
                     f"{r['t_loop_s']:.1f} | {r['t_loop_s'] / r['nloop']:.2f} | {r['h_nucleo']:.3f} | "
                     f"{r['dE_meV_atomo']:.3f} | {r['dm_muB'] if r['dm_muB'] != '' else ''} |\n")
    print("  escrito tablaC2.md")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--datos", default="../datos")
    ap.add_argument("--out", default="../reporte/figuras")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    print("A:")
    sA = parte_A(a.datos, a.out)
    print("B:")
    parte_B(a.datos, a.out, sA)
    print("C.1:")
    parte_C1(a.datos, a.out)
    print("C.2:")
    parte_C2(a.datos, a.out)


if __name__ == "__main__":
    main()
