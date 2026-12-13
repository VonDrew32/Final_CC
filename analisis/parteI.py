#!/usr/bin/env python3
"""Calculos numericos de la Parte I (problemas 1 y 3). Salida: teoria/parteI_calculos.txt"""
import numpy as np

lineas = []
def pr(s=""):
    print(s); lineas.append(s)

# Problema 1(b)
f = 0.05
S24 = 1 / (f + (1 - f) / 24)
pr("Problema 1(b): f = 0.05")
pr(f"  Amdahl  S(24) = 1/(0.05 + 0.95/24) = {S24:.3f}   E(24) = {S24/24:.3f}")
pr(f"  Amdahl  S(inf) = 1/f = {1/f:.1f}")
pr(f"  Gustafson (fraccion serial {f} del tiempo paralelo) S(24) = 24 - 0.05*23 = {24 - f*23:.2f}")

# Problema 3
p = np.array([1, 4, 16, 24.0]); t = np.array([100, 30, 11, 9.0])
S = t[0] / t; E = S / p
pr("\nProblema 3: t(1)=100, t(4)=30, t(16)=11, t(24)=9")
pr("   p      t      S      E     e_KF=(1/S-1/p)/(1-1/p)")
for pi, ti, si, ei in zip(p, t, S, E):
    kf = (1 / si - 1 / pi) / (1 - 1 / pi) if pi > 1 else float('nan')
    pr(f"  {pi:3.0f}  {ti:5.0f}  {si:6.3f}  {ei:5.3f}   {kf:.4f}")
# E < 50 %: interpolacion lineal entre 16 y 24 y modelo de Amdahl
pc = 16 + (24 - 16) * (E[2] - 0.5) / (E[2] - E[3])
pr(f"\n  E cae por debajo de 0.5 entre p=16 (E={E[2]:.3f}) y p=24 (E={E[3]:.3f}); interpolacion lineal: p = {pc:.1f}")
# ajuste de f por minimos cuadrados ponderados de T = a + b/p  (T(1) = a + b)
A = np.column_stack([np.ones_like(p), 1 / p]) / t[:, None]
(a, b), *_ = np.linalg.lstsq(A, np.ones_like(t), rcond=None)
fa = a / (a + b)
pr(f"  Ajuste T(p) = a + b/p (pesos 1/T): a = {a:.2f} s, b = {b:.2f} s  ->  f = a/(a+b) = {fa:.4f}, S_inf = {1/fa:.1f}")
pr(f"  Con f = 0.05: E(p) = 1/(1 + f(p-1)) < 0.5  <=>  p > 1 + 1/f = {1 + 1/0.05:.0f}  ->  p >= 22")
pr(f"  Con el f del ajuste ({fa:.4f}): p > {1 + 1/fa:.1f}")
open("teoria/parteI_calculos.txt", "w").write("\n".join(lineas) + "\n")
