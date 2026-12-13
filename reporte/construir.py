#!/usr/bin/env python3
"""Arma reporte_final.md sustituyendo las marcas <<...>> con las tablas generadas por figuras.py
y compila el PDF con pandoc + xelatex.  Uso (desde reporte/): python3 construir.py"""
import os, subprocess
base = open("reporte.md").read()
for marca, f in (("<<TABLA_A1>>", "figuras/tablaA1.md"), ("<<TABLA_C2>>", "figuras/tablaC2.md")):
    base = base.replace(marca, open(f).read())
for marca, f in (("<<CONSUMO>>", "figuras/consumo_texto.txt"), ("<<NSIM>>", "figuras/nsim_texto.txt")):
    base = base.replace(marca, open(f).read().strip() if os.path.exists(f) else "(pendiente)")
open("reporte_final.md", "w").write(base)
subprocess.run(["pandoc", "reporte_final.md", "-o", "reporte_barrios.pdf", "--pdf-engine=xelatex",
                "-V", "mainfont=DejaVu Serif"], check=True)
subprocess.run(["pandoc", "reporte_final.md", "-s", "-o", "reporte_barrios.tex", "-V", "mainfont=DejaVu Serif"], check=True)
print("reporte_barrios.pdf y reporte_barrios.tex listos")
