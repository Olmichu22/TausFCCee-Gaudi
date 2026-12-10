#!/usr/bin/env python3
"""Gate F7(a, b): summary of polOptimize --soft-check.

(a) AutoDiff gradient vs central finite differences of the soft objective (softness 0.01);
(b) soft objective vs hard (fast fit) objective as the softness decreases.

  python validation/compare/summarize_soft.py soft_check.txt -o report.md
"""
import argparse
from collections import defaultdict

import numpy as np


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("check")
    ap.add_argument("-o", "--output", required=True)
    args = ap.parse_args()
    soft = defaultdict(list)
    grads = []
    for line in open(args.check):
        t = line.split()
        if t[0] == "point":
            hard = float(t[3])
            for k in range(4, len(t), 2):
                soft[t[k][4:]].append(abs(float(t[k + 1]) - hard) / hard)
        else:
            grads.append((t[1], t[2], float(t[3]), float(t[4])))
    L = ["# F7 · Variante derivable (números)", "",
         "## (b) Objetivo suave frente al duro", "",
         "σ(A_τ) en train de los 16 puntos de F6(a); τ en fracción del rango de cada parámetro.", "",
         "| τ | Dif. relativa mediana | Máx. |", "| --- | ---: | ---: |"]
    for tau, v in soft.items():
        L.append(f"| {tau} | {np.median(v):.1e} | {np.max(v):.1e} |")
    g = np.array([[a, b] for _, _, a, b in grads])
    scale = np.abs(g).max()
    big = np.abs(g[:, 1]) > 1e-6 * scale
    rel = np.abs(g[big, 0] - g[big, 1]) / np.abs(g[big, 1])
    absd = np.abs(g[~big, 0] - g[~big, 1]) / scale
    L += ["", "## (a) Gradiente AutoDiff frente a diferencias finitas centrales", "",
          f"{len(grads)} componentes (16 puntos × 11 parámetros), τ = 0.01.", "",
          f"- Componentes no nulas ({big.sum()}): dif. relativa mediana {np.median(rel):.1e}, máxima {rel.max():.1e}",
          f"- Componentes ~0 ({(~big).sum()}, |∂f| < 1e-6 del máximo): dif. absoluta máxima {absd.max() if len(absd) else 0:.1e}"
          " relativa a la mayor componente"]
    text = "\n".join(L) + "\n"
    open(args.output, "w").write(text)
    print(text)


if __name__ == "__main__":
    main()
