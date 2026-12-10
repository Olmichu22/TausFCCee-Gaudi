#!/usr/bin/env python3
"""Gate F6(c): SA on the real problem (cutopt.py, objective 'fit', total) per seed.

Reads the result JSON of the original (cutopt.py run now on dumps_recoPair) and of the port
(polOptimize), and compares best_f and sigma(A_tau) on the full samples at the best point.

  python validation/compare/compare_sa_real.py --orig <dir> --port <dir> -o report.md
"""
import argparse
import glob
import json
import os

import numpy as np

ORDER = ["rhoP_min", "rhoP_max", "rhoM_min", "rhoM_max", "cosRho_max", "cosRhoFwd_max",
         "lepP_min", "lepP_max", "cosLep_max", "dR_min", "Esum_max"]


def load(pattern, port):
    out = []
    for f in sorted(glob.glob(pattern), key=lambda p: int(p.rsplit("_s", 1)[1].split(".")[0])):
        d = json.load(open(f))
        x = dict(zip(d["names"], d["best_x"])) if not port else dict(zip(ORDER, d["best_x"]))
        out.append({"seed": d["seed"], "f1": d["best_f_level1"], "f": d["best_f"],
                    "all": d["best"]["all"]["sigma_Atau"], "train": d["best"]["train"]["sigma_Atau"],
                    "test": d["best"]["test"]["sigma_Atau"], "x": x,
                    "sec": d.get("seconds")})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--orig", required=True)
    ap.add_argument("--port", required=True)
    ap.add_argument("-o", "--output", required=True)
    args = ap.parse_args()
    o = load(os.path.join(args.orig, "result_fit_s*.json"), False)
    p = load(os.path.join(args.port, "result_fit_s*.json"), True)
    L = ["# F6 · SA sobre el problema real (números)", "",
         "Problema de `cutopt.py` (11 cortes de rho-e, objetivo `fit`, fondo total) sobre "
         "`dumps_recoPair`; el original se ha vuelto a ejecutar ahora sobre esos dumps.", "",
         "| Implementación | Semilla | best_f nivel 1 | best_f | σ(A_τ) train | σ(A_τ) test | σ(A_τ) all |",
         "| --- | ---: | ---: | ---: | ---: | ---: | ---: |"]
    for name, rs in (("original", o), ("port", p)):
        for r in rs:
            L.append(f"| {name} | {r['seed']} | {r['f1']:.5f} | {r['f']:.5f} | {r['train']:.7f} | "
                     f"{r['test']:.7f} | {r['all']:.7f} |")
    fo, fp = np.array([r["f"] for r in o]), np.array([r["f"] for r in p])
    ao, apo = np.array([r["all"] for r in o]), np.array([r["all"] for r in p])
    L += ["", "| Magnitud | Original (min .. max) | Port (min .. max) |", "| --- | --- | --- |",
          f"| best_f | {fo.min():.5f} .. {fo.max():.5f} | {fp.min():.5f} .. {fp.max():.5f} |",
          f"| σ(A_τ) all | {ao.min():.7f} .. {ao.max():.7f} | {apo.min():.7f} .. {apo.max():.7f} |", ""]
    lo, hi = fo.min() * 0.99, fo.max() * 1.01
    inside = np.mean((fp >= lo) & (fp <= hi))
    best_rel = abs(apo[np.argmin(fp)] - ao[np.argmin(fo)]) / ao[np.argmin(fo)]
    L += [f"- Semillas del port con best_f dentro del rango del original ± 1 %: {inside * 100:.0f} %",
          f"- σ(A_τ) all del mejor punto, port frente a original: diferencia relativa {best_rel:.2e}", "",
          "Mejor punto de cada implementación:", "", "| Corte | Original | Port |", "| --- | ---: | ---: |"]
    xo, xp = o[int(np.argmin(fo))]["x"], p[int(np.argmin(fp))]["x"]
    for n in ORDER:
        L.append(f"| {n} | {xo[n]:.3f} | {xp[n]:.3f} |")
    text = "\n".join(L) + "\n"
    open(args.output, "w").write(text)
    print(text)


if __name__ == "__main__":
    main()
