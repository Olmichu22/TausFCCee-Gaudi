#!/usr/bin/env python3
"""Gate F6(a): objective of the port at fixed points against cutopt.py.

Evaluates X_LEGACY, X_BASIC and the best points of the original SA runs with the ORIGINAL
cutopt.evaluate on the current dumps (dumps_recoPair), and with polOptimize --eval on the
trees, for train / test / all and for the total and split background models.

  python validation/compare/compare_optimize.py --polopt <polOptimize> --samples <S.yaml> \
      --cutset config/polarization/cutsets/rho_e_bhabha_opt.yaml -o report.md
"""
import argparse
import glob
import json
import os
import subprocess
import sys

import numpy as np
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
CFG = yaml.safe_load(open(os.path.join(HERE, "..", "reference_paths.yaml")))
ORIG = CFG["original_repo"]
sys.path.insert(0, os.path.join(ORIG, "RhoAnalysis", "scripts_bhabha_cutopt"))
import cutopt as C  # noqa: E402

DUMPS = os.path.join(ORIG, "Results/RhoAnalysis/BhabhaCutOpt_CLD/dumps_recoPair")
SA_DIR = os.path.join(ORIG, "Results/RhoAnalysis/BhabhaCutOpt_CLD/sa")
# cutopt names in the parameter order of rho_e_bhabha_opt.yaml
PORT_ORDER = ["rhoP_min", "rhoP_max", "rhoM_min", "rhoM_max", "cosRho_max", "cosRhoFwd_max",
              "lepP_min", "lepP_max", "cosLep_max", "dR_min", "Esum_max"]
# (cutopt key, port key)
KEYS = [("sigma_Atau", "sigma_Atau"), ("sigma_Ae", "sigma_Ae"), ("mc_Atau", "mc_Atau"), ("mc_Ae", "mc_Ae"),
        ("sigma_Pfull", "sigma_Pfull"), ("mc_Pfull", "mc_Pfull"), ("n_sig", "n_sig"), ("n_mig", "n_mig"),
        ("n_bha", "n_Bhabha"), ("n_bha_raw", "n_Bhabha_raw"), ("n_zqq", "n_Zqq"), ("n_zee", "n_Zee"),
        ("mc_Atau_bha", "mc_Atau_Bhabha"), ("mc_Atau_zqq", "mc_Atau_Zqq"), ("mc_Atau_zee", "mc_Atau_Zee")]


def points():
    pts = {"X_LEGACY": C.X_LEGACY, "X_BASIC": C.X_BASIC}
    for f in sorted(glob.glob(os.path.join(SA_DIR, "result_*.json"))):
        d = json.load(open(f))
        tag = os.path.basename(f)[len("result_"):-len(".json")]
        pts[f"best_{tag}"] = np.array(d["best_x"])
    return pts


def to_port(x):
    p = dict(zip(C.NAMES, x))
    return [p[n] for n in PORT_ORDER]


def ref_eval(x, half, split):
    r = C.evaluate(DUMPS, np.asarray(x, float), half, split=split)
    out = {k: float(r[k]) for k, _ in KEYS if k in r}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--polopt", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--cutset", required=True)
    ap.add_argument("--workdir", default=os.path.join(HERE, "..", "refdata", "F6"))
    ap.add_argument("-o", "--output", required=True)
    args = ap.parse_args()
    os.makedirs(args.workdir, exist_ok=True)
    pts = points()
    pfile = os.path.join(args.workdir, "points.txt")
    with open(pfile, "w") as f:
        for lab, x in pts.items():
            f.write(lab + " " + " ".join(repr(float(v)) for v in to_port(x)) + "\n")
    lines = ["# F6 · Objetivo en puntos fijos (números)", "",
             f"Original: `cutopt.evaluate` sobre `{DUMPS}`. Port: `polOptimize --eval` sobre los árboles.", ""]
    worst = {}
    for mode in ("total", "split"):
        out = os.path.join(args.workdir, f"eval_{mode}.json")
        if not os.path.exists(out):
            subprocess.run([args.polopt, "--samples", args.samples, "--cutset", args.cutset, "--eval", pfile,
                            "--bg-mode", mode, "-o", out, "--threads", "16"], check=True,
                           stdout=subprocess.DEVNULL)
        port = json.load(open(out))
        lines += [f"## Modo {mode}", "", "| Punto | Mitad | Máx. dif. relativa | En | σ(A_τ) original | σ(A_τ) port |",
                  "| --- | --- | ---: | --- | ---: | ---: |"]
        for lab, x in pts.items():
            for half in ("train", "test", "all"):
                ref = ref_eval(x, half, mode == "split")
                got = port[lab][half]
                wmax, wkey = 0.0, ""
                for kr, kp in KEYS:
                    if kr not in ref or kp not in got or got[kp] is None:
                        continue
                    a, b = got[kp], ref[kr]
                    d = abs(a - b) / max(abs(b), 1e-12) if np.isfinite(b) else (0.0 if a is None else 1.0)
                    if d > wmax:
                        wmax, wkey = d, kp
                    worst[kp] = max(worst.get(kp, 0.0), d)
                lines.append(f"| {lab} | {half} | {wmax:.1e} | {wkey} | {ref['sigma_Atau']:.8f} | {got['sigma_Atau']:.8f} |")
        lines.append("")
    lines += ["## Peor diferencia relativa por magnitud", "", "| Magnitud | Máx. dif. relativa |", "| --- | ---: |"]
    for k, v in worst.items():
        lines.append(f"| {k} | {v:.1e} |")
    text = "\n".join(lines) + "\n"
    open(args.output, "w").write(text)
    print(text)


if __name__ == "__main__":
    main()
