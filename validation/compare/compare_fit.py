#!/usr/bin/env python3
"""Gate F5: fit of the port against fitPolAssym.py.

Runs the ORIGINAL fitPolAssym.main (no plots) on a BINED file for the requested background
modes and compares A_tau, A_e, sin2 (full precision) and every per-bin parameter with the
fit_full_precision_*.txt written by polFit on the same file.

  python validation/compare/compare_fit.py --bined <BINED.root> --port-dir <polFit outdir prefix> \
      --label "BINED original" -o report.md
"""
import argparse
import contextlib
import io
import os
import sys
import tempfile

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
CFG = yaml.safe_load(open(os.path.join(HERE, "..", "reference_paths.yaml")))
sys.path.insert(0, os.path.join(CFG["original_repo"], "RhoAnalysis"))
sys.path.insert(0, CFG["original_repo"])
import fitPolAssym  # noqa: E402

TAG = {"total": "_def", "split": "_def_split", "mig": "_def_migonly", "ext": "_def_extonly"}


def read_port(path):
    out, bins = {}, []
    for line in open(path):
        t = line.split()
        if t[0] == "bin":
            bins.append([float(x) for x in t[2:]])
        else:
            out[t[0]] = (float(t[1]), float(t[2]))
    return out, bins


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-12)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bined", required=True)
    ap.add_argument("--port-dir", required=True, help="prefix: <prefix>_<mode>/ are polFit outputs")
    ap.add_argument("--modes", nargs="+", default=["total", "split"])
    ap.add_argument("--label", default="")
    ap.add_argument("-o", "--output", required=True)
    args = ap.parse_args()
    lines = [f"## Fit sobre {args.label}", "",
             "| Modo | Magnitud | Original | Port | Dif. relativa |", "| --- | --- | ---: | ---: | ---: |"]
    worst_bins = {}
    for m in args.modes:
        tmp = tempfile.mkdtemp()
        captured = io.StringIO()
        with contextlib.redirect_stdout(captured):
            ref = fitPolAssym.main(args.bined, bg_mode=m, outdir=tmp, save_plots=False, quiet=True)
        port, pbins = read_port(f"{args.port_dir}_{m}/fit_full_precision{TAG[m]}.txt")
        for k, (rk, rek) in (("Atau", ("Atau", "Atau_err")), ("Ae", ("Ae", "Ae_err")),
                             ("sin2theta_eff", ("sin2theta_eff", "sin2theta_eff_err"))):
            for idx, name in ((0, rk), (1, rek)):
                o, p = ref[name], port[k][idx]
                lines.append(f"| {m} | {name} | {o:.10f} | {p:.10f} | {rel(p, o):.1e} |")
        # per bin: the original per-bin table (no newlines between rows, 9 tokens per row)
        tok = open(os.path.join(tmp, f"fit_parameters_per_bin{TAG[m]}.txt")).read().split("\n", 1)[1].split()
        rows = [tok[i:i + 9] for i in range(0, len(tok), 9)]
        w = 0.0
        for r, pb in zip(rows, pbins):
            # original columns: scale_sig err pol err (printed with 5 / 6 decimals)
            for col, pcol, dec in ((3, 0, 5), (4, 1, 5), (5, 2, 6), (6, 3, 6)):
                w = max(w, abs(float(r[col]) - round(pb[pcol], dec)))
        worst_bins[m] = (len(rows), w)
    lines += ["", "| Modo | Bins comparados | Máx. diferencia absoluta (a los dígitos impresos) |", "| --- | ---: | ---: |"]
    for m, (n, w) in worst_bins.items():
        lines.append(f"| {m} | {n} | {w:.1e} |")
    text = "\n".join(lines) + "\n"
    open(args.output, "a").write(text + "\n")
    print(text)


if __name__ == "__main__":
    main()
