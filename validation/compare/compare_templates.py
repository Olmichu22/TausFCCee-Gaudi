#!/usr/bin/env python3
"""Gates F3 and F4: selection and templates of the port against the original.

  (a) event by event (key: tree entry), against the dumps of dump_rho_lep_events.py:
      X (omega reco), Y (signed cos theta), joint weights, truth of both taus;
  (b) WP decision event by event, against the hist-stage selection of the original evaluated
      on the dump columns with the ORIGINAL cut expressions of CLD_rho_lep_WP.yaml;
  (c) BINED templates bin by bin, against ClosedWP_CLD/rho_lep/fit/BINED_*.root.

  python validation/compare/compare_templates.py --events <events.root> --bined <BINED.root> \
      -o validation/reports/F4_templates_numbers.md
"""
import argparse
import math
import os

import numpy as np
import uproot
import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
CFG = yaml.safe_load(open(os.path.join(HERE, "..", "reference_paths.yaml")))
RES = CFG["results"]
CHANNEL = {0: 11, 1: 13}          # port channel index -> dump 'ch'
SAMPLES = {"Ztt": "ztt15M", "Bhabha": "bhabha", "Zqq": "zqq", "Zee": "zee"}
EVT_KEYS = ["evt_P2", "evt_P3", "evt_Pinv", "evt_Pe", "evt_nCh", "evt_nGam"]


def reldiff(a, b, floor=1e-12):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return np.abs(a - b) / np.maximum(np.abs(b), floor)


def original_wp_mask(d):
    """Hist-stage decision of the original (process_tree_range_mdecs, pair mode) for the runs of
    CLD_rho_lep_WP.yaml, evaluated on the dump columns with the original expressions."""
    wp = yaml.safe_load(open(os.path.join(CFG["original_repo"],
                                          "config/pipeline/closed_wp/CLD_rho_lep_WP.yaml")))
    runs = {tuple(r["decay_pair"]): r for r in wp["pipeline"]["hist_runs"]}
    n = len(d["entry"])
    out = np.zeros(n, bool)
    # recoCharge of the rho is not in the dump: Y = sign * cos(theta), sign = +1 for charge < 0
    charge = np.where(d["Y"] * np.cos(d["rho_theta"]) > 0, -1.0, 1.0)
    for k in range(n):
        ch = int(d["ch"][k])
        r = runs[(2, -ch)]
        meson = r.get("meson_cut") or [0.0, math.inf]
        lepton = r.get("lepton_cut") or [0.0, math.inf]
        ang = r.get("ang") or [0.0, math.inf]
        cos_acc = r.get("cos_acceptance") or 1.0
        rho_P, lep_P = d["rho_P"][k], d["lep_P"][k]
        if not (rho_P >= 0.0):                                   # tauPCut = 0
            continue
        if not (0.0 <= d["ZMass"][k] <= math.inf):               # zmass_cut default
            continue
        if not (meson[0] <= rho_P <= meson[1]):
            continue
        if abs(math.cos(d["rho_theta"][k])) > cos_acc:
            continue
        if not (lepton[0] <= lep_P <= lepton[1]):
            continue
        if not (ang[0] <= d["dR"][k] <= ang[1]):
            continue
        flat = {"recoVisM": d["rho_M"][k], "recoVisTheta": d["rho_theta"][k],
                "recoVisP": rho_P, "recoCharge": charge[k],
                "d1_recoVisTheta": d["lep_theta"][k], "d1_recoVisP": lep_P,
                **{e: d[e][k] for e in EVT_KEYS}}
        ok = True
        for expr in r.get("cut", []):
            try:
                if not eval(expr, {"__builtins__": {}}, flat):
                    ok = False
                    break
            except Exception:
                ok = False
                break
        out[k] = ok
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--events", required=True)
    ap.add_argument("--bined", required=True)
    ap.add_argument("-o", "--output", required=True)
    ap.add_argument("--x-abs-tol", type=float, default=None,
                    help="compare X with this absolute tolerance instead of 1e-9 relative (F2: the "
                         "leading pion is a float PFO in podio; X lives in [-1, 1])")
    args = ap.parse_args()
    lines = ["# F3/F4 · Números de la comparación", ""]
    ok_all = True

    # ── (a) + (b): event by event ────────────────────────────────────────────
    lines += ["## (a) Evento a evento frente a los dumps; (b) decisión del WP", "",
              "| Muestra | Eventos (port / dump) | Sin pareja | X | Y | w A_τ=+1 | w A_τ=−1 | verdad ρ / ℓ distinta | WP: pasan (port / original) | WP: discrepancias |",
              "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- | ---: |"]
    ev_file = uproot.open(args.events)
    for name, dump in SAMPLES.items():
        d = dict(np.load(os.path.join(RES, CFG["dumps"], dump + ".npz")))
        e = ev_file[f"events_{name}"].arrays(library="np")
        e_ch = np.array([CHANNEL.get(int(c), 0) for c in e["channel"]])
        key_p = e["entry"].astype(np.int64) * 100 + e_ch
        key_d = d["entry"].astype(np.int64) * 100 + d["ch"].astype(np.int64)
        common, ip, idd = np.intersect1d(key_p, key_d, return_indices=True)
        unmatched = len(key_p) + len(key_d) - 2 * len(common)
        if args.x_abs_tol is None:
            dx = reldiff(e["X"][ip], d["X"][idd]).max(initial=0)
            x_ok = dx < 1e-9
        else:
            dx = np.abs(e["X"][ip] - d["X"][idd]).max(initial=0)
            x_ok = dx < args.x_abs_tol
        dy = reldiff(e["Y"][ip], d["Y"][idd]).max(initial=0)
        dw1 = reldiff(e["w_aTauP1"][ip], d["w_corr_P1"][idd]).max(initial=0)
        dw2 = reldiff(e["w_aTauM1"][ip], d["w_corr_M1"][idd]).max(initial=0)
        truth = int(((e["target_signal"][ip] == 1) != (d["gen_rho"][idd] > 0.5)).sum()
                    + ((e["other_signal"][ip] == 1) != (d["gen_lep"][idd] > 0.5)).sum())
        sub = {k: v[idd] for k, v in d.items()}
        ref = original_wp_mask(sub)
        mine = e["pass"][ip] == 1
        nmis = int((ref != mine).sum())
        ok = unmatched == 0 and x_ok and max(dy, dw1, dw2) < 1e-9 and truth == 0 and nmis == 0
        ok_all &= ok
        lines.append(f"| {name} | {len(key_p)} / {len(key_d)} | {unmatched} | {dx:.1e} | {dy:.1e} | "
                     f"{dw1:.1e} | {dw2:.1e} | {truth} | {int(mine.sum())} / {int(ref.sum())} | {nmis} |")
        if nmis:
            bad = np.flatnonzero(ref != mine)[:10]
            lines.append(f"|  | primeras entradas distintas: {d['entry'][idd][bad].astype(int).tolist()} | | | | | | | | |")

    # ── (c) BINED bin by bin ─────────────────────────────────────────────────
    ref_f = uproot.open(os.path.join(RES, CFG["wp_bined"]))
    mine_f = uproot.open(args.bined)
    lines += ["", "## (c) Templates BINED bin a bin", "",
              "| Template | Integral (port) | Integral (original) | Máx. dif. relativa por bin |",
              "| --- | ---: | ---: | ---: |"]
    for key in ["SIGNAL", "SIGNAL_P1", "SIGNAL_M1", "BG_migrations", "BG_Bhabha", "BG_Zqq", "BG_Zee", "BG"]:
        worst, im, ir = 0.0, 0.0, 0.0
        for b in [str(i) for i in range(20)] + ["full"]:
            hr = ref_f[f"histo_{key}_{b}"].values()
            hm = mine_f[f"histo_{key}_{b}"].values()
            worst = max(worst, float(np.max(np.abs(hm - hr) / np.maximum(np.abs(hr), 1e-9))))
            if b == "full":
                im, ir = hm.sum(), hr.sum()
        ok_all &= worst < 1e-6
        lines.append(f"| {key} | {im:.4f} | {ir:.4f} | {worst:.1e} |")
    lines += ["", f"**Resultado global: {'superada' if ok_all else 'NO superada'}.**", ""]
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    open(args.output, "w").write("\n".join(lines))
    print("\n".join(lines))


if __name__ == "__main__":
    main()
