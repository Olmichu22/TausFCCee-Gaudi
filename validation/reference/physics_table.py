#!/usr/bin/env python3
"""Reference table for the physics functions (phase F1).

Runs the ORIGINAL functions of ../TausFCCee (weightsPol, optimalVariabRho) on real inputs of
the Ztt MDecs tree and writes one CSV row per tau with the inputs and the outputs. The C++
test (testPolPhysics) reads the table, recomputes the outputs and compares.

  python validation/reference/physics_table.py -o validation/refdata/physics_table.csv
"""
import argparse
import csv
import math
import os
import sys

import yaml

HERE = os.path.dirname(os.path.abspath(__file__))
CFG = yaml.safe_load(open(os.path.join(HERE, "..", "reference_paths.yaml")))
sys.path.insert(0, CFG["original_repo"])

import ROOT  # noqa: E402
from modules import optimalVariabRho, weightsPol  # noqa: E402
from modules.rhoTreeUtils import make_p4  # noqa: E402

SIN = 0.2315
KIN = ["P", "Theta", "Phi", "E"]
VIS = ["visP", "visTheta", "visPhi", "visE"]
PION = ["pionP", "pionTheta", "pionPhi", "pionE"]
RVIS = ["recoVisP", "recoVisTheta", "recoVisPhi", "recoVisE"]
RPION = ["recoPionP", "recoPionTheta", "recoPionPhi", "recoPionE"]
NAN = float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("-o", "--output", required=True)
    ap.add_argument("--n-events", type=int, default=20000)
    args = ap.parse_args()

    f = ROOT.TFile.Open(os.path.join(CFG["results"], CFG["trees"]["ztt"]))
    t = f.Get(CFG["tree_name"])
    for pat in ("*photons*", "evt_*"):
        t.SetBranchStatus(pat, 0)

    cols = (["entry", "slot", "decayID", "tauPDG", "recoTauID", "beamE"]
            + [f"tau_{k}" for k in KIN] + VIS + PION + RVIS + RPION
            + ["omega_stored", "z", "H_had", "H_lep", "cts", "omega_gen",
               "ct_reco", "cp_reco", "cb_reco", "omega_reco",
               "w_tau_P1", "w_tau_M1", "w_joint_P1", "w_joint_M1",
               "w_joint_other_P1", "w_joint_other_M1", "H_other"])
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    out = csv.writer(open(args.output, "w"))
    out.writerow(cols)

    n = 0
    for i in range(t.GetEntries()):
        if n >= args.n_events:
            break
        t.GetEntry(i)
        beamE = float(t.beamE)
        taus = []
        for s in (1, 2):
            g = lambda k: float(getattr(t, f"tau{s}_{k}"))
            taus.append({"slot": s, "decayID": int(g("decayID")), "tauPDG": int(g("tauPDG")),
                         "recoTauID": int(g("recoTauID")), "omega": g("omega"),
                         **{k: g(k) for k in KIN + VIS + PION + RVIS + RPION}})
        if any(abs(v["tauPDG"]) != 15 for v in taus):
            continue
        n += 1
        p4 = lambda v, ks: make_p4(*[v[k] for k in ks])
        Hs = []
        for v in taus:
            tau, vis, pion = p4(v, KIN), p4(v, VIS), p4(v, PION)
            d = v["decayID"]
            v["z"] = weightsPol._z_taum(tau, v["tauPDG"])
            h = weightsPol._compute_H(vis, tau, d) if d in (0, 1, 10) else None
            v["H_had"] = NAN if h is None else h
            v["H_lep"] = weightsPol._compute_H_lep(vis, beamE) if d in (-11, -13) else NAN
            v["cts"] = weightsPol.cosThetaStar(tau, vis) if d == 0 else NAN
            v["omega_gen"] = (optimalVariabRho.wVariab(tau, vis, pion, beamE, tau_pdg=v["tauPDG"])[3]
                              if d == 1 else NAN)
            if v["recoTauID"] in (1, 2) and beamE > 0:
                r = optimalVariabRho.wVariabRECO(p4(v, RVIS), p4(v, RPION), beamE)
            else:
                r = (NAN,) * 4
            v["ct_reco"], v["cp_reco"], v["cb_reco"], v["omega_reco"] = r
            # Spin analyser of the joint weight, as _get_H_for_joint with omega recomputed
            if d == 1:
                H = v["omega_gen"]
            elif d == 0:
                H = v["cts"]
            elif d == 10:
                H = v["H_had"]
            elif d in (-11, -13):
                H = v["H_lep"]
            else:
                H = 0.0
            Hs.append(H)
            v["H"] = H
            v["w_tau_P1"] = weightsPol.newAtauFromH(tau, H, +1, tau_pdg=v["tauPDG"], sin_eff=SIN)
            v["w_tau_M1"] = weightsPol.newAtauFromH(tau, H, -1, tau_pdg=v["tauPDG"], sin_eff=SIN)
        for k, v in enumerate(taus):
            o = taus[1 - k]
            tau = p4(v, KIN)
            for a, sfx in ((+1, "P1"), (-1, "M1")):
                v[f"w_joint_{sfx}"] = weightsPol.newAtauJoint(tau, v["H"], o["H"], a,
                                                              tau_pdg=v["tauPDG"], sin_eff=SIN)
                v[f"w_joint_other_{sfx}"] = weightsPol.newAtauJoint(p4(o, KIN), o["H"], v["H"], a,
                                                                    tau_pdg=o["tauPDG"], sin_eff=SIN)
            v["H_other"] = o["H"]
            row = ([i, v["slot"], v["decayID"], v["tauPDG"], v["recoTauID"], beamE]
                   + [v[k2] for k2 in KIN + VIS + PION + RVIS + RPION]
                   + [v["omega"], v["z"], v["H_had"], v["H_lep"], v["cts"], v["omega_gen"],
                      v["ct_reco"], v["cp_reco"], v["cb_reco"], v["omega_reco"],
                      v["w_tau_P1"], v["w_tau_M1"], v["w_joint_P1"], v["w_joint_M1"],
                      v["w_joint_other_P1"], v["w_joint_other_M1"], v["H_other"]])
            out.writerow([repr(float(x)) if isinstance(x, float) else x for x in row])
    print(f"[OK] {n} events -> {args.output}")


if __name__ == "__main__":
    main()
