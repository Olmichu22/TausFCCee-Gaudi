#!/usr/bin/env python3
"""Validation of PFOVariation against the --photon-syst variations of the original.

Input: the EDM4hep reco file and the output of runPolFromReco.py with POL_KEEP_PFOS=1 on it
(same events, in the same order). For every variation collection PandoraPFOs_<suffix>:

  energy / charged  the original TTreesTausLong.vary_photons on the same input PFOs, rounded
                    to float (the PFOs store float), must equal the output: max difference in
                    float ulps (gate: <= 1 ulp, from the double rounding of sin/cos/atan2).
  direction         (a) geometry: the C++ rotation (syst::rotateDirection, through PyROOT) and
                    the original electromagnetic_direction_error_p4_extremes with the same
                    (theta, phi) draws on random vectors (gate: 1e-12 relative);
                    (b) statistics: the random numbers are not the original's (numpy PCG64 vs
                    mt19937_64), so the opening angle between nominal and varied photon is
                    checked against |N(0, sigma)|: mean sigma*sqrt(2/pi), rms sigma (gate: 5
                    standard errors), and |p| kept (gate: 1e-6 relative, float storage).
  every variation   particles the variation does not act on are bit-identical, PDG, charge,
                    mass and the track / cluster relations are kept.

  python3 check_variations.py --input reco.root --output polreco.root --syst syst.yml \
      [--max-events N] [--report out.md]
"""
import argparse
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
ORIG = os.path.abspath(os.path.join(REPO, "..", "TausFCCee"))
sys.path.insert(0, os.path.join(REPO, "k4TauAnalysis", "k4TauAnalysis", "options"))
sys.path.insert(0, ORIG)

import ROOT  # noqa: E402
from podio.root_io import Reader  # noqa: E402

import polSystematics  # noqa: E402
from TauAnalysis import TTreesTausLong as orig  # noqa: E402
from modules import tauReco  # noqa: E402

ULP_GATE = 1
GEOM_GATE = 1e-12
PMAG_GATE = 1e-6


def f32(x):
    return np.float32(x)


def ulps(a, b):
    """Distance in float32 ulps between two float32 values."""
    ia = np.array([a], dtype=np.float32).view(np.int32)[0].astype(np.int64)
    ib = np.array([b], dtype=np.float32).view(np.int32)[0].astype(np.int64)
    if ia < 0:
        ia = -(ia & 0x7FFFFFFF)
    if ib < 0:
        ib = -(ib & 0x7FFFFFFF)
    return abs(int(ia - ib))


def arr3(v):
    a = ROOT.std.array("double", 3)()
    a[0], a[1], a[2] = v
    return a


def mom(p):
    m = p.getMomentum()
    return (m.x, m.y, m.z)


def load_cpp():
    inc = os.path.join(REPO, "k4TauAnalysis", "k4TauAnalysis", "include")
    ROOT.gInterpreter.AddIncludePath(inc)
    ROOT.gInterpreter.Declare('#include "k4TauAnalysis/pol/Variations.h"')
    for d in os.environ.get("LD_LIBRARY_PATH", "").split(":"):
        if os.path.exists(os.path.join(d, "libPolAnalysis.so")):
            ROOT.gSystem.Load(os.path.join(d, "libPolAnalysis.so"))
            return
    lib = os.path.join(REPO, "k4TauAnalysis", "install", "lib64", "libPolAnalysis.so")
    if not os.path.exists(lib):
        lib = lib.replace("lib64", "lib")
    ROOT.gSystem.Load(lib)


class FixedRng:
    """rng for the original function that returns given (theta, phi)."""

    def __init__(self, theta, phi):
        self.theta, self.phi = theta, phi

    def normal(self, loc, scale):
        return self.theta

    def uniform(self, lo, hi):
        return self.phi


def check_geometry(n=200000, seed=7):
    rs = np.random.default_rng(seed)
    worst = 0.0
    for _ in range(n):
        p = rs.normal(size=3) * rs.uniform(0.01, 50)
        theta = rs.normal(0, 0.05)
        phi = rs.uniform(0, 2 * math.pi)
        v = ROOT.TLorentzVector()
        v.SetXYZM(p[0], p[1], p[2], 0.0)
        o = tauReco.electromagnetic_direction_error_p4_extremes(v, {"sigma_theta": 1.0}, rng=FixedRng(theta, phi))
        c = ROOT.tautool.pol.syst.rotateDirection(arr3(p), theta, phi)
        pm = math.sqrt(sum(x * x for x in p))
        d = max(abs(c[0] - o.X()), abs(c[1] - o.Y()), abs(c[2] - o.Z())) / pm
        worst = max(worst, d)
    return worst


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--syst", required=True)
    ap.add_argument("--seeds", default="12345")
    ap.add_argument("--max-events", type=int, default=-1)
    ap.add_argument("--geometry-samples", type=int, default=200000)
    ap.add_argument("--report", default="")
    a = ap.parse_args()

    load_cpp()
    variations = polSystematics.variations(a.syst, [int(s) for s in a.seeds.split(",")])
    rin = Reader(a.input).get("events")
    rout = Reader(a.output).get("events")
    n = min(len(rin), len(rout))
    if a.max_events > 0:
        n = min(n, a.max_events)

    stats = {v.suffix: dict(n=0, varied=0, max_ulp=0, untouched_bad=0, rel_bad=0, ang=[], pmag=0.0)
             for v in variations}
    for i in range(n):
        ein, eout = rin[i], rout[i]
        pin = list(ein.get("PandoraPFOs"))
        for v in variations:
            st = stats[v.suffix]
            pout = list(eout.get(f"PandoraPFOs_{v.suffix}"))
            if len(pout) != len(pin):
                raise SystemExit(f"{v.suffix}: event {i} has {len(pout)} PFOs, input {len(pin)}")
            if v.kind == "PhDir":
                ref = None
            else:
                kind = {"PhEnUp": "energy_up", "PhEnDown": "energy_down",
                        "ChPUp": "charged_up", "ChPDown": "charged_down"}[v.kind]
                cfg = {"factor": v.factor, "const": v.const}
                ref = orig.vary_photons(pin, kind, cfg, None)
            for k, (a_in, a_out) in enumerate(zip(pin, pout)):
                st["n"] += 1
                same_meta = (a_in.getPDG() == a_out.getPDG() and a_in.getCharge() == a_out.getCharge()
                             and a_in.getMass() == a_out.getMass()
                             and len(a_in.getTracks()) == len(a_out.getTracks())
                             and len(a_in.getClusters()) == len(a_out.getClusters())
                             and all(t1.id() == t2.id() for t1, t2 in zip(a_in.getTracks(), a_out.getTracks()))
                             and all(c1.id() == c2.id() for c1, c2 in zip(a_in.getClusters(), a_out.getClusters())))
                if not same_meta:
                    st["rel_bad"] += 1
                pi, po = mom(a_in), mom(a_out)
                acts = ROOT.tautool.pol.syst.applies(ROOT.tautool.pol.syst.kindFromString(v.kind), a_in.getPDG(),
                                                     a_in.getCharge(), arr3(pi))
                if not acts:
                    if pi != po or a_in.getEnergy() != a_out.getEnergy():
                        st["untouched_bad"] += 1
                    continue
                st["varied"] += 1
                if ref is not None:
                    r = ref[k]
                    rp = tauReco.particleP4(r) if r is a_in else r.getMomentum()
                    want = (f32(rp.X()), f32(rp.Y()), f32(rp.Z()))
                    st["max_ulp"] = max(st["max_ulp"], *(ulps(w, f32(o)) for w, o in zip(want, po)))
                else:
                    vi, vo = np.array(pi, dtype=float), np.array(po, dtype=float)
                    ni, no = np.linalg.norm(vi), np.linalg.norm(vo)
                    st["pmag"] = max(st["pmag"], abs(no - ni) / ni)
                    st["ang"].append(math.acos(max(-1.0, min(1.0, float(vi @ vo) / (ni * no)))))

    lines = ["| variation | events | PFOs | varied | check | value | gate | result |",
             "| --- | ---: | ---: | ---: | --- | ---: | ---: | --- |"]
    ok = True

    def row(v, st, check, value, gate, passed):
        nonlocal ok
        ok &= passed
        lines.append(f"| {v.suffix} | {n} | {st['n']} | {st['varied']} | {check} | {value} | {gate} | "
                     f"{'OK' if passed else 'FAIL'} |")

    for v in variations:
        st = stats[v.suffix]
        row(v, st, "untouched PFOs bit-identical", st["untouched_bad"], 0, st["untouched_bad"] == 0)
        row(v, st, "PDG, charge, mass, relations kept", st["rel_bad"], 0, st["rel_bad"] == 0)
        if v.kind != "PhDir":
            row(v, st, "max float ulps vs original", st["max_ulp"], ULP_GATE, st["max_ulp"] <= ULP_GATE)
            continue
        ang = np.array(st["ang"])
        s = v.sigma_theta
        mean, rms = ang.mean(), math.sqrt((ang ** 2).mean())
        # standard errors of the mean and of the rms of |N(0, s)|
        se_mean = s * math.sqrt(1 - 2 / math.pi) / math.sqrt(len(ang))
        se_rms = s / math.sqrt(2 * len(ang))
        pm = abs(mean - s * math.sqrt(2 / math.pi)) / se_mean
        pr = abs(rms - s) / se_rms
        row(v, st, "mean angle / (sigma sqrt(2/pi))", f"{mean / (s * math.sqrt(2 / math.pi)):.4f} ({pm:.1f} se)",
            "5 se", pm < 5)
        row(v, st, "rms angle / sigma", f"{rms / s:.4f} ({pr:.1f} se)", "5 se", pr < 5)
        row(v, st, "max rel. change of abs(p)", f"{st['pmag']:.2e}", PMAG_GATE, st["pmag"] < PMAG_GATE)

    geom = check_geometry(a.geometry_samples)
    lines.append(f"| PhDir geometry | | {a.geometry_samples} vectors | | C++ vs original rotation, "
                 f"max rel. diff | {geom:.2e} | {GEOM_GATE} | {'OK' if geom < GEOM_GATE else 'FAIL'} |")
    ok &= geom < GEOM_GATE

    text = "\n".join(lines)
    print(text)
    print("[OK]" if ok else "[FAIL]")
    if a.report:
        with open(a.report, "w") as f:
            f.write(text + "\n")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
