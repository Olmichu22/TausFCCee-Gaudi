#!/bin/bash
# Object-level systematic variations (PFOVariation) on the first events of a CLD Ztt reco file:
#  1. the variations reproduce the original (validation/compare/check_variations.py);
#  2. the nominal branch is the same with and without variations in the job;
#  3. the direction smearing is reproducible (same seed -> same PFOs);
#  4. plumbing of the full chain with the test pair builder (PolPairPlaceholder): one
#     PolSelection per variation, and polTemplates --podio-events reads each PolEvents_<V>
#     with the count of the metadata pol.<V>.selected.<channel>.
# Usage: testPolVariations.sh REPO_DIR [BIN_DIR]  (exit 77 = skipped: reco file or ../TausFCCee missing)
set -e
REPO=$1
BIN=${2:-$REPO/k4TauAnalysis/install/bin}
IN=${POL_TEST_RECO:-/pnfs/ciemat.es/data/calice/local/arqolmo/CLDFCCFullSim/Ztt_SM_2M_SigmaZ/out_reco_edm4hep_1.root}
[ -f "$IN" ] || { echo "no reco file $IN"; exit 77; }
[ -d "$REPO/../TausFCCee/TauAnalysis" ] || { echo "no ../TausFCCee"; exit 77; }
# TauTool dictionaries for the python podio reader
for d in "$REPO"/TauTool/install/lib "$REPO"/TauTool/install/lib64; do
  [ -d "$d" ] && export LD_LIBRARY_PATH=$d:$LD_LIBRARY_PATH
done
export ROOT_INCLUDE_PATH=$REPO/TauTool/install/include:$ROOT_INCLUDE_PATH
OPT=$REPO/k4TauAnalysis/k4TauAnalysis/options/runPolFromReco.py
SYST=$REPO/config/polarization/systematics/check_variations.yml
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
run() {  # run OUTPUT [SYST]
  POL_INPUT=$IN POL_OUTPUT=$1 POL_EVTMAX=${POL_TEST_EVENTS:-200} POL_KEEP_PFOS=1 POL_KEEP_INPUT=1 POL_SYST=$2 \
    k4run "$OPT" > "$1.log" 2>&1 || { cat "$1.log"; exit 1; }
}
run "$T/nominal.root"
run "$T/syst1.root" "$SYST"
run "$T/syst2.root" "$SYST"
python3 "$REPO/validation/compare/check_variations.py" --input "$IN" --output "$T/syst1.root" --syst "$SYST" \
  --geometry-samples 20000
python3 - "$T" <<'PY'
import sys
from podio.root_io import Reader
t = sys.argv[1]
def dump(path, names):
    out = []
    for ev in Reader(path).get("events"):
        row = []
        for n in names:
            for o in ev.get(n):
                if n.startswith("PandoraPFOs"):
                    m = o.getMomentum(); row.append((o.getPDG(), m.x, m.y, m.z, o.getEnergy()))
                elif n.startswith("PolEventCounts"):
                    row.append((o.getNCharged(), o.getNPhotons(), o.getBeamEnergy()))
                else:
                    m = o.getMomentum()
                    row.append((o.getPhotonDecayMode(), o.getCharge(), m.x, m.y, m.z, o.getMass(),
                                len(o.getConstituents())))
        out.append(row)
    return out
nom = ["RecoTauCandidates", "PolEventCounts"]
ok = dump(f"{t}/nominal.root", nom) == dump(f"{t}/syst1.root", nom)
print(f"nominal branch unchanged by the variations: {'OK' if ok else 'FAIL'}")
d = ["PandoraPFOs_PhDir_s0p01", "RecoTauCandidates_PhDir_s0p01"]
rep = dump(f"{t}/syst1.root", d) == dump(f"{t}/syst2.root", d)
print(f"direction smearing reproducible: {'OK' if rep else 'FAIL'}")
sys.exit(0 if ok and rep else 1)
PY

# 4. full chain with the placeholder pair builder
C=$REPO/config/polarization/cutsets/test_rho_pi_plumbing.yaml
POL_INPUT=$IN POL_OUTPUT=$T/chain.root POL_EVTMAX=${POL_TEST_EVENTS:-200} POL_PAIR_ALG=PolPairPlaceholder \
  POL_CUTSET=$C POL_SYST=$SYST k4run "$OPT" > "$T/chain.log" 2>&1 || { cat "$T/chain.log"; exit 1; }
cat > "$T/samples.yaml" <<YAML
lumi_pb: 1000
sin2eff: 0.2315
bg_def: rho_only
signal: {name: Ztt, path: $T/chain.root, xsec_pb: 1476.58, ngen: 1000}
external: []
YAML
python3 - "$T" "$BIN" "$C" "$SYST" "$REPO" <<'PY'
import subprocess, sys, re
t, bin_, cutset, syst, repo = sys.argv[1:]
sys.path.insert(0, f"{repo}/k4TauAnalysis/k4TauAnalysis/options")
import polSystematics
from podio.root_io import Reader
meta = Reader(f"{t}/chain.root").get("metadata")[0]
ok = True
for v in [None] + polSystematics.variations(syst):
    tag = "" if v is None else v.suffix + "."
    coll = "PolEvents" if v is None else f"PolEvents_{v.suffix}"
    want = meta.get_parameter(f"pol.{tag}selected.rho_pi")
    out = subprocess.run([f"{bin_}/polTemplates", "--samples", f"{t}/samples.yaml", "--cutset", cutset,
                          "-o", f"{t}/bined.root", "--podio-events", coll, "--threads", "2"],
                         capture_output=True, text=True, check=True).stdout
    got = float(re.search(r"selected \(all\) ([0-9.]+)", out).group(1))
    good = got == want
    ok &= good
    print(f"{coll}: polTemplates {got:g}, metadata {want:g}: {'OK' if good else 'FAIL'}")
sys.exit(0 if ok else 1)
PY
