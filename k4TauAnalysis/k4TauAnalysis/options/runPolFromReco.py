# Polarisation chain on EDM4hep reco files (F8), optionally with object-level systematics.
#
#   GenTauClassifier -> RecoTauBuilder -> PolEventCounter -> <pair builder> -> PolSelection
#
# and, per variation V of POL_SYST (same YAML format as config/systematics/err_sys.yml of the
# original), a second reco branch on a varied copy of the PFOs:
#
#   PFOVariation_V (PandoraPFOs -> PandoraPFOs_V) -> RecoTauBuilder_V -> PolEventCounter_V
#     -> <pair builder>_V -> PolSelection_V (PolEvents_V, PolSelectedTaus_V)
#
# The gen side is shared. The pair builder is the step that picks the two taus of the event
# and labels them with the gen taus (docs/polarization_reco_contract.md); give its Gaudi type
# in POL_PAIR_ALG. Without it the chain stops after PolEventCounter (useful to check the reco
# and the variations).
#
# Environment:
#   POL_INPUT     EDM4hep reco file(s), comma separated (required)
#   POL_OUTPUT    output file (default polreco.root)
#   POL_CUTSET    CutSet YAML (required with POL_PAIR_ALG)
#   POL_PAIR_ALG  Gaudi type of the pair builder (default: none)
#   POL_SYST      systematics YAML (default: none, nominal only)
#   POL_SYST_SEEDS  seeds of the direction smearing, comma separated (default 12345)
#   POL_KEEP_PFOS   1 = also write the varied PFO collections (default 0)
#   POL_KEEP_INPUT  1 = write every input collection (default 0: only EventHeader, MCParticles,
#                   PandoraPFOs and the collections of this chain)
#   POL_SIN2EFF, POL_EVTMAX, POL_BEAM_ENERGY (<= 0: energy of MCParticles[0])
#
#   POL_INPUT=reco.root POL_SYST=err_sys.yml k4run runPolFromReco.py
import os
import sys

from Gaudi.Configuration import INFO, WARNING
from Configurables import (EventDataSvc, GenTauClassifier, PolEventCounter, PolSelection,
                           RecoTauBuilder)
from k4FWCore import ApplicationMgr, IOSvc

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import polSystematics  # noqa: E402

env = os.environ.get
io = IOSvc("IOSvc")
io.Input = [p for p in env("POL_INPUT", "").split(",") if p]
if not io.Input:
    raise SystemExit("POL_INPUT not set")
io.Output = env("POL_OUTPUT", "polreco.root")

pair_type = env("POL_PAIR_ALG", "")
cutset = env("POL_CUTSET", "")
if pair_type and not cutset:
    raise SystemExit("POL_PAIR_ALG needs POL_CUTSET")
sin2eff = float(env("POL_SIN2EFF", "0.2315"))
beam_energy = float(env("POL_BEAM_ENERGY", "-1"))

algs = [GenTauClassifier("GenTauClassifier", InputCollection="MCParticles",
                         OutputCollection="GenTauCandidates", OutputLevel=WARNING)]


def reco_branch(suffix, pfos):
    """Reco + selection algorithms on the PFO collection pfos; collections get _<suffix>."""
    sfx = f"_{suffix}" if suffix else ""
    cands = f"RecoTauCandidates{sfx}"
    out = [
        RecoTauBuilder(f"RecoTauBuilder{sfx}", InputCollection=pfos, OutputCollection=cands,
                       OutputLevel=WARNING),
        PolEventCounter(f"PolEventCounter{sfx}", PFOs=[pfos], Candidates=[cands],
                        MCParticles=["MCParticles"], OutputCollection=[f"PolEventCounts{sfx}"],
                        BeamEnergy=beam_energy),
    ]
    if pair_type:
        import Configurables
        pair_cls = getattr(Configurables, pair_type)
        out.append(pair_cls(f"{pair_type}{sfx}", Candidates=[cands], GenTaus=["GenTauCandidates"],
                            OutputPairTaus=[f"PolPairTaus{sfx}"]))
        out.append(PolSelection(f"PolSelection{sfx}", EventHeader=["EventHeader"], Candidates=[cands],
                                PairTaus=[f"PolPairTaus{sfx}"], EventCounts=[f"PolEventCounts{sfx}"],
                                OutputEvents=[f"PolEvents{sfx}"],
                                OutputSelectedTaus=[f"PolSelectedTaus{sfx}"],
                                CutSet=cutset, Sin2Eff=sin2eff, MetadataTag=suffix, OutputLevel=INFO))
    return out


algs += reco_branch("", "PandoraPFOs")

syst_path = env("POL_SYST", "")
varied = []
if syst_path:
    seeds = [int(s) for s in env("POL_SYST_SEEDS", "12345").split(",")]
    for v in polSystematics.variations(syst_path, seeds):
        pfos = f"PandoraPFOs_{v.suffix}"
        varied.append(pfos)
        algs.append(polSystematics.pfo_variation(v))
        algs += reco_branch(v.suffix, pfos)
    print(f"runPolFromReco: {len(varied)} variation(s) from {syst_path}: "
          + ", ".join(p.split("_", 1)[1] for p in varied))
if not pair_type:
    print("runPolFromReco: POL_PAIR_ALG not set, the chain stops after PolEventCounter")

keep = ["keep *"] if env("POL_KEEP_INPUT", "0") == "1" else [
    "drop *", "keep EventHeader", "keep MCParticles", "keep PandoraPFOs", "keep GenTauCandidates",
    "keep RecoTauCandidates*", "keep PolEventCounts*", "keep PolPairTaus*", "keep PolEvents*",
    "keep PolSelectedTaus*"]
if env("POL_KEEP_PFOS", "0") == "1":
    keep += [f"keep {p}" for p in varied]
else:
    keep += [f"drop {p}" for p in varied]
io.outputCommands = keep

ApplicationMgr(TopAlg=algs, EvtSel="NONE", EvtMax=int(env("POL_EVTMAX", "-1")),
               ExtSvc=[EventDataSvc("EventDataSvc"), io], OutputLevel=INFO)
