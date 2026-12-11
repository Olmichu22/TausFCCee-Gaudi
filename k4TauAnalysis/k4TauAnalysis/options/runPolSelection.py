# Polarisation selection on a podio file with the PolSelection inputs (polImportMDecsTree or
# the reco chain + PolEventCounter). Writes PolEvents / PolSelectedTaus next to the inputs.
#   POL_INPUT=in.root POL_OUTPUT=out.root POL_CUTSET=cutset.yaml k4run runPolSelection.py
import os
from Gaudi.Configuration import INFO
from Configurables import PolSelection, EventDataSvc
from k4FWCore import ApplicationMgr, IOSvc

io = IOSvc("IOSvc")
io.Input = os.environ["POL_INPUT"]
io.Output = os.environ.get("POL_OUTPUT", "polselection.root")

sel = PolSelection("PolSelection",
                   CutSet=os.environ["POL_CUTSET"],
                   Sin2Eff=float(os.environ.get("POL_SIN2EFF", "0.2315")),
                   OutputLevel=INFO)

ApplicationMgr(TopAlg=[sel], EvtSel="NONE", EvtMax=int(os.environ.get("POL_EVTMAX", "-1")),
               ExtSvc=[EventDataSvc("EventDataSvc"), io], OutputLevel=INFO)
