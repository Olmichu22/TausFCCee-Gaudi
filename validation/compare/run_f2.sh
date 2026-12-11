#!/bin/bash
# F2 (usage: validation/compare/run_f2.sh SAMPLE, SAMPLE in Ztt Bhabha Zqq Zee). Outputs in
# validation/refdata/F2. Import the four MDecs trees, check the round trip, run PolSelection (k4run) and check it.
set -e
cd /nfs/cms/arqolmo/TausFCCee-Gaudi
source setupKey4Hep.sh >/dev/null 2>&1
B=$PWD/k4TauAnalysis/build
export LD_LIBRARY_PATH=$B:$B/k4TauAnalysis:$PWD/TauTool/install/lib64:$LD_LIBRARY_PATH
export PYTHONPATH=$B/k4TauAnalysis/genConfDir:$PYTHONPATH
S=config/polarization/samples/CLD_rho_lep_closedWP.yaml
C=$PWD/config/polarization/cutsets/rho_lep_WP_v0.yaml
D=validation/refdata/F2
name=$1
tree=$(python3 -c "import yaml,sys; c=yaml.safe_load(open('$S')); s=[c['signal']]+c['external']; print([x['path'] for x in s if x['name']=='$name'][0])")
/usr/bin/time -v $B/k4TauAnalysis/polImportMDecsTree --samples $S --sample $name --cutset $C -o $D/${name}_input.root > $D/${name}_import.log 2>&1
$B/k4TauAnalysis/polCheckImport --tree $tree --podio $D/${name}_input.root --cutset $C > $D/${name}_check_input.md
POL_INPUT=$D/${name}_input.root POL_OUTPUT=$D/${name}_polsel.root POL_CUTSET=$C /usr/bin/time -v k4run k4TauAnalysis/k4TauAnalysis/options/runPolSelection.py > $D/${name}_k4run.log 2>&1
$B/k4TauAnalysis/polCheckImport --tree $tree --podio $D/${name}_polsel.root --cutset $C --selection > $D/${name}_check_selection.md
echo "$name done"
