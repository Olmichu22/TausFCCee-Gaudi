#!/bin/bash
# F2 round trip on the first entries of the Ztt MDecs tree: import -> podio -> EventData,
# compared field by field with TreeSource; then PolSelection (k4run) compared with the library.
# Usage: testPolPodio.sh BIN_DIR REPO_DIR   (exit 77 = skipped: tree not available)
set -e
BIN=$1; REPO=$2
S=$REPO/config/polarization/samples/CLD_rho_lep_closedWP.yaml
C=$REPO/config/polarization/cutsets/rho_lep_WP_v0.yaml
TREE=$(sed -n 's/^signal:.*path: \([^,]*\),.*/\1/p' "$S")
[ -f "$TREE" ] || { echo "no tree $TREE"; exit 77; }
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
"$BIN/polImportMDecsTree" --samples "$S" --sample Ztt --cutset "$C" -o "$T/in.root" --max-entries 20000
"$BIN/polCheckImport" --tree "$TREE" --podio "$T/in.root" --cutset "$C"
POL_INPUT=$T/in.root POL_OUTPUT=$T/sel.root POL_CUTSET=$C k4run "$REPO/k4TauAnalysis/k4TauAnalysis/options/runPolSelection.py" > "$T/k4run.log" 2>&1 || { cat "$T/k4run.log"; exit 1; }
"$BIN/polCheckImport" --tree "$TREE" --podio "$T/sel.root" --cutset "$C" --selection
