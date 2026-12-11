# TausFCCee-Gaudi

Native Gaudi/key4hep port of the tau reconstruction and classification analysis in
[TausFCCee](https://github.com/Olmichu22/TausFCCee) (Python), for the CLD detector at FCC-ee.

## Layout

The repository holds two independent CMake projects:

| Directory | Contents |
| --- | --- |
| `TauTool/` | podio datamodel (`tautool.yaml`) defining `tautool::GenTauCandidate` (generator-level tau with its decay topology, kinematics, provenance and relations to `edm4hep::MCParticle`) and `tautool::RecoTauCandidate` (reconstructed tau built from PFOs, with relations to `edm4hep::ReconstructedParticle`). Builds `libTauTool` and its ROOT dictionary `TauToolDict`. |
| `k4TauAnalysis/` | Gaudi algorithms, created from `k4-project-template`. Consumes `TauTool` via `find_package`. |

Inside `k4TauAnalysis/`:

- `TauClassification`: shared library without Gaudi dependencies, with the helpers used by the
  algorithms:
  - `GenTauUtils.h` (namespace `tautool::gen`): generator-level logic — `isFinalTau`,
    `isNeutrino`, `isExtraNeutral`, `getDecayProducts`, `visibleDecayMode`,
    `canonicalDaughters` + `trueMode`, `photonOrigin` and `tauOrigin`, with the code tables in
    `tautool::gen::decaymode`, `truemode` and `photonorigin`.
  - `RecoTauUtils.h` (namespace `tautool::reco`): reconstruction-level logic — `selectSeeds`,
    `buildTauFromPion` (cone around a leading pion, configured by `RecoTauCuts`),
    `isDuplicate`, `photonDecayMode` and `toPi0DecayMode` (photon counting → gen pi0 encoding).
  - `KinematicUtils.h` (namespace `tautool::kin`): `deltaRThetaPhi`, the (theta, phi) distance
    used for cone sizes and matching.
  - `PdgCodes.h` (namespace `tautool::pdgid`): PDG codes used by the classification.
- `k4TauAnalysisPlugins`: Gaudi plugin with two `k4FWCore::Transformer`s:
  - `GenTauClassifier`: `MCParticles` → `GenTauCandidates`.
  - `RecoTauBuilder`: `PandoraPFOs` → `RecoTauCandidates`.
- `options/runGenTauClassifier.py`: steering file running both algorithms.
- `test/`: unit tests for the helpers and an integration test running the steering file with `k4run`.

## Status

**Generator level** (`GenTauClassifier`), complete. For every final tau (status 2) it fills:
the tau itself, its charge and helicity (if available in the input), its visible constituents
(pi0 kept unexpanded) with the photon origin of each one, neutrinos, extra neutrals and FSR
photons; full and visible kinematics (`genMomentum`, `genMass`, `visMomentum`, `visMass`,
`maxConeAngle`); the visible decay mode and the true decay mode (from the direct daughters);
and its provenance (`originPDG`, plus `motherTau` and `radiativePhoton` for secondary taus,
tau → γ → ττ).

**Reconstruction level** (`RecoTauBuilder`), first version. Seeds are the charged-pion PFOs
(sorted by momentum); each one builds a candidate from the PFOs in a (theta, phi) cone
(pions, photons and neutrons inside their momentum windows; electrons and muons ignored), and
candidates closer than `DuplicateDR` to an accepted one are dropped. Each candidate stores its
charge, visible momentum and mass, `maxConeAngle`, leading pion, constituents, the decay mode
counting photons (`photonDecayMode`) and folded to the gen pi0 encoding (`decayMode`). All cuts
are Gaudi properties (`DRMax`, `Min/Max{Any,Photon,Pion,Neutron}P`, `ChargeCondition`,
`DuplicateDR`). Known differences with the Python version are documented in `RecoTauUtils.h`.

Still to do:

- Gen ↔ reco matching (port of `MatchRecoGenTau`).
- Leptonic taus at reco level (only charged-pion seeds for now).
- Validation of the outputs against the Python ntuples.

**Polarisation analysis** (`PolSelection`, templates, fit, cut optimisation), validated against
the original on its MDecs trees: phases F1–F7 and F2 (podio + Gaudi), see
`docs/polarization_implementation_plan.md` and `validation/reports/`. Object-level systematics
(`PFOVariation`: photon energy and direction, charged momentum) validated in SYS1. The chain
on EDM4hep (`options/runPolFromReco.py`) needs the pair builder (pair selection + gen
matching), specified in `docs/polarization_reco_contract.md` (F8).

## Building and running

```bash
./build.sh          # configure (first time), build and install both projects, run the tests
source env.sh       # runtime environment, once per shell
cd k4TauAnalysis
k4run k4TauAnalysis/options/runGenTauClassifier.py
```

`build.sh` uses the pinned key4hep release from `setupKey4Hep.sh` and only configures a project
if its `build/` directory does not exist yet. `env.sh` must be sourced, not executed: it runs
`k4_local_repo` and adds the `TauTool` dictionary to `LD_LIBRARY_PATH` (needed by `podio-dump`
and PyROOT; the plugin itself finds `libTauTool.so` through its RPATH).

The input file defaults to the CIEMAT storage. Override it with:

```bash
export TAU_INPUT=/path/to/events_edm4hep.root
```

Inspect the output:

```bash
podio-dump -e 0 -d genrecotaus.root
```

## Tests

```bash
ctest --test-dir k4TauAnalysis/build --output-on-failure
```

`build.sh` already runs them. The `GenTauClassifier` integration test runs the full steering file
(both algorithms, 100 events) and needs an accessible input file (see `TAU_INPUT` above).

## Code style

C++ follows the `.clang-format` at the repository root:

```bash
git ls-files '*.cpp' '*.h' | xargs clang-format -i
```

## License

Apache 2.0, see `LICENSE`.