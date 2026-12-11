# Contrato reco → análisis de polarización (F8)

Qué tiene que escribir la reconstrucción para que la cadena de polarización corra sobre los
EDM4hep, y cómo se lanza. La parte de análisis (`PolEventCounter`, `PolSelection`, templates,
fit) ya está validada contra el original sobre las colecciones importadas de los árboles MDecs
(F2). Lo que falta es la parte de reco: leptones en `RecoTauCandidates` y el **constructor del
par** (selección de los dos taus del evento y etiquetado con la verdad).

## 1. Cadena

```mermaid
flowchart LR
    MC[/"MCParticles"/] --> GTC["GenTauClassifier"] --> GT[/"GenTauCandidates"/]
    PFO[/"PandoraPFOs"/] --> RTB["RecoTauBuilder<br/>(+ leptones)"] --> RT[/"RecoTauCandidates"/]
    RT & GT --> PB["Constructor del par<br/>(tuyo)"] --> PP[/"PolPairTaus"/]
    PFO & RT & MC --> PEC["PolEventCounter"] --> PC[/"PolEventCounts"/]
    RT & PP & PC --> PS["PolSelection"] --> OUT[/"PolEvents<br/>PolSelectedTaus"/]
```

`options/runPolFromReco.py` monta esta cadena. El constructor del par se pasa por nombre de
tipo Gaudi en `POL_PAIR_ALG`. Sin él, la cadena se para en `PolEventCounter`.

```bash
source env.sh
POL_INPUT=reco1.root,reco2.root POL_OUTPUT=out.root \
POL_PAIR_ALG=MiConstructorDelPar POL_CUTSET=$PWD/../config/polarization/cutsets/rho_lep_WP_v0.yaml \
  k4run k4TauAnalysis/options/runPolFromReco.py
```

`PolPairPlaceholder` es un constructor de prueba: los dos candidatos de mayor |p|, sin verdad.
Solo sirve para probar la cadena (ctest `PolVariations`). **No** es el del análisis.

## 2. `RecoTauCandidates`

Todos los candidatos del evento, hadrónicos **y leptónicos**. Sobre ellos corren el pool L0,
`n_pool`, `pool_all_valid` y la lista de candidatos del evento (`evt_cand*` del original).

| Campo | Contenido |
| --- | --- |
| `photonDecayMode` | id reco del original: 0 π, 2 ρ, 10 a1 (contando fotones, como ahora), **−11 e, −13 μ**; −1/−20/−21 inválidos |
| `decayMode` | codificación π⁰ (`toPi0DecayMode`); leptones e inválidos sin cambio |
| `charge` | carga reco (el signo da el τ⁻/τ⁺ de cos θ) |
| `momentum`, `mass` | visible; E = √(p² + m²) |
| `leadingPion` | PFO del pion líder (hadrónicos). Entra en ω reco del ρ |
| `constituents` | PFOs del cono. `PolEventCounter` cuenta N_ch con los \|PDG\| = 211 de **todos** los candidatos |

Leptones en el original (`_build_reco_candidates`): electrones y muones de `electronReco` /
`muonReco` con P > `minPTauElectron` / `minPTauMuon`; momento visible = el del leptón. El corte
opcional `lepton_xor_p` (exactamente un e XOR un μ) estaba desactivado (0) en los árboles de
referencia.

## 3. `PolPairTaus`: el constructor del par

Un `Transformer` con entradas `Candidates` (`RecoTauCandidateCollection`) y `GenTaus`
(`GenTauCandidateCollection`) y salida `OutputPairTaus` (`PolTauCollection`). Son los nombres
de propiedad que usa `runPolFromReco.py`; las colecciones llevan el sufijo de la variación.

**Exactamente 2 `PolTau` por evento, o ninguno** (sin par: `PolSelection` escribe un PolEvent
sin niveles superados y lo cuenta aparte). Definición del original (`_select_decay_modes`):

1. Pool = candidatos con id en el filtro reco (todos si no hay filtro). Menos de 2 → sin par.
2. Par = los dos de mayor |p| del pool. **Solo reco**, igual en señal y fondos.
3. Orden: índice 0 = el de mayor E visible (`tau1` del original).
4. Verdad, a posteriori y sin cambiar el par: a cada candidato se le asigna el gen tau más
   cercano en ΔR (`dRAngle(gen τ completo, vis reco)`). Si los dos apuntan al mismo, el más
   cercano se lo queda (`genMatched = true`) y el otro recibe el gen tau restante con
   `genMatched = false`. Sin gen tau restante (fondos), sin `gen`.

Campos de cada `PolTau`:

| Campo | Contenido |
| --- | --- |
| `reco` | el `RecoTauCandidate` (de la colección de entrada, sin clonar) |
| `gen` | el `GenTauCandidate` asignado (sin poner si no hay) |
| `genMatched` | punto 4 |
| `spinAnalyser` | ω gen si el gen es ρ (`decayMode == 1`): `rhoOmegaGen(τ gen, vis gen, π± gen, E_beam)` de `pol/Physics.h`; −999 si no |
| `perTauWeightATauP1/M1` | pesos por tau del productor (`weight_P1/M1` de `_fill_tau_branches_mdecs`: ρ `wVariab`, π `newAtauFromH` con cos θ*, a1 `newAtau`, e/μ `newAtauLep`); solo se usan si el peso conjunto no está definido; 1 sin gen o modo sin analizador |

Lo demás (`role`, `observable`, `signedCosTheta`) lo pone `PolSelection` en su salida.
`GenTauCandidate.decayMode` ya es el id gen del original (1 ρ, 0 π, 10 a1, −11, −13).

El π± gen del ρ es la primera hija con |PDG| ∈ {211, 321, 323}. Todas las funciones de física
de la tabla están en `pol/Physics.h`, validadas en F1.

## 4. Validación (F8)

Con el constructor del par hecho:

1. `runPolFromReco.py` sobre los mismos EDM4hep que los árboles de referencia.
2. `polTemplates --podio` + `polFit`, como en F2 (`config/polarization/samples/*_podio.yaml`
   apuntando a las salidas nuevas).
3. Conteos por canal y A_τ frente al original. Aquí no se busca igualdad: cada diferencia se
   atribuye a una diferencia de reco ya conocida o se investiga.

## 5. Sistemáticos a nivel de objeto

`POL_SYST=<yaml>` añade, por cada variación V del YAML (mismo formato que
`config/systematics/err_sys*.yml` del original), una rama de reco completa sobre una copia
variada de los PFOs: `PFOVariation_V` → `RecoTauBuilder_V` → … → `PolSelection_V`
(`PolEvents_V`, metadatos `pol.V.selected.<canal>`). La verdad es común. Tu código de reco no
cambia: solo lee otra colección.

| Variación | Qué hace |
| --- | --- |
| `PhEnUp/Down_<tag>` | fotones: E → E ± σ_E, σ_E/E = factor/√E ⊕ const, dirección fija |
| `PhDir_<tag>` | fotones: rotación θ ~ N(0, σ_θ) alrededor de un eje perpendicular aleatorio, \|p\| fijo |
| `ChPUp/Down_<tag>` | partículas cargadas: \|p\| → \|p\|(1 ± const), dirección y masa fijas |

Desplazamiento de un sistemático, con el convenio del original (pseudo-datos variados, templates
nominales):

```bash
polTemplates --samples S.yaml --cutset C.yaml -o nominal.root --podio
polTemplates --samples S.yaml --cutset C.yaml -o PhEnUp_c0p01.root --podio-events PolEvents_PhEnUp_c0p01
polFit -i nominal.root -o fit_nom
polFit -i nominal.root --data PhEnUp_c0p01.root -o fit_PhEnUp_c0p01   # ΔA_τ = A_τ − A_τ(nominal)
```

Validación del módulo: `validation/reports/SYS1_reco_variations.md`.
