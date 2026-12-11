# F2 · Datamodel, adaptador podio y `PolSelection` en Gaudi

**Resultado: superada.** Números de templates en
[`F2_templates_numbers.md`](F2_templates_numbers.md); tablas campo a campo en
`validation/refdata/F2/*_check_{input,selection}.md` (fuera de git). Script:
`validation/compare/run_f2.sh SAMPLE`.

## Qué se añadió

- **Datamodel** (`TauTool/tautool.yaml`): tipos nuevos `tautool::PolTau` y `tautool::PolEvent`.
  Los tipos existentes no cambian. Hubo que activar la opción `includeSubfolder: True`: sin ella
  podio no genera los includes entre tipos de TauTool (PolEvent → RecoTauCandidate, PolTau →
  GenTauCandidate) y no compila. Solo cambia la forma de los includes generados
  (`TauTool/X.h`); el código de usuario ya usaba esa forma.
- **`PolPodio`** (librería sin Gaudi): `PodioConvert` (EventData ↔ colecciones, PolEvent →
  EventRecord) y `PodioSource` (lectura fuera de Gaudi, con metadatos de la muestra).
- **`polImportMDecsTree`**: árbol MDecs → fichero podio con las entradas de `PolSelection`;
  solo los eventos cuyo par reco cae en un canal del CutSet (L2 primero). Metadatos de la
  muestra (`pol.sample`, `pol.xsecPb`, `pol.nGen`, árbol de origen) en el Frame de metadatos.
- **Gaudi**: `PolSelection` (MultiTransformer → `PolEvents`, `PolSelectedTaus`; cutflow al
  final y en los metadatos) y `PolEventCounter` (PFOs → N_ch, N_γ, E_beam, con las
  definiciones del original: π± constituyentes de todos los candidatos, PFOs con |PDG| = 22,
  energía del primer MCParticle). `options/runPolSelection.py`.
- **`polTemplates --podio`**: templates desde la salida de `PolSelection`.
- **`polCheckImport`**: la comparación de esta puerta. ctest `PolPodio` (20k entradas de Ztt).

### Esquema de entrada

| Colección | Tipo | Contenido |
| --- | --- | --- |
| `EventHeader` | `edm4hep::EventHeader` | `eventNumber` = entrada del árbol original |
| `RecoTauCandidates` | `RecoTauCandidate` | todos los candidatos del evento (`evt_cand*`) |
| `PolPairTaus` | `PolTau` | los dos taus del par por hemisferio, con la verdad que usan los pesos |
| `PolPairRecoTaus` | `RecoTauCandidate` | candidato reco de cada hemisferio |
| `PolPairLeadingPions` | `edm4hep::ReconstructedParticle` | pion líder |
| `PolPairGenTaus` | `GenTauCandidate` | tau gen del hemisferio (solo MC) |
| `PolEventCounts` | `PolEvent` | E_beam, N_ch, N_γ (lo que escribe `PolEventCounter`) |

Codificación de modos: el id reco del original es el modo por conteo de fotones, así que va a
`photonDecayMode` tal cual y `decayMode` recibe la codificación en π⁰ (la de
`toPi0DecayMode`); leptones e inválidos sin cambio. El id gen coincide con
`GenTauCandidate::decayMode` (ρ = 1, 3 prongs = 10 + N, −11/−13).

### Diferencias con el esquema del diseño (§4.1)

- `PolTau` lleva también `genMatched`, los pesos por tau de reserva
  (`perTauWeightATauP1/M1`, que el original usa cuando el peso conjunto no está definido) y
  `signedCosTheta`. `spinAnalyser` guarda el ω gen del original para el ρ.
  El matching gen ↔ reco se expresa así (relación `gen` + `genMatched`) sin tocar los tipos
  existentes ni añadir un tipo de link: es la parte de la reco que queda pendiente.
- `observable`, `signedCosTheta`, pesos y `beamEnergy` en `double` (en el diseño, `float`):
  con `float` ω cambiaría ~1e-7 y podría mover eventos de bin.
- `PolEvent.truthCategory` guarda dos bits (target correcto, pareja correcta) en lugar de
  SIGNAL/MIG, para que cualquier `bg_def` se aplique después. `passed` separado de `cutflow`.
- `zRecoMass` no se guarda: se recalcula del par (coincide con `ZMass` a 5e-12 relativo).

## Qué se comparó

Las cuatro muestras completas del WP ρ-lep (Ztt 15M, Bhabha, Zqq, Zee), con el CutSet
`rho_lep_WP_v0.yaml`:

- **(a) Ida y vuelta**: cada campo de `EventData` leído del podio frente a `TreeSource` sobre
  la misma entrada; además `CutSet::select` y `makeRecord` sobre las dos entradas.
- **(a') Gaudi**: `k4run PolSelection` sobre el fichero importado; su `PolEvent` frente a la
  librería sobre la misma entrada podio (debe ser exacto) y frente al árbol.
- **(b) y templates**: `polTemplates --podio` sobre la salida de Gaudi →
  `compare_templates.py` (las mismas comprobaciones de F3/F4: evento a evento frente a los
  dumps del original, que incluyen las variables de evento `evt_*` a través de la decisión del
  WP, y BINED bin a bin) y `polFit`.

## Resultados

| Muestra | Eventos importados (de entradas) | Pasan el WP | Discrepancias de selección (podio / Gaudi) |
| --- | --- | --- | --- |
| Ztt | 1769583 (de 8771370) | 922771 | 0 / 0 |
| Bhabha | 8191 (de 381992) | 30 | 0 / 0 |
| Zqq | 217292 (de 4339289) | 39 | 0 / 0 |
| Zee | 45968 (de 1840973) | 85 | 0 / 0 |

Máximas diferencias en la ida y vuelta (todas las muestras):

| Magnitud | Máx. diferencia | Origen |
| --- | --- | --- |
| P, θ, φ, E de candidatos, par reco y taus gen | 6e-16 relativo | p⃗ en double ↔ (P, θ, φ); E = √(p² + m²) |
| ids, cargas, N_ch, N_γ, E_beam, verdad, ω gen, pesos por tau | 0 | |
| masa del pion líder | 1.8e-9 relativo | `ReconstructedParticle` guarda la masa en float |
| ω reco (X) | 9.2e-10 absoluto (7.5e-9 en un evento de Zee con E_vis > E_beam, fuera de la selección) | la masa float del pion |
| pesos conjuntos A_τ = ±1 | 1.4e-11 relativo | |
| Salida de Gaudi frente a la librería (misma entrada) | 0 (bit a bit) | |

Templates y fit desde la salida de Gaudi:

| Comprobación | Resultado |
| --- | --- |
| Eventos frente a los dumps, sin pareja | 0 |
| Decisión del WP | 0 discrepancias (922771 / 30 / 39 / 85) |
| SIGNAL, BG_migrations | idénticos bin a bin (869226 / 53545) |
| SIGNAL_P1/M1, fondos externos | máx. 3.1e-7 relativo (precisión float del BINED original, como en F4) |
| Migraciones de bin de ω (eventos seleccionados) | 0 |
| A_τ / A_e / sin²θ_eff | 0.1472127 ± 0.0026152 / 0.1469657 ± 0.0034893 / 0.2315290 ± 0.0004434 |
| A_τ frente al fit del original sobre su BINED | 4.6e-9 absoluto; errores a 1e-6 relativo |

## Observaciones

- **Pion líder en float.** Las componentes de su momento ya son float en el original (salen
  de PFOs), así que P, θ, φ vuelven exactas; solo la masa se redondea a float32. ω reco cambia
  como mucho 9e-10 en Ztt. La comparación de X frente a los dumps usa entonces 1e-6 absoluto
  (`compare_templates.py --x-abs-tol 1e-6`; X ∈ [−1, 1], tolerancia de valores float del plan
  §1.3) en lugar de 1e-9 relativo; el criterio estricto de F3 sigue siendo el de defecto.
  La medida relativa (2.2e-6) solo se dispara en eventos con ω ≈ 0.
- **`PolEventCounter`** sigue las definiciones del original, pero no se puede validar aquí:
  sus entradas son PFOs y candidatos de la reco propia. Se valida en F8.
- **Tiempos** (1 hilo): importar Ztt 7 min (1.5 GB), `k4run PolSelection` sobre 1.77M eventos
  11 min (2.0 GB de salida con las entradas), `polTemplates --podio` 47 s con 12 hilos.
- Los metadatos de la muestra pasan del fichero importado a la salida de `k4run` (MetadataSvc).
