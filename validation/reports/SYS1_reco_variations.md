# SYS1 · Variaciones de la reco para sistemáticos (`PFOVariation`)

**Resultado: superada.** Port de las variaciones `--photon-syst` del original
(`TauAnalysis/TTreesTausLong.vary_photons`, `modules/tauReco.*_error_p4_extremes`).
Script: `validation/compare/check_variations.py`; ctest `PolVariations`.

## Qué se añadió

- `pol/Variations.h` (en `PolAnalysis`, sin edm4hep): la aritmética de cada variación, función
  a función como el original, y el generador aleatorio de la dirección.
- `PFOVariation` (Gaudi): copia de `PandoraPFOs` (clon de cada PFO, con sus relaciones) con la
  variación aplicada. Masa fija; energía = √(p'² + m²).
- `options/polSystematics.py`: lee el YAML de sistemáticos del original (mismo formato, misma
  validación y mismos nombres de variación: `PhEnUp_c0p01`, `PhDir_s0p001_seed1`, …).
- `options/runPolFromReco.py`: cadena reco → selección, con una rama completa por variación
  (`POL_SYST`). La verdad es común. Salida reducida por defecto (EventHeader, MCParticles,
  PandoraPFOs y las colecciones de la cadena; `POL_KEEP_INPUT=1` lo guarda todo).
- `PolSelection.MetadataTag` (metadatos `pol.<V>.selected.<canal>` por variación),
  `polTemplates --podio-events PolEvents_<V>`, y `PolSelection` acepta eventos sin par.
- `config/polarization/systematics/`: los YAML del WP cerrado del original
  (`err_sys_wp_15M.yml`, `err_sys_chargedp_closedwp.yml`) y uno pequeño de comprobación.

## Comprobaciones

Entrada: `Ztt_SM_2M_SigmaZ/out_reco_edm4hep_1.root` (1000 sucesos), las 29 variaciones del WP
cerrado (6 de energía × 2, 5 de dirección, 6 de momento cargado × 2). Además, el YAML de
comprobación (energía con término estocástico 0.1 y constante 0.01) en los 200 primeros
sucesos, que es lo que corre el ctest.

| Comprobación | Resultado | Puerta |
| --- | --- | --- |
| Energía de fotones y momento cargado: el original (`vary_photons`) sobre los mismos PFOs, redondeado a float, frente a la salida | 0 ulp de float en todas las componentes (3103 fotones, 2653 cargados, 24 variaciones; y en el YAML de comprobación, 200 sucesos) | ≤ 1 ulp |
| Dirección, geometría: rotación C++ frente a `electromagnetic_direction_error_p4_extremes` con los mismos (θ, φ), 200 000 vectores aleatorios | 2.2·10⁻¹⁶ relativo | 10⁻¹² |
| Dirección, estadística: ángulo entre fotón nominal y variado frente a \|N(0, σ)\| | media/(σ√(2/π)) = 1.0044 (0.3 e.s.), rms/σ = 1.0070 (0.6 e.s.) | 5 e.s. |
| Dirección: \|p\| conservado | ≤ 1.7·10⁻⁷ relativo (float) | 10⁻⁶ |
| PFOs sobre los que no actúa la variación | idénticos bit a bit | 0 |
| PDG, carga, masa y relaciones a tracks/clusters | conservados | 0 |
| Rama nominal con y sin variaciones en el mismo job | idéntica (`RecoTauCandidates`, `PolEventCounts`) | igualdad |
| Reproducibilidad de la dirección (misma semilla, dos jobs) | idéntica | igualdad |
| Cadena completa (con `PolPairPlaceholder`): `polTemplates --podio-events` frente a los metadatos de cada `PolSelection_V` | igual en las 6 colecciones | igualdad |

Coste: 29 variaciones añaden 8 s por 1000 sucesos (34 s frente a 26 s nominal, 1 hilo); la
memoria no cambia (~0.95 GB en ambos casos). La salida reducida ocupa 18 MB por 1000 sucesos con las 29 variaciones.

## Diferencias aceptadas con el original

- **Números aleatorios de la dirección.** El original usa `numpy.default_rng([semilla, id
  global del suceso])` (PCG64); aquí `mt19937_64` sembrado con (semilla, run, evento) del
  EventHeader. La geometría es la misma (comprobada con los mismos θ, φ); las realizaciones
  no. El desplazamiento de A_τ por dirección es un efecto aleatorio: se compara en
  distribución (varias semillas), no suceso a suceso. Igual que en el original, todos los
  σ_θ con la misma semilla comparten los números aleatorios.
- **Precisión float.** El original pasa el PFO variado en double a la reco; aquí el PFO se
  guarda en float (como cualquier PFO). Efecto relativo ≤ 6·10⁻⁸, frente a variaciones ≥ 10⁻³.
- El regulador `1e-8` de la normalización en la rotación del original se mantiene (cambia
  \|p\| en ~10⁻⁸ relativo, invisible en float).

## Pendiente

El desplazamiento ΔA_τ (pseudo-datos variados, templates nominales:
`polFit -i nominal --data variado`) necesita la señal con verdad, es decir el constructor del
par (`docs/polarization_reco_contract.md`). Cuando exista, se compara con los resultados del
original (pendiente ΔA_τ/δ del ρ = −0.28 ± 0.08 en energía de fotones, dirección compatible
con 0), con las diferencias de reco que haya.
