# Plan de implementación y validación del pipeline de polarización

Plan para implementar el diseño de [`polarization_pipeline_design.md`](polarization_pipeline_design.md)
de forma autónoma y demostrar, fase a fase, que da lo mismo que `../TausFCCee`.

## 1. Estrategia de validación

### 1.1 Separar la reco del análisis

La reconstrucción del port todavía no es igual que la del original. `RecoTauBuilder` tiene
diferencias conocidas, aún no hay leptones a nivel reco y falta el matching gen ↔ reco. Esa
parte es tuya. Si se comparara el pipeline completo, cualquier diferencia de reco taparía los
errores del análisis.

Por eso el análisis se valida con **las mismas entradas reco que usó el original**. Un adaptador
(`polImportMDecsTree`) lee el TTree MDecs del original y escribe un fichero podio con las
colecciones que el pipeline espera como entrada:

- `RecoTauCandidate` del par y de todos los candidatos del evento (`evt_cand*`);
- `ReconstructedParticle` del pion líder del ρ;
- `GenTauCandidate` con la verdad;
- los conteos de evento N_ch y N_γ;
- los metadatos de la muestra (σ, N_gen).

A partir de ahí corre el código real: `k4run` con `PolSelection`, y después `polOptimize` y
`polFit`. Todo lo que hay después de la reco queda validado con la misma entrada que el original.

La comparación con la reco propia es la última fase (F8). Depende de tu parte y sus diferencias
se interpretan como diferencias de reco.

Pequeña adición al diseño que esto exige: los conteos de evento (N_ch, N_γ, electrón extra)
salen de un algoritmo propio, `PolEventCounter` (PFOs → conteos). El adaptador lo sustituye
escribiendo los conteos del árbol. Así `PolSelection` no lee PFOs directamente y es el mismo
código en los dos casos.

### 1.2 Qué cuenta como referencia

La referencia se genera **ejecutando ahora el código original** sobre la misma entrada, con
scripts de `validation/reference/` que importan `../TausFCCee` con `PYTHONPATH`, en modo solo
lectura. Los resultados guardados en `Results/` (JSON del SA, `asymmetry_results_*.txt`) sirven
como comprobación cruzada, pero no como única referencia: pueden venir de versiones anteriores
de los dumps o del código.

Entradas fijas (todas en `../TausFCCee/Results/RhoAnalysis/`):

| Referencia | Ruta | Para qué |
| --- | --- | --- |
| Árbol MDecs Ztt 15M (8.77M entradas) | `PolAnalysis_RECO_CLD_ztt15M_recoPair_.../TTree_MDecs_*.root` | entrada del adaptador |
| Árboles MDecs Bhabha, Zqq, Zee | `PolAnalysis_RECO_CLD_{bhabhaFilt_recoPair,zqqFull,zeeFull}_.../` | entrada del adaptador |
| Dumps por evento ρ-lep (con `entry`) | `BhabhaCutOpt_CLD/dumps_recoPair/{ztt15M,bhabha,zqq,zee}.npz` + `meta.json` | variables, X, Y y pesos evento a evento; objetivo del optimizador |
| Templates del WP | `ClosedWP_CLD/rho_lep/fit/BINED_MDecs_rho_lep_corr_rho_only.root` | templates bin a bin |
| Fit del WP | `ClosedWP_CLD/rho_lep/fit/fit_{total,split}/` | A_τ, A_e, parámetros por bin, conteos |
| Resultados del SA | `BhabhaCutOpt_CLD/sa/result_*.json` | objetivo en puntos conocidos, comportamiento del SA |
| WP | `config/pipeline/closed_wp/CLD_rho_lep_WP.yaml` | CutSet a traducir |

Números de referencia del WP ρ-lep (fit `total`, Asimov):

| Magnitud | Valor |
| --- | --- |
| A_τ | 0.147213 ± 0.002615 |
| A_e | 0.146966 ± 0.003489 |
| sin²θ_eff | 0.231529 ± 0.000443 |
| Señal / Migraciones / Zqq / Bhabha / Zee | 869226.0 / 53545.0 / 2624.0 / 2777.0 / 635.1 |

Las rutas viven en `validation/reference_paths.yaml`. Los datos de referencia que se generan van
a `validation/refdata/`, que no se sube a git. Los tests que los necesitan se saltan si no están,
igual que el test de integración con `TAU_INPUT`.

### 1.3 Tolerancias

| Tipo de comparación | Tolerancia | Motivo |
| --- | --- | --- |
| Funciones de física (mismas entradas double) | relativa 1e-9 | misma aritmética |
| Valores guardados como `float` en podio | relativa 1e-6 | precisión float32 |
| Decisión de un corte, por evento | 0 discrepancias | un desacuerdo solo se acepta si el valor está a menos de 1e-6 relativo del umbral (float vs double), y se documenta caso a caso |
| Conteos crudos por bin | exactos | |
| Contenidos ponderados por bin | relativa 1e-6 | |
| Fit de producción (Minuit2 frente a TMinuit) | A: 1e-6 absoluto; errores: relativa 1e-3 | minimizadores distintos |
| Fit rápido frente a producción | relativa 1e-3 (< 0.1 %) | lo mismo que se exigió a `fastfit.py` |
| SA (no es reproducible bit a bit: otro generador aleatorio) | estadística, ver F6 | |

## 2. Fases

Cada fase termina con una **puerta**: tests en `ctest` más un informe de comparación en
`validation/reports/<fase>.md`. No se pasa a la siguiente fase sin cerrar la anterior. Trabajo
en una rama `feat/polarization` que sale de esta, con un commit por fase.

```mermaid
flowchart TD
    F0["F0 · Esqueleto<br/>PolAnalysis, CMake, scripts de referencia"]
    F1["F1 · Física<br/>P(z), H, ω, pesos"]
    F2["F2 · Datamodel + adaptador<br/>PolEvent/PolTau, polImportMDecsTree"]
    F3["F3 · Variables + CutSet + PolSelection"]
    F4["F4 · Templates"]
    F5["F5 · Fit"]
    F6["F6 · Optimización (SA)"]
    F7["F7 · Variante derivable"]
    F8["F8 · Reco propia<br/>(bloqueada por la reco)"]
    F0 --> F1 --> F2 --> F3 --> F4 --> F5 --> F6 --> F7
    F5 --> F8
    F1 -.-> F5
```

F5 se puede empezar en paralelo a F3–F4: su primera puerta usa el fichero BINED del original
y no depende de los templates propios.

### F0 · Esqueleto

- Librería `PolAnalysis` (sin Gaudi) dentro de `k4TauAnalysis`, con dependencias de yaml-cpp,
  Minuit2 y Eigen. Todas están en el stack de key4hep fijado en `setupKey4Hep.sh`, pero hay que
  comprobar que CMake las encuentra.
- Tests como ejecutables `add_test`, igual que los actuales.
- `validation/`: `reference_paths.yaml`, `reference/` (scripts que ejecutan el original) y
  `compare/` (scripts uproot/numpy que comparan y escriben el informe).

**Puerta**: `./build.sh` compila y pasa los tests existentes. Un script de referencia de prueba
importa los módulos del original sin errores.

### F1 · Funciones de física

Port de `weightsPol.py` y `optimalVariabRho.py`:

- `A_ℓ(sin²θ)`, `P(z)`, `α_V`, `z_R`, `H_π`, `H_V`, `H_ℓ` (forma factorizada), `zTauMinus`,
  `cosThetaStar`;
- `wVariab` (gen) y `wVariabRECO`, `optimal_var`;
- `newAtauJoint` y las versiones por tau.

Referencia: `reference/physics_table.py` toma 10⁴ entradas del árbol Ztt (todos los canales y
las dos cargas), más casos límite (x → 1, |cos| = 1, m_ρ en los bordes). Llama a las funciones
originales y escribe una tabla de entradas y salidas. El test en C++ lee la tabla y compara.

**Puerta**: todas las salidas dentro de una tolerancia relativa de 1e-9. Además, cada peso
conjunto debe salir igual se le pase el hemisferio τ⁻ o el τ⁺ (es la invariancia que señala
`newAtauJoint`).

### F2 · Datamodel y adaptador

- `tautool::PolTau` y `tautool::PolEvent` en `tautool.yaml`, más los conteos de evento (§1.1).
- `polImportMDecsTree`, que convierte el árbol MDecs en un fichero podio de entrada:
  - traduce las codificaciones de modo (en el árbol el ρ reco es `2`; `RecoTauCandidate` usa
    `photonDecayMode` / `decayMode`);
  - guarda los metadatos de la muestra en el Frame de metadatos;
  - escribe solo los eventos cuyo par reco cae en algún canal del CutSet. Es equivalente a
    aplicar L2 antes, y el orden de los niveles no cambia qué eventos pasan.

**Puerta**:

- (a) Ida y vuelta: cada rama usada se lee del podio igual que en el árbol (exacto, float32).
- (b) Las variables de evento (`P2`, `P3`, `Pinv`, `Pe`, `nCh`, `nGam`) recalculadas sobre el
  pool coinciden con las columnas `evt_*` de los dumps, cruzando por `entry`.

### F3 · Variables, CutSet y `PolSelection`

- Registro de variables por contexto (`Candidate`, `Event`, `TauInRole`, `Pair`), `RangeCut`,
  lector del CutSet YAML, `loosened()` y cutflow por nivel.
- Algoritmos de Gaudi `PolEventCounter` y `PolSelection` (escribe `PolEvent` y `PolTau`, sin
  pesos todavía).
- `cutsets/rho_lep_WP_v0.yaml`: traducción literal de `CLD_rho_lep_WP.yaml` (incluidos
  `cos_acceptance`, `ang`, `meson_cut`, `lepton_cut` y los `cut:`).

**Puerta**:

- (a) **Por evento**, con `entry`: la decisión de paso de `PolSelection` coincide con
  `cutopt.select` + `evt_select` del original sobre los dumps, con los parámetros del WP, en las
  cuatro muestras. Cero discrepancias, según la regla de §1.3.
- (b) Conteos finales por canal y categoría iguales a los del original sobre las mismas
  muestras.
- (c) `loosened()`: el WP aplicado sobre la muestra loose da los mismos eventos que aplicado
  sobre la muestra completa.

### F4 · Templates (pasos F1–F4 del fit)

- Observable (ω reco para el ρ, x para el resto), `zTauMinus`, pesos correlados con el
  convenio de nombres nuevo, categorización `rho_only` / `ss` / `sa`, normalización L·σ/N
  desde los metadatos, histogramas 2D (100 × 20, rebin 2).
- `PolSelection` pasa a rellenar los pesos y el observable en `PolEvent` / `PolTau`.

**Puerta**:

- (a) Por evento, con `entry`: X, Y y `w_corr_P1/M1` frente al dump (relativa 1e-6),
  comprobando explícitamente el intercambio `P1 ← corr_M1`.
- (b) Bin a bin frente a `BINED_MDecs_rho_lep_corr_rho_only.root`: `SIGNAL`, `SIGNAL_P1`,
  `SIGNAL_M1`, `BG_migrations`, `BG_Zqq`, `BG_Bhabha`, `BG_Zee` en cada bin de cos θ.
- (c) Integrales iguales a la tabla de conteos de §1.2.

### F5 · Fit

- Fit de producción: NLL de Poisson por bin de cos θ con Minuit2 (y χ² como opción),
  `bg_mode` total / split / mig / ext / sin fondo, ajuste de P(z) → A_τ, A_e, sin²θ_eff;
  pseudo-datos Asimov, toy y variación sistemática.
- Fit rápido: Newton con Hessiano analítico y propagación de la estadística MC (port de
  `fastfit.py`).
- Ejecutable `polFit` (los plots se pueden dejar para el final).

**Puerta**:

- (a) Sobre el BINED del **original**, en modo total y split: A_τ, A_e y sin²θ_eff frente a
  `asymmetry_results_def*.txt`, y cada bin frente a `fit_parameters_per_bin_def*.txt`. Esto
  aísla el fit de los templates.
- (b) Sobre los templates **propios** (F4): los mismos números. Cierra la cadena desde el árbol
  hasta A_τ.
- (c) Fit rápido frente a producción (< 0.1 %), y frente a `fastfit.py` sobre la misma entrada
  (relativa 1e-6).
- (d) Toys: pulls con media compatible con 0 y anchura compatible con 1 en 500 toys.

### F6 · Optimización (SA)

- `SelectedSample` con el precálculo O1, la partición train/test por paridad de `entry`, los
  objetivos `fit`, `fit+mc` y `σ(P)` inclusivo, el límite superior de Poisson, las etapas y
  `ParamSpace` construido desde los `optimize:` del CutSet.
- SA con parallel tempering: port de `pso_calibration/sa.py` (escalera geométrica, enfriamiento
  solo de la cadena más caliente, intercambios entre vecinas, adaptación del paso, reflexión en
  los bordes, paciencia), paralelizado con hilos.
- Ejecutable `polOptimize`: escribe el CutSet WP más un JSON con la procedencia.
- `cutsets/rho_e_bhabha_opt.yaml`: CutSet con los mismos 11 parámetros libres y los mismos
  bounds que `cutopt.py`.

**Puerta**:

- (a) **Objetivo en puntos fijos**: `X_LEGACY`, `X_BASIC` y el `best_x` de cada
  `result_*.json`. σ(A_τ), σ(A_e), σ_MC, n_sig y n_bha en train / test / all, frente a
  `cutopt.summary` ejecutado ahora (relativa 1e-6) y frente a los JSON guardados.
- (b) **SA en funciones de prueba** (Rastrigin, Rosenbrock con restricciones): encuentra el
  mínimo conocido.
- (c) **SA sobre el problema real**, con la misma configuración y 3 semillas: el mejor `f` de
  cada semilla cae dentro del rango de las semillas originales ± 1 %, y el σ(A_τ) del mejor
  punto en `all` queda a menos del 1 % del original. Al no ser reproducible bit a bit, esta es
  la comparación honesta.

### F7 · Variante derivable

- `RangeCut::soft`, templates con pesos suaves y objetivo Fisher/Asimov, todo con plantilla
  sobre el tipo escalar y gradiente con `Eigen::AutoDiffScalar`.
- Optimizadores con gradiente (Adam con proyección a los bounds, L-BFGS-B) detrás de
  `IOptimizer`, y modo mixto (SA para los enteros).

**Puerta**:

- (a) Gradiente frente a diferencias finitas (relativa 1e-4).
- (b) Con τ → 0, el objetivo suave tiende al duro (fit rápido) en los puntos de F6(a).
- (c) Exploratoria, no comparable con el original porque allí no existe: sobre el mismo problema
  que F6(c), el óptimo por gradiente queda dentro del 2 % del SA. Si no llega, se documenta
  por qué.

### F8 · Cadena completa con la reco propia (bloqueada)

Depende de que `RecoTauBuilder` tenga leptones y matching. Cuando los tenga:

- se corre `GenTauClassifier`, `RecoTauBuilder`, `PolEventCounter` y `PolSelection` sobre los
  mismos EDM4hep;
- se comparan conteos por canal y A_τ con el original.

Aquí no se busca igualdad: cada diferencia se atribuye a una diferencia de reco ya conocida o
se investiga.

## 3. Cuándo paro y pregunto

- Una discrepancia en una puerta que no consigo explicar tras investigarla. No ajusto
  tolerancias para que pase.
- Si la implementación obliga a desviarse del diseño: un cambio de esquema distinto al de §4.1,
  o una interfaz que no encaja.
- Antes de modificar tipos existentes de `TauTool` (`RecoTauCandidate`, `GenTauCandidate`) o el
  código de reco, que es tu parte.
- Nunca modifico `../TausFCCee`: solo lo leo y lo ejecuto.
- Antes de lanzar trabajos a condor. Las fases F2–F4 sobre los 8.77M eventos de Ztt pueden
  necesitarlo. En local uso como mucho la mitad de los cores.
- Antes de hacer push (ver abajo).

## 4. Entregables por fase

- Código y tests en la rama `feat/polarization`, un commit por fase.
- `validation/reports/<fase>.md`: qué se comparó, con qué entrada, números, tolerancia y
  resultado. Cualquier discrepancia aceptada se justifica ahí.
- Una línea por fase cerrada en la sección *Status* del `README.md`.

## Estado

| Fase | Estado | Informe |
| --- | --- | --- |
| F0 | hecha | |
| F1 | superada | `validation/reports/F1_physics.md` |
| F2 | superada (PolTau/PolEvent con campos de verdad extra; pion líder en float) | `validation/reports/F2_datamodel_podio.md` |
| F3 + F4 | superadas (con `TreeSource`; el adaptador podio se valida en F2) | `validation/reports/F3_F4_selection_templates.md` |
| F5 | superada (TMinuit en lugar de Minuit2, para igualdad bit a bit) | `validation/reports/F5_fit.md` |
| F6 | superada (referencia de (c) recalculada sobre los dumps actuales) | `validation/reports/F6_optimization.md` |
| F7 | superada | `validation/reports/F7_differentiable.md` |
| F8 | preparada: cadena `runPolFromReco.py` y contrato (`docs/polarization_reco_contract.md`); falta el constructor del par | |
| SYS1 | superada (variaciones de la reco: energía y dirección de fotones, momento cargado) | `validation/reports/SYS1_reco_variations.md` |
