# Diseño del pipeline de polarización

Diseño (todavía sin implementar) de la parte de análisis de polarización del port a Gaudi. Toma
como referencia la cadena de `../TausFCCee`:

| Paso en el original | Fichero de referencia |
| --- | --- |
| Variables por tau y por evento | `modules/optimalVariabRho.py` (`optimal_var`, `wVariab`), `modules/rhoTreeUtils.py` (`event_cut_vars`) |
| WP ρ-lep (selección) | `config/pipeline/closed_wp/CLD_rho_lep_WP.yaml`, `docs/analysis_pipeline_logbook.md` (2026-11-26) |
| Optimización (parallel tempering SA) | `RhoAnalysis/scripts_bhabha_cutopt/cutopt.py`, `cutopt_zqq.py` |
| Fit rápido (réplica numpy de `fitPolAssym`) | `RhoAnalysis/scripts_bhabha_cutopt/fastfit.py` |
| Pesos y templates | `modules/weightsPol.py` (`newAtauJoint`), `RhoAnalysis/RhoHistFromTree_MDecs_parallel.py`, `RhoAnalysis/makeCosBins_MDecs.py` |
| Fit | `RhoAnalysis/fitPolAssym.py` |

## 0. Visión global

Los módulos tienen dos naturalezas distintas:

- **Por evento** (variables y selección): encajan en el bucle de eventos de Gaudi.
- **Por muestra** (optimización y fit): trabajan con histogramas de muestras completas (señal +
  fondos, normalizadas a luminosidad). No son algoritmos de Gaudi; leen la salida del paso por
  evento (la colección `PolEvent`, §4).

Todo está en C++. La lógica vive en una librería sin dependencias de Gaudi, `PolAnalysis`
(como `TauClassification`). Contiene el registro de variables, el CutSet, los templates, el fit y
las interfaces de optimización. Gaudi la usa para seleccionar (algoritmo `PolSelection`) y unos
ejecutables propios la usan para optimizar y ajustar (`polOptimize`, `polFit`). Así hay **un solo
evaluador del CutSet**, el mismo en producción y en la optimización.

El elemento que conecta los tres es el **CutSet**: una descripción declarativa (YAML) de la
selección. La selección lo *aplica*, la optimización lo *modifica* (sus cortes libres son el
vector de parámetros) y el fit solo *consume* lo que ha pasado. La optimización y el fit
comparten también el constructor de templates y el fit por bin, para que el objetivo que se
optimiza sea el mismo fit que luego se hace (como `fastfit.py` replica `fitPolAssym.py`).

```mermaid
flowchart LR
    subgraph EVT["Por evento (Gaudi)"]
        V["0. Variables<br/>por tau, por par, por evento<br/>+ verdad gen"]
        S["1. Selección<br/>CutSet → N taus/evento<br/>+ cutflow"]
    end
    subgraph SMP["Por muestra (ejecutables C++ sobre PolEvent)"]
        O["2. Optimización<br/>de los cortes libres del CutSet"]
        F["3. Fit<br/>templates → P(cosθ) → A_τ, A_e"]
    end
    CL[("CutSet loose<br/>(preselección)")]
    WP[("CutSet WP<br/>(YAML)")]
    NT[("PolEvent (podio) por muestra<br/>señal + fondos<br/>+ metadatos σ, N_gen")]

    V --> S
    CL --> S
    S -->|"preselección loose"| NT
    NT --> O
    O -->|"escribe"| WP
    WP --> S
    S -->|"selección WP"| F
    F -.->|"mismo template builder<br/>y fit por bin (versión rápida)"| O
```

Hay dos flujos distintos:

- **Producción** (cada vez que se corre el análisis, sistemáticos, toys…): 0 → 1 (WP) → 3.
  El WP es una entrada fija.
- **Optimización** (una vez, fuera de producción): 0 → 1 (loose) → 2 → WP. Solo se repite si
  cambia algo que invalida el óptimo: la reconstrucción, el detector (CLD/ILD), un fondo nuevo
  (p. ej. Zμμ) o un canal nuevo (π).

El WP resultante se guarda como fichero versionado, con su procedencia: muestras, objetivo,
semillas, σ(A_τ) en train/test y commit. A partir de ahí la producción lo lee y no vuelve a
pasar por el módulo 2. Los sistemáticos se evalúan con el WP congelado, sin reoptimizar.

```mermaid
flowchart LR
    subgraph ONCE["Una vez (offline)"]
        direction LR
        A0["0. Variables"] --> A1["1. Selección loose"] --> A2["2. Optimización"]
    end
    WPF[("WP congelado<br/>cutsets/rho_lep_WP_v1.yaml<br/>+ procedencia")]
    subgraph PROD["Producción (cada análisis)"]
        direction LR
        B0["0. Variables"] --> B1["1. Selección WP"] --> B3["3. Fit"]
    end
    A2 --> WPF --> B1
```

Consecuencias para el diseño:

- La optimización no forma parte del flujo de producción. Es un ejecutable aparte (`polOptimize`)
  que se corre cuando hace falta un WP nuevo.
- La preselección loose solo hace falta para optimizar. Se deriva sola del CutSet (§1.3).
- El fit rápido (F6+F7, Newton + Hessiano analítico) se usa mientras se optimiza. En producción
  se usa el de Minuit2. Los dos comparten interfaz y un test de regresión los compara.

---

## 1. Módulo de selección

### 1.1 Niveles de corte

En el WP ρ-lep aparecen cinco niveles distintos. Mezclarlos en una lista plana de expresiones
(como el `cut:` del YAML original) es lo que lo hace difícil de leer; aquí cada nivel es explícito
y se evalúa en este orden:

| Nivel | Sobre qué actúa | Ejemplos del WP ρ-lep |
| --- | --- | --- |
| **L0 candidato** | cada candidato del evento, sin mirar los demás | P > 2 GeV, \|cos θ\| < 0.95 (define el *pool*) |
| **L1 evento** | el pool y el evento completo | exactamente 2 candidatos en el pool (`evt_P2 > 2 && evt_P3 <= 2`), todos con id válido (`evt_Pinv <= 2`), sin electrón extra > 40 GeV, N_ch ≤ 6, N_γ ≤ 10 |
| **L2 canal** | modos reco de los N taus seleccionados | el par es (ρ, e) o (ρ, μ); decide qué bloque de cortes se aplica |
| **L3 tau en su rol** | cada tau según su papel en el canal | ρ: P ∈ [7, 46], m_vis ∈ [0.36, 1.22], \|cos θ\| ≤ 0.89; e: P ∈ [10, 36], θ ∈ (0.451, 2.691) |
| **L4 par** | variables de los dos taus juntos | ΔR ≥ 3.06, E_sum/2E_beam, carga·cos θ_ρ ≤ 0.875 |

L0 y L1 son comunes a todos los canales; L3 y L4 dependen del canal. Los cortes de L1 que en el
original se escriben con `evt_P2`/`evt_P3`/`evt_Pinv` quedan expresados como lo que significan
("N = 2", "todos válidos"), y la variable técnica queda dentro de su implementación.

### 1.2 Grafo

```mermaid
flowchart TD
    IN[/"RecoTauCandidates + PFOs<br/>(+ GenTauCandidates, matching)"/]
    VAR["Variables<br/>tau: P, θ, m_vis, id, ω/x<br/>evento: N_ch, N_γ, P_e extra"]
    L0["L0 · cortes de candidato<br/>→ pool"]
    L1["L1 · cortes de evento<br/>multiplicidad, validez, vetos"]
    PICK["Elección de los N taus<br/>(N = 2: los dos del pool)"]
    L2{"L2 · canal<br/>según modos reco"}
    L3A["L3 · cortes por rol<br/>canal ρ-e"]
    L3B["L3 · cortes por rol<br/>canal ρ-μ"]
    L4A["L4 · cortes de par<br/>ρ-e"]
    L4B["L4 · cortes de par<br/>ρ-μ"]
    TRUTH["Categoría de verdad<br/>SIGNAL / MIG (solo MC)"]
    OUT[/"Salida: taus seleccionados,<br/>canal, categoría, cutflow"/]
    CF[("Cutflow ponderado<br/>por nivel y canal")]
    REJ(["rechazado"])

    IN --> VAR --> L0 --> L1
    L1 -->|"pasa"| PICK --> L2
    L1 -->|"falla"| REJ
    L2 -->|"ρ-e"| L3A --> L4A --> TRUTH
    L2 -->|"ρ-μ"| L3B --> L4B --> TRUTH
    L2 -->|"otro"| REJ
    TRUTH --> OUT
    L0 & L1 & L2 & L3A & L3B & L4A & L4B -.-> CF
```

### 1.3 El CutSet

Cada corte es un dato, no código: `variable`, `nivel`, rango `[min, max]` y, opcionalmente, un
bloque `optimize` con los límites en que el optimizador puede moverlo. Las variables se
referencian por nombre y se registran una sola vez (módulo 0), con la misma definición para la
selección y para el optimizador.

```yaml
cutset:
  name: rho_lep_WP
  candidate:                       # L0: define el pool
    - {var: P,             min: 2.0}
    - {var: abs_cos_theta, max: 0.95}
  event:                           # L1
    - {var: n_pool,        eq: 2}          # "N taus por evento"
    - {var: pool_all_valid, eq: true}
    - {var: P_extra_e,     max: 40.0, optimize: {bounds: [20, 46]}}
    - {var: n_charged,     max: 6}
    - {var: n_photons,     max: 10}
  channels:                        # L2 → L3 / L4
    rho_e:
      modes: [rho, e]
      roles:
        rho:
          - {var: P,             min: 7.0,  max: 46.0, optimize: {bounds: [[0, 10], [25, 46]]}}
          - {var: vis_mass,      min: 0.36, max: 1.22}
          - {var: abs_cos_theta, max: 0.89}
        e:
          - {var: P,     min: 10.0, max: 36.0}
          - {var: theta, min: 0.45103, max: 2.69056}
      pair:
        - {var: dR,               min: 3.06, optimize: {bounds: [0, 3.10]}}
        - {var: charge_cos_theta_rho, max: 0.875}
    rho_mu:
      modes: [rho, mu]
      roles:
        mu:
          - {var: P,     min: 10.0}
          - {var: theta, min: 0.3175604, max: 2.8240322}
```

#### Selección loose (derivada del CutSet)

La selección loose es la preselección que se aplica una vez antes de optimizar (§0, flujo de
optimización). Deja solo los eventos que algún WP posible podría aceptar. Sirve para reducir el
tamaño de las muestras que carga el optimizador y para aplicar los cortes fijos una sola vez
(lo que hace `_basic()` en `cutopt.py`; en el original es la selección "basic" de los dumps).

Tiene que ser más abierta que cualquier `CutSet(x)` con `x` dentro de sus bounds. Si no lo es,
el optimizador nunca ve eventos que algunos `x` aceptarían, y el óptimo sale sesgado. Por eso no
se escribe a mano: se deriva del propio CutSet.

| Corte en el CutSet | En la selección loose |
| --- | --- |
| fijo | se aplica tal cual |
| libre, tipo `min` (`var ≥ x`) | `var ≥` límite inferior de sus bounds |
| libre, tipo `max` (`var ≤ x`) | `var ≤` límite superior de sus bounds |

Ejemplos: `dR ≥ x` con bounds [0, 3.10] queda `dR ≥ 0`; `P_extra_e ≤ x` con bounds [20, 46]
queda `P_extra_e ≤ 46`. Así la selección loose contiene por construcción todos los WP que el
optimizador puede elegir. Un test puede comprobarlo: el WP final aplicado sobre la muestra
completa debe dar lo mismo que aplicado sobre la muestra loose.

En el código es `CutSet::loosened()`, que devuelve una copia del mismo CutSet con los cortes
libres llevados a su extremo abierto. No hay fichero de selección loose: si cambia un bound, la
loose cambia con él.

Puntos de diseño:

- **N taus**: lo fija L1 (`n_pool`), no la elección de pares. Si algún día N ≠ 2, cambia el corte
  y la regla de elección, no el resto.
- **Cutflow**: cada nivel (y cada corte, si se quiere) cuenta eventos ponderados por muestra y
  canal; es lo primero que se compara con el original.
- **Un solo evaluador**: el CutSet se evalúa con el mismo código C++ (`PolAnalysis`) en el
  algoritmo de Gaudi y en el optimizador. Para optimizar no hace falta vectorizar: el optimizador
  precalcula las variables de cada evento una vez (O1) y luego solo compara números.
- **Verdad separada de selección**: la categoría SIGNAL/MIG se calcula aparte y nunca entra en
  un corte; en datos no existe.

### 1.4 Añadir un corte: plantilla genérica

El requisito es que añadir un corte nuevo a cualquier nivel sea trivial. Por eso hay **una sola
plantilla de filtro**; lo único que cambia entre niveles es el *contexto* que recibe:

| Nivel | Contexto | Qué ve |
| --- | --- | --- |
| L0 | `Candidate` | un `RecoTauCandidate` |
| L1 | `Event` | el `PolEvent` (pool, cantidades de evento) |
| L3 | `TauInRole` | un candidato y su rol en el canal |
| L4 | `Pair` | los N taus seleccionados |

```cpp
template <class Ctx, class T = double> using VarFn = std::function<T(const Ctx&)>;

template <class Ctx>
struct RangeCut {
  std::string name;                 // nombre de la variable en el registro
  VarFn<Ctx>  var;
  double lo = -inf, hi = +inf;      // eq: lo = hi
  std::optional<Bounds> optimize;   // parámetros libres (uno por extremo libre)

  bool pass(const Ctx& c) const { double v = var(c); return v >= lo && v <= hi; }

  // Versión suave para el gradiente: σ((v−lo)/τ)·σ((hi−v)/τ); tiende a pass() cuando τ → 0
  template <class S> S soft(const Ctx& c, const S& lo, const S& hi, double tau) const;
};
```

Las variables se registran por nombre en un registro por contexto:

```cpp
registerVar<Pair>("z_reco_mass",
    [](const Pair& p) { return (p.tau(0).p4() + p.tau(1).p4()).M(); });
```

Coste de añadir un corte:

- **Si la variable ya existe**: una línea en el YAML.
- **Si es nueva**: una función y una línea de registro, y después la línea en el YAML.
- **Si además se quiere optimizar**: añadirle `optimize: {bounds}`. El optimizador y
  `loosened()` lo recogen sin tocar más código.

Ejemplo: corte en la masa reconstruida del Z para el canal π (el `--zmass-cut` del original, que
mata migraciones). En ρ-e simplemente no se pone, y no hay código específico de ningún canal:

```yaml
    pi_lep:
      modes: [pi, lep]
      pair:
        - {var: z_reco_mass, min: 15.28, max: 86.86, optimize: {bounds: [[0, 40], [70, 100]]}}
```

---

## 2. Módulo de optimización de cortes

Trabaja a nivel de muestra. Una evaluación de un vector de cortes `x` = aplicar las máscaras a
todas las muestras, construir los templates y calcular el objetivo. Por defecto reproduce
`cutopt.py`: parallel tempering SA en dos niveles sobre el error del fit.

```mermaid
flowchart TD
    subgraph IN["Entradas"]
        NT[/"Ntuples loose<br/>Ztt + Bhabha + Zqq + Zee"/]
        META[/"σ, N_gen, L<br/>→ peso L·σ/N por muestra"/]
        CS[/"CutSet con cortes libres<br/>(optimize: bounds)"/]
    end

    PRE["O1 · Carga y precálculo (cache por proceso)<br/>variables derivadas, índice de bin (X, cosθ),<br/>cortes fijos aplicados una sola vez"]
    SPLIT["O2 · Partición train / test de los fondos<br/>(paridad de entrada, peso ×2)"]
    SPACE["O3 · Espacio de parámetros<br/>x = cortes libres, bounds,<br/>restricciones (is_feasible: min < max − δ)"]

    subgraph EVAL["O4 · Evaluación de x  (se repite miles de veces)"]
        MASK["Máscaras del CutSet(x)<br/>por muestra y canal"]
        TPL["Templates<br/>= F4 del módulo de fit"]
        OBJ{{"O5 · Objetivo f(templates, x)"}}
        MASK --> TPL --> OBJ
    end

    subgraph OBJS["Objetivos intercambiables"]
        O_FIT["fit: σ(A_τ) del fit rápido (F6+F7)"]
        O_MC["fit+mc: σ(A_τ) ⊕ k·σ_MC(fondos)"]
        O_PF["nivel 1: σ(P) inclusivo"]
        O_SB["S/√(S+B), S/B ..."]
        O_PEN["penalizaciones: Poisson UL si 0 eventos<br/>de fondo, normalización a un WP de referencia"]
    end

    OPT["O6 · Optimizador<br/>parallel tempering SA<br/>N cadenas, escalera de T, enfriamiento"]
    L1["Nivel 1 · exploración<br/>objetivo σ(P) inclusivo, pasos grandes"]
    L2["Nivel 2 · refinamiento<br/>objetivo σ(A_τ), semillas = mejores de nivel 1"]
    VAL["O7 · Validación<br/>mejor x en train / test / todo,<br/>vs WPs de referencia, dispersión entre semillas"]
    OUT[/"CutSet WP (YAML)<br/>+ informe JSON + trazas"/]

    NT --> PRE
    META --> PRE
    CS --> SPACE
    PRE --> SPLIT --> EVAL
    SPACE --> OPT
    OBJS -.->|"se elige uno"| OBJ
    OPT --> L1 --> L2
    L1 <-->|"x → f(x)"| EVAL
    L2 <-->|"x → f(x)"| EVAL
    L2 --> VAL --> OUT
```

Interfaces que hacen el módulo flexible:

```cpp
struct IObjective {
  virtual ~IObjective() = default;
  virtual double value(const Params& x) = 0;                  // siempre
  virtual bool   hasGradient() const { return false; }
  virtual double valueAndGradient(const Params& x, Params& grad);  // solo si hasGradient()
};

struct IOptimizer {
  virtual ~IOptimizer() = default;
  virtual bool   needsGradient() const = 0;
  virtual Result minimize(IObjective& f, const ParamSpace& space, const Seeds& seeds) = 0;
};
```

- **Objetivo**: es una función de la muestra seleccionada (templates SM, P1, M1, MIG, EXT_k,
  conteos crudos y pesos) y de los cortes `x`. El optimizador no sabe nada de física.
- **Optimizador**: SA con parallel tempering es el de serie (sin gradiente). PSO u otro cabe
  detrás de la misma interfaz. Se elige por configuración; si pide gradiente y el objetivo no lo
  da, se rechaza al arrancar.
- **`ParamSpace`**: se construye leyendo los `optimize: {bounds}` del CutSet. Incluye las
  restricciones (`min < max − δ`) y marca qué parámetros son enteros (N_ch, N_γ).
- **Niveles**: una lista de etapas `(objetivo, config del optimizador, semillas)`; dos etapas
  reproducen `cutopt.py`, una sola es un caso particular.
- **Robustez** (ya aprendida en el logbook): train/test con los fondos de poca estadística,
  límite superior de Poisson cuando quedan 0 eventos crudos, y varias semillas, porque la
  dispersión entre semillas puede ser del orden de la ganancia.

### 2.1 Variante derivable (descenso del gradiente)

Es la idea de neos/INFERNO: hacer derivable toda la cadena de los cortes al objetivo.

1. **Cortes suaves.** Cada evento lleva un peso `w_i(x) = w_i · Π σ((v − lo)/τ) · σ((hi − v)/τ)`
   en lugar de una máscara 0/1 (`RangeCut::soft`). τ se reduce durante la optimización y en el
   límite τ → 0 se recupera el corte duro.
2. **Templates.** Los bins de X y cos θ no son parámetros, así que se llenan con bins normales:
   cada template es una suma de `w_i(x)` y es derivable en `x`.
3. **Objetivo sin minimizar.** Con pseudo-datos Asimov, el mínimo del fit por bin está en el
   punto nominal y no hace falta buscarlo. El error de P en cada bin sale de la información de
   Fisher, `I = Σ_k (∂μ_k/∂θ)(∂μ_k/∂θ)ᵀ / μ_k`, analítica en los templates. σ(A_τ) sale de
   `[JᵀWJ]⁻¹` como en F7. Todo es álgebra cerrada.
4. **Derivadas.** Diferenciación automática en modo forward con `Eigen::AutoDiffScalar` (está en
   el stack de key4hep; Clad no se distribuye como librería). El objetivo se escribe una vez,
   con plantilla sobre el tipo escalar: con `double` da el valor y con `AutoDiffScalar` el
   gradiente. Con ~10–30 parámetros el modo forward es suficiente.
5. **Límites.** Los cortes enteros (N_ch, N_γ) no tienen gradiente útil. Se dejan fijos o se
   combinan las dos cosas: SA para los enteros y gradiente para los continuos.
6. **Validación.** El gradiente se compara con diferencias finitas, y el objetivo suave con τ
   pequeño se compara con el duro (fit rápido) en el mismo `x`.

---

## 3. Módulo de fit

Por defecto reproduce la cadena `RhoHistFromTree` → `makeCosBins` → `fitPolAssym`. Cada caja es
una función con entrada y salida definidas; cambiar un paso es cambiar la implementación de esa
caja en la configuración.

```mermaid
flowchart TD
    IN[/"Eventos seleccionados (WP)<br/>por muestra: taus, canal, categoría"/]

    F1["F1 · Observable por tau<br/>ρ → ω (wVariab)<br/>π, a1, e, μ → x = E_vis / E_τ"]
    F2["F2 · Ángulo con signo<br/>z = cos θ del τ⁻ (carga × cos θ_vis)"]
    F3["F3 · Pesos de repesado<br/>W = [1 + P'(z)(H+H') + HH'] / [1 + P(z)(H+H') + HH']<br/>con A'_τ = ±1 → w_P1, w_M1<br/>(correlado: H' del otro hemisferio)"]
    F4["F4 · Templates 2D (X × cosθ)<br/>SIGNAL, P1, M1, BG_mig, BG_ext,k<br/>normalizados a L·σ/N"]
    F5["F5 · Pseudo-datos<br/>Asimov = SIGNAL + BG<br/>| toy Poisson | variación sistemática | datos"]
    F6["F6 · Fit por bin de cosθ<br/>μ = s·[(1−P)/2·M1 + (1+P)/2·P1] + Σ b_k·BG_k<br/>NLL Poisson (o χ²)"]
    F7["F7 · Fit de P(cosθ)<br/>P(z) = −[A_τ(1+z²) + 2A_e z] / [1 + z² + 2A_eA_τ z]<br/>→ A_τ, A_e, sin²θ_eff"]
    F8[/"F8 · Resultados y diagnóstico<br/>errores, propagación de estadística MC,<br/>pulls de toys, plots"/]

    CAT["Categorización (de la selección)<br/>SIGNAL / MIG según bg_def:<br/>ss | sa | rho_only"]
    BGM{{"bg_mode<br/>total: una escala para todo el fondo<br/>split: migraciones + externos<br/>mig | ext | sin fondo"}}

    IN --> F1 --> F2 --> F3 --> F4
    CAT --> F4
    F4 --> F5 --> F6 --> F7 --> F8
    F4 --> F6
    BGM -.-> F6
```

Notas para la implementación:

- **F1**: la definición es por canal y única (`optimal_var` del original), compartida por la
  selección, la optimización y el fit. En reco, E_τ es la energía del haz.
- **F2**: z es siempre el cos θ del τ⁻, también en el hemisferio τ⁺. Usar el ángulo propio del
  hemisferio invierte A_e en la mitad de los eventos (README del original, §6).
- **F3**: los pesos dividen por la densidad SM con la que se generó la muestra. En el original
  hay un intercambio de nombres: el template `P1` (P_τ = +1) se llena con `corr_M1` (A_τ = −1),
  porque P_τ ≈ −A_τ. En el port conviene nombrar cada cosa por lo que es (`w_Atau_m1` frente a
  template `Ptau_p1`) para que el intercambio no quede escondido.
- **F4**: es el mismo código que usa la optimización (O4). Binning por defecto: X en 100 bins con
  rebin 2, cos θ en 20 bins.
- **F6**: las escalas de señal y de cada componente de fondo son libres en cada bin de cos θ; lo
  que fija `bg_mode` es cuántas componentes de fondo tienen escala propia.
- **F6 + F7** tienen dos implementaciones con la misma interfaz: la de producción (Minuit2, con
  plots) y la rápida (Newton + Hessiano analítico) que usa el optimizador. Un test de
  regresión debe compararlas, como se validó `fastfit.py` contra `fitPolAssym.py` (< 0.1 %).

---

## 4. Módulo 0 (opcional): creación de variables

Se puede hacer como paso aparte antes de la selección. Tiene sentido porque las tres etapas usan
las mismas variables y conviene calcularlas una sola vez:

```mermaid
flowchart LR
    RT[/"RecoTauCandidates"/] --> TV["Por tau<br/>P, θ, φ, m_vis, id, carga,<br/>observable F1"]
    PF[/"PFOs del evento"/] --> EV["Por evento<br/>N_ch, N_γ, pool, P_e extra,<br/>validez de ids"]
    GT[/"GenTauCandidates<br/>+ matching"/] --> TR["Verdad<br/>modo gen, helicidad,<br/>categoría"]
    TV --> PV["Por par<br/>ΔR, E_sum, carga·cos θ"]
    TV & EV & PV & TR --> OUTV[("Registro de variables por nombre<br/>+ colección PolEvent / PolTau")]
```

El registro de variables por nombre es lo que permite que el CutSet, el objetivo y el fit hablen
de `dR` o `vis_mass` sin saber cómo se calculan.

### 4.1 Colección podio: `PolEvent` y `PolTau`

Criterio: se guarda solo lo que **no se puede derivar** de `RecoTauCandidate`. Lo derivable
(P, θ, m_vis, ΔR, masa del par…) lo calcula el registro de variables al vuelo, así que un corte
nuevo sobre esas variables no cambia el esquema. Se añade a `TauTool/tautool.yaml`:

```yaml
  tautool::PolTau:
    Description: "Tau entering the polarisation analysis: role, observable and spin analyser."
    Author: "Olmo Arquero"
    Members:
      - int32_t role{-1}                 // Role in the channel (rho, e, mu, pi, a1)
      - float observable{-999}           // F1: omega (rho) or x = E_vis / E_beam (pi, a1, e, mu)
      - float spinAnalyser{-999}         // H entering the weights (omega, alpha_V z_R, H_lep)
    OneToOneRelations:
      - tautool::RecoTauCandidate reco
      - tautool::GenTauCandidate gen     // Matched gen tau (MC only)

  tautool::PolEvent:
    Description: "Per-event summary of the polarisation selection."
    Author: "Olmo Arquero"
    Members:
      - int32_t channel{-1}              // rho_e, rho_mu, ... (-1: not selected)
      - uint32_t cutflow{0}              // Bit per level L0..L4 passed
      - int32_t truthCategory{-1}        // SIGNAL / MIG (MC only)
      - float zTauMinus{-999}            // F2: cos(theta) of the tau-, sign convention
      - float weightPtauP1{1}            // F3: reweighting to the P_tau = +1 template
      - float weightPtauM1{1}            // F3: reweighting to the P_tau = -1 template
      - float beamEnergy [GeV]
      - int32_t nCharged                 // Event quantities that need the PFOs
      - int32_t nPhotons
      - float maxPExtraElectron{-1} [GeV]
    OneToManyRelations:
      - tautool::RecoTauCandidate pool   // Candidates passing L0
      - tautool::PolTau selected         // The N selected taus, ordered by role
```

- Los pesos se nombran por el template que llenan (`PtauP1` = template P_τ = +1, que corresponde
  a A_τ = −1). Así desaparece el intercambio `P1 ← corr_M1` del original.
- **Metadatos de la muestra** (σ, N_gen, L, nombre): parámetros del Frame de metadatos de podio
  (MetadataSvc de k4FWCore). El peso L·σ/N viaja con el fichero.
- **Cutflow total**: metadato escrito en `finalize`.
- **Coste aceptado**: una variable de evento nueva que necesite los PFOs (como N_ch) sí obliga a
  cambiar el esquema. Si pasa a menudo se puede añadir un `VectorMember float extraVars` con los
  nombres en los metadatos; de momento no.
- Los ejecutables de muestra (`polOptimize`, `polFit`) leen la colección una vez y la vuelcan a
  memoria (O1), así que el formato podio no frena la optimización.

---

## 5. Decisiones

1. **Dónde vive el WP** — *decidido*: todo en C++. Un único evaluador del CutSet en
   `PolAnalysis`, que usan el algoritmo de Gaudi y el optimizador.
2. **Formato intermedio** — *decidido*: colección podio propia `PolEvent` / `PolTau` (§4.1).
3. **Optimización conjunta** — *aceptada, para más adelante*: el WP actual combina cortes
   optimizados por separado contra Bhabha y contra Zqq. El diseño ya permite la conjunta (todos
   los fondos en un solo objetivo), que es el TODO del logbook, cuando existan las muestras de
   Zμμ.

El plan de implementación y de validación contra el original está en
[`polarization_implementation_plan.md`](polarization_implementation_plan.md).
