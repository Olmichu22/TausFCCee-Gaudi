# F6 · Optimización (SA)

**Resultado: superada.** Números en [`F6_objective_numbers.md`](F6_objective_numbers.md),
[`F6_sa_numbers.md`](F6_sa_numbers.md) y [`F6_sa_real_numbers.md`](F6_sa_real_numbers.md).

## Qué se ha implementado

- `SelectedSample`: lee los árboles una vez con el CutSet loose y guarda, por evento, el bin,
  la clase de verdad, los pesos de A_τ y el valor de cada corte libre. Reglas de `cutopt.py`:
  eventos fuera del rango de los templates descartados, fondos externos partidos por paridad de
  `entry` (peso ×2), canales sin cortes libres llenados una vez con las muestras completas.
- `FastFit`: port de `fastfit.py` (Newton + hessiano analítico, propagación de la estadística MC).
- `Optimize`: `ParamSpace` (desde los `optimize:` del CutSet, con `gap` → restricciones),
  `IObjective`, `IOptimizer`, `ParallelTemperingSA` (port de `sa.py`) y `FitObjective`
  (niveles 1 y 2, `fit` / `fit+mc`).
- `polOptimize`: dos niveles como `cutopt.main`; escribe el WP (`CutSet::toYaml`) y un JSON con
  la procedencia. `--eval` evalúa puntos fijos.
- `config/polarization/cutsets/rho_e_bhabha_opt.yaml`: el problema de `cutopt.py` (11 cortes,
  mismos límites; valores iniciales = X_LEGACY, loose = X_BASIC).

## Puertas

| Puerta | Resultado |
| --- | --- |
| (a) Objetivo en 16 puntos × train/test/all × total/split frente a `cutopt.evaluate` | máx. 7e-15 relativo en todas las magnitudes; conteos crudos idénticos |
| (b) SA en Rastrigin 3D y Rosenbrock 4D con restricciones, 100 semillas | distribuciones iguales al original (KS p = 0.47 y 0.11) |
| (c) SA en el problema real, 10 semillas del port frente a 3 del original | 100 % de las semillas en el rango del original ± 1 %; σ(A_τ) all del mejor punto a 0.24 % |
| Fit rápido frente al de producción (puerta pendiente de F5) | errores a ≤ 2.8e-4 relativo (`ctest -R PolFit`) |

Tiempo: el port hace la optimización completa (350 iteraciones × 12 cadenas) en ~10 s; el
original, ~5 min por semilla.

## Desviaciones del plan

- **Referencia de (c).** Los `sa/result_*.json` guardados se hicieron el 13-11 sobre unos dumps
  que ya no existen (los actuales, `dumps_recoPair`, son del 26-11 e incluyen Zqq y Zee). Sus
  `best_x` sí se usan como puntos de (a), pero para (c) se ha vuelto a ejecutar `cutopt.py` del
  original (semillas 1–3, objetivo `fit`) sobre los dumps actuales, con salida en
  `validation/refdata/F6/orig_sa/`.
- **ctest de (b).** El SA es heurístico: tanto el original como el port acaban a menudo a un
  valle del mínimo global de Rastrigin. El test exige que todas las semillas caigan en el valle
  global o en uno vecino y que alguna encuentre el mínimo; la equivalencia con el original es
  estadística (`compare_sa.py`).
- `cutopt_zqq.py` (cortes de evento por canal con interruptores y `pmin`) no está portado: un
  `pmin` libre cambia el pool de candidatos y el precálculo no lo admite todavía (lanza un
  error explicativo). Queda para la optimización conjunta, ya aplazada.
