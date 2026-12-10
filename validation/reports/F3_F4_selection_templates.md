# F3 + F4 · Selección y templates

**Resultado: superadas.** Números completos en
[`F4_templates_numbers.md`](F4_templates_numbers.md).

## Qué se comparó

`polTemplates` (CutSet `config/polarization/cutsets/rho_lep_WP_v0.yaml`, traducción literal de
`CLD_rho_lep_WP.yaml`) sobre los árboles MDecs completos del original: Ztt 15M (8.77M
entradas), Bhabha, Zqq 4.5M y Zee 2M. Muestras y pesos en
`config/polarization/samples/CLD_rho_lep_closedWP.yaml`. Tiempo: ~10 s con 16 hilos.

- **(a) Evento a evento** frente a los dumps de `dump_rho_lep_events.py` (todas las parejas
  ρ-e y ρ-μ, 2.04M eventos, cruzando por entrada del árbol y canal): X (ω reco), Y (cos θ con
  signo de carga), pesos conjuntos gen A_τ = ±1 y verdad de los dos taus.
- **(b) Decisión del WP** frente a la selección del hist stage original, evaluada sobre las
  columnas del dump con las **expresiones originales** de `CLD_rho_lep_WP.yaml`
  (`validation/compare/compare_templates.py: original_wp_mask`).
- **(c) Templates BINED** bin a bin frente a
  `ClosedWP_CLD/rho_lep/fit/BINED_MDecs_rho_lep_corr_rho_only.root`.

## Resultados

| Comprobación | Resultado |
| --- | --- |
| Eventos sin pareja (port frente a dump) | 0 en las 4 muestras |
| X, Y | idénticos (diferencia 0) |
| Pesos A_τ = ±1 | máx. 6.6e-15 relativo |
| Verdad ρ / leptón | 0 discrepancias |
| Decisión del WP | 0 discrepancias (Ztt 922771, Bhabha 30, Zqq 39, Zee 85 eventos) |
| Conteos de señal / migraciones | 869226 / 53545, iguales que `event_counts_def.txt` |
| Templates nominales y migraciones | idénticos bin a bin |
| Templates ponderados (P1, M1) y fondos externos | máx. 3.1e-7 relativo |

La diferencia de 3e-7 en los templates ponderados es de precisión de almacenamiento: el
original guarda los histogramas en float. Está dentro de la tolerancia de 1e-6.

## Observaciones

- Los cortes de evento del original (`evt_P2 > 2 and evt_P3 <= 2`, `evt_Pinv <= 2`) quedan
  expresados como pool L0 (P > 2, |cos θ| < 0.95) + `n_pool == 2` y `pool_all_valid == 1`.
  Dan exactamente los mismos eventos.
- El corte con signo de carga usa la constante truncada del original (1.570796, no π/2): la
  variable `charge_theta_offset` la reproduce tal cual.
- Cambio respecto al plan: estas puertas se validan leyendo los árboles del original con
  `TreeSource` en lugar de pasar por el adaptador podio + `k4run`. La lógica validada
  (`CutSet`, `Templates`) es la misma librería que usará el algoritmo de Gaudi; el adaptador se
  validará después comprobando que da los mismos `EventData` que `TreeSource`.
