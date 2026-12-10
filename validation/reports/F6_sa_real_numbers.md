# F6 · SA sobre el problema real (números)

Problema de `cutopt.py` (11 cortes de rho-e, objetivo `fit`, fondo total) sobre `dumps_recoPair`; el original se ha vuelto a ejecutar ahora sobre esos dumps.

| Implementación | Semilla | best_f nivel 1 | best_f | σ(A_τ) train | σ(A_τ) test | σ(A_τ) all |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| original | 1 | 0.99683 | 0.99561 | 0.0031623 | 0.0031700 | 0.0031694 |
| original | 2 | 0.98346 | 0.98056 | 0.0031146 | 0.0031202 | 0.0031193 |
| original | 3 | 0.98721 | 0.98154 | 0.0031177 | 0.0031276 | 0.0031251 |
| port | 1 | 0.98233 | 0.98103 | 0.0031160 | 0.0031189 | 0.0031199 |
| port | 2 | 0.99946 | 0.99765 | 0.0031688 | 0.0031743 | 0.0031756 |
| port | 3 | 0.98708 | 0.98483 | 0.0031281 | 0.0031344 | 0.0031340 |
| port | 4 | 1.00000 | 0.99370 | 0.0031563 | 0.0031615 | 0.0031615 |
| port | 5 | 0.98959 | 0.98821 | 0.0031388 | 0.0031573 | 0.0031519 |
| port | 6 | 0.97904 | 0.97849 | 0.0031080 | 0.0031122 | 0.0031119 |
| port | 7 | 0.99896 | 0.99682 | 0.0031662 | 0.0031746 | 0.0031741 |
| port | 8 | 0.99018 | 0.98882 | 0.0031408 | 0.0031535 | 0.0031505 |
| port | 9 | 0.98159 | 0.98073 | 0.0031151 | 0.0031218 | 0.0031207 |
| port | 10 | 1.00000 | 0.98799 | 0.0031382 | 0.0031517 | 0.0031480 |

| Magnitud | Original (min .. max) | Port (min .. max) |
| --- | --- | --- |
| best_f | 0.98056 .. 0.99561 | 0.97849 .. 0.99765 |
| σ(A_τ) all | 0.0031193 .. 0.0031694 | 0.0031119 .. 0.0031756 |

- Semillas del port con best_f dentro del rango del original ± 1 %: 100 %
- σ(A_τ) all del mejor punto, port frente a original: diferencia relativa 2.38e-03

Mejor punto de cada implementación:

| Corte | Original | Port |
| --- | ---: | ---: |
| rhoP_min | 9.343 | 7.522 |
| rhoP_max | 45.972 | 45.991 |
| rhoM_min | 0.310 | 0.299 |
| rhoM_max | 1.238 | 1.183 |
| cosRho_max | 0.945 | 0.950 |
| cosRhoFwd_max | 0.948 | 0.949 |
| lepP_min | 10.006 | 10.020 |
| lepP_max | 40.021 | 44.166 |
| cosLep_max | 0.946 | 0.949 |
| dR_min | 2.101 | 2.756 |
| Esum_max | 0.866 | 1.065 |
