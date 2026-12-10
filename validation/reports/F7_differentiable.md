# F7 · Variante derivable

**Resultado: superada.** Números en [`F7_soft_numbers.md`](F7_soft_numbers.md).

## Qué se ha implementado

Lo que describe el diseño (§2.1), sobre el mismo `SelectedSample` que usa el SA:

1. **Cortes suaves.** `SelectedSample::softTemplates` sustituye cada borde libre por una
   sigmoide de anchura τ × (rango del parámetro). Los bordes fijos ya los aplica la selección
   loose. El gradiente de los templates respecto a `x` se calcula analíticamente evento a
   evento, en `double`: `∂w/∂x_p = w · Σ ∓(1 − σ)/τ`.
2. **Fit.** El fit rápido (Newton por bin → σ(P_b) → σ(A_τ) con el jacobiano en el punto de
   referencia) está escrito una vez, con plantilla sobre el tipo escalar, en `SoftFit.cpp`. Con
   `double` da el valor y con `Eigen::AutoDiffScalar` el gradiente, que se propaga por las
   iteraciones de Newton y por la inversa del hessiano.
3. **Optimizador.** `AnnealedAdam`: Adam en el cubo unidad, proyectado sobre los límites y las
   restricciones `gap`, con τ ∈ {0.05, 0.02, 0.01, 0.005, 0.002} y 60 iteraciones por etapa.
   Está detrás de la misma interfaz `IOptimizer` y se elige con `polOptimize --method gradient`.

Diferencias con el diseño:

- Se deriva a través del fit completo, no a través de la información de Fisher en el punto
  nominal. Así el objetivo suave tiende **exactamente** al fit rápido cuando τ → 0, que es lo que
  pide la puerta (b), y el coste es el mismo (~0.2 s por gradiente con 11 parámetros).
- Solo el objetivo `fit` (sin el término de estadística MC, que no es derivable de forma útil
  con tan pocos eventos de Bhabha).

## Puertas

| Puerta | Criterio | Resultado |
| --- | --- | --- |
| (a) Gradiente | AutoDiff frente a diferencias finitas centrales | 154 componentes no nulas: mediana 1e-8, máximo 8e-6 relativo |
| (b) Suave → duro | La diferencia baja con τ | mediana 7e-3 (τ = 1e-2), 1e-4 (1e-3), 1e-5 (1e-4), 9e-7 (1e-6) |
| (c) Óptimo | Dentro del 2 % del SA | f = 0.9745 (objetivo duro): **mejor** que todas las semillas del SA, ver abajo |

(c) se compara en el problema de F6(c) (`cutopt.py`, objetivo `fit`, total, train):

| Método | Mejor f (duro, train) |
| --- | ---: |
| Gradiente, desde X_LEGACY y desde X_BASIC (ambas llegan al mismo punto) | 0.97452 |
| SA del port, mejor de 10 semillas | 0.97849 |
| SA del original, mejor de 3 semillas | 0.98056 |

El gradiente usa 610 evaluaciones con gradiente (~2 min) y llega al mismo punto desde las dos
semillas. El SA usa 4 200 evaluaciones por semilla y la dispersión entre semillas es del orden de
la ganancia (como ya decía el logbook). En este problema el gradiente es la mejor opción. La
validación en test está en el JSON del resultado (`validation/refdata/F7/result_gradient.json`).
