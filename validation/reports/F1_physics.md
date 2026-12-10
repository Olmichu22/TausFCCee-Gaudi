# F1 · Funciones de física

**Resultado: superada.**

## Qué se comparó

`PolAnalysis/Physics` (C++) frente a las funciones originales de `modules/weightsPol.py` y
`modules/optimalVariabRho.py`, ejecutadas sobre las mismas entradas:

- Entrada: las primeras 20 000 entradas del árbol MDecs Ztt 15M con dos taus gen (40 000 taus,
  todos los modos: e, μ, π, ρ, a1 y modos de 2–3 π⁰).
- Referencia: `validation/reference/physics_table.py` → `validation/refdata/physics_table.csv`.
- Test: `testPolPhysics` (ctest `PolPhysics`), tolerancia relativa 1e-9.

## Resultados

| Magnitud | n | Máx. diferencia relativa |
| --- | ---: | ---: |
| z = cos θ del τ⁻ | 40000 | 0 |
| H hadrónico (z_R, α_V z_R) | 20798 | 1.9e-15 |
| H leptónico | 17454 | 7.6e-16 |
| cos θ* (π gen) | 5474 | 0 |
| ω gen (`wVariab`) | 11554 | 0 |
| ω reco y ángulos (`wVariabRECO`) | 11609 | 0 |
| Pesos por tau (P1, M1) | 40000 | 2.1e-16 |
| Pesos conjuntos (P1, M1) | 40000 | 1.8e-16 |
| Peso conjunto con z del otro hemisferio | 40000 | 1.6e-16 |
| ω gen recalculado frente a la rama `omega` (float32) | 11554 | 3.2e-10 |

## Observación

El peso conjunto **no** es invariante frente a qué hemisferio define z, en contra de lo que
sugiere el docstring de `newAtauJoint`: los taus gen no salen exactamente opuestos (ISR/FSR).
La diferencia relativa entre usar un hemisferio u otro tiene mediana 1.6e-4, percentil 99 1.1e-2
y máximo 0.29. El port debe usar el mismo hemisferio que el original (el hadrónico; en ρ-lep,
dec0). No es un error del port; se deja anotado como propiedad del método.
