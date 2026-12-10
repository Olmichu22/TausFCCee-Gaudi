# F5 · Fit

**Resultado: superada.** Números completos en [`F5_fit_numbers.md`](F5_fit_numbers.md).

## Qué se comparó

`polFit` (port de la parte numérica de `fitPolAssym.py`, con TMinuit y los mismos parámetros,
pasos, límites y definición de error) frente a `fitPolAssym.main` del original, ejecutado ahora
sobre los mismos ficheros (`validation/compare/compare_fit.py`), en modos `total` y `split`.

1. **Fit aislado**: los dos fits sobre el BINED del original
   (`ClosedWP_CLD/rho_lep/fit/BINED_MDecs_rho_lep_corr_rho_only.root`).
2. **Cadena completa**: el port sobre sus propios templates (F4) frente al original sobre los
   suyos. Es la comparación de punta a punta: árboles → selección → templates → fit.
3. **Toys**: 500 pseudo-experimentos Poisson sobre los templates propios (modo total).

## Resultados

| Comprobación | Resultado |
| --- | --- |
| Fit aislado, A_τ, A_e, sin²θ_eff y errores | idénticos (diferencia 0; 2e-12 en un error de split) |
| Fit aislado, los 21 ajustes por bin | idénticos a los dígitos impresos |
| Cadena completa, A_τ = 0.1472127 | diferencia relativa 3e-8 (total) y 3e-8 (split) |
| Cadena completa, errores | diferencia relativa ≤ 2.2e-6 |
| Toys: pull de A_τ | media 0.017 ± 0.045, anchura 0.983 ± 0.031 |
| Toys: pull de A_e | media −0.014 ± 0.045, anchura 1.019 ± 0.032 |

La diferencia residual de la cadena completa (3e-8 en A_τ) viene de la precisión float con la
que el original guarda los templates (3e-7 por bin, F4). Está muy por debajo de la tolerancia
(1e-6 absoluto en A_τ, 1e-3 relativo en los errores).

## Notas

- Se usa **TMinuit**, no Minuit2 como decía el plan: es el mismo minimizador que el original y
  así los resultados coinciden bit a bit. Minuit2 daría diferencias pequeñas por tener otro
  algoritmo de convergencia.
- El bucle de la likelihood del original va de `FindBin(-1)` a `FindBin(1.4) + 1`, es decir,
  incluye el bin de overflow (X ≥ 1). El port lo replica.
- Los toys usan `std::mt19937_64` y no el generador de numpy, así que no son iguales toy a
  toy; se comparan estadísticamente.
- Test de regresión: `ctest -R PolFit` (se salta si el BINED del original no es accesible).
