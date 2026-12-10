# F6 · SA en funciones de prueba (números)

100 semillas en cada implementación, misma configuración (12 cadenas, 300 iteraciones, T ∈ [0.01, 5], enfriamiento 0.98).

| Función | Implementación | Mediana f | Media f | Percentil 90 | f < 0.05 |
| --- | --- | ---: | ---: | ---: | ---: |
| Rastrigin 3D | original | 1.99 | 1.63 | 3 | 19 % |
| Rastrigin 3D | port | 1.99 | 1.68 | 3 | 11 % |
| Rosenbrock 4D + restricciones | original | 0.0604 | 0.214 | 0.701 | 46 % |
| Rosenbrock 4D + restricciones | port | 0.0639 | 0.221 | 0.667 | 46 % |

Test de Kolmogorov-Smirnov de dos muestras (original frente a port):

- Rastrigin: p = 0.47
- Rosenbrock: p = 0.11
