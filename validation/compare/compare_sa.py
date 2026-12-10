#!/usr/bin/env python3
"""Gate F6(b): the SA port against pso_calibration.sa on test functions.

Same configuration in both (see testPolOptimize --bench): 3D Rastrigin and 4D Rosenbrock with
two linear constraints. The generators differ, so the comparison is of the distributions of
the final value over N seeds.

  python validation/compare/compare_sa.py --test <testPolOptimize> -n 40 -o report.md
"""
import argparse
import subprocess
import sys

import numpy as np

sys.path.insert(0, "/nfs/cms/arqolmo/SDHCAL_Energy")
from pso_calibration.sa import SAConfig, sa_minimize  # noqa: E402


def rastrigin(x):
    return 10 * len(x) + float(np.sum(x**2 - 10 * np.cos(2 * np.pi * x)))


def rosenbrock(x):
    return float(np.sum(100 * (x[1:] - x[:-1] ** 2) ** 2 + (1 - x[:-1]) ** 2))


def feas(x):
    return x[0] < x[1] + 0.5 and x[2] < x[3] + 0.5


def stats(v):
    v = np.asarray(v)
    return (f"{np.median(v):.3g} | {np.mean(v):.3g} | {np.percentile(v, 90):.3g} | "
            f"{np.mean(v < 0.05) * 100:.0f} %")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--test", required=True)
    ap.add_argument("-n", type=int, default=40)
    ap.add_argument("-o", "--output", required=True)
    args = ap.parse_args()
    port = np.loadtxt(subprocess.run([args.test, "--bench", str(args.n)], check=True, capture_output=True,
                                     text=True).stdout.splitlines())
    ra, ro = [], []
    for s in range(1, args.n + 1):
        cfg = SAConfig(n_chains=12, n_iters=300, t_max=5, t_min=0.01, cooling=0.98, seed=s, njobs=1)
        ra.append(sa_minimize(rastrigin, [(-5.12, 5.12)] * 3, cfg).best_f)
        ro.append(sa_minimize(rosenbrock, [(-2, 2)] * 4, cfg, init_x=np.array([-1.5, -1.0, 0.0, 0.0]),
                              is_feasible=feas).best_f)
    lines = ["# F6 · SA en funciones de prueba (números)", "",
             f"{args.n} semillas en cada implementación, misma configuración "
             "(12 cadenas, 300 iteraciones, T ∈ [0.01, 5], enfriamiento 0.98).", "",
             "| Función | Implementación | Mediana f | Media f | Percentil 90 | f < 0.05 |",
             "| --- | --- | ---: | ---: | ---: | ---: |",
             f"| Rastrigin 3D | original | {stats(ra)} |", f"| Rastrigin 3D | port | {stats(port[:, 1])} |",
             f"| Rosenbrock 4D + restricciones | original | {stats(ro)} |",
             f"| Rosenbrock 4D + restricciones | port | {stats(port[:, 3])} |"]
    from scipy.stats import ks_2samp
    lines += ["", "Test de Kolmogorov-Smirnov de dos muestras (original frente a port):", "",
              f"- Rastrigin: p = {ks_2samp(ra, port[:, 1]).pvalue:.2f}",
              f"- Rosenbrock: p = {ks_2samp(ro, port[:, 3]).pvalue:.2f}"]
    text = "\n".join(lines) + "\n"
    open(args.output, "w").write(text)
    print(text)


if __name__ == "__main__":
    main()
