#!/usr/bin/env python3
"""Classical seed-fraction scan using the fourth-order elementary Raman model.

Uses the same normal-ordered coherent-state mean and variance as
fourth_order_engine.py, reduced to explicit real-amplitude polynomials.
Symmetric Raman channels, G_eff=1e-12, constructive coherent phase,
initial vibrational vacuum, no dephasing within the interaction.
Outputs numerical candidates, NOT guaranteed global optimizers.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar

G = 1e-12
BUDGETS = (100, 1000, 10000, 100000, 1000000)
FRACTIONS = tuple(10.0**i for i in range(-14, 0))


def coherent_snr(p, s, a):
    """Fourth-order optical mean and variance, for a coherent optical input."""
    if min(p, s, a) < 0:
        return 0.0
    x, y, z = np.sqrt(p), np.sqrt(s), -np.sqrt(a)
    c = -z*(x*x*y + x*x*z + z)
    e = (
        3*x**4*y**2 + 6*x**4*y*z + 3*x**4*z**2 + 3*x**4
        + 4*x*x*y**3*z + 4*x*x*y*y*z*z - 4*x*x*y*z**3
        + 13*x*x*y*z - 4*x*x*z**4 + 12*x*x*z*z
        + 4*y*y*z*z - 4*z**4 + 6*z*z
    )/12
    v4 = (
        3*x**4*y**2 + 6*x**4*y*z + 9*x**4*z*z + 3*x**4
        + 4*x*x*y**3*z + 4*x*x*y*y*z*z + 12*x*x*y*z**3
        + 13*x*x*y*z + 12*x*x*z**4 + 12*x*x*z*z
        + 4*y*y*z*z + 6*z*z
    )/12
    signal = 2*G*c + 4*G*G*e
    variance = a + 2*G*c + 4*G*G*v4
    if signal <= 0 or variance <= 0:
        return 0.0
    return signal/np.sqrt(variance)


def fixed_seed_optimum(total, seed):
    """Reoptimize pump/Stokes allocation with the anti-Stokes seed fixed."""
    def objective(q):
        return coherent_snr((total-seed)*q, (total-seed)*(1-q), seed)
    guesses = np.linspace(.05, .95, 13)
    values = [objective(q) for q in guesses]
    k = int(np.argmax(values))
    left, right = guesses[max(0, k-1)], guesses[min(12, k+1)]
    fit = minimize_scalar(lambda q: -objective(q), bounds=(left, right),
                          method="bounded", options={"xatol": 1e-12})
    return -fit.fun, fit.x


def free_seed_optimum(total):
    """Logarithmic seed-grid search followed by local refinement."""
    exponents = np.arange(-18., .01, .25)
    candidates = [
        (fixed_seed_optimum(total, total*10.**v)[0], total*10.**v)
        for v in exponents
    ]
    candidates.append((fixed_seed_optimum(total, 0.)[0], 0.))
    k = int(np.argmax([u[0] for u in candidates[:-1]]))
    if 0 < k < len(exponents)-1:
        fit = minimize_scalar(
            lambda logf: -fixed_seed_optimum(total, total*10.**logf)[0],
            bounds=(exponents[k-1], exponents[k+1]),
            method="bounded", options={"xatol": 1e-11})
        candidates.append((-fit.fun, total*10.**fit.x))
    best_snr, best_seed = max(candidates)
    _, q = fixed_seed_optimum(total, best_seed)
    pump, stokes = (total-best_seed)*q, (total-best_seed)*(1-q)
    zeta = 2*G*(pump*(stokes+1)+(pump+1)*best_seed
                -2*pump*np.sqrt(stokes*best_seed))
    return dict(N_total=total, optimal_seed=best_seed,
                optimal_seed_fraction=best_seed/total,
                SNR_reference=best_snr, pump=pump, Stokes=stokes, zeta=zeta)


def main():
    try:
        from fourth_order_engine import coherent, signal_variance
        for p, s, a in [(66., 33., 1e-5), (6666., 3333., .01)]:
            actual = coherent_snr(p, s, a)
            expected = signal_variance(coherent(p, s, a), G)["snr"]
            assert np.isclose(actual, expected, rtol=1e-6)
    except ImportError:
        pass
    optima = [free_seed_optimum(n) for n in BUDGETS]
    out = Path(__file__).resolve().parent
    with open(out/"classical_seed_fraction_optima.csv", "w", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=list(optima[0]))
        wr.writeheader()
        wr.writerows(optima)
    with open(out/"classical_seed_fraction_scan.csv", "w", newline="") as f:
        fields = ["N_total", "seed_fraction", "seed_photons",
                  "fixed_seed_SNR", "reference_SNR", "retained_SNR"]
        wr = csv.DictWriter(f, fieldnames=fields)
        wr.writeheader()
        for row in optima:
            n = row["N_total"]
            for frac in FRACTIONS:
                seed = frac*n
                snr, _ = fixed_seed_optimum(n, seed)
                wr.writerow(dict(N_total=n, seed_fraction=frac,
                                 seed_photons=seed, fixed_seed_SNR=snr,
                                 reference_SNR=row["SNR_reference"],
                                 retained_SNR=snr/row["SNR_reference"]))
    for row in optima:
        print(row)
    print("Wrote seed optima and sensitivity-grid CSV files.")

if __name__ == "__main__":
    main()
