#!/usr/bin/env python3
"""Verify heatmap candidates and plot two inequivalent 20-dB resource conventions.

Run: python plot_gate_vs_effective_20dB.py
Requires numpy, scipy, matplotlib, fourth_order_engine.py and gaussian_architectures.py.
"""
import csv
import math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fourth_order_engine import signal_variance
from gaussian_architectures import six_squeezer_state, DB

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
HEAT = HERE / "heatmap_optimized_grid_2026_10_22.csv"
DUAL = HERE / "matched_20dB_revalidated_2026_10_22.csv"
OUTPUT = ROOT / "figures" / "SCARS_optimum"
G = 1e-12
PHOTONS = (10, 100, 1000, 10000, 100000)

def load_heatmap():
    with HEAT.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    return {int(float(r["N_total"])): r for r in rows
            if int(float(r["N_total"])) in PHOTONS
            and math.isclose(float(r["G"]), G, rel_tol=1e-8)}

def check_heatmap_state(N, row):
    x = np.array([float(t) for t in row["parameters"].split(";")])
    assert len(x) == 16
    gate_db = x[:6]
    assert np.max(gate_db) <= 20 + 1e-7
    n, m = six_squeezer_state(gate_db / DB, x[6:12])
    sq = np.trace(n).real
    coh = N - sq
    assert coh > 0
    fa = 10 ** x[13]  # archived coherent anti-Stokes FRACTION
    fp = x[12]
    alpha = np.array([
        np.sqrt(coh * (1-fa) * fp),
        np.sqrt(coh * (1-fa) * (1-fp)) * np.exp(1j * x[14]),
        np.sqrt(coh * fa) * np.exp(1j * x[15])
    ])
    out = signal_variance((alpha, n, m), G)
    eta = out["snr"] / float(row["SNR_coherent"])
    assert math.isclose(eta, float(row["eta_six"]), rel_tol=2e-6), (N, eta, row["eta_six"])
    largest = DB * np.arcsinh(np.sqrt(max(0, np.linalg.eigvalsh(n).max().real)))
    return eta, largest

def main():
    heat = load_heatmap()
    with DUAL.open(newline="") as handle:
        dual = {int(r["N_total"]): r for r in csv.DictReader(handle)}
    assert set(heat) == set(dual) == set(PHOTONS)
    data = []
    for N in PHOTONS:
        gate, eff = check_heatmap_state(N, heat[N])
        strict = float(dual[N]["six_eta"])
        strict_eff = float(dual[N]["six_effective_Rmax"])
        assert strict_eff <= 20.0001
        data.append((N, gate, strict, eff))
        print(f"N={N:6d}   gate-only eta={gate:.6f}   dual-cap eta={strict:.6f}"
              f"   effective squeezing in heatmap state={eff:.2f} dB")
    OUTPUT.mkdir(parents=True, exist_ok=True)
    n = np.array([x[0] for x in data])
    fig, ax = plt.subplots(figsize=(7.5, 4.65))
    ax.semilogx(n, [x[1] for x in data], "o-", lw=2.0,
                label="20 dB per gate (heatmap states)")
    ax.semilogx(n, [x[2] for x in data], "s--", lw=2.0,
                label="20 dB per gate AND effective supermode")
    ax.axhline(1, ls=":", lw=1.1, color="gray", label="Coherent reference")
    ax.set_xlabel(r"Total mean incident photons $N_{\rm tot}$")
    ax.set_ylabel("SNR enhancement over optimized coherent SCARS")
    ax.set_ylim(.85, 3.4)
    ax.set_xticks(n)
    ax.grid(True, alpha=.3)
    ax.legend(fontsize=9, loc="best")
    fig.tight_layout()
    for ext in ("pdf", "png", "svg"):
        fig.savefig(OUTPUT / ("elementary_raman_gate_vs_effective_20db." + ext),
                    dpi=210 if ext=="png" else None)
    print("Saved", OUTPUT / "elementary_raman_gate_vs_effective_20db.pdf")

if __name__ == "__main__":
    main()
