#!/usr/bin/env python3
"""Matplotlib plot for fig:optimized-six-absolute-snr (matched 20 dB).

Requires pandas, numpy, matplotlib. Run from repository root:
python studies/elementary_raman_equal_pulses_2026_10_21/plot_absolute_snr_20dB.py
"""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

HERE = Path(__file__).resolve().parent
df = pd.read_csv(HERE / "absolute_snr_matched20dB_results.csv").sort_values("N_total")
plt.rcParams.update({"font.family": "serif", "font.size": 10,
                     "axes.labelsize": 11, "mathtext.fontset": "dejavuserif"})
fig, ax = plt.subplots(figsize=(7.2, 4.3), layout="constrained")
x = df["N_total"]
ax.loglog(x, df["SNR_six"], "-o", linewidth=2, markersize=6.5,
          label="Six-gate Gaussian state", zorder=3)
ax.loglog(x, df["SNR_BM"], "--s", linewidth=1.8, markersize=5.5,
          fillstyle="none", label="Bloch--Messiah Gaussian state", zorder=4)
ax.loglog(x, df["SNR_coherent"], ":^", linewidth=2, markersize=6.5,
          label="Optimized coherent reference", zorder=2)
ax.set_xlabel(r"Total mean input photons $N_{\mathrm{tot}}$")
ax.set_ylabel("Ideal single-shot Raman SNR")
ax.set_xticks([10, 100, 1000, 10000, 100000])
ax.set_xlim(8, 1.4e5)
ax.set_ylim(1e-11, 1.5e-4)
ax.grid(True, which="major", alpha=0.27)
ax.grid(True, which="minor", alpha=0.09)
ax.legend(loc="upper left", frameon=False)
for ext in ("png", "pdf"):
    fig.savefig(HERE / f"elementary_absolute_snr_matched20dB.{ext}",
                dpi=280 if ext == "png" else None)
plt.close(fig)
