#!/usr/bin/env python3
"""Generate diagnostic plots from the archived manuscript data."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
data, figs = root / "data", root / "figures"
figs.mkdir(exist_ok=True)
plt.rcParams.update({"font.family": "serif", "font.size": 9, "pdf.fonttype": 42})

cap = pd.read_csv(data / "squeezing_cap_heatmaps_2026_10_23.csv")
fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.2), layout="constrained")
lo, hi = cap.eta_SNR.min(), cap.eta_SNR.max()
for ax, family, label in zip(axes, ("BM", "six"), ("Effective supermode cap", "Individual gate cap")):
    g = cap.loc[cap.family == family].pivot(index="squeezing_cap_dB", columns="N_tot", values="eta_SNR")
    im = ax.pcolormesh(np.log10(g.columns.to_numpy(dtype=float)), g.index,
                       g.to_numpy(), shading="nearest", vmin=lo, vmax=hi)
    ax.set(xlabel="log10 total input photons", ylabel="Ceiling (dB)", title=label)
fig.colorbar(im, ax=axes, label="SNR / coherent SNR")
fig.savefig(figs / "squeezing_caps.pdf")
plt.close(fig)

fig, ax = plt.subplots(figsize=(4.8, 3), layout="constrained")
for N in (100, 10000):
    df = pd.read_csv(data / f"integration_time_vs_loss_N{N}_20dB.csv")
    ax.plot(df.loss_dB, df.eta_six_over_coherent, "o-", label=f"N = {N:,}")
ax.axhline(1, color="gray", ls=":")
ax.set(xlabel="Loss per stage (dB)", ylabel="Fixed quantum / reoptimized coherent SNR")
ax.legend()
ax.grid(alpha=.2)
fig.savefig(figs / "loss_enhancement.pdf")
plt.close(fig)

source = data / "principal_high_order_convergence.csv"
if not source.exists():
    source = data / "principal_high_order_convergence_snapshot.csv"
df = pd.read_csv(source)
fig, ax = plt.subplots(figsize=(4.8, 3), layout="constrained")
g = df.groupby("G")[["dR4", "dR6", "dR8"]].max()
for col, label in zip(g.columns, ("2 to 4", "4 to 6", "6 to 8")):
    ax.loglog(g.index, g[col], "o-", label=label)
ax.set(xlabel="G", ylabel="Maximum relative SNR change")
ax.legend(title="Perturbative orders")
ax.grid(alpha=.2, which="both")
fig.savefig(figs / "perturbative_convergence.pdf")
plt.close(fig)
