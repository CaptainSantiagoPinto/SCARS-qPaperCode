from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[1]
counts = pd.read_csv(root / "data/sequential_counts.csv")
alloc = pd.read_csv(root / "data/sequential_coherent_allocations.csv")
assert len(counts) == 7
assert np.allclose(counts.signal / np.sqrt(counts.variance_pair),
                   counts.R, rtol=1e-7, atol=0)
assert np.allclose(alloc[["n_p", "n_S", "n_aS"]].sum(axis=1),
                   0.2176893, rtol=2e-7, atol=0)

plt.rcParams.update({"font.family": "serif", "font.size": 8,
                     "pdf.fonttype": 42})
fig = plt.figure(figsize=(7.1, 3.25), layout="constrained")
gs = fig.add_gridspec(2, 2, width_ratios=(1.05, 1.0),
                      height_ratios=(1, 1), wspace=0.42, hspace=0.08)
ax_signal = fig.add_subplot(gs[0, 0])
ax_snr = fig.add_subplot(gs[1, 0], sharex=ax_signal)
ax_alloc = fig.add_subplot(gs[:, 1])

labels = ["UC", "MC", "Q", "CM", "UQ", "C*", "Q*"]
colors = ["#888888", "#b56a24", "#174f78", "#d5a66a",
          "#779d91", "#6b4c9a", "#2a9d8f"]
x = np.arange(len(counts))
for ax, key, ylabel in (
    (ax_signal, "signal", "Net detected mean, S"),
    (ax_snr, "R", "Single-pair factor, R_pair"),
):
    ax.bar(x, counts[key], color=colors, width=0.76)
    ax.set_yscale("log")
    ax.set_ylabel(ylabel, labelpad=4)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=0.2, which="both")
    ax.set_axisbelow(True)
ax_signal.tick_params(axis="x", labelbottom=False)
ax_snr.set_xticks(x, labels)
ax_snr.set_xlabel("Sequential input candidate")
ax_signal.text(-0.17, 1.06, "(a)", transform=ax_signal.transAxes,
               fontsize=10, fontweight="bold")
ax_alloc.text(-0.10, 1.06, "(b)", transform=ax_alloc.transAxes,
              fontsize=10, fontweight="bold")

mode_columns = ["n_p", "n_S", "n_aS"]
mode_labels = ["Pump", "Stokes", "Anti-Stokes"]
mode_colors = ["#174f78", "#b56a24", "#779d91"]
y = np.arange(len(alloc))
left = np.zeros(len(alloc))
totals = alloc[mode_columns].sum(axis=1).to_numpy()
fractions = alloc[mode_columns].to_numpy() / totals[:, None]
for j, (label, color) in enumerate(zip(mode_labels, mode_colors)):
    width = fractions[:, j]
    ax_alloc.barh(y, width, left=left, color=color, height=0.58,
                  label=label, edgecolor="white", linewidth=0.5)
    for i, (w, lft) in enumerate(zip(width, left)):
        if w >= 0.17:
            ax_alloc.text(lft + w / 2, i, f"{100*w:.0f}%",
                          ha="center", va="center", color="white",
                          fontsize=7, fontweight="bold")
    left += width
ax_alloc.set_yticks(y, ["Matched to Q", "Mean search", "SNR search"])
ax_alloc.invert_yaxis()
ax_alloc.set_xlim(0, 1)
ax_alloc.set_xticks(np.linspace(0, 1, 5), ["0", "25", "50", "75", "100"])
ax_alloc.set_xlabel("Fraction of coherent photon budget (%)")
ax_alloc.set_title("Coherent-state photon allocation", pad=8)
ax_alloc.spines[["top", "right", "left"]].set_visible(False)
ax_alloc.tick_params(axis="y", length=0, pad=5)
ax_alloc.grid(axis="x", alpha=0.2)
ax_alloc.set_axisbelow(True)
ax_alloc.legend(loc="lower center", bbox_to_anchor=(0.5, -0.28),
                ncol=3, frameon=False, fontsize=7, handlelength=1.0,
                columnspacing=1.0)
fig.savefig(root / "figures/sequential_counts.pdf", bbox_inches="tight")
plt.close(fig)
