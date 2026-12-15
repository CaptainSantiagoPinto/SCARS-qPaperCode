from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p = Path(__file__).resolve().parents[1]
d = pd.read_csv(p/'data/sequential_counts.csv')
assert np.allclose(d.signal / np.sqrt(d.variance_pair), d.R, rtol=1e-7, atol=0)
plt.rcParams.update({'font.family':'serif','font.size':9,'pdf.fonttype':42})
f, ax = plt.subplots(2, 1, figsize=(3.35, 3.15), sharex=True, layout='constrained')
for a, key, label in zip(ax, ['signal','R'], ['Net detected mean, S','Single-pair factor, R']):
    a.bar(range(5), d[key], color=['#888888','#b56a24','#174f78','#d5a66a','#779d91'])
    a.set_yscale('log')
    a.set_ylabel(label)
    a.spines[['top','right']].set_visible(False)
    a.grid(axis='y', alpha=.15)
ax[-1].set_xticks(range(5), ['UC','MC','Q','CM','UQ'])
f.savefig(p/'figures/sequential_counts.pdf')
