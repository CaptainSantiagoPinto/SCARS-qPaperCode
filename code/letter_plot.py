from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(__file__).resolve().parents[1]; d=pd.read_csv(p/'data/matched_gate20_BM40_2026_10_23.csv')
plt.rcParams.update({'font.family':'serif','font.size':9,'pdf.fonttype':42})
f,a=plt.subplots(figsize=(3.35,2.4),layout='constrained')
a.loglog(d.N_total,d.six_SNR,'o-',color='#174f78',label='Six-gate candidate');a.loglog(d.N_total,d.coherent_SNR,'s--',color='#b56a24',label='Coherent reference');a.set(xlabel=r'$N_{\rm tot}$',ylabel='Single-shot SNR');a.legend(fontsize=8);a.spines[['top','right']].set_visible(False);a.grid(alpha=.15);f.savefig(p/'figures/letter_absolute.pdf')
