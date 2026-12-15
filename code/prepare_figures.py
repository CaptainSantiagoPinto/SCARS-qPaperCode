from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[1]
plt.rcParams.update({'font.family':'serif','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'savefig.bbox':'tight','pdf.fonttype':42})
d=pd.read_csv(root/'data/matched_gate20_BM40_2026_10_23.csv'); a=pd.read_csv(root/'data/antiStokes_only_20dB_reference.csv')
fig,ax=plt.subplots(1,2,figsize=(6.8,2.55),layout='constrained')
ax[0].semilogx(d.N_total,d.six_eta,'o-',color='#174f78',label='Six-gate candidate')
ax[0].semilogx(a.N_total,a.R3_eta,'s--',color='#b56a24',label='Anti-Stokes squeezing only')
ax[0].set(xlabel=r'Total mean photons $N_{\rm tot}$',ylabel=r'SNR / coherent SNR',ylim=(.8,3.5)); ax[0].legend(fontsize=7,loc='upper right')
ax[1].semilogx(d.N_total,d.six_eta/a.R3_eta,'o-',color='#174f78'); ax[1].axhline(1,color='gray',ls=':');ax[1].set(xlabel=r'Total mean photons $N_{\rm tot}$',ylabel='Six-gate / anti-Stokes-only SNR',ylim=(.8,3.5))
for label,x in zip(['(a)','(b)'],ax):x.text(.02,.96,label,transform=x.transAxes,va='top');x.grid(alpha=.15)
fig.savefig(root/'figures/gain_comparison.pdf');plt.close(fig)
fig,ax=plt.subplots(1,2,figsize=(6.8,2.6),layout='constrained')
for col,label,color in [('six_SNR','Six-gate','#174f78'),('coherent_SNR','Coherent','#b56a24')]:
 ax[0].loglog(d.N_total,d[col],'o-',label=label,color=color)
 ax[1].loglog(d.N_total,1/(8e7*d[col]**2),'o-',label=label,color=color)
ax[0].set(xlabel=r'$N_{\rm tot}$',ylabel='Single-shot SNR');ax[0].legend()
ax[1].set(xlabel=r'$N_{\rm tot}$',ylabel='Time to SNR = 1 (s)')
for label,x in zip(['(a)','(b)'],ax):x.text(.02,.96,label,transform=x.transAxes,va='top');x.grid(alpha=.15)
fig.savefig(root/'figures/absolute_snr.pdf');plt.close(fig)
fig,ax=plt.subplots(1,2,figsize=(6.8,2.6),layout='constrained')
for N,x in zip([100,10000],ax):
 l=pd.read_csv(root/f'data/integration_time_vs_loss_N{N}_20dB.csv')
 x.semilogy(l.loss_dB,l.t_years_six,'o-',label='Fixed six-gate',color='#174f78'); x.semilogy(l.loss_dB,l.t_years_coherent,'s--',label='Reoptimized coherent',color='#b56a24')
 x.set(xlabel='Loss per stage (dB)',ylabel='Time to SNR = 3 (years)',title=rf'$N_{{\rm tot}}={N}$');x.grid(alpha=.15)
ax[0].legend(fontsize=7)
fig.savefig(root/'figures/loss_times.pdf');plt.close(fig)
# Re-evaluate the saved candidate parameters, without optimization.
from fourth_order_engine import signal_variance
from gaussian_architectures import six_squeezer_state
rows=[]
for _,row in d.iterrows():
 x=np.array([float(v) for v in row.six_phase_and_coherent_vector.split(';')]);x[:6]*=np.log(10)/20
 n,m=six_squeezer_state(x[:6],x[6:12])
 coherent_budget=row.N_total-np.trace(n).real
 fa=10**x[13];fp=x[12]
 alpha=np.sqrt(coherent_budget*np.array([fp*(1-fa),(1-fp)*(1-fa),fa]))*np.exp(1j*np.array([0,x[14],x[15]]))
 state=(alpha,n,m);v=signal_variance(state)
 rows.append({'N_total':row.N_total,'saved_SNR':row.six_SNR,'reevaluated_SNR':v['snr'],'relative_difference':v['snr']/row.six_SNR-1,'reconstructed_photons':sum(abs(state[0])**2)+np.trace(state[1]).real})
pd.DataFrame(rows).to_csv(root/'data/recheck_saved_candidates.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False))
