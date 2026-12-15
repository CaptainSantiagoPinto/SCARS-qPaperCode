import sys,numpy as np,pandas as pd
from pathlib import Path
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'code'))
from gaussian_architectures import six_squeezer_state
from fourth_order_engine import signal_variance
rows=[]
for _,row in pd.read_csv(root/'data/matched_gate20_BM40_2026_10_23.csv').iterrows():
 x=np.array(list(map(float,row.six_phase_and_coherent_vector.split(';'))));r=x[:6]*np.log(10)/20
 n,m=six_squeezer_state(r,x[6:12]);c=row.N_total-np.trace(n).real;fp=x[12];fa=10**x[13]
 alpha=np.sqrt(c*np.array([fp*(1-fa),(1-fp)*(1-fa),fa]))*np.exp(1j*np.array([0,x[14],x[15]]))
 out=signal_variance((alpha,n,m));record={'N':row.N_total,'coherent_budget':c,'fa':fa,'seed_photons':c*fa}
 for key,saved in [('signal',row.six_signal),('variance',row.six_variance),('snr',row.six_SNR)]:record.update({key:out[key],key+'_relerr':out[key]/saved-1})
 rows.append(record)
print(pd.DataFrame(rows).to_string(index=False));pd.DataFrame(rows).to_csv(root/'data/correct_fraction_recheck.csv',index=False)
