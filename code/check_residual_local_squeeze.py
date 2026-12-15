#!/usr/bin/env python3
"""Extra archived-state control: remove ALL anti-Stokes gates and its seed."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from gaussian_architectures import six_squeezer_state
from fourth_order_engine import signal_variance
data=Path(__file__).resolve().parents[1]/'data'
rows=[]
for row in pd.read_csv(data/'matched_gate20_BM40_2026_10_23.csv').itertuples():
    if row.N_total>1000: continue
    x=np.fromstring(row.six_phase_and_coherent_vector,sep=';')
    r=x[:6]*np.log(10)/20; phi=x[6:12]
    residual=np.sinh(r[3])**2
    r[3:]=0
    n,m=six_squeezer_state(r,phi)
    C=row.N_total-n.trace().real
    def evaluate(f):
        a=np.array([np.sqrt(C*f),np.sqrt(C*(1-f))*np.exp(1j*x[14]),0])
        return signal_variance((a,n,m),row.G_eff)['snr']/row.coherent_SNR
    fit=minimize_scalar(lambda f:-evaluate(f),bounds=(0,1),method='bounded')
    best=max(evaluate(0),evaluate(1),-fit.fun)
    rows.append(dict(N=int(row.N_total),residual_local_photons=residual,unseeded_enhancement=best))
out=pd.DataFrame(rows)
out.to_csv(data/'residual_local_squeeze_control.csv',index=False)
print(out.to_string(index=False))
