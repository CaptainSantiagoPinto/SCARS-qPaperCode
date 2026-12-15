#!/usr/bin/env python3
"""Weak-pair ablation of the five archived common-envelope states."""
import numpy as np
import pandas as pd
from scipy.optimize import minimize, minimize_scalar
from pathlib import Path
from gaussian_architectures import six_squeezer_state
from fourth_order_engine import signal_variance

def audit(row):
    N=row.N_total; G=row.G_eff; ref=row.coherent_SNR
    x=np.fromstring(row.six_phase_and_coherent_vector,sep=';')
    r=x[:6]*np.log(10)/20; phi=x[6:12]; f=x[12]; fa=10**x[13]
    n,m=six_squeezer_state(r,phi); C=N-n.trace().real
    phase=np.array([0,x[14],x[15]])
    a=np.sqrt(C*np.array([f*(1-fa),(1-f)*(1-fa),fa]))*np.exp(1j*phase)
    full=signal_variance((a,n,m),G)
    assert np.isclose(full['snr'],row.six_SNR,rtol=1e-8,atol=0)
    r[4:6]=0; nn,mm=six_squeezer_state(r,phi)
    C2=N-nn.trace().real; occ=abs(a)**2+n.diagonal().real
    matched=occ-nn.diagonal().real
    if min(matched)<-1e-9: raise ValueError('Matched population control infeasible')
    aa=np.sqrt(np.maximum(matched,0))*np.exp(1j*phase)
    off=signal_variance((aa,nn,mm),G)
    def evaluate(z):
        f,lg,ps,pa=z; fa=10**lg
        av=np.sqrt(C2*np.array([f*(1-fa),(1-f)*(1-fa),fa]))*np.exp(1j*np.array([0,ps,pa]))
        return signal_variance((av,nn,mm),G)
    best=off['snr']; bestx=None
    def obj(z): return -evaluate(z)['snr']/ref
    rng=np.random.default_rng(815)
    starts=[x[12:], [f,-18,phase[1],phase[2]], [.67,-18,0,np.pi], [.67,-8,0,np.pi], [.67,-2,0,np.pi]]
    starts += [[rng.uniform(.15,.9),rng.uniform(-14,-.1),rng.uniform(-np.pi,np.pi),rng.uniform(-np.pi,np.pi)] for _ in range(15)]
    for z in starts:
        opt=minimize(obj,z,method='L-BFGS-B',bounds=[(0,1),(-22,0),(-2*np.pi,2*np.pi),(-2*np.pi,2*np.pi)],options={'maxiter':400,'ftol':1e-13,'gtol':1e-8})
        snr=evaluate(opt.x)['snr']
        if snr>best: best=snr; bestx=opt.x
    def zero(f):
        av=np.sqrt(C2*np.array([f,1-f,0]))*np.exp(1j*phase)
        return signal_variance((av,nn,mm),G)['snr']
    opt=minimize_scalar(lambda f:-zero(f)/ref,bounds=(0,1),method='bounded')
    for z in [0.,1.,opt.x]:
        if zero(z)>best: best=zero(z); bestx=np.array([z,-np.inf,phase[1],phase[2]])
    return dict(N=int(N),full=full['snr']/ref,off_matched=off['snr']/ref,off_refit=best/ref,incident_aS=occ[2],full_signal=full['signal'],off_signal=off['signal'],full_variance=full['variance'],off_variance=off['variance'],refit_vector=';'.join(map(str,bestx)) if bestx is not None else 'matched')

if __name__=='__main__':
    data=Path(__file__).resolve().parents[1]/'data'
    rows=pd.read_csv(data/'matched_gate20_BM40_2026_10_23.csv')
    out=pd.DataFrame([audit(row) for row in rows.itertuples(index=False)])
    out.to_csv(data/'archived_weak_gate_ablation.csv',index=False)
    print(out.to_string(index=False))
