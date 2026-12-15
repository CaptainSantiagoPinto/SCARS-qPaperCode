#!/usr/bin/env python3
"""Independent exploratory Bloch-Messiah local searches at elementary Raman O(g^2).
Run in same directory as elementary_raman_pilot.py. Requires numpy/scipy.
NOT final/global optima; unseeded CARS fourth-order signal omitted.
"""
import csv
import math
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize
from elementary_raman_pilot import output, optimize_classical

G=1e-12
SEED_FLOOR=1e-4
RMAX=16*math.log(10)/20

def gaussian_from_params(x,Ntot):
    """16 variables: 9 generators for W in U(3), 3 squeezers, 2 modal
    allocation fractions, 2 relative displacement phases."""
    H=np.zeros((3,3),complex)
    H[np.diag_indices(3)]=x[:3]
    for k,(i,j) in enumerate([(0,1),(0,2),(1,2)]):
        H[i,j]=x[3+2*k]+1j*x[4+2*k]
        H[j,i]=H[i,j].conjugate()
    W=expm(1j*H)
    r=x[9:12]
    squeeze_photons=np.sum(np.sinh(r)**2)
    remaining=Ntot-squeeze_photons
    if remaining<SEED_FLOOR: return None
    free=remaining-SEED_FLOOR
    np_=free*x[12]
    ns=(free-np_)*x[13]
    na=SEED_FLOOR+(free-np_)*(1-x[13])
    alpha=np.array([np.sqrt(np_),np.sqrt(ns)*np.exp(1j*x[14]),
                    np.sqrt(na)*np.exp(1j*x[15])])
    U=W@np.diag(np.cosh(r))
    V=W@np.diag(np.sinh(r))
    normal=V.conjugate()@V.T
    anomalous=U@V.T
    return alpha,normal,anomalous

def run_local_starts(Ntot,restarts=3,maxiter=85):
    alloc,ref=optimize_classical(Ntot,G,SEED_FLOOR)
    rng=np.random.default_rng(10421)
    bounds=[(-1.5,1.5)]*9+[(0,RMAX)]*3+[(1e-6,1-1e-6)]*2+[(-math.pi,math.pi)]*2
    def objective(x):
        state=gaussian_from_params(x,Ntot)
        if state is None: return 1e5
        return -output(state,G)["snr"]/G
    trials=[]
    for k in range(restarts):
        x=np.zeros(16)
        x[12]=alloc[0]/(Ntot-SEED_FLOOR)
        x[13]=alloc[1]/(Ntot-SEED_FLOOR-alloc[0])
        x[14]=0.;x[15]=math.pi
        if k==1:
            x[9:12]=[.1,.25,.08]
            x[:9]=rng.normal(0,.15,9)
        if k==2:
            x[9:12]=[.25,.05,.4]
            x[:9]=rng.normal(0,.25,9)
        fit=minimize(objective,x,method="SLSQP",bounds=bounds,
                     options={"maxiter":maxiter,"ftol":1e-7})
        y=output(gaussian_from_params(fit.x,Ntot),G)
        print(f"N={Ntot}, start={k}, eta={y['snr']/ref['snr']:.6g}, "
              f"success={fit.success}, evals={fit.nfev}",flush=True)
        trials.append((y["snr"],fit.x,fit.success,fit.nfev))
    snr,x,success,nfev=max(trials,key=lambda z:z[0])
    y=output(gaussian_from_params(x,Ntot),G)
    return {"N_total":Ntot,"SNR_BM":snr,"SNR_coherent":ref["snr"],
            "eta_snr":snr/ref["snr"],"signal_BM":y["signal"],
            "variance_BM":y["V_out"],
            "R1_dB":x[9]*20/math.log(10),
            "R2_dB":x[10]*20/math.log(10),
            "R3_dB":x[11]*20/math.log(10),
            "converged":success,"objective_evaluations":nfev,
            "n_restarts":restarts,
            "seed_floor":SEED_FLOOR}

def main():
    rows=[run_local_starts(n) for n in [3,10,100]]
    out=Path(__file__).resolve().parent/"generated"
    out.mkdir(exist_ok=True)
    with open(out/"bm_second_order_exploratory.csv","w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)
    print(rows)

if __name__=="__main__":
    main()
