#!/usr/bin/env python3
"""Reoptimize elementary Raman SNR, G=1e-12, equal resonant pulses.

Numerically explores coherent, six-gate, Bloch--Messiah and R3-only Gaussian
states using microscopic output mean/variance consistently through fourth
order. Results are LOCAL candidates, not certified global optimizations.
Requires numpy/scipy and accompanying fourth_order_engine.py,
gaussian_architectures.py. Run: python reoptimize_fourth_order.py
"""
import csv,math
from pathlib import Path
import numpy as np
from scipy.optimize import minimize, differential_evolution
from fourth_order_engine import signal_variance,coherent
from gaussian_architectures import prepared_state
G=1e-12
DB=20/math.log(10)

def classical(N):
    """Allows seeds down to 1e-30 photons rather than an arbitrary seed floor."""
    bounds=[(1e-6,1-1e-6),(-30,math.log10(N))]
    def params(x):
        a=10**x[1]
        p=(N-a)*x[0]
        s=N-a-p
        return p,s,a
    def obj(x):
        y=signal_variance(coherent(*params(x)),G)
        return -y['snr']/G
    starts=[(2/3,-28),(2/3,-20),(2/3,-12),
            (2/3,math.log10(max(1e-30,4*G**2*(2*N/3)**2*(N/3)))),
            (.5,-8)]
    sols=[]
    for x in starts:
        fit=minimize(obj,x,bounds=bounds,method="Nelder-Mead",
                     options={"maxiter":240,"xatol":1e-8})
        sols.append(fit)
    best=min(sols,key=lambda r:r.fun)
    return params(best.x),signal_variance(coherent(*params(best.x)),G)

def optimize_gaussian(N,family,restarts=5,maxiter=130):
    """Local seeded searches. SLSQP can stop at suboptimal or nonconverged
    points; retain flags and rerun at increased restarts for final data."""
    rng=np.random.default_rng(211026+int(N)+{"six":1,"BM":3,"R3":5}[family])
    nr={"six":6,"BM":3,"R3":1}[family]
    no={"six":6,"BM":9,"R3":1}[family]
    cap=(20 if family!="BM" else 16)/DB
    bounds=[(0,cap)]*nr+([(-1.4,1.4)]*no if family=="BM"
            else [(-math.pi,math.pi)]*no)+[(1e-6,1-1e-6),
             (-30,math.log10(N))]+[(-math.pi,math.pi)]*2
    (cp,cs,ca),ref=classical(N)
    def objective(x):
        st=prepared_state(N,family,x)
        if st is None:return 1e3
        y=signal_variance(st,G)
        if y["variance"]<=0:return 1e3
        return -y["signal"]/np.sqrt(y["variance"])/G
    best=None
    for k in range(restarts):
        x=np.zeros(len(bounds))
        x[nr+no]=cp/max(N-ca,1e-30)
        x[nr+no+1]=math.log10(max(ca,1e-30))
        x[-2:]=[0,math.pi-1e-7]
        if k==1:
            x[3 if family=="six" else 0]=min(.35,cap)
        elif k>=2:
            x[:nr]=rng.uniform(0,min(.5,cap),nr)
            x[nr:nr+no]=rng.uniform(-.3,.3,no)
            x[nr+no]=rng.uniform(.25,.85)
            x[nr+no+1]=rng.uniform(-24,-9)
            x[-2:]=[rng.normal(0,.2),math.pi-rng.uniform(0,.4)]
        sol=minimize(objective,x,method="SLSQP",bounds=bounds,
                     options={"maxiter":maxiter,"ftol":1e-8,"eps":5e-6})
        state=prepared_state(N,family,sol.x)
        if state is None:continue
        y=signal_variance(state,G)
        if y["variance"]<=0 or y["signal"]<=0:continue
        if best is None or y["snr"]>best[1]["snr"]:best=(sol,y,state)
    if best is None:return {"N_total":N,"family":family,"error":"no positive-signal candidate"}
    sol,y,st=best
    return dict(N_total=N,family=family,SNR=y["snr"],
                SNR_classical=ref["snr"],eta=y["snr"]/ref["snr"],
                signal=y["signal"],variance=y["variance"],
                signal2=y["signal2"],signal4=y["signal4"],
                variance2=y["variance2"],variance4=y["variance4"],
                input_variance=y["input_variance"],
                squeezing_photons=np.trace(st[1]).real,
                coherent_seed_aS=abs(st[0][2])**2,
                squeezing_dB=";".join(f"{r*DB:.7g}" for r in sol.x[:nr]),
                converged=bool(sol.success),message=str(sol.message),
                evals=int(sol.nfev),local_starts=restarts,
                parameters=";".join(map(str,sol.x)))

def main():
    dest=Path(__file__).resolve().parent/"generated_fourth_order"
    dest.mkdir(exist_ok=True)
    rows=[]
    for N in (3,10,100,1000):
        for family in ("six","BM","R3"):
            result=optimize_gaussian(N,family,restarts=5,maxiter=130)
            print(N,family,result.get("eta"),result.get("converged"),flush=True)
            rows.append(result)
            with open(dest/"candidate_search.csv","w",newline="") as f:
                fields=sorted(set().union(*(set(r) for r in rows)))
                writer=csv.DictWriter(f,fieldnames=fields)
                writer.writeheader()
                writer.writerows(rows)
    classical_rows=[]
    for N in (3,10,100,1000,10000):
        (p,s,a),y=classical(N)
        classical_rows.append({"N_total":N,"n_p":p,"n_S":s,
                              "n_aS":a,"signal":y["signal"],
                              "variance":y["variance"],"SNR":y["snr"]})
    with open(dest/"classical_reference.csv","w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(classical_rows[0]))
        writer.writeheader()
        writer.writerows(classical_rows)
if __name__=="__main__":main()
