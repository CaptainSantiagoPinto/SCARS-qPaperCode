#!/usr/bin/env python3
"""Run additional high-photon searches and fixed-seed sensitivity profiles.

This reruns local searches rather than guaranteeing the CSV candidates already
archived in this study: local SLSQP solutions depend on seeds and tolerances.
The model is the identical-pulse, vacuum-vibration, negligible-T2-dephasing
microscopic fourth-order mean AND output-variance implementation.
"""
import csv
import math
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from fourth_order_engine import signal_variance, coherent
from gaussian_architectures import prepared_state
from reoptimize_fourth_order import classical

G=1e-12
DB=20/math.log(10)
DIR=Path(__file__).parent/"generated_high_photon"
DIR.mkdir(exist_ok=True)
families=("six","BM","R3")
Nvalues=(10_000,100_000,1_000_000)

def sizes(family):
    return {"six":(6,6),"BM":(3,9),"R3":(1,1)}[family]

def box(N,family,seed=None):
    nr,no=sizes(family)
    cap=math.log(10) if family!="BM" else 16/DB
    b=[(0,cap)]*nr+([(-math.pi,math.pi)]*no if family!="BM"
                    else [(-1.4,1.4)]*no)
    b+=[(1e-5,1-1e-5),(-30,math.log10(N))]+[(-math.pi,math.pi)]*2
    if seed is not None:
        b[nr+no+1]=(math.log10(seed),math.log10(seed))
    return b

def score(N,family,x):
    st=prepared_state(N,family,x)
    if st is None:return None
    z=signal_variance(st,G)
    if z["variance"]<=0:return None
    return z,st

def run_search(N,family,reference,allocation,fixed_seed=None,
               warm=None,restarts=6,maxiter=180):
    rng=np.random.default_rng(20261021+int(N)+len(family))
    b=box(N,family,fixed_seed)
    nr,no=sizes(family)
    best=None
    def objective(x):
        v=score(N,family,x)
        if v is None:return 100.
        z,_=v
        return -z["signal"]/math.sqrt(z["variance"])/reference
    for k in range(restarts):
        x=np.array([(lo+hi)/2 for lo,hi in b])
        x[:nr+no]=0
        x[nr+no]=allocation[0]/(N-allocation[2])
        x[nr+no+1]=math.log10(max(allocation[2],1e-30))
        x[-2:]=[0,math.pi-1e-6]
        if warm is not None and k%3==0:x=warm.copy()
        if k>=1 and not (warm is not None and k%3==0):
            x[:nr]=rng.uniform(0,min(.9,b[0][1]),nr)
            x[nr:nr+no]=rng.uniform(-.4,.4,no)
            x[nr+no]=rng.uniform(.3,.8)
            x[nr+no+1]=rng.uniform(-12,math.log10(max(N*.02,1.)))
        if fixed_seed is not None:x[nr+no+1]=math.log10(fixed_seed)
        x=np.array([np.clip(v,lo,hi) for v,(lo,hi) in zip(x,b)])
        fit=minimize(objective,x,bounds=b,method="SLSQP",
                     options={"maxiter":maxiter,"ftol":3e-9,"eps":2e-5})
        result=score(N,family,fit.x)
        if result is None:continue
        z,st=result
        if z["signal"]<=0:continue
        if best is None or z["snr"]>best["snr"]:
            best=dict(snr=float(z["snr"]),eta=float(z["snr"]/reference),
                      signal=float(z["signal"]),variance=float(z["variance"]),
                      seed_coherent=float(abs(st[0][2])**2),
                      seed_total=float(abs(st[0][2])**2+st[1][2,2].real),
                      converged=bool(fit.success),x=fit.x.copy())
    return best

def write_csv(name,rows):
    if not rows:return
    cols=[k for k in rows[0] if k!="x"]
    with open(DIR/name,"w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=cols);w.writeheader()
        for r in rows:w.writerow({k:v for k,v in r.items() if k!="x"})
    with open(DIR/(name+".parameters.txt"),"w") as f:
        for r in rows:f.write(str({k:(v.tolist() if isinstance(v,np.ndarray) else v) for k,v in r.items()})+"\n")

def main():
    arches=[];seeds=[]
    for N in Nvalues:
        alloc,ref=classical(N)
        print("coherent",N,ref["snr"],alloc,flush=True)
        sampled=[]
        for family in families:
            z=run_search(N,family,ref["snr"],alloc)
            if z is None:continue
            row=dict(N=N,family=family,**z)
            arches.append(row);sampled.append(row)
            print("architecture",N,family,z["eta"],z["converged"],flush=True)
            write_csv("architecture_candidates.csv",arches)
        if not sampled:continue
        best=max(sampled,key=lambda r:r["snr"])
        for seed in sorted(set((.01,.1,1,10,100,1000,best["seed_coherent"],
                                .03*N,.1*N,.3*N))):
            if seed>=N/2:continue
            family=best["family"]
            x=best["x"].copy()
            nr,no=sizes(family);x[nr+no+1]=math.log10(seed)
            fixed=score(N,family,x)
            fixed_snr=fixed[0]["snr"] if fixed is not None else 0.
            z=run_search(N,family,ref["snr"],alloc,fixed_seed=seed,
                         warm=best["x"],restarts=4)
            seeds.append(dict(N=N,family=family,seed=seed,
                snr_unconstrained=best["snr"],snr_fixed=fixed_snr,
                snr_reoptimized=(z["snr"] if z else float("nan")),
                retained_fixed=fixed_snr/best["snr"],
                retained_reoptimized=(z["snr"]/best["snr"] if z else float("nan")),
                converged=(z["converged"] if z else False)))
            write_csv("seed_cost.csv",seeds)
            print("seed",N,seed,seeds[-1]["retained_reoptimized"],flush=True)

if __name__=="__main__":main()
