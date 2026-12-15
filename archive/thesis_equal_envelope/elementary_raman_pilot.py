#!/usr/bin/env python3
"""Reproducible equal-pulse elementary Raman pilot (NOT the final optimized plots).
Requirements: numpy scipy matplotlib. Run: python elementary_raman_pilot.py
Works at second order in the microscopic Raman vertices with b initially in vacuum.
It does not model the fourth-order unseeded CARS signal, nor certify global optima.
"""
import csv
import math
from functools import lru_cache
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from scipy.special import erfcx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

Nw=((2,1),(2,0))
Dw=((2,1),(2,0),(0,1),(0,0))
Ow=((2,1),(1,1),(0,0),(0,0))
Odw=((0,1),(0,1),(1,0),(2,0))

def kernel(sigma_over_T2=0.0, sigma_detuning=0.0):
    """Normalized Gaussian f: K=(1/2)*erfcx(sigma/T2+i*sigma*Delta).
    The resonant optical beating cancels the Omega_R carrier phase.
    """
    return .5 * erfcx(sigma_over_T2+1j*sigma_detuning)

def coherent(np_, ns, na):
    alpha=np.array([np.sqrt(np_),np.sqrt(ns),-np.sqrt(na)],dtype=complex)
    return alpha,np.zeros((3,3),complex),np.zeros((3,3),complex)

def twin(np_,ns,na,r):
    alpha,N,M=coherent(np_,ns,na)
    N[1,1]=N[2,2]=np.sinh(r)**2
    M[1,2]=M[2,1]=-np.sinh(r)*np.cosh(r)
    return alpha,N,M

def moment(state, word):
    alpha,N,M=state
    @lru_cache(None)
    def evaluate(w):
        if not w: return 1+0j
        (i,dag),tail=w[0],w[1:]
        val=(alpha[i].conjugate() if dag else alpha[i])*evaluate(tail)
        for k,(j,d2) in enumerate(tail):
            if dag and d2: pair=M[i,j].conjugate()
            elif not dag and not d2: pair=M[i,j]
            elif dag: pair=N[i,j]
            else: pair=(i==j)+N[j,i]
            val+=pair*evaluate(tail[:k]+tail[k+1:])
        return val
    return evaluate(tuple(word))

def output(state,G=1e-12,sigma_T2=0.0,detuning=0.0):
    """S and Var(N_out) to second order from the vacuum-phonon reduced map.
    Set r_S=r_aS=sqrt(2G); G_forward=K*r_S*r_aS, K=1/2 on resonance.
    Drift terms: -2Re(K)r² [N_a N_p+N_a]-K r² O-K* r² O†.
    Variance: V_in+2Cov_sym(N,drift)+2Re(K)r² <D>.
    """
    K=kernel(sigma_T2,detuning); r2=2*G
    m=lambda w:moment(state,w)
    mu=m(Nw).real
    Vin=max(0.0,(m(Nw+Nw).real-mu**2))
    D=m(Dw)+m(Nw)
    coeffs=[(-2*K.real*r2,Dw),(-2*K.real*r2,Nw),
            (-K*r2,Ow),(-K.conjugate()*r2,Odw)]
    S=sum(c*m(w) for c,w in coeffs).real
    cov=sum(c*(.5*(m(Nw+w)+m(w+Nw))-mu*m(w)) for c,w in coeffs)
    variance=Vin+2*cov.real+(2*K.real*r2*D).real
    snr=S/math.sqrt(variance) if S>0 and variance>0 else 0.0
    return {"signal":S,"V_in":Vin,"V_out":variance,"snr":snr}

def checks():
    assert abs(kernel()-.5)<1e-13
    for p,s,a in [(2.,3.,.3),(60.,20.,5.),(10.,0.,.1)]:
        v=output(coherent(p,s,a),1e-9)
        expected=2e-9*(p*math.sqrt(s*a)-(p+1)*a)
        assert abs(v["signal"]-expected)<1e-11
        assert abs(v["V_in"]-a)<1e-8
        assert abs(v["V_out"]-(a+expected))<1e-7
    v=output(coherent(10,5,0))
    assert abs(v["signal"])<1e-18 and abs(v["V_out"])<1e-15

def optimize_classical(n,G,seed_floor):
    """Illustrative positive-gain coherent benchmark; use seeded domain."""
    def alloc(x):
        a=seed_floor+(n-seed_floor)*x[1]
        p=(n-a)*x[0]
        return p,n-a-p,a
    def objective(x):
        p,s,a=alloc(x)
        S=2*G*(p*math.sqrt(s*a)-(p+1)*a)
        return -S/math.sqrt(a+S)/G if S>0 and a+S>0 else 0.
    candidates=[]
    for start in [(2/3,0.),(.5,.15),(.8,.005),(.65,.02)]:
        fit=minimize(objective,start,method="SLSQP",
                     bounds=[(1e-5,1-1e-5),(0.,1-1e-5)],
                     options={"maxiter":200,"ftol":1e-11})
        candidates.append((objective(fit.x),fit.x))
    # Include a known near-boundary candidate to avoid scale-dependent stalls.
    candidate=np.array([2/3,0.])
    candidates.append((objective(candidate),candidate))
    _,x=min(candidates,key=lambda z:z[0])
    p,s,a=alloc(x)
    return (p,s,a),output(coherent(p,s,a),G)

def save_csv(file,rows):
    with open(file,"w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)

def main():
    checks()
    G=1e-12
    seed_floor=1e-4
    out=Path(__file__).resolve().parent/"generated"
    out.mkdir(exist_ok=True)
    basic=[];curves=[]
    for n in [3.,10.,100.,1000.]:
        alloc,ref=optimize_classical(n,G,seed_floor)
        basic.append({"N_total":n,"n_p":alloc[0],"n_S":alloc[1],
                      "n_aS":alloc[2],"SNR":ref["snr"],"signal":ref["signal"],
                      "V_out":ref["V_out"],"seed_floor":seed_floor})
        for R in np.linspace(0,5.5,23):
            r=R*math.log(10)/20
            nsq=math.sinh(r)**2
            if 2*nsq>=n: continue
            coherent_budget=n-2*nsq
            p,s,a=coherent_budget*np.array(alloc)/n
            a=max(seed_floor,a);s=coherent_budget-p-a
            q=output(twin(p,s,a,r),G)
            matched=output(coherent(p,s+nsq,a+nsq),G)
            curves.append({"N_total":n,"R_dB":R,"signal_q":q["signal"],
                           "variance_q":q["V_out"],"SNR_q":q["snr"],
                           "signal_matched_coherent":matched["signal"],
                           "SNR_classical_optimized":ref["snr"],
                           "eta_signal_signed":q["signal"]/matched["signal"]
                           if abs(matched["signal"])>1e-25 else np.nan,
                           "eta_SNR":q["snr"]/ref["snr"]})
    save_csv(out/"classical_baseline.csv",basic)
    save_csv(out/"twin_mode_pilot.csv",curves)
    for key,ylabel,title,file in [
        ("eta_signal_signed","Signed quantum / modal-matched coherent signal",
         "Elementary Raman second-order: matched modal occupation",
         "matched_modal_signal_pilot.png"),
        ("eta_SNR","SNR quantum / optimized coherent",
         "Elementary Raman second-order: finite-seed pilot, NOT optimum",
         "twin_mode_snr_pilot.png")]:
        fig,ax=plt.subplots(figsize=(7,4.5))
        for n in [3.,10.,100.,1000.]:
            rr=[v for v in curves if v["N_total"]==n]
            ax.plot([v["R_dB"] for v in rr],[v[key] for v in rr],label=f"N={n:g}")
        ax.axhline(1,color="gray",lw=.8)
        ax.set(xlabel="Two-mode squeezing (dB)",ylabel=ylabel,title=title)
        ax.legend();fig.tight_layout();fig.savefig(out/file,dpi=160);plt.close(fig)
    print("Checks passed; wrote",out)
    print(*basic,sep="\n")

if __name__=="__main__":
    main()
