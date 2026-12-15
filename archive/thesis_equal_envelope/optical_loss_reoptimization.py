#!/usr/bin/env python3
"""Exploratory loss-aware elementary Raman Gaussian reoptimization.

Run from this directory with numpy/scipy installed:
    python optical_loss_reoptimization.py

Requires fourth_order_engine.py and gaussian_architectures.py. Gaussian
photon-number moments include the complete microscopic interaction-induced
noise through fourth order in the *elementary* integrated Raman vertices.

Assumptions: identical resonant normalized pulses, vibrational vacuum,
negligible dephasing during the pulse, G=r_vertex^2/2 = 10^-12.
Optical vacuum loss is before the Raman region; detector loss is after.
Same SOURCE photon budget and loss channels for quantum and coherent input.
This is neither a finite-T2 calculation nor a global-optimality certificate.
"""
import math
import csv
import ast
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
from fourth_order_engine import coherent, signal_variance
from gaussian_architectures import bm_state

G = 1e-12
DB = 20 / math.log(10)
OUT = Path(__file__).parent / "generated_loss"
OUT.mkdir(exist_ok=True)

# Converged lossless local candidates used as continuation seeds.
INITIAL = {
 (10000,"BM"):np.array([
  1.08791780145, 1.84206807440, 0.07320363716,
  -1.08820715741, 0.42939761158, -1.08926793172,
  0.56139074091, -0.92994810047, 1.27956395674,
  0.16785366462, -1.08110725151, -0.09658802756,
  0.61095819708, 2.23760219523, 1.28380219976, 1.85776863667
 ]),
 (100000,"R3"):np.array([
  1.47632073530, 2.97904224100, 0.61083297380, 3.24592795539,
  0.08128302129, 3.06031687686
 ]),
 (1000000,"R3"):np.array([
  1.86104855329, 2.30882993749, 0.61082126310, 4.24769999738,
  0.41637473986, 2.72521123766
 ])}

def state_from_params(N, family, x):
    if family == "BM":
        r, h = x[:3], x[3:12]
        n,m = bm_state(r,h)
        j=12
    elif family == "R3":
        r,phi=x[:2]; j=2
        n=np.zeros((3,3),complex)
        m=np.zeros((3,3),complex)
        n[2,2]=math.sinh(r)**2
        m[2,2]=np.exp(1j*phi)*math.sinh(r)*math.cosh(r)
    else:
        raise ValueError(family)
    remaining=N-np.trace(n).real-10**x[j+1]
    if remaining<=0: return None
    p=remaining*x[j]
    s=remaining-p
    a=10**x[j+1]
    alpha=np.array([np.sqrt(p),np.sqrt(s)*np.exp(1j*x[j+2]),
                    np.sqrt(a)*np.exp(1j*x[j+3])])
    return alpha,n,m

def preparation_loss(state, eta_p, eta_s, eta_a):
    """Independent pure-vacuum beam splitters for the optical input modes."""
    alpha,n,m=state
    u=np.sqrt(np.array([eta_p,eta_s,eta_a]))
    factor=np.outer(u,u)
    return alpha*u, n*factor, m*factor

def measured_snr(state, preparation_eta=1., detector_eta=1.):
    """Background assumed calibrated without uncertainty. Binomial detector
    variance includes η(1−η)×total output mean, not only Raman signal."""
    st=preparation_loss(state,*([preparation_eta]*3))
    z=signal_variance(st,G)
    input_as=abs(st[0][2])**2+st[1][2,2].real
    mean_out=input_as+z["signal"]
    s_det=detector_eta*z["signal"]
    v_det=detector_eta**2*z["variance"] + detector_eta*(1-detector_eta)*mean_out
    return s_det / np.sqrt(v_det) if v_det>0 and s_det>0 else 0.

def classical_reference(N, prep_eta, det_eta):
    """Independent coherent reference optimization under same SOURCE budget."""
    def val(x):
        a=min(N,10**x[1])
        p=(N-a)*x[0]
        return measured_snr(coherent(p,N-a-p,a),prep_eta,det_eta)
    b=[(1e-5,1-1e-5),(-30,math.log10(N))]
    starts=[(.66667,math.log10(max(1e-30,1.1e-13*N*N))),
            (.66667,-30),(.66667,-15),(.6,-6)]
    result=[]
    for start in starts:
        f=minimize(lambda x:-val(x),start,method="Nelder-Mead",bounds=b,
                   options={"maxiter":160,"xatol":2e-7})
        result.append((val(f.x),f.x))
    return max(result,key=lambda r:r[0])

def quantum_bounds(N, fam):
    if fam=="BM":
        return [(0,16/DB)]*3+[(-1.4,1.4)]*9 + \
               [(1e-5,1-1e-5),(-30,math.log10(N))] + [(-math.pi,math.pi)]*2
    return [(0,20/DB),(-math.pi,math.pi),
            (1e-5,1-1e-5),(-30,math.log10(N))] + [(-math.pi,math.pi)]*2

def quantum_reopt(N, fam, prep_eta, det_eta, initial):
    reference,_=classical_reference(N,prep_eta,det_eta)
    def score(x):
        state=state_from_params(N,fam,x)
        if state is None:return 0.
        return measured_snr(state,prep_eta,det_eta)
    b=quantum_bounds(N,fam)
    starts=[initial.copy(),INITIAL[N,fam].copy()]
    fit_results=[]
    for start in starts:
        fit=minimize(lambda x:-score(x)/reference,start,
                     method="SLSQP",bounds=b,
                     options={"maxiter":170,"ftol":1e-11,"eps":2e-6})
        fit_results.append((score(fit.x),fit))
    snr,fit=max(fit_results,key=lambda z:z[0])
    return {"N_total":N,"family":fam,"preparation_eta":prep_eta,
      "detection_eta":det_eta,"quantum_snr":snr,
      "coherent_optimized_snr":reference,"enhancement":snr/reference,
      "seed_fraction":10**fit.x[13]/N if fam=="BM" else 10**fit.x[3]/N,
      "converged":fit.success,"candidate_parameters":repr(fit.x.tolist())}

def checks():
    # Coherent Poisson statistics are invariant under binomial thinning.
    # For uniform loss and identical coherent input, independently reducing
    # input amplitudes is mathematically equivalent to applying input loss.
    a=coherent(12,4,1)
    z=preparation_loss(a,.8,.6,.7)
    assert np.isclose(abs(z[0][0])**2,9.6)
    assert np.isclose(abs(z[0][1])**2,2.4)
    assert np.isclose(abs(z[0][2])**2,.7)
    assert np.allclose(z[1],0)
    assert np.allclose(z[2],0)

def main():
    checks()
    rows=[]
    for (N,fam),guess in INITIAL.items():
        for eta in (1.,.9,.8,.5):
            result=quantum_reopt(N,fam,eta,eta,guess)
            print(N,fam,eta,result["seed_fraction"],
                  result["enhancement"],result["converged"],flush=True)
            rows.append(result)
            guess=np.array(ast.literal_eval(result["candidate_parameters"]))
            with open(OUT/"optical_loss_candidates.csv","w",newline="") as f:
                writer=csv.DictWriter(f,fieldnames=list(rows[0]))
                writer.writeheader();writer.writerows(rows)

if __name__=="__main__":
    main()
