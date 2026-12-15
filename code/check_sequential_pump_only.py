#!/usr/bin/env python3
"""Fixed-budget pump-only coherent counterexample for the sequential SCARS model.
Initial Stokes, anti-Stokes and vibrational modes are vacuum.
Optical number n and b = s-a are conserved. Detector loss is binomial.
Run: python code/check_sequential_pump_only.py
"""
import math
import numpy as np
from scipy.linalg import expm

def evaluate(cut, nbar=0.2176893, u=0.05, v=0.005, eta=0.8):
    mu = m2 = 0.0
    for n in range(cut+1):
        states = [(p,s,a,b) for p in range(n+1)
                  for s in range(n-p+1) for a in [n-p-s]
                  for b in [s-a] if b>=0]
        index = {q:i for i,q in enumerate(states)}
        xp = np.zeros((len(states),len(states)))
        xr = xp.copy()
        for j,(p,s,a,b) in enumerate(states):
            if p:
                k = index.get((p-1,s+1,a,b+1))
                if k is not None:
                    xp[k,j] = xp[j,k] = np.sqrt(p*(s+1)*(b+1))
            if p and b:
                k = index.get((p-1,s,a+1,b-1))
                if k is not None:
                    xr[k,j] = xr[j,k] = np.sqrt(p*(a+1)*b)
        initial = np.zeros(len(states))
        initial[index[(n,0,0,0)]] = 1
        prob = abs(expm(1j*v*xr) @ expm(-1j*u*xp) @ initial)**2
        counts = np.array([q[2] for q in states])
        w = np.exp(-nbar)*nbar**n/math.factorial(n)
        mu += w*np.dot(prob, counts)
        m2 += w*np.dot(prob, counts**2)
    detected = eta*mu
    variance = eta**2*(m2-mu**2)+eta*(1-eta)*mu
    # Vacuum reference contributes no variance or mean.
    return detected, variance, detected/np.sqrt(variance)

if __name__ == "__main__":
    print("optical cutoff, detected mean, pair variance, pair SNR")
    for cutoff in (7,9,11):
        print(cutoff, *evaluate(cutoff))
