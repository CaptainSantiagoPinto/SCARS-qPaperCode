#!/usr/bin/env python3
"""Exact four-mode Fock validation of microscopic fourth-order mean & variance.
Run from this directory; requires numpy and scipy.
Residual should scale as r^6 on halving elementary integrated vertex r.
"""
import math
import numpy as np
from scipy.sparse import csr_matrix,identity,kron
from scipy.sparse.linalg import expm_multiply
from fourth_order_engine import coherent,signal_variance

D=(9,9,9,6)
def annih(n):return csr_matrix(np.diag(np.sqrt(np.arange(1,n)),1).astype(complex))
def mode(j):
    z=None
    for k,n in enumerate(D):
        a=annih(n) if j==k else identity(n,format="csr",dtype=complex)
        z=a if z is None else kron(z,a,format="csr")
    return z
p,s,a,b=[mode(j) for j in range(4)]
N=a.conjugate().T@a
H=b.conjugate().T@(s.conjugate().T@p+p.conjugate().T@a)+b@(p.conjugate().T@s+a.conjugate().T@p)
def fock_coherent(alpha,n):
    v=np.array([alpha**k/math.sqrt(math.factorial(k)) for k in range(n)],complex)
    return v/np.linalg.norm(v)

for np_,ns,na in ((.3,.5,0.),(.35,.5,.25)):
    alpha=[math.sqrt(np_),math.sqrt(ns),-math.sqrt(na),0.]
    psi=fock_coherent(alpha[0],D[0])
    for v,n in zip(alpha[1:],D[1:]):
        psi=np.kron(psi,fock_coherent(v,n))
    mean0=np.vdot(psi,N@psi).real
    residuals=[]
    for r in (.18,.09,.045):
        final=expm_multiply(-1j*r*H,psi)
        mean=np.vdot(final,N@final).real
        variance=np.vdot(final,N@N@final).real-mean**2
        y=signal_variance(coherent(np_,ns,na),r*r/2)
        dm=mean-mean0-y["signal"]
        dv=variance-y["variance"]
        residuals.append((abs(dm),abs(dv)))
        print((np_,ns,na),"r=",r,"mean residual=",dm,"variance residual=",dv)
    print("Error decrease on r halving:",[(residuals[i][j]/residuals[i+1][j]) if residuals[i+1][j] else float("nan") for j in (0,1) for i in (0,1)])
