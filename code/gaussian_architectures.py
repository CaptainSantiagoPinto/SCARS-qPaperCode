#!/usr/bin/env python3
"""Three-mode Gaussian architectures for microscopic Raman SNR calculations.

Equal-envelope state order (operators act right-to-left):
  D S_aS S_paS S_SaS S_pS S_p S_S |000>
Corresponding doubled Heisenberg matrix product:
  T_aS T_paS T_SaS T_pS T_p T_S
This is the order used by six_squeezer_state below.
"""
import math
import numpy as np
from scipy.linalg import expm

def six_squeezer_state(r, phi):
    """Physical-mode N=<da† da>, M=<da da> for fixed-order six-gate circuit.
    r and phi are [p,S,pS,aS,paS,SaS] in that parameter order.
    """
    U=np.eye(3,dtype=complex)
    V=np.zeros((3,3),complex)
    # Reproduce the original fixed-order Heisenberg substitution exactly.
    # Old MGQS/scars_gaussian.py composes each transform on the RIGHT.
    modes=[(2,),(0,2),(1,2),(0,1),(0,),(1,)]
    for index,modeset in enumerate(modes):
        j=[3,4,5,2,0,1][index]
        rr=r[j]
        cc=np.cosh(rr)
        ss=np.sinh(rr)*np.exp(1j*phi[j])
        u=np.eye(3,dtype=complex)
        v=np.zeros((3,3),complex)
        for k in modeset:
            u[k,k]=cc
        if len(modeset)==1:
            v[modeset[0],modeset[0]]=ss
        else:
            i,k=modeset
            v[i,k]=v[k,i]=ss
        U,V=U@u+V@v.conjugate(),U@v+V@u.conjugate()
    return V.conjugate()@V.T,U@V.T

def bm_state(r,h):
    """Bloch--Messiah with a 9-real-parameter Hermitian generator for U(3)."""
    H=np.zeros((3,3),complex)
    H[np.diag_indices(3)]=h[:3]
    for k,(i,j) in enumerate([(0,1),(0,2),(1,2)]):
        H[i,j]=h[3+2*k]+1j*h[4+2*k]
        H[j,i]=H[i,j].conjugate()
    W=expm(1j*H)
    U=W@np.diag(np.cosh(r))
    V=W@np.diag(np.sinh(r))
    return V.conjugate()@V.T,U@V.T

def prepared_state(Ntotal,family,x):
    """x=[squeeze r..., six phase angles OR nine W parameters,
    pump fraction, log10(coherent aS photons), two optical phases].
    Returns a physical pure-Gaussian state or None when budget is violated.
    """
    nr=6 if family=="six" else (3 if family=="BM" else 1)
    nparams=6 if family=="six" else (9 if family=="BM" else 1)
    r=np.asarray(x[:nr])
    theta=np.asarray(x[nr:nr+nparams])
    frac=x[nr+nparams]
    a_coh=10**x[nr+nparams+1]
    ph=x[-2:]
    if family=="six":n,m=six_squeezer_state(r,theta)
    elif family=="BM":n,m=bm_state(r,theta)
    elif family=="R3":
        n=np.zeros((3,3),complex)
        m=np.zeros((3,3),complex)
        n[2,2]=np.sinh(r[0])**2
        m[2,2]=np.exp(1j*theta[0])*np.sinh(r[0])*np.cosh(r[0])
    else:raise ValueError(family)
    squeezing_photons=float(np.trace(n).real)
    remaining=Ntotal-squeezing_photons-a_coh
    if remaining<0:return None
    alpha=np.array([np.sqrt(remaining*frac),
                    np.sqrt(remaining*(1-frac))*np.exp(1j*ph[0]),
                    np.sqrt(a_coh)*np.exp(1j*ph[1])])
    return alpha,n,m

def squeezing_photons(state):
    return float(np.trace(state[1]).real)

