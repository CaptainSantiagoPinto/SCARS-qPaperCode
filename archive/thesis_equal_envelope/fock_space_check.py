#!/usr/bin/env python3
"""Independent exact closed-system short-pulse Fock check for the O(r^2) Raman map.
Run alongside elementary_raman_pilot.py. Requires numpy and scipy.
On resonance with T2 >> pulse duration, U=exp[-i r(b†F0+bF0†)]
where F0 = a_S† a_p + a_p† a_aS. The O(r^2) microscopic
Gaussian formula must differ from the exact output only by O(r^4).
"""
import math
import numpy as np
from scipy.sparse import csr_matrix, identity, kron
from scipy.sparse.linalg import expm_multiply
from elementary_raman_pilot import output, coherent

CUT,BCUT=9,4
dims=(CUT,CUT,CUT,BCUT)

def eye(n): return identity(n,format="csr",dtype=complex)
def annihilator(n):
    return csr_matrix(np.diag(np.sqrt(np.arange(1,n)),1).astype(complex))
def mode_op(j):
    z=None
    for i,n in enumerate(dims):
        a=annihilator(n) if i==j else eye(n)
        z=a if z is None else kron(z,a,format="csr")
    return z
def coherent_fock(alpha,cut):
    v=np.array([alpha**k/math.sqrt(math.factorial(k)) for k in range(cut)],complex)
    v*=math.exp(-abs(alpha)**2/2)
    return v/np.linalg.norm(v)

p,s,a,b=[mode_op(i) for i in range(4)]
N=a.conjugate().T@a
H=b.conjugate().T@(s.conjugate().T@p+p.conjugate().T@a)+b@(p.conjugate().T@s+a.conjugate().T@p)

for np_,ns,na in [(0.35,0.5,0.25),(0.7,0.25,0.15)]:
    alpha=[math.sqrt(np_),math.sqrt(ns),-math.sqrt(na),0.]
    psi=coherent_fock(alpha[0],CUT)
    for v,n in zip(alpha[1:],dims[1:]):
        psi=np.kron(psi,coherent_fock(v,n))
    before=np.vdot(psi,N@psi).real
    for r in [0.025,0.0125]:
        final=expm_multiply(-1j*r*H,psi)
        mean=np.vdot(final,N@final).real
        variance=np.vdot(final,N@N@final).real-mean**2
        perturbative=output(coherent(np_,ns,na),G=r*r/2)
        print(np_,ns,na,r,
              "mean_error",float(mean-before-perturbative["signal"]),
              "variance_error",float(variance-perturbative["V_out"]))
# Halving r reduces each remainder by approximately 16, consistent with O(r^4).
