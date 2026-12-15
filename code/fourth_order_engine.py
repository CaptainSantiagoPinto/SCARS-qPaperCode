#!/usr/bin/env python3
"""Elementary Raman fourth-order mean/variance for identical resonant pulses.

Initially vacuum vibration. No vibrational dephasing during the pulse.
The normalized pulse integral is one, K=1/2, and r²=2G.
The optical generator is F=a_S^dag a_p+a_p^dag a_aS and
H/hbar=b^dag F+b F^dag. Optical moments use ordered Gaussian Wick
contractions after exact normal ordering. Not a finite-T2 calculation.
"""
import math
from functools import lru_cache
import numpy as np

ZERO=(0,0,0,0,0,0)
def term(creators=(),annih=(),weight=1.):
    k=[0]*6
    for i in creators:k[i]+=1
    for i in annih:k[3+i]+=1
    return {tuple(k):complex(weight)}
def plus(*ops):
    z={}
    for p in ops:
        for k,v in p.items():z[k]=z.get(k,0)+v
    return {k:v for k,v in z.items() if abs(v)>1e-13}
def scale(a,c):return {k:v*c for k,v in a.items() if abs(v*c)>1e-14}
def dagger(a):return {tuple(k[3:]+k[:3]):v.conjugate() for k,v in a.items()}
def mul(a,b):
    z={}
    for u,c in a.items():
        for v,d in b.items():
            for k0 in range(min(u[3],v[0])+1):
              for k1 in range(min(u[4],v[1])+1):
                for k2 in range(min(u[5],v[2])+1):
                    ks=(k0,k1,k2)
                    w=list(u)
                    for i,k in enumerate(ks):
                        w[i]+=v[i]-k
                        w[i+3]+=v[i+3]-k
                    coeff=c*d
                    for i,k in enumerate(ks):
                        coeff*=math.comb(u[i+3],k)*math.comb(v[i],k)*math.factorial(k)
                    w=tuple(w)
                    z[w]=z.get(w,0)+coeff
    return {k:v for k,v in z.items() if abs(v)>1e-11}

F=plus(term((1,),(0,)),term((0,),(2,)))
FD=dagger(F)
N=term((2,),(2,))
N2=mul(N,N)
A=mul(FD,F)
B=plus(mul(F,mul(FD,F)),scale(mul(FD,mul(F,F)),2))
C=plus(mul(FD,mul(F,mul(FD,F))),scale(mul(FD,mul(FD,mul(F,F))),2))
FF=mul(F,F)
FFd=dagger(FF)

def order_2(X):
    return plus(mul(FD,mul(X,F)),scale(mul(A,X),-.5),
                scale(mul(X,A),-.5))
def order_4(X):
    return plus(scale(mul(dagger(C),X),1/24),
                scale(mul(X,C),1/24),scale(mul(A,mul(X,A)),1/4),
                scale(mul(dagger(B),mul(X,F)),-1/6),
                scale(mul(FD,mul(X,B)),-1/6),
                scale(mul(FFd,mul(X,FF)),1/2))
N_2=order_2(N)
N_4=order_4(N)
N2_2=order_2(N2)
N2_4=order_4(N2)
OPS=[N,N2,N_2,N2_2,N_4,N2_4]
ALL_KEYS=sorted(set().union(*(set(o) for o in OPS)))

def gauss_moments(state):
    alpha,n,m=state
    means=np.r_[alpha.conj(),alpha]
    cov=np.zeros((6,6),complex)
    cov[:3,:3]=m.conj()
    cov[3:,3:]=m
    cov[:3,3:]=n
    cov[3:,:3]=n.T
    @lru_cache(None)
    def go(z):
        if not any(z):return 1.+0j
        i=next(i for i,a in enumerate(z) if a)
        w=list(z)
        w[i]-=1
        ans=means[i]*go(tuple(w))
        for j,count in enumerate(w):
            if count:
                s=w.copy()
                s[j]-=1
                ans+=count*cov[i,j]*go(tuple(s))
        return ans
    return {k:go(k) for k in ALL_KEYS}

def signal_variance(state,G=1e-12,order=4):
    """Output mean change and variance consistently through elementary O(r^4)."""
    r2=2*G
    r4=r2*r2
    moments=gauss_moments(state)
    a,b,c,d,e,f=[sum(coeff*moments[k] for k,coeff in op.items()).real
                 for op in OPS]
    signal=r2*c+(r4*e if order==4 else 0.)
    variance=b-a*a+r2*(d-2*a*c)
    if order==4:variance+=r4*(f-2*a*e-c*c)
    return dict(signal=signal,variance=variance,
                snr=signal/math.sqrt(variance) if variance>0 and signal>0 else 0.,
                input_variance=b-a*a,signal2=r2*c,signal4=r4*e,
                variance2=r2*(d-2*a*c),variance4=r4*(f-2*a*e-c*c))

def coherent(n_p,n_s,n_a,phase=math.pi):
    alpha=np.array([np.sqrt(n_p),np.sqrt(n_s),
                    np.sqrt(n_a)*np.exp(1j*phase)])
    z=np.zeros((3,3),complex)
    return alpha,z,z.copy()

def selfcheck():
    assert abs(len(ALL_KEYS)-31)==0
    for p,s in [(1.5,1.),(6.,3.)]:
        y=signal_variance(coherent(p,s,0),1e-8)
        assert np.isclose(y["signal"],1e-16*p*p*(s+1),rtol=1e-11)
        assert np.isclose(y["variance"],y["signal"],rtol=1e-11)
    y=signal_variance(coherent(6,3,.1),1e-9)
    predicted=2e-9*(6*np.sqrt(3*.1)-7*.1)
    assert abs(y["signal2"]-predicted)<1e-16
    print("PASS: fourth-order unseeded CARS and coherent second-order limit")

if __name__=="__main__":
    selfcheck()
    print("Normal-ordered polynomial sizes:",[len(z) for z in OPS])

