#!/usr/bin/env python3
"""Raman number-operator series through epsilon^8, vibrational vacuum.

Identical resonant pulse; F=a_S^dag a_p+a_p^dag a_aS; G=epsilon^2/2.
Uses EXACT rational normal-order coefficients and high-precision Gaussian Wick
contractions for N_aS and N_aS^2. No photon Fock cutoff. Does not prove
operator-norm convergence or include finite-T2 vibrational bath dynamics.

Dependencies: numpy, mpmath; accepts the (alpha,n,m) states returned by
gaussian_architectures.prepared_state or fourth_order_engine.coherent.
"""
import math
from fractions import Fraction
from functools import lru_cache
from collections import defaultdict
import mpmath as mp

ZERO=(0,)*6

def term(creators=(),annihilators=()):
    k=[0]*6
    for j in creators:k[j]+=1
    for j in annihilators:k[j+3]+=1
    return {tuple(k):1}

def add(*ops):
    z=defaultdict(int)
    for op in ops:
        for key,c in op.items():z[key]+=c
    return {k:c for k,c in z.items() if c}

def scale(op,c):
    return {k:c*v for k,v in op.items() if c*v}

def dagger(op):
    return {key[3:]+key[:3]:c for key,c in op.items()}

def multiply(a,b):
    result=defaultdict(int)
    for u,c in a.items():
        for v,d in b.items():
            for i in range(min(u[3],v[0])+1):
                for j in range(min(u[4],v[1])+1):
                    for k in range(min(u[5],v[2])+1):
                        w=list(u);factor=c*d
                        for mode,t in enumerate((i,j,k)):
                            w[mode]+=v[mode]-t
                            w[mode+3]+=v[mode+3]-t
                            factor*=math.comb(u[mode+3],t)*math.comb(v[mode],t)*math.factorial(t)
                        result[tuple(w)]+=factor
    return {k:c for k,c in result.items() if c}

F=add(term((1,),(0,)),term((0,),(2,)))
FD=dagger(F)
Na=term((2,),(2,))
Na2=multiply(Na,Na)

@lru_cache(None)
def observable_coefficients(max_order=8):
    """Kraus expansion using B[k,m]=<m|V**k|0>/sqrt(m!)."""
    B={(0,0):term()}
    for k in range(1,max_order+1):
        for m in range(k%2,k+1,2):
            parts=[]
            if (k-1,m-1) in B:parts.append(multiply(F,B[k-1,m-1]))
            if (k-1,m+1) in B:parts.append(scale(multiply(FD,B[k-1,m+1]),m+1))
            B[k,m]=add(*parts)
    def observable(X):
        coeffs={}
        for order in range(0,max_order+1,2):
            out=defaultdict(Fraction)
            for k in range(order+1):
                l=order-k
                for m in range(min(k,l)+1):
                    if (k,m) not in B or (l,m) not in B:continue
                    parity=(l-k)//2
                    sign=1 if parity%2==0 else -1
                    factor=Fraction(sign*math.factorial(m),math.factorial(k)*math.factorial(l))
                    p=multiply(dagger(B[l,m]),multiply(X,B[k,m]))
                    for key,c in p.items():out[key]+=factor*c
            coeffs[order]={k:c for k,c in out.items() if c}
        return coeffs
    return observable(Na),observable(Na2)

def _mp(z):
    return mp.mpc(str(z.real),str(z.imag))

def moments(state,needed):
    alpha,n,m=state
    means=[_mp(z).conjugate() for z in alpha]+[_mp(z) for z in alpha]
    cov=[[mp.mpc(0) for _ in range(6)] for _ in range(6)]
    for i in range(3):
        for j in range(3):
            cov[i][j]=_mp(m[i,j]).conjugate()
            cov[i+3][j+3]=_mp(m[i,j])
            cov[i][j+3]=_mp(n[i,j])
            cov[i+3][j]=_mp(n[j,i])
    @lru_cache(None)
    def wick(k):
        if not any(k):return mp.mpc(1)
        i=next(j for j in range(6) if k[j])
        rest=list(k);rest[i]-=1
        z=means[i]*wick(tuple(rest))
        for j,count in enumerate(rest):
            if count:
                q=rest.copy();q[j]-=1
                z+=count*cov[i][j]*wick(tuple(q))
        return z
    return {k:wick(k) for k in needed}

def evaluate(state,G="1e-12",dps=70):
    """Return order-2,4,6,8 mean changes, variance coefficients and SNRs."""
    mp.mp.dps=dps
    n,n2=observable_coefficients(8)
    keys=set().union(*(set(z) for z in list(n.values())+list(n2.values())))
    z=moments(state,keys)
    def average(op):
        return mp.re(mp.fsum([(mp.mpf(c.numerator)/c.denominator)*z[key]
                              for key,c in op.items()]))
    a={k:average(x) for k,x in n.items()}
    b={k:average(x) for k,x in n2.items()}
    v={0:b[0]-a[0]*a[0]}
    for k in (2,4,6,8):
        v[k]=b[k]-mp.fsum([a[j]*a[k-j] for j in range(0,k+1,2)])
    r2=2*mp.mpf(str(G))
    signal_terms={k:r2**(k//2)*a[k] for k in (2,4,6,8)}
    variance_terms={0:v[0],**{k:r2**(k//2)*v[k] for k in (2,4,6,8)}}
    s4=signal_terms[2]+signal_terms[4]
    s6=s4+signal_terms[6]
    s8=s6+signal_terms[8]
    vv4=sum(variance_terms[k] for k in (0,2,4))
    vv6=vv4+variance_terms[6]
    vv8=vv6+variance_terms[8]
    return dict(signal_coefficients=signal_terms,variance_coefficients=variance_terms,
                S4=s4,S6=s6,S8=s8,V4=vv4,V6=vv6,V8=vv8,
                snr4=s4/mp.sqrt(vv4),snr6=s6/mp.sqrt(vv6),snr8=s8/mp.sqrt(vv8),
                relative_sixth_signal=signal_terms[6]/s4,
                relative_sixth_variance=variance_terms[6]/vv4,
                relative_sixth_snr=mp.expm1(mp.log1p(signal_terms[6]/s4)
                                            -mp.log1p(variance_terms[6]/vv4)/2))

if __name__=="__main__":
    from fourth_order_engine import coherent,signal_variance
    from gaussian_architectures import prepared_state
    for Ntotal,seed in [(100,1.06182907283772e-9),(10000,1.1103130352348331e-5),
                        (100000,1.11e-3),(1000000,.1108)]:
        state=coherent(2*(Ntotal-seed)/3,(Ntotal-seed)/3,seed)
        t=evaluate(state)
        old=signal_variance(state)
        assert mp.almosteq(t["S4"],old["signal"],rel_eps=mp.mpf("1e-8"))
        print("coherent",Ntotal,"SNR4",mp.nstr(t["snr4"],9),
              "dSNR6/SNR4",mp.nstr(t["relative_sixth_snr"],5))
    # Reconstruct published high-photon sample states from parameter archive.
    archive={
      10000:("BM",[1.0879178014,1.8420680744,0.073203637156,-1.0882071574,
        0.42939761158,-1.0892679317,0.56139074091,-0.92994810047,
        1.2795639567,0.16785366462,-1.0811072515,-0.096588027557,
        0.61095819708,2.2376021952,1.2838021998,1.8577686367]),
      100000:("R3",[1.4763207353,2.979042241,0.6108329738,3.2459279554,
        0.081283021287,3.0603168769]),
      1000000:("R3",[1.8610485533,2.3088299375,0.6108212631,4.2476999974,
        0.41637473986,2.7252112377])
    }
    for Ntotal,(family,x) in archive.items():
        state=prepared_state(Ntotal,family,x)
        t=evaluate(state)
        print(family,Ntotal,"SNR4",mp.nstr(t["snr4"],9),
              "dSNR6/SNR4",mp.nstr(t["relative_sixth_snr"],5),
              "eighth/signal4",mp.nstr(t["signal_coefficients"][8]/t["S4"],5))
