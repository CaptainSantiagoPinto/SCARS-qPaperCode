#!/usr/bin/env python3
"""Independent high-order common-envelope Raman convergence audit.
Exact integer nested commutators in four modes, vacuum projection, rational
Taylor coefficients and 70-digit Gaussian reconstruction and Wick averaging.
Run: python code/check_principal_high_order.py (requires mpmath).
Writes data/principal_high_order_convergence.csv.
Quantum parameters: matched_gate20_BM40_2026_10_23.csv, all five rows.
Coherent parameters: thesis heatmap_refined_coherent_reference_2026_10_22.csv
(N=10,100), absolute_snr_matched20dB_results.csv (N=1000,10000,100000;
these are alternative archived coherent vectors reproducing the reference
SNRs, not claimed identical to the original optimizer vectors).
All displacement seed coordinates are log10 of the coherent-budget fraction.
"""
import math, csv
from pathlib import Path
from fractions import Fraction
from collections import defaultdict
from functools import lru_cache
from itertools import product
import mpmath as mp
mp.mp.dps=70

def term(c=(),a=()):
    k=[0]*8
    for j in c:k[j]+=1
    for j in a:k[j+4]+=1
    return {tuple(k):1}

def add(*ops):
    z=defaultdict(int)
    for o in ops:
        for k,v in o.items():z[k]+=v
    return {k:v for k,v in z.items() if v}

def scale(o,s):return {k:v*s for k,v in o.items() if v*s}

@lru_cache(None)
def mulkey(u,v):
    ret=[]
    for ks in product(*(range(min(u[i+4],v[i])+1) for i in range(4))):
        w=tuple(u[i]+v[i]-ks[i%4] for i in range(8))
        c=math.prod(math.comb(u[i+4],k)*math.comb(v[i],k)*math.factorial(k) for i,k in enumerate(ks))
        ret.append((w,c))
    return ret

def mul(a,b):
    z=defaultdict(int)
    for u,c in a.items():
        for v,d in b.items():
            for w,k in mulkey(u,v):z[w]+=c*d*k
    return {k:v for k,v in z.items() if v}

H=add(term((1,3),(0,)),term((0,),(1,3)),term((0,3),(2,)),term((2,),(0,3)))
Na=term((2,),(2,));Na2=mul(Na,Na)

def series(o):
    out={}
    for k in range(9):
        if k%2==0:
            out[k]={t[:3]+t[4:7]:Fraction(c*(-1)**(k//2),math.factorial(k))
                    for t,c in o.items() if t[3]==t[7]==0}
        if k<8:o=add(mul(H,o),scale(mul(o,H),-1))
    return out
A,B=series(Na),series(Na2)

DATA="""10|12.110295033770862;3.768754079888301;6.4021088115704385;0.0;2.891182315497541e-07;5.656593677585511e-07;0.17796165504320297;-0.09267853404633661;0.03970749294209314;-2.687985902763592;-2.816760600222311;-2.967997842356584;0.6904804912350984;-17.99999999927634;0.06653334113405401;2.264761323988715|0.6666666615280084;-12.16983959961452;1.685605883121373;1.4559867708312195|2.434314502548928e-11|7.626225769259152e-11
100|19.9999999999;5.363902886433689;8.699528113919541;1.6728536343353833e-07;8.71435936566703e-05;0.00016941004340865698;0.014076621589188099;0.050241328007626825;0.03636524806079034;-3.0761659572066407;3.1080650165863597;-3.110601600922188;0.6874682117514268;-9.41478555575841;0.02691809649659939;3.1181667978407095|0.6666654901747213;-10.973948979032873;3.141592653589793;9.640488816800256e-09|7.697915390404654e-10|2.304628388141656e-09
1000|19.999999999943476;9.31040491988711;18.30110793259898;3.0724818357120146e-05;4.727187344797539e-05;0.001039145902093525;-0.005852585511833076;0.42529223836484764;0.21345129992741857;2.6045477580327465;-2.068963862199886;3.091555419512965;0.7353801178271854;-8.160158536788348;0.2213403040056562;2.9103434686645517|0.6666626709200845;-9.956223151090661;-1.2240672007949112;-1.9175253551769336|2.4342336582347203e-08|6.808878578675705e-08
10000|19.999999999900886;19.999999999900886;19.999999999900886;10.08369638252294;9.911536905430691e-11;0.0018043042362556783;-0.0001887370713699831;0.01599673038154079;0.007885193055175021;3.1253018273139426;-3.1402093556619475;3.141324392442607;0.6196843893796109;-1.44835246525269;0.00809383526174609;3.133446793319783|0.6666537929020007;-8.9546013471533;-0.2951588904574892;-2.846434036725638|7.697114843962646e-07|1.9563237095578095e-06
100000|19.999999999945462;19.999999999945462;19.999999999945462;12.916503378822002;0.0001096312890256414;9.007939619428764e-05;-1.672914873319372e-05;0.01822337665221561;0.009019503239431252;3.1224425758427103;-3.1408897191368883;3.1409026211968767;0.6108766177659375;-1.715528689138832;0.009471997687036287;3.13201780789376|0.6666261254281959;-7.954635663524503;0.7217559255320048;2.4198367353813706|2.4334338389835803e-05|6.886303173536388e-05"""

def state(N,x,quantum):
    U=mp.eye(3);V=mp.zeros(3)
    if quantum:
        for j,ms in [(3,(2,)),(4,(0,2)),(5,(1,2)),(2,(0,1)),(0,(0,)),(1,(1,))]:
            r=x[j]*mp.log(10)/20;c=mp.cosh(r);t=mp.sinh(r)*mp.exp(1j*x[j+6])
            u=mp.eye(3);v=mp.zeros(3)
            for k in ms:u[k,k]=c
            if len(ms)==1:v[ms[0],ms[0]]=t
            else:v[ms[0],ms[1]]=v[ms[1],ms[0]]=t
            U,V=U*u+V*v.conjugate(),U*v+V*u.conjugate()
    n=V.conjugate()*V.T;m=U*V.T
    C=N-sum(n[i,i].real for i in range(3))
    f,lg,ps,pa=x[-4:];fa=mp.power(10,lg)
    alpha=[mp.sqrt(C*(1-fa)*f),mp.sqrt(C*(1-fa)*(1-f))*mp.exp(1j*ps),mp.sqrt(C*fa)*mp.exp(1j*pa)]
    return alpha,n,m

def evaluate(st,G):
    alpha,n,m=st;mean=[z.conjugate() for z in alpha]+alpha
    cov=mp.zeros(6)
    for i in range(3):
        for j in range(3):
            cov[i,j]=m[i,j].conjugate();cov[i+3,j+3]=m[i,j]
            cov[i,j+3]=n[i,j];cov[i+3,j]=n[j,i]
    @lru_cache(None)
    def wick(k):
        if not any(k):return mp.mpf(1)
        i=next(j for j in range(6) if k[j]);r=list(k);r[i]-=1
        z=mean[i]*wick(tuple(r))
        for j,t in enumerate(r):
            if t:
                rr=r.copy();rr[j]-=1;z+=t*cov[i,j]*wick(tuple(rr))
        return z
    def avg(o):
        return mp.re(mp.fsum(mp.mpf(c.numerator)/c.denominator*wick(k) for k,c in o.items()))
    a={k:avg(o) for k,o in A.items()};b={k:avg(o) for k,o in B.items()}
    v={k:b[k]-mp.fsum(a[j]*a[k-j] for j in range(0,k+1,2)) for k in a}
    ss={k:mp.fsum((2*G)**(j//2)*a[j] for j in range(2,k+1,2)) for k in (2,4,6,8)}
    vv={k:mp.fsum((2*G)**(j//2)*v[j] for j in range(0,k+1,2)) for k in (2,4,6,8)}
    snr={k:ss[k]/mp.sqrt(vv[k]) if vv[k]>0 else mp.nan for k in ss}
    return {**{f'S{k}':ss[k] for k in ss},**{f'V{k}':vv[k] for k in vv},
            **{f'R{k}':snr[k] for k in snr},
            **{f'd{n}{k}':abs(d[k]/d[k-2]-1) for n,d in [('S',ss),('V',vv),('R',snr)] for k in (4,6,8)}}

def main():
    rows=[]
    for line in DATA.splitlines():
        N,q,c,cr,qr=line.split('|');N=int(N)
        for family,x,ref in [('C',c,cr),('Q',q,qr)]:
            st=state(N,list(map(mp.mpf,x.split(';'))),family=='Q')
            for G in ['1e-12','1e-11','1e-10','1e-9']:
                r=evaluate(st,mp.mpf(G))
                assert all(r[k]>0 for k in ['S2','S4','S6','S8','V2','V4','V6','V8'])
                r['archive_R4_rel']=abs(r['R4']/mp.mpf(ref)-1) if G=='1e-12' else mp.nan
                if G=='1e-12':assert r['archive_R4_rel']<mp.mpf('1e-11')
                rows.append(dict(N=N,family=family,G=G,parameters=x,**{k:mp.nstr(v,25) for k,v in r.items()}))
                if G=='1e-12':print(N,family,*(f'{k}={mp.nstr(r[k],9)}' for k in ['R2','R4','R6','dS6','dV6','dR6','dR8','archive_R4_rel']))
    path=Path(__file__).resolve().parents[1]/'data'/'principal_high_order_convergence.csv'
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)

if __name__=='__main__':main()
