#!/usr/bin/env python3
"""Verify the saved 16 dB Raman candidates; not a global-optimum certificate."""
import csv
import math
from pathlib import Path
import numpy as np
import fourth_order_engine as eng
from gaussian_architectures import six_squeezer_state, bm_state

DB=20/math.log(10)
CAP=16/DB
CSV=Path(__file__).with_name("matched_16dB_revalidated_2026_10_22.csv")
eng.ALL_KEYS=sorted(set(eng.ALL_KEYS).union(eng.A))

def prepared(N,family,x):
    nr,no=(6,6) if family=="six" else (3,9)
    r=np.clip(np.asarray(x[:nr]),0,CAP)
    ph=np.asarray(x[nr:nr+no])
    fp=float(np.clip(x[nr+no],1e-5,1-1e-5))
    fa=float(10**np.clip(x[nr+no+1],-30,0))
    if family=="six":
        for _ in range(3):
            n,m=six_squeezer_state(r,ph)
            eff=np.arcsinh(np.sqrt(max(0.,np.linalg.eigvalsh(n).max().real)))
            if eff<CAP-1e-12:break
            r=r*(CAP-1e-6)/eff
    else:
        n,m=bm_state(r,ph)
    sq=float(np.trace(n).real)
    if sq>N*(1-1e-7):
        for _ in range(7):
            r=r*min(.98,np.sqrt(N*(1-1e-7)/sq))
            n,m=(six_squeezer_state(r,ph) if family=="six" else bm_state(r,ph))
            sq=float(np.trace(n).real)
            if sq<N*(1-1e-7):break
    assert 0<=sq<N
    c=N-sq
    a=np.array([np.sqrt(c*(1-fa)*fp),
                np.sqrt(c*(1-fa)*(1-fp))*np.exp(1j*x[-2]),
                np.sqrt(c*fa)*np.exp(1j*x[-1])])
    return (a,n,m),r

def recheck(row,family):
    N=int(row["N_total"])
    x=np.array([float(t) for t in row[family+"_x"].split(";")])
    st,r=prepared(N,family,x)
    G=float(row["G_eff"])
    out=eng.signal_variance(st,G)
    mom=eng.gauss_moments(st)
    Lambda=2*G*sum(c*mom[k] for k,c in eng.A.items()).real
    n=st[1]
    cap=DB*np.arcsinh(np.sqrt(max(0.,np.linalg.eigvalsh(n).max().real)))
    assert cap<=16.00005
    assert math.isclose(sum(abs(st[0])**2)+np.trace(n).real,N,rel_tol=5e-11)
    if family=="six":
        assert max(r*DB)<=16.00005
        for i,k in enumerate(("six_Rp","six_RS","six_RpS","six_RaS","six_RpaS","six_RSaS")):
            assert math.isclose(r[i]*DB,float(row[k]),rel_tol=1e-6,abs_tol=2e-6)
    for key,value in (("SNR",out["snr"]),("eta",out["snr"]/float(row["coherent_SNR"])),("Lambda",Lambda)):
        expected=float(row[family+"_"+key])
        assert math.isclose(value,expected,rel_tol=1e-6,abs_tol=1e-16),(N,family,key,value,expected)
    return out["snr"]/float(row["coherent_SNR"]),cap

def main():
    with CSV.open(newline="") as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==5
    for row in rows:
        N=int(row["N_total"])
        six,cap6=recheck(row,"six")
        bm,capbm=recheck(row,"BM")
        assert bm+1e-7>=six
        print(f"N={N:6d}: six eta={six:.6f}, BM eta={bm:.6f}, caps={cap6:.5f}/{capbm:.5f} dB")
    print("PASS: 5 photon budgets; photon numbers, squeezing caps, Raman SNR and Lambda")

if __name__=="__main__":
    main()
