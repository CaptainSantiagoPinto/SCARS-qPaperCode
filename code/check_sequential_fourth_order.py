#!/usr/bin/env python3
"""Check every fourth-order sequential mean coefficient in vacuum sectors."""
import numpy as np, math
max_error=0.
for n in range(2,8):
    for k in range(-n,n+1):
        states=[(p,s,a,b) for p in range(n+1) for s in range(n-p+1) for a in [n-p-s] for b in [k+s-a] if b>=0]
        idx={q:i for i,q in enumerate(states)}
        ini=[i for i,q in enumerate(states) if q[3]==0]
        if not ini: continue
        P=np.zeros((len(states),len(states))); R=P.copy(); F=P.copy()
        for j,(p,s,a,b) in enumerate(states):
            if p:
                i=idx.get((p-1,s+1,a,b+1))
                if i is not None: P[i,j]=P[j,i]=np.sqrt(p*(s+1)*(b+1))
            if p and b:
                i=idx.get((p-1,s,a+1,b-1))
                if i is not None: R[i,j]=R[j,i]=-np.sqrt(p*(a+1)*b)
            if p>=2:
                i=idx.get((p-2,s+1,a+1,b))
                if i is not None: F[i,j]=np.sqrt(p*(p-1)*(s+1)*(a+1))
        def ad(X,A,j):
            for _ in range(j): A=X@A-A@X
            return A
        p,s,a,b=(np.diag(np.array(states)[:,i]) for i in range(4)); I=np.eye(len(states))
        h=F@a-(p+I)@F; j31=F@(p-4*s-8*I)
        expected={(0,4):(p+I)@a@(p-a+2*I)/3,(1,3):2/3*(h+h.T),(2,2):p@(p-I)@(s+I),(3,1):(j31+j31.T)/6,(4,0):np.zeros_like(P)}
        for (j,l),E in expected.items():
            actual=ad(P,ad(R,a,l),j)/math.factorial(j)/math.factorial(l)
            error=np.max(abs((actual-E)[np.ix_(ini,ini)]))
            max_error=max(max_error,error)
assert max_error<1e-10
print('PASS all fourth-order coefficients; max absolute error',max_error)
