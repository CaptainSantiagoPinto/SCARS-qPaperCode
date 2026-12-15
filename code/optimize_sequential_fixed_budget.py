#!/usr/bin/env python3
"""Exact sequential SCARS fixed-budget searches.
Requires numpy and scipy. Run from any directory. Local searches use
a total optical cutoff of 8; verify/refine at cutoffs 12,16,20,24.
The pure Gaussian input has Bargmann matrix B and displacement alpha.
The conserved optical photon number and b-s+a permit exact sectors.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.linalg import expm
from scipy.optimize import minimize, minimize_scalar
from scipy.sparse import coo_matrix
import json
from pathlib import Path

N=.2176893;u=.05;v=.005;eta=.8
class Engine:
 def __init__(self,cut):
  self.ns=ns=np.array([(p,s,n-p-s) for n in range(cut+1) for p in range(n+1) for s in range(n-p+1)]);look={tuple(q):i for i,q in enumerate(ns)}
  self.par=[];self.prev=[];self.ix=[];self.a=ns[:,2].astype(float)
  for q in ns[1:]:
   i=np.flatnonzero(q)[0];t=q.copy();t[i]-=1;self.ix.append(i);self.par.append(look[tuple(t)]);self.prev.append([(j,look[tuple(t-np.eye(3,dtype=int)[j])],np.sqrt(t[j])) for j in np.flatnonzero(t)])
  self.blocks=[]
  for n in range(cut+1):
   for k in range(-n,n+1):
    st=[(p,s,a,b) for p in range(n+1) for s in range(n-p+1) for a in [n-p-s] for b in [k+s-a] if b>=0];idx={q:i for i,q in enumerate(st)};ini=[i for i,q in enumerate(st) if q[3]==0]
    if not ini:continue
    xp=np.zeros((len(st),len(st)));xr=xp.copy()
    for j,(p,s,a,b) in enumerate(st):
     if p:
      i=idx.get((p-1,s+1,a,b+1))
      if i is not None:xp[i,j]=xp[j,i]=np.sqrt(p*(s+1)*(b+1))
     if p and b:
      i=idx.get((p-1,s,a+1,b-1))
      if i is not None:xr[i,j]=xr[j,i]=np.sqrt(p*(a+1)*b)
    E=(expm(1j*v*xr)@expm(-1j*u*xp))[:,ini];a=np.array([q[2] for q in st]);ai=a[ini];D=E.conj().T@(a[:,None]*E)-np.diag(ai);D2=E.conj().T@((a*a)[:,None]*E)-np.diag(ai*ai);ids=[look[st[i][:3]] for i in ini]
    self.blocks.append((ids,D,D2))
  rr=[];cc=[];d1=[];d2=[]
  for ids,D,D2 in self.blocks:
   for i,r in enumerate(ids):
    for j,c in enumerate(ids):rr.append(r);cc.append(c);d1.append(D[i,j]);d2.append(D2[i,j])
  self.D=coo_matrix((d1,(rr,cc)),shape=(len(ns),len(ns))).tocsr();self.D2=coo_matrix((d2,(rr,cc)),shape=(len(ns),len(ns))).tocsr()
 def evaluate(self,B,a):
  sv=np.linalg.svd(B,compute_uv=False);C=np.exp(.25*np.log1p(-sv**2).sum()-.5*np.vdot(a,a).real+.5*(a.conj()@B@a.conj()).real);y=a-B@a.conj();c=np.zeros(len(self.ns),complex);c[0]=C
  for k,(i,p,prev) in enumerate(zip(self.ix,self.par,self.prev),1):c[k]=(y[i]*c[p]+sum(B[i,j]*fac*c[r] for j,r,fac in prev))/np.sqrt(self.ns[k,i])
  p=abs(c)**2;m=p@self.a;m2=p@(self.a**2);d=np.vdot(c,self.D@c).real;e=np.vdot(c,self.D2@c).real;out=m+d;var=eta**2*(m2-m*m+m2+e-out*out)+eta*(1-eta)*(m+out)
  return eta*d,var,eta*d/np.sqrt(var) if var>0 else 0.,m,out,p.sum()
tri=np.triu_indices(3)
def state(x,mode):
 B=np.zeros((3,3),complex);a=np.zeros(3,complex)
 if mode=='coh':
  a=np.array([x[0],x[1],x[2]+1j*x[3]],complex);return B,a*np.sqrt(N)/np.linalg.norm(a)
 if mode=='unseeded':
  B[0,0]=x[0]+1j*x[3];B[0,1]=B[1,0]=x[1]+1j*x[4];B[1,1]=x[2]+1j*x[5];a[:2]=x[6:8]+1j*x[8:10]
 else:
  B[tri]=x[:6]+1j*x[6:12];B=B+B.T-np.diag(B.diagonal());a=x[12:15]+1j*x[15:18]
 s2=np.linalg.svd(B,compute_uv=False)**2;a2=np.vdot(a,a).real;lo=0.;hi=N/(s2.sum()+a2)
 for _ in range(40):
  t=(lo+hi)/2
  if t*a2+np.sum(t*s2/(1-t*s2))>N:hi=t
  else:lo=t
 t=np.sqrt((lo+hi)/2);return t*B,t*a

def refine(e):
 a=np.zeros(3,complex)
 def pair(logx):
  x=10**logx;B=np.zeros((3,3),complex);B[0,0]=np.sqrt((N-2*x)/(1+N-2*x));B[1,2]=B[2,1]=np.sqrt(x/(1+x));return e.evaluate(B,a)
 fit=minimize_scalar(lambda z:-pair(z)[2]*1e5,bounds=(-12,-4),method='bounded',options={'xatol':1e-8})
 x=10**fit.x
 return x,pair(fit.x),np.arcsinh(np.sqrt(N-2*x)),np.arcsinh(np.sqrt(x))

if __name__=='__main__':
 e=Engine(8);rng=np.random.default_rng(327);best={}
 for mode,dim,num in [('coh',4,5),('unseeded',10,5),('all',18,6)]:
  x=np.zeros(dim);x[0]=1;starts=[x.copy()];x[1]=.2;starts.append(x.copy())
  if mode=='all':
   B,a=state(best['unseeded'][1], 'unseeded');starts.append(np.r_[B[tri].real,B[tri].imag,a.real,a.imag]);x[2]=.0001;starts.append(x.copy())
  starts += [rng.normal(size=dim) for _ in range(num-len(starts))]
  def obj(x):return -e.evaluate(*state(x,mode))[2]*1e5
  for i,x in enumerate(starts):
   fit=minimize(obj,x,method='L-BFGS-B',options={'maxiter':65,'ftol':1e-11,'gtol':1e-5,'eps':1e-7,'maxls':25})
   z=fit.x if fit.fun<=obj(x) else x;val=-obj(z)
   if mode not in best or val>best[mode][0]:best[mode]=(val,z,fit.success)
   print(mode,i,val,fit.success,flush=True)
  print('BEST',mode,best[mode][0],state(best[mode][1],mode),e.evaluate(*state(best[mode][1],mode)),flush=True)
  Path('seq_candidates.json').write_text(json.dumps({k:{'snr':v[0]*1e-5,'x':v[1].tolist(),'success':bool(v[2])} for k,v in best.items()},indent=2))
 for cut in [12,16,20,24]:
  ee=Engine(cut)
  for mode,(_,x,_) in best.items():
   B,a=state(x,mode);sv=np.linalg.svd(B,compute_uv=False);ng=B@np.linalg.solve(np.eye(3)-B.conj().T@B,B.conj().T)
   print('CHECK',cut,mode,ee.evaluate(B,a),'occ',np.diag(ng).real+abs(a)**2,'dB',20*np.arctanh(sv)/np.log(10),flush=True)
  print('REFINEMENT',cut,refine(ee),flush=True)
