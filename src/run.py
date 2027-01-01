"""Run in this directory. Natural logarithms. Archived XII indices include zero."""
import os
for key in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']:os.environ[key]='1'
import numpy as np
from scipy.special import loggamma, logsumexp, ndtri
from scipy.optimize import brentq
from scipy.stats import qmc
import csv,sys
from multiprocessing import Pool
from functools import lru_cache
@lru_cache(None)
def data(mesh):
 with np.load(f'B0.08_{mesh}.npz') as f:
  l=f['lam'][1:601]; d=f['diag'].T
 z=.5+1j*np.sqrt(l-.25+0j)
 s=np.exp((loggamma(z/2)+loggamma((1-z)/2)-loggamma((1+z)/2)-loggamma(1-z/2)).real)
 q=np.r_[s/l,2*(2/np.arange(601,60001))**1.5]
 return q,d/np.sqrt(l[:8])
@lru_cache(None)
def channel(mesh,m):
 q,_=data(mesh); R=np.log(m); p=int(np.ceil(R**1.125))
 def rr(t):return 2*q/(t+np.hypot(t,2*q))
 t=brentq(lambda t:-.5*np.log1p(-rr(t)**2).sum()-R,1e-5,1e3,xtol=2e-15)
 r=rr(t)
 assert p<=8
 return q[:p],r[:p],t,(q*(1-r)).sum()
def normal1(x,sig):
 m=len(x)
 u=ndtri(np.arange(0,m+1)/m)
 pdf=np.exp(-.5*u*u)/np.sqrt(2*np.pi)
 return np.mean(x*x)+sig**2-2*sig*np.sort(x)@(pdf[:-1]-pdf[1:])
def calc(arg):
 mesh,N,a,n,m,case,seed,k=arg
 R=np.log(m); q,r,t,B=channel(mesh,m); p=len(q);v=1-r*r;w=r*r
 if case.startswith('G'):
  X=np.random.default_rng(481123+n+100000*a).normal(size=(m,p))*np.sqrt(q)
 else:X=data(mesh)[1][n:n+m,:p]*(8*np.pi**2*n)**.25
 mask=np.linalg.norm(X,axis=1)>R
 if case.endswith('cut'): X[mask]=0
 x=X/np.sqrt(q);U=X*np.sqrt(r/t); U2=(U*U).sum(1)
 h=(x*x-1)@w
 Rp=-.5*np.log(v).sum()
 # log K using a nonpositive distance term
 z=x*np.sqrt(w/(1-w*w))
 g=(x*x)@(w/(1+w))
 zz=(z*z).sum(1)
 K=-.5*np.log1p(-w*w).sum()+z@z.T+.5*((g-zz)[:,None]+g-zz)
 np.fill_diagonal(K,-np.inf)
 off=np.logaddexp(0,logsumexp(K,axis=1)-R).mean()
 sig2=.5*(w*w).sum()+(x*x)@(w*v)
 diag=np.mean(np.maximum(0,Rp-R+h/2)+.5*np.sqrt(sig2))
 eps=ndtri(qmc.Sobol(p,scramble=True,seed=31513+seed+100*n+1000000*a).random_base2(k))
 rank=post=0.
 # stable posterior log sum; equal scores ordered by original label
 for b in range(0,m,20):
  ix=np.arange(b,min(b+20,m))
  d=U[None,:,:]-U[ix,None,:]
  L=eps@d.transpose(0,2,1)-.5*(d*d).sum(2)[:,None,:]
  rk=1+(L>0).sum(2)+((L==0)&(np.arange(m)<ix[:,None,None])).sum(2)
  rank+=np.log(rk).sum()
  post+=logsumexp(L,axis=2).sum()
 rank/=m*len(eps);post/=m*len(eps)
 kl=Rp-R+h.mean()/2+post
 A=x*r; C=np.cov(A.T,bias=True)+np.diag(v)
 gauss=.5*(np.mean((A*A).sum(1))+v.sum()-p-np.linalg.slogdet(C)[1])
 return dict(mesh=mesh,N=N,a=a/10,n=n,m=m,case=case,seed=seed,k=k,p=p,R=R,B=B,theta=t,
    clipped=mask.mean(),tail=(R-Rp)/R,tilt=h.mean()/(2*R),rank=rank/R,post=post/R,KL=kl/R,
    fit=gauss/R,resid=(kl-gauss)/R,off=off/R,diag=diag/R,bound=(off+diag)/R,
    first=normal1(X[:,0],np.sqrt(q[0]))/B,mean2=np.sum((r*X.mean(0))**2)/B)
def jobs(mode):
 for N in [128,256,512,1024,2048]:
  for a in [5,7]:
   n=N
   while n+(m:=int(n**(a/10)))<=2*N:
    if mode=='main':
     for case in ['Xraw','Xcut','Graw','Gcut']:
      for seed in range(4):yield 124,N,a,n,m,case,seed,7
    if mode=='mesh' and N>=1024:
     for case in ['Xraw','Xcut']:yield 122,N,a,n,m,case,0,7
    if mode=='fine' and n==N:
     for case in ['Xraw','Xcut']:
      for seed in range(4):yield 124,N,a,n,m,case,seed,10
    n+=m
if __name__=='__main__':
 with Pool(6) as pool:
  for mode in sys.argv[1:] or ['main','mesh','fine']:
   with open(mode+'.csv','w',newline='') as f:
    for i,row in enumerate(pool.imap(calc,jobs(mode))):
     if i==0:wrt=csv.DictWriter(f,fieldnames=row);wrt.writeheader()
     wrt.writerow(row)
   print(mode,i+1,flush=True)
