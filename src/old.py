from run import *
import pandas as pd
from pathlib import Path
def prefix(arg):
 mesh,N,a,n,m,case,seed,k=arg
 R=np.log(m);q,r,t,B=channel(mesh,m); p=len(q); v=1-r*r;w=r*r
 if case.startswith('G'): X=np.random.default_rng(481123+n+100000*a).normal(size=(m,p))*np.sqrt(q)
 else: X=data(mesh)[1][n:n+m,:p]*(8*np.pi**2*n)**.25
 mask=np.linalg.norm(X,axis=1)>R
 if case.endswith('cut'):X[mask]=0
 x=X/np.sqrt(q);prefixes=[]
 K=np.zeros((m,m));mu=np.zeros(m);var=np.zeros(m)
 for j in range(p):
  y=x[:,j];b=w[j]
  K+=-.5*np.log1p(-b*b)-.5*b/(1-b*b)*(y[:,None]-y)**2+.5*b/(1+b)*(y[:,None]**2+y**2)
  mu+=-.5*np.log(v[j])+.5*b*(y*y-1);var+=.5*b*b+b*v[j]*y*y
  full=logsumexp(K,axis=1)-R
  off=K.copy();np.fill_diagonal(off,-np.inf)
  u=logsumexp(off,axis=1)-R
  sep=np.logaddexp(u,mu-R)+.5*np.sqrt(var)
  upper=np.minimum(full,sep).mean()
  prefixes.append(upper)
 assert np.all(q[:-1]>=q[1:]) and min(prefixes)>-1.e-8
 # KL is monotone; suffix minimum is a valid tighter bound
 U=np.minimum.accumulate(prefixes[::-1])[::-1]
 cost=-2*np.diff(np.r_[q,0])*U/B
 return dict(N=N,a=a/10,n=n,case=case,p=p,m=m,cert=cost.sum(),top=cost[:3].sum(),full=U[-1]/R,
             rbound=U[-1]/R+1+.5*(np.log(v).sum()-((x*x-1)@w).mean())/R,
             **{'U'+str(j+1):e for j,e in enumerate(U)})
