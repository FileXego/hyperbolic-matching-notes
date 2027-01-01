"""Lower bound on Gaussian cross moments via a positive grid expansion."""
from old import prefix
from run import *
import pandas as pd
from scipy.special import ndtr
from itertools import permutations
def setup(n,m,case,mesh=124):
 q,r,t,B=channel(mesh,m)
 X=data(mesh)[1][n:n+m,:len(q)]*(8*np.pi**2*n)**.25
 if case=='Xcut': X[np.linalg.norm(X,axis=1)>np.log(m)]=0
 return q,r*X,np.sqrt(t*r),B
def grid(a,s,ratio,ext):
 step=ratio*s
 return np.arange(a.min()-ext*s,a.max()+ext*s+step,step), step
def table(a,s,frac,space):
 # sub-density on the whole real line, not merely on the grid
 z,h=grid(a,s,space*np.sqrt(frac*(1-frac)),4.5)
 eta=np.exp(-2*np.pi**2/space**2)
 sd=s*np.sqrt(1-frac)
 w=h/(sd*np.sqrt(2*np.pi))*np.exp(-.5*((z[:,None]-a)/sd)**2)*(1-eta)/(1+eta)
 assert np.max(w.sum(0))<=1+1.e-12
 return w[w.max(1)>1e-11]
def targets(a,s,ratio):
 x,h=grid(a,s,ratio,7)
 return ndtr((x[None,:]-a[:,None])/s),h
def cross(W,F,h,s):
 # Integral of the Gaussian isoperimetric profile along each posterior CDF
 result=s
 for i in range(0,len(W),256):
  w=W[i:i+256];m=w.sum(1)
  ok=m>1e-16
  if not ok.any():continue
  w=w[ok];m=m[ok]
  D=np.clip((w/m[:,None])@F,0,1)
  Y=np.exp(-.5*ndtri(D)**2)/np.sqrt(2*np.pi)
  corr=(Y.sum(1)-.5*(Y[:,0]+Y[:,-1]))*h-h*h/(4*s)
  result+=m@np.maximum(corr-s,0)
 return result
def evaluate(arg):
 n,a,case,mesh,frac,space,ratio=arg;m=int(n**(a/10)); q,A,s,B=setup(n,m,case,mesh)
 p=len(q);V=q+(A*A).mean(0)+s*s
 u=prefix((mesh,2048,a,n,m,case,0,0))
 ent=np.array([u['U'+str(k+1)] for k in range(p)])
 S=np.cov(A[:,:3].T,bias=True)+np.diag(s[:3]**2)
 k=.5*((V[:3]/q[:3]).sum()-6+np.log(q[:3]).sum()-np.linalg.slogdet(S)[1])
 tail=min((V[3:]-2*np.sqrt(q[3:])*s[3:]).sum(),(-2*np.diff(np.r_[q,0])*ent)[3:].sum()-2*q[3]*k if p>3 else 0.)
 assert tail>=-1e-9
 W=[table(A[:,j],s[j],frac,space) for j in range(3)]
 F=[targets(A[:,j],s[j],ratio) for j in range(3)]
 costs={}
 for j in range(3):
  i,l=[b for b in range(3) if b!=j]
  for ix,w in [((),np.ones((1,m))),((i,),W[i]),((l,),W[l]),((i,l),(W[i][:,None,:]*W[l][None,:,:]).reshape(-1,m))]:
   val=cross(w/m,*F[j],s[j])
   costs[(ix,j)]=V[j]-2*np.sqrt(q[j])*val
   assert costs[(ix,j)]>-1e-8
 out={}
 for order in permutations(range(3)):
  out[''.join(str(j+1) for j in order)]=(sum(costs[(tuple(sorted(order[:t])),j)] for t,j in enumerate(order))+tail)/B
 return dict(n=n,a=a/10,case=case,mesh=mesh,frac=frac,space=space,ratio=ratio,tail=tail/B,upper=min(out.values()),order=min(out,key=out.get),**out)
if __name__=='__main__':
 df=pd.read_csv('combined.csv').query('N==2048')
 choices=set((n,a) for n in (2048,2143,2343,2808,3021,3037) for a in (5,7))
 for j in df.groupby(['a','case']).best.idxmax():
  row=df.loc[j];choices.add((int(row.n),round(10*row.a)))
 args=[(n,a,c,mesh,*v) for n,a in sorted(choices) for c in ('Xcut','Xraw') for mesh,v in [(124,(.25,1.5,.14)),(124,(.1,1.3,.07)),(122,(.1,1.3,.07))]]
 with Pool(5) as pool:r=pd.DataFrame(pool.map(evaluate,args))
 x=r.merge(df[['n','a','case','total','best']],on=['n','a','case'])
 x.to_csv('transport.csv',index=False)
 z=x.query('mesh==124 and frac==0.1')
 assert (z.total<z.upper+1e-8).all()
 print(z[['n','a','case','total','best','upper','order','tail']].round(6).to_string(index=False))
 print('mesh diff',abs(z.upper.to_numpy()-x.query('mesh==122').upper.to_numpy()).max())
