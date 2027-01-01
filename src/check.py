from transport import *
from scipy.special import roots_jacobi,eval_jacobi
from scipy.integrate import quad
from scipy.linalg import eigh_tridiagonal
from itertools import product
def kernel(d,l):
 # Highest-eigenvalue polynomial on degrees 1 through l.
 k=np.arange(1,l,dtype=float)
 b=np.sqrt((k+1)*(k+d-1)/((2*k+d-1)*(2*k+d+1)))
 val,v=eigh_tridiagonal(np.zeros(l),b)
 t,w=roots_jacobi(l+3,d/2-1,d/2-1);w=w/w.sum()
 P=np.stack([eval_jacobi(j,d/2-1,d/2-1,t) for j in range(1,l+1)])
 P=P/np.sqrt(P**2@w)[:,None]
 W=w*(P.T@v[:,-1])**2
 assert abs(W.sum()-1)<1e-10 and abs(W@t-val[-1])<1e-10
 return 2*(1-val[-1])
def parity():
 # uniform 4 signs vs even parity, witnesses for degrees up to 3
 x=np.array(list(product((-1,1),repeat=4)))
 y=x[x.prod(1)>0]
 for n in range(1,5):
  error=max(abs(x[:,i].prod(1).mean()-y[:,i].prod(1).mean()) for i in product(range(4),repeat=n))
  assert error==float(n==4)
def verify():
 parity();res=[]
 for d in (1,2,3,5,12,25,64):
  for l in (8,16,32,64,128):
   e=kernel(d,l)
   assert e<=20*(d/l)**2
   res.append(dict(d=d,l=l,degree=2*l,chord2=e))
 pd.DataFrame(res).to_csv('kernel.csv',index=False)
 print('kernel and parity tests OK')
 worst=0;gap=[]
 for n,m in [(3037,55),(2343,228)]:
  for c in ('Xcut','Xraw'):
   q,A,s,B=setup(n,m,c)
   for a,b in zip(A.T[:3],s[:3]):
    F,h=targets(a,b,.07)
    rho=cross(np.ones((1,m))/m,F,h,b)
    def fun(x):
     u=min(ndtr((x-a)/b).mean(),ndtr((a-x)/b).mean())
     return np.exp(-.5*ndtri(u)**2)/np.sqrt(2*np.pi)
    val=quad(fun,a.min()-11*b,a.max()+11*b,epsabs=1e-11)[0]
    gap.append(val-rho)
    assert val>=rho-1.e-10
    for f,r in [(.18,1.55),(.075,1.35),(.036,1.24),(.25,1.5),(.1,1.3)]:
     z,h=grid(a,b,r*np.sqrt(f*(1-f)),4.5)
     u=np.linspace(-7*b,7*b,400)
     eta=np.exp(-2*np.pi**2/r**2)
     for shift in [a.min(),a.mean(),a.max()]:
      sd=np.sqrt(f*(1-f))*b
      ratio=np.exp(-.5*((u[:,None]+shift-z[None,:])/sd)**2).sum(1)*h/(sd*np.sqrt(2*np.pi))*(1-eta)/(1+eta)
      worst=max(worst,ratio.max())
      assert ratio.max()<1+1e-11
 print('largest sampled density ratio',worst)
 print('1D integration gaps',min(gap),max(gap))
 d=pd.read_csv('high.csv')
 assert len(d)==7432 and (d.final>=d.total-1e-8).all()
 assert (d['final']==d[['pass0','pass1','pass2','best']].min(axis=1)).all()
 r=pd.read_csv('transport.csv').query('mesh==124 and frac==0.1')
 print('improved (selected)',(r.upper<r.best).sum(),'/',len(r))
 for key,g in d.groupby(['a','case']):
  print(key,len(g),'improved',(g.final<g.best).sum(),'median',g.final.median(),'max',g.final.max(),'n',g.loc[g.final.idxmax(),'n'])
 print(d.query('(n==3037 and a==0.5) or (n==2343 and a==0.7)').round(6).to_string(index=False))
if __name__=='__main__':verify()
