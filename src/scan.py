from transport import *
def fast(arg):
 n,a,case,frac,space,ratio,order=arg
 m=int(n**(a/10));q,A,s,B=setup(n,m,case)
 V=q+(A*A).mean(0)+s*s
 tail=(V[3:]-2*np.sqrt(q[3:])*s[3:]).sum()
 w=np.ones((1,m))/m
 cost=tail
 for k,j in enumerate(order):
  rho=cross(w,*targets(A[:,j],s[j],ratio),s[j])
  cost+=V[j]-2*np.sqrt(q[j])*rho
  if k<2:w=(w[:,None,:]*table(A[:,j],s[j],frac,space)[None,:,:]).reshape(-1,m)
 return cost/B
if __name__=='__main__':
 x=pd.read_csv('combined.csv').query('N==2048').copy()
 with Pool(6) as pool:
  for j,(f,u,v,o) in enumerate([(.18,1.55,.13,(2,1,0)),(.075,1.35,.065,(1,2,0)),(.036,1.24,.035,(2,1,0))]):
   if j==0:S=x
   else:S=x.sort_values('final').groupby(['a','case']).tail([0,70,15][j])
   vals=pool.map(fast,[(n,int(round(a*10)),c,f,u,v,o) for n,a,c in zip(S.n,S.a,S.case)],chunksize=5)
   x.loc[S.index,'pass'+str(j)]=vals
   x['final']=x[['best']+['pass'+str(i) for i in range(j+1)]].min(axis=1)
   assert (x.final>=x.total-1e-9).all()
   print(j,x.groupby(['a','case'])[['best','final']].max().round(6),flush=True)
   x.to_csv('high.csv',index=False)
 print(x.loc[x.groupby(['a','case']).final.idxmax(),['a','case','n','best','final','total']])
