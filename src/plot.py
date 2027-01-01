import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
mpl.rcParams.update({'font.family':'Noto Sans CJK JP','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#b8c8cf','xtick.color':'#536d7d','ytick.color':'#536d7d','svg.hashsalt':'xvi-match'})
d=pd.read_csv("high.csv").query("case=='Xcut'")
fig,ax=plt.subplots(1,2,figsize=(7.45,2.95))
for a,v in zip(ax,[.5,.7]):
 z=d[d.a==v].sort_values('n')
 a.grid(axis='y',lw=.5,c='#d5e1e4')
 a.set_axisbelow(True)
 for col,c,t in [('best','#B76A3D','XV 上界'),('final','#00796B','XVI 上界'),('total','#34577B','XIV 下界')]:
  a.plot(z.n,z[col],lw=.9,c=c,label=t)
 y=z.loc[z.final.idxmax()]
 a.scatter(y.n,y.final,c='#00796B',s=24,edgecolor='white',linewidth=.7,zorder=5)
 a.set(xticks=[2048,2600,3200,3750],xlim=(2030,4060 if v==.5 else 3810),ylim=(0,1.36 if v==.5 else .93),yticks=[0,.3,.6,.9,1.2] if v==.5 else [0,.2,.4,.6,.8])
 a.tick_params(length=0,labelsize=8.8,pad=3)
 a.set_title(f'α = {v}    /    {len(z):,} 个窗口',loc='left',color='#153449',fontsize=10.5,weight='bold',pad=3)
fig.subplots_adjust(left=.054,right=.994,top=.865,bottom=.22,wspace=.18)
fig.legend(*ax[0].get_legend_handles_labels(),loc='lower center',bbox_to_anchor=(.50,-.018),frameon=False,ncol=3,fontsize=9.5)
fig.savefig('high.svg',metadata={'Date':None})
