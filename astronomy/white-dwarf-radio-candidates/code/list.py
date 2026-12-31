import pandas as pd,numpy as np; pd.set_option('display.width',260); pd.set_option('display.max_rows',200)
from scipy.spatial import cKDTree
R=pd.read_parquet('cool.parquet'); g=R[(R.logfap<-8)&((R.lf2<-3)|(R.lf3<-3))].copy()
g['ell']=(g.amp2>1.2*g.amp1.fillna(0))|(g.half<-4); g['Porb']=np.where(g.ell,48/g.f0,24/g.f0)
c=pd.read_parquet('chen.parquet')
def xyz(r,d): r,d=np.radians(r),np.radians(d); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
q,i=cKDTree(xyz(c.ra.values,c.dec.values)).query(xyz(g.ra.values,g.dec.values)); m=q*206265<4; g['chenP']=np.where(m,c.P.values[i]*24,np.nan); g['chenT']=np.where(m,c.type.values[i],'')
g['gap']=g.Porb.between(2.0,3.3); g.sort_values(['gap','d'],ascending=[False,True],inplace=True); g.to_parquet('periodic_cool.parquet')
print(len(g),'gap',g.gap.sum(),'gap&margin>4',(g.gap&(g.margin>4)).sum()); print(g[['source_id','ra','dec','phot_g_mean_mag','d','SpT','T125','T09','fWDg','Porb','ell','f0','logfap','margin','half','amp1','amp2','amp3','N','vt','chenP','chenT']].round(3).to_string())
