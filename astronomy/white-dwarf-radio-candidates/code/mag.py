import sys; sys.path.insert(0,'/tmp/lpt'); import pandas as pd,numpy as np
from ztf import zpart
g=pd.read_parquet('periodic_cool.parquet'); g=g[g.gap&g.ell]; o=[]
def F(t,y,e,P,rows):
    # weighted harmonic fit, orders in rows; returns chi2, coef
    A=np.c_[np.ones(len(t))]+0; 
    for k in rows: A=np.c_[A,np.cos(2*np.pi*k*t/P),np.sin(2*np.pi*k*t/P)]
    c=np.linalg.lstsq(A/e[:,None],y/e,rcond=None)[0]; return (((y-A@c)/e)**2).sum(),c
for r in g.itertuples():
    op=zpart(r.ra,r.dec); x=pd.read_parquet(f'Z/{op[0]}_{op[1]}.parquet',filters=[('source_id','==',r.source_id)]); d=dict(source_id=r.source_id,d=round(r.d),P=round(r.Porb,3),T=r.T125,mg=round(r.margin,1))
    for b in (1,2):
        q=x[x.filt==b]; y=(q.mag-q.groupby('oid').mag.transform('median')).values
        if len(q)<40: continue
        s=1.4826*np.median(abs(y)); k=abs(y)<6*s; t=q.t.values[k]; y=y[k]; e=np.hypot(q.err.values[k],.015); c0,_=F(t,y,e,r.Porb/24,[2]); c1,co=F(t,y,e,r.Porb/24,[1,2]); n=len(t)-5
        d[f'A1{b}']=round(np.hypot(*co[1:3]),3); d[f'A2{b}']=round(np.hypot(*co[3:5]),3); d[f'dchi{b}']=round((c0-c1)/(c1/n),1)
    o.append(d)
M=pd.DataFrame(o); M.to_parquet('mag.parquet'); print(M.sort_values('dchi1',ascending=False).to_string())
