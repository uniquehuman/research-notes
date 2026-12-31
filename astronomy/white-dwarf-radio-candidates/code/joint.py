import sys; sys.path.insert(0,'/tmp/lpt'); import pandas as pd,numpy as np
from ztf import zpart
g=pd.read_parquet('periodic_cool.parquet').set_index('source_id')
for i in (6285270400986331136,6898681169253935488,3547540903713974912,4384149753578863744):
    r=g.loc[i]; op=zpart(r.ra,r.dec); x=pd.read_parquet(f'Z/{op[0]}_{op[1]}.parquet',filters=[('source_id','==',i)]); B=[]
    for b in (1,2,3):
        q=x[x.filt==b]
        if len(q)<40: continue
        y=(q.mag-q.groupby('oid').mag.transform('median')).values; s=1.4826*np.median(abs(y)); k=abs(y)<6*s; B.append((q.t.values[k],y[k],np.hypot(q.err.values[k],.02)))
    T=np.ptp(x.t); F=np.arange(4.5,15,1/(6*T)); C=np.zeros(len(F)); N=sum(len(b[0]) for b in B)
    for t,y,e in B:
        w=1/e**2; Y=y-np.average(y,weights=w)
        for a in range(0,len(F),2000):
            f=F[a:a+2000,None]; ph=2*np.pi*f*t[None]; D=np.stack([np.ones_like(ph),np.cos(ph),np.sin(ph),np.cos(2*ph),np.sin(2*ph)],-1); M=np.einsum('fni,n,fnj->fij',D,w,D); v=np.einsum('fni,n->fi',D,w*Y); c=np.linalg.solve(M,v[...,None])[...,0]; C[a:a+2000]+=(w*Y**2).sum()-(c*v).sum(-1)
    q=C.copy(); L=[]
    for _ in range(4): j=q.argmin(); L.append((round(24/F[j],4),round(F[j],3),q[j])); q[abs(F-F[j])<.03]=1e99
    print(i,'N',N,[(p,f,round((c-L[0][2])/(L[0][2]/N),1)) for p,f,c in L],'chi2/N',round(L[0][2]/N,2),'u/s chi',round(1,1))
