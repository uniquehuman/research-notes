import sys; sys.path.insert(0,'/tmp/lpt'); import os; os.chdir('/tmp/lpt'); import pandas as pd,numpy as np
from ztf import zpart
from astropy.coordinates import SkyCoord,EarthLocation; import astropy.units as u
from astropy.time import Time; from astropy.utils import iers; iers.conf.auto_download=False
g=pd.read_parquet('periodic_cool.parquet').set_index('source_id'); rng=np.random.default_rng(1)
P0={6898681169253935488:176.52539/1440,6285270400986331136:2.3342/24,3547540903713974912:2.4781/24}
def load(i):
    r=g.loc[i]; op=zpart(r.ra,r.dec); x=pd.read_parquet(f'Z/{op[0]}_{op[1]}.parquet',filters=[('source_id','==',i)]); B=[]
    for b in (1,2,3):
        q=x[x.filt==b]
        if len(q)<40: continue
        y=(q.mag-q.groupby('oid').mag.transform('median')).values; s=1.4826*np.median(abs(y)); k=abs(y)<6*s; B.append((b,q.t.values[k],y[k],np.hypot(q.err.values[k],.02)))
    return r,B
def chi(B,F,T0):
    C=np.zeros(len(F)); 
    for b,t,y,e in B:
        ph=2*np.pi*F[:,None]*(t[None]-T0); D=np.stack([np.ones_like(ph),np.cos(ph),np.sin(ph),np.cos(2*ph),np.sin(2*ph)],-1)/e[None,:,None]
        Y=y/e; M=np.einsum('fni,fnj->fij',D,D); v=np.einsum('fni,n->fi',D,Y); c=np.linalg.solve(M,v[...,None])[...,0]; C+=(Y**2).sum()-(c*v).sum(-1)
    return C
for i,p in P0.items():
    r,B=load(i); T=np.concatenate([b[1] for b in B]); T0=np.round(T.mean()); N=len(T); print(i,'N',N,'span',np.ptp(T).round(),'bands',[(b[0],len(b[1])) for b in B],'T',T.min().round(2),T.max().round(2))
    sc=SkyCoord(r.ra,r.dec,unit='deg'); loc=EarthLocation.from_geodetic(-116.863,33.356,1700)
    def lt(t): return Time(t,format='mjd',scale='utc',location=loc).light_travel_time(sc).jd
    F=1/p+np.arange(-1500,1501)*1e-6*2
    for nm,s in (('as is',0),('+LTT',1),('-LTT',-1)):
        BB=[(b,t+s*lt(t),y,e) for b,t,y,e in B]; C=chi(BB,F,T0); j=C.argmin(); print('  ',nm,'chi2',C.min().round(1),'P_h',(24/F[j]).round(6))
    C=chi(B,F,T0); j=C.argmin(); s2=C[j]/N; ok=C<C[j]+s2; print('   P=%.6f h  +- %.6f'%(24/F[j],(24/F[ok].min()-24/F[ok].max())/2),'chi2/N',round(s2,2))
    f=F[j]
    for b,t,y,e in B:
        ph=2*np.pi*f*(t-T0); D=np.c_[np.ones(len(t)),np.cos(ph),np.sin(ph),np.cos(2*ph),np.sin(2*ph)]
        cov=np.linalg.inv((D/e[:,None]).T@(D/e[:,None])); c=cov@((D/e[:,None]).T@(y/e)); red=(((y-D@c)/e)**2).sum()/(len(t)-5); h=np.linspace(0,1,2001); m=np.c_[np.ones(2001),np.cos(2*np.pi*h),np.sin(2*np.pi*h),np.cos(4*np.pi*h),np.sin(4*np.pi*h)]@c
        print('   band',b,'A1 %.3f A2 %.3f err %.3f'%(np.hypot(*c[1:3]),np.hypot(*c[3:5]),np.sqrt(cov[1,1]*red)),'faintest phase %.3f'%h[m.argmax()],'T0',T0)
