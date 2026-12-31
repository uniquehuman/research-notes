import numpy as np,pandas as pd
from scipy.spatial import cKDTree
def xyz(r,d): r,d=np.radians(r),np.radians(d); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
D=pd.read_parquet('sample.parquet'); V=pd.read_parquet('vlass.parquet')
D=D[D.dec>-40.1].reset_index(drop=True); dt=2018.6-2016.0
D['r18']=D.ra+D.pmra.fillna(0)*dt/3.6e6/np.cos(np.radians(D.dec)); D['d18']=D.dec+D.pmdec.fillna(0)*dt/3.6e6
T=cKDTree(xyz(V.ra.values,V.decl.values)); out=[]
rng=np.random.default_rng(1)
for k in range(9):
    if k==0: r,d=D.r18.values,D.d18.values
    else:
        s=rng.uniform(60,120,len(D))/3600; a=rng.uniform(0,2*np.pi,len(D)); d=D.d18.values+s*np.sin(a); r=D.r18.values+s*np.cos(a)/np.cos(np.radians(d))
    q,i=T.query(xyz(r,d),distance_upper_bound=2.5/206265,workers=3); m=np.isfinite(q)
    o=D[m].copy(); o['sepV']=q[m]*206265; o['k']=k
    for c in ['total_flux','peak_flux','isl_rms','dc_maj','s_code','tile']: o[c]=V[c].values[i[m]]
    o['vra'],o['vde']=V.ra.values[i[m]],V.decl.values[i[m]]; out.append(o)
O=pd.concat(out); O.to_parquet('vm.parquet'); print(len(D))
b=[0,.5,1,1.5,2,2.5]
for k in range(9): print(k,(O.k==k).sum(),np.histogram(O[O.k==k].sepV,b)[0])
