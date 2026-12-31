import sys; from ps1 import *; import os,time
from scipy.spatial import cKDTree
CC[:]=['raMean','decMean','nDetections']+[b+'MeanPSFMag'+s for b in 'griy' for s in ['','Err']]
def xyz(r,d): r,d=np.radians(r),np.radians(d); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
D=pd.read_parquet('sample.parquet',columns=['source_id','ra','dec','pmra','pmdec']); D=D[D.dec>-31].reset_index(drop=True)
V=pd.read_parquet('vm.parquet',columns=['source_id','k']); pri=set(V[V.k==0].source_id)
D['o'],D['p']=-1,-1
for o in (3,4,5,6):
    p=hp.ang2pix(2**o,D.ra.values,D.dec.values,nest=True,lonlat=True); h=np.array(sorted(b for a,b in H if a==o)); m=np.isin(p,h)&(D.o.values<0); D.loc[m,'o']=o; D.loc[m,'p']=p[m]
D=D[D.o>=0]; D['pri']=D.source_id.isin(pri); Gp={k:g for k,g in D.groupby(['o','p'])}
L=sorted(Gp,key=lambda k:-Gp[k].pri.sum()); w,n=int(sys.argv[1]),int(sys.argv[2]); L=L[w::n]; print(len(Gp),len(L),flush=True)
def one(k):
    out=f'P/{k[0]}_{k[1]}.parquet'
    if os.path.exists(out): return
    d=load(k); g=Gp[k]
    if d is None: print('FAIL',k,flush=True); return
    d=d[d.nDetections>=3]; dt=-4.0
    t=cKDTree(xyz(d.raMean.values,d.decMean.values)); q,i=t.query(xyz(g.ra+g.pmra*dt/3.6e6/np.cos(np.radians(g.dec)),g.dec+g.pmdec*dt/3.6e6),distance_upper_bound=1.2/206265)
    m=np.isfinite(q); r=d.iloc[i[m]].reset_index(drop=True); r['source_id']=g.source_id.values[m]; r['sepP']=q[m]*206265; r.to_parquet(out+'.t'); os.rename(out+'.t',out)
t=time.time()
with T(12) as ex:
    for i,_ in enumerate(ex.map(one,L)):
        if i%50==0: print(i,round(time.time()-t),flush=True)
print('ALLDONE')
