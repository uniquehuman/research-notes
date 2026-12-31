import sys; sys.path.insert(0,'/tmp/lpt'); from ztf import *; import time,pickle
from concurrent.futures import ThreadPoolExecutor as T, ProcessPoolExecutor as PP
D=pd.read_parquet('/tmp/lpt/ztarg.parquet'); w,n=int(sys.argv[1]),int(sys.argv[2]); dt=3.5
D['rz']=D.ra+D.pmra*dt/3.6e6/np.cos(np.radians(D.dec)); D['dz']=D.dec+D.pmdec*dt/3.6e6
D['op']=[zpart(r,d) for r,d in zip(D.rz,D.dz)]; D=D[D.op.notna()]
Gp={k:[(int(i),r,d) for i,r,d in zip(g.source_id,g.rz,g.dz)] for k,g in D.groupby('op')}; L=[tuple(k) for k in pd.read_pickle('/tmp/lpt/rank.pkl').op[:1600]][w::n]; Gp={k:Gp[k] for k in L if k in Gp}; L=[k for k in L if k in Gp]; print(len(D),len(Gp),len(L),flush=True)
def one(k):
    out=f'/tmp/lpt/Z/{k[0]}_{k[1]}.parquet'
    if os.path.exists(out): return
    for a in range(3):
        try: R=lcs(k,Gp[k]); break
        except Exception as e: err=e; time.sleep(2)
    else: print('FAIL',k,str(err)[:100],flush=True); return
    x=pd.concat([v.assign(source_id=i) for i,v in R.items()]) if R else pd.DataFrame({'source_id':pd.Series(dtype='int64')})
    x.drop(columns=['cf'],errors='ignore').to_parquet(out+'.t'); os.rename(out+'.t',out)
t=time.time()
with T(9) as ex:
    for i,_ in enumerate(ex.map(one,L)):
        if i%50==0: print(i,round(time.time()-t),flush=True)
print('ALLDONE')
