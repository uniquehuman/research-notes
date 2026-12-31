from g import *; import sys,os,time,threading
from concurrent.futures import ThreadPoolExecutor as T
xs=[0.8,1,1.2,1.4,1.6,1.8,2,2.2,2.4,2.6,2.8,3,3.2,3.5]; ys=[5,6,6.7,7.25,7.8,8.3,8.9,9.5,10.15,10.9,11.55,12.1,12.6,13.3]
os.makedirs('/tmp/lpt/A',exist_ok=True)
import pyarrow.compute as pc
def one(op):
    o,p=op; out=f'/tmp/lpt/A/{o}_{p}.parquet'
    if os.path.exists(out): return 0
    for k in range(4):
        try:
            t=pq.read_table(path(o,p),filesystem=S,columns=C,filters=[('parallax_over_error','>',4)],use_threads=False); break
        except Exception as e: err=e; time.sleep(3*k+2)
    else: print('FAIL',op,err,flush=True); return 0
    d=t.to_pandas(); x=d.phot_bp_mean_mag-d.phot_rp_mean_mag; M=d.phot_g_mean_mag+5*np.log10(d.parallax/100)
    off=M-np.interp(x,xs,ys)
    m=(x>0.8)&(x<3.5)&(off>0.7)&(M<2.7*x+10.7)
    d=d[m].copy(); d['bprp']=x[m]; d['MG']=M[m]; d['off']=off[m]
    d.to_parquet(out+'.tmp'); os.rename(out+'.tmp',out); return len(d)
L=PART.values.tolist(); t0=time.time(); n=0
with T(14) as ex:
    for i,r in enumerate(ex.map(one,L)):
        n+=r
        if i%50==0: print(i,n,round(time.time()-t0),flush=True)
print('ALLDONE',n,time.time()-t0)
