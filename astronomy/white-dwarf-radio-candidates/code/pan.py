import os; os.environ['OMP_NUM_THREADS']='1'
import pandas as pd,numpy as np,glob,sys
from multiprocessing import Pool
from astropy.timeseries import LombScargle as LS
def ana(x,fmin=2.15,fmax=20,nterms=1):
    ts,ys,es,fs=[],[],[],[]
    for o,g in x.groupby('oid'):
        if len(g)<25: continue
        y=(g.mag-g.mag.median()).values; s=1.4826*np.median(abs(y)); k=abs(y)<np.clip(6*s,.1,3)
        ts.append(g.t.values[k]);ys.append(y[k]);es.append(np.hypot(g.err.values[k],.01));fs.append(np.full(k.sum(),g.filt.iloc[0]))
    if not ts: return None
    t,y,e,fl=map(np.concatenate,(ts,ys,es,fs)); N=len(t)
    if N<60: return None
    T=np.ptp(t)
    if T<100: return None
    # remove lunar-phase dependence
    ph=2*np.pi*t/29.530589; w=1/e**2; A=np.c_[np.ones(N),np.cos(ph),np.sin(ph),np.cos(2*ph),np.sin(2*ph)]; c=np.linalg.lstsq(A*np.sqrt(w)[:,None],y*np.sqrt(w),rcond=None)[0]; y=y-A@c
    fr=np.arange(fmin,fmax,1/(2.5*T)); fr=fr[abs(fr-np.round(fr))>.045]; L=LS(t,y,e); p=L.power(fr,method='fast',assume_regular_frequency=False) if 0 else LS(t,y,e).power(np.arange(fmin,fmax,1/(2.5*T)),method='fast'); ff=np.arange(fmin,fmax,1/(2.5*T)); m=abs(ff-np.round(ff))>.045; p=np.where(m,p,0)
    i=p.argmax(); f=ff[i]; pw=min(p[i],.9999); lf=np.log10(18*T)+(N-3)/2*np.log10(1-pw)
    r=dict(n=N,f=f,Pmin=1440/f,power=pw,logfap=lf,rms=y.std(),mede=np.median(e),chi=np.sqrt(np.mean((y/e)**2)))
    for b in (1,2,3):
        k=fl==b
        if k.sum()>=30:
            q=LS(t[k],y[k],e[k]); r[f'pw{b}']=float(q.power(f)); r[f'amp{b}']=float(np.hypot(*q.model_parameters(f)[1:3])); r[f'n{b}']=k.sum(); r[f'lf{b}']=(k.sum()-3)/2*np.log10(1-min(max(r[f'pw{b}'],0),.9999))
    return r
def do(f):
    c=f.replace('/Z/','/ZP/')
    if os.path.exists(c): return
    x=pd.read_parquet(f); o=[]
    for i,g in (x.groupby('source_id') if len(x) else []):
        try: r=ana(g)
        except Exception as e: r=None
        if r: r['source_id']=i; o.append(r)
    pd.DataFrame(o if o else {'source_id':pd.Series(dtype='int64')}).to_parquet(c)
if __name__=='__main__':
    os.makedirs('/tmp/lpt/ZP',exist_ok=True); fs=glob.glob('/tmp/lpt/Z/*.parquet')
    with Pool(3) as p: list(p.imap_unordered(do,fs))
    R=pd.concat([pd.read_parquet(f) for f in glob.glob('/tmp/lpt/ZP/*.parquet')]); R.to_parquet('/tmp/lpt/per.parquet'); print(len(fs),len(R),(R.logfap<-8).sum())
