import os; os.environ['OMP_NUM_THREADS']='1'
import sys; sys.path.insert(0,'/tmp/lpt'); from pan import *
def one(a):
    f,ids=a; o=[]
    X=pd.read_parquet(f,filters=[('source_id','in',ids)])
    for i,x in X.groupby('source_id'):
        ts,ys,es,fs=[],[],[],[]
        for _,g in x.groupby('oid'):
            if len(g)<25: continue
            y=(g.mag-g.mag.median()).values; s=1.4826*np.median(abs(y)); k=abs(y)<np.clip(6*s,.1,3)
            ts.append(g.t.values[k]);ys.append(y[k]);es.append(np.hypot(g.err.values[k],.01));fs.append(np.full(k.sum(),g.filt.iloc[0]))
        if not ts: continue
        t,y,e,fl=map(np.concatenate,(ts,ys,es,fs)); N=len(t); T=np.ptp(t)
        if N<60 or T<100: continue
        ph=2*np.pi*t/29.530589; A=np.c_[np.ones(N),np.cos(ph),np.sin(ph)]; y=y-A@np.linalg.lstsq(A/e[:,None],y/e,rcond=None)[0]
        fr=np.arange(2.15,45,1/(3*T)); p=LS(t,y,e).power(fr,method='fast'); p[abs(fr-np.round(fr))<.045]=0; q=p.copy(); pk=[]
        for _ in range(2): j=q.argmax(); pk.append((fr[j],min(q[j],.9999))); q[abs(fr-fr[j])<.05]=0
        f0=pk[0][0]; L=LS(t,y,e); r=y-L.model(t,f0); H=float(LS(t,r,e).power(f0/2)); d=dict(source_id=i,f0=f0,power=pk[0][1],logfap=np.log10(43*T)+(N-3)/2*np.log10(1-pk[0][1]),alias=pk[1][0],margin=(N-3)/2*np.log10((1-pk[1][1])/(1-pk[0][1])),half=(N-3)/2*np.log10(1-max(H,0)),N=N)
        for b in (1,2,3):
            k=fl==b
            if k.sum()>=30: z=LS(t[k],y[k],e[k]); d[f'lf{b}']=(k.sum()-3)/2*np.log10(1-np.clip(float(z.power(f0)),0,.9999)); d[f'amp{b}']=float(np.hypot(*z.model_parameters(f0)[1:3]))
        o.append(d)
    return o
if __name__=='__main__':
    c=pd.read_pickle('/tmp/lpt/classC.pkl'); J=[]
    for k,g in c.groupby('op'):
        f=f'/tmp/lpt/Z/{k[0]}_{k[1]}.parquet'
        if os.path.exists(f): J.append((f,g.source_id.tolist()))
    with Pool(4) as p: R=pd.DataFrame([r for o in p.imap_unordered(one,J,4) for r in o])
    R=R.merge(c,on='source_id'); R.to_parquet('/tmp/lpt/cool.parquet'); print('searched',len(R),'of',len(c),'periodic',(R.logfap<-8).sum(),flush=True)
