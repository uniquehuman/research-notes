"""Exploratory conditional check of 3D shell thickness for the Big Ring.
Preserves directions, depth distribution and the multiplicity of each sightline.
Requires inner_matched.csv, numpy 2. Run python inner_depth.py.
"""
from pathlib import Path
import numpy as np
import json
base=Path(__file__).resolve().parent
x=np.genfromtxt(base/'inner_matched.csv',names=True,delimiter=',')
q=np.stack([x['gr_u_mpc'],x['gr_v_mpc'],x['gr_w_mpc']],1)
chi=x['chi_mpc']
los=x['PARENT_QSO_ID'].astype(int)
rays=q/chi[:,None]
def shell(data):
    """Geometric shell fit in batch. Returns R, radial RMS and RMS/R."""
    ref=data.mean(1,keepdims=True)
    y=data-ref
    A=np.concatenate([2*y,np.ones_like(y[:,:,:1])],2)
    T=np.swapaxes(A,1,2)
    p=np.linalg.solve(T@A,T@np.sum(y*y,axis=2,keepdims=True))
    c=p[:,:3,0]
    for _ in range(50):
        v=c[:,None,:]-y
        d=np.linalg.norm(v,axis=2)
        r=d.mean(1,keepdims=True)
        g=v/np.maximum(d[:,:,None],1e-10)
        g-=g.mean(1,keepdims=True)
        Jt=np.swapaxes(g,1,2)
        step=np.linalg.solve(Jt@g,Jt@(d-r)[:,:,None])[:,:,0]
        c-=step
        if np.max(abs(step))<1e-7: break
    d=np.linalg.norm(c[:,None,:]-y,axis=2)
    return np.stack([d.mean(1),d.std(1),d.std(1)/d.mean(1)],1)
def check(mask,N,seed):
    rng=np.random.default_rng(seed)
    ids=np.unique(los[mask])
    groups=[np.flatnonzero(mask&(los==i)) for i in ids]
    idx=np.concatenate(groups)
    fixed=rays[idx]
    spans=[]
    for k in sorted(set(map(len,groups))):
        blocks=np.stack([np.flatnonzero(los[idx]==i) for i in ids if np.sum(los[idx]==i)==k])
        spans.append(blocks)
    data=chi[idx]
    obs=shell(q[idx][None])[0]
    sims=[]
    for _ in range(N//250):
        sample=np.empty((250,len(idx)))
        for blocks in spans:
            order=np.argsort(rng.random((250,len(blocks))),axis=1)
            sample[:,blocks]=data[blocks[order]]
        sims.append(shell(fixed[None]*sample[:,:,None]))
    sims=np.vstack(sims)
    lt=(sims<=obs).sum(0)
    return dict(n=len(idx),seed=seed,draws=len(sims),sightlines=len(ids),
        R_RMS_fractional=obs.tolist(),
        null_percentiles_2p5_50_97p5=np.percentile(sims,[2.5,50,97.5],axis=0).tolist(),
        radial_RMS_at_or_below=int(lt[1]),p_RMS_lower=(1+lt[1])/(1+len(sims)),
        p_fractional_RMS_lower=(1+lt[2])/(1+len(sims)))
z=x['Z_ABS']
ans={'full':check(z>0,20000,47291),'nominal_z':check((z>=.742)&(z<=.862),10000,47292)}
txt=json.dumps(ans,indent=2,allow_nan=False)
print(txt)
(base/'inner_depth.json').write_text(txt+'\n')
