"""Reconstruct line of sight by matching v2 Figs 9 and 4 (Lopez and Clowes).
Mpc, degrees. No external catalogues. Figure images are digitizations, not raw data.
"""
import numpy as np
from register import *
def tiltp(radec,params,dist=2806.,tilt=.1):
    ra,dec,roll,shift,mu=params
    a,d=deg2rad(radec).T
    r,s,t,e=deg2rad([ra,dec,roll,shift])
    x=cos(d)*sin(a-r)
    y=sin(d)*cos(s)-cos(d)*sin(s)*cos(a-r)
    w=sin(d)*sin(s)+cos(d)*cos(s)*cos(a-r)
    u=dist*(x*cos(t)+y*sin(t))
    v=(dist*(y*cos(t)-x*sin(t))-tilt*(dist*w-mu))/np.sqrt(1+tilt*tilt)
    return np.stack([u*cos(e)+v*sin(e),v*cos(e)-u*sin(e)],1)
def npairs(p,sky,points,d=2806.,tilt=.1):
    pred=tiltp(sky,p,d,tilt)
    a,b=np.where(((pred[:,None,:]-points[None,:,:])**2).sum(2)<165**2)
    return a,points[b]
def trial(p,pairs,sky,sig=7.,d=2806.,width=198.,tilt=.1):
    a,t=pairs
    x=tiltp(sky,p,d,tilt)
    y=tiltp(sky,p,d+width,tilt)-x
    u,v=(x[a]-t).T
    r,s=y[a].T
    # Use Gaussian-blurred approximation to uniform comoving depth.
    W=np.maximum(r*r+s*s,1e-8)
    z=(u*r+v*s)/W
    perp2=(u*s-v*r)**2/W
    k=1.6*np.sqrt(W)/sig
    cdf=np.tanh(.5*k*(z+1))-np.tanh(.5*k*(z-1))
    wgt=np.exp(-.5*perp2/sig**2)*cdf/(4*np.sqrt(W)*sig*np.sqrt(2*np.pi))
    den=np.bincount(a,weights=wgt,minlength=len(sky))
    return np.log(1+den/.00035)
def fit(p,sky,points,steps,sigs=(12,8,5),d=2806.,width=198.,tilt=.1,weights=None):
    if weights is None:weights=np.ones(len(sky))
    p=np.array(p,dtype=float,copy=True)
    steps=np.asarray(steps,dtype=float)
    pairs=npairs(p,sky,points,d,tilt)
    def score(p,sig):return trial(p,pairs,sky,sig,d,width,tilt)@weights
    for sig in sigs:
        for i in range(10):
            old=p.copy()
            for j in np.argsort(steps)[::-1]:
                if not steps[j]: continue
                q=p*0;q[j]=steps[j]*max(.15,.80**i)*sig/8.
                f0=score(p,sig)
                f1=score(p+q,sig)
                f2=score(p-q,sig)
                step=(np.clip(.5*(f1-f2)/(2*f0-f1-f2),-1,1) if 2*f0>f1+f2 else np.sign(f1-f2))
                p+=q*step
            if np.linalg.norm(old-p)<5e-5: break
    return p,score(p,sigs[-1])
if __name__=='__main__':
    sky,points=coords9(),coords4()
    for delta in [0,-1.,-.5,.5,1.]:
        p,score=fit([214.55,46.56,6-delta,delta,2690],sky,points,[.18,.15,.4,0,0])
        print('tilt',p.round(4),score)
    p,score=fit([214.55,46.56,6,0,2690],sky,points,[.18,.15,.4,0,0],tilt=0.)
    print('no tilt',p.round(4),score)
