# rough two-component SED: M dwarf (PS1 mean colours, approximate, Best+2018-like) + blackbody white dwarf
import numpy as np
SP=np.array([2,3,4,5,6]); GR=[1.19,1.22,1.24,1.28,1.35]; RI=[1.05,1.32,1.64,1.96,2.18]; IZ=[.48,.61,.75,.90,1.00]; ZY=[.26,.31,.38,.46,.52]
lam=dict(g=4810,r=6170,i=7520,z=8660,y=9620)
def bb(l,T): l=l*1e-10; return 1e40*2*6.626e-34*3e8/l**3/(np.exp(6.626e-34*3e8/(l*1.381e-23*T))-1)/1e40
def fit(m,plx,err=.05):
    best=[]; b='grizy'; obs=np.array([m[k] for k in b]); f=10**(-.4*(obs+48.6)); d=1000/plx*3.086e18
    for s in np.arange(2,6.05,.1):
        c=np.array([0,-np.interp(s,SP,GR),-np.interp(s,SP,GR)-np.interp(s,SP,RI),0,0]); c[3]=c[2]-np.interp(s,SP,IZ); c[4]=c[3]-np.interp(s,SP,ZY); M=10**(-.4*c)
        for T in range(4000,20001,250):
            W=np.array([bb(lam[k],T) for k in b])*1e3*np.pi   # erg/s/cm2/Hz surface flux
            A=np.c_[M/f,W/f]/err; x,*_=np.linalg.lstsq(A,np.ones(5)/err,rcond=None)
            if (x<=0).any(): continue
            chi=((A@x-1/err)**2).sum(); R=np.sqrt(x[1])*d/6.96e10; best.append((chi,s,T,R,x[0]*M[0]/f[0]))
    best.sort(); c0=best[0][0]; ok=[q for q in best if q[0]<c0+4 and .004<q[3]<.03]
    return best[0],((min(q[1] for q in ok),max(q[1] for q in ok)),(min(q[2] for q in ok),max(q[2] for q in ok)),(min(q[3] for q in ok),max(q[3] for q in ok))) if ok else None
if __name__=='__main__':
    print('J1435',fit(dict(g=18.2616,r=17.3738,i=16.0259,z=15.3425,y=14.965),12.058))
    print('J1101',fit(dict(g=21.8622,r=20.8839,i=19.2821,z=18.5129,y=18.1509),2.3))
