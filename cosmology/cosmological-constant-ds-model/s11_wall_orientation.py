"""Step 11. Does another orientation of the magnetic flux on the wall help? Reduced model of step 8 with
F ~ dx^du (paper), dx^dv, dx^ds; the y-orientations follow from (x,u)<->(y,v), n1<->n2. Only the energy is
compared: whether a wall bundle with the glides exists for dx^dv, dx^ds was not checked."""
import multiprocessing as mp
import os

import numpy as np

import s8_twist_table as T
from common import write_csv
from scipy.optimize import root
Q,PI=T.Q,T.PI
def expo(phi,j):
    s=2/(3-phi); d=np.array([2,1+phi,2,1+phi,2.5+phi/2]); d[j]+=1-phi
    return s*d+(1-s)*np.array([2,2,6,0,4.]),s
def shp(dl,phi,j,y0):
    t,_=expo(phi,j); y0=y0-y0.mean()+np.log(150.)
    def f(q):
        y=y0+T.BAS.T@q
        if np.max(np.abs(y-np.log(150.)))>4: return 1e2*(1+np.abs(q))
        D,g=T.casimir(y,1-dl); return T.BAS@(g/D+t)
    r=root(f,np.zeros(4),options=dict(xtol=1e-11,maxfev=250)); return np.max(np.abs(f(r.x)))<1e-8,y0+T.BAS.T@r.x
def fin(dl,phi,j,y,n2=2/3,w=1.,R=.5):
    _,s=expo(phi,j)
    def S(y):
        L=np.exp(y);U,V,F,W,Z=L;XY=R*U*V*F*F*Z/Q
        return 2*np.sqrt(2*Q*w/(3*Z*L[j]**2)/(1-phi))*Q*n2/(2*U*W*Z)/XY
    y=y+np.log(S(y)/T.casimir(y,1-dl)[0]/s)/-1.5
    L=np.exp(y);U,V,F,W,Z=L;XY=R*U*V*F*F*Z/Q;D=T.casimir(y,1-dl)[0]
    M2=2*XY*U*V*F*W*Z/16/(2*PI)**8; g=2*np.sqrt((1-s)*D)*XY*F*Z/Q
    A=2*Q*w/(3*Z*L[j]**2); n1=np.sqrt(A*phi/(1-phi))*2*V*W*Z/Q
    return y,2*(1-s)*D/M2,g,n1,D,L
def hes(dl,j,y0,g,n1,D,n2=2/3,w=1.,R=.5):
    def E(y):
        L=np.exp(y);U,V,F,W,Z=L;XY=R*U*V*F*F*Z/Q
        S=2*np.sqrt(2*Q*w/(3*Z*L[j]**2)+(Q*n1/(2*V*W*Z))**2)*Q*n2/(2*U*W*Z)/XY
        return (S+(Q*g/(XY*F*Z))**2/4-T.casimir(y,1-dl)[0])/(XY*U*V*F*W*Z)
    L=np.exp(y0);vol=R*L[0]*L[1]*L[2]**2*L[4]/Q*np.prod(L);h=2e-3;I=np.eye(5)*h;H=np.zeros((5,5))
    for a in range(5):
        for b in range(a,5): H[a,b]=H[b,a]=(E(y0+I[a]+I[b])-E(y0+I[a]-I[b])-E(y0-I[a]+I[b])+E(y0-I[a]-I[b]))/(4*h*h)
    return np.linalg.eigvalsh(H*vol/D)[0]
def job(a):
    j,dl=a; rng=np.random.default_rng(5); best=(np.inf,0,None)
    for phi in (0.,.1,.2,.35,.5,.7):
        for _ in range(14):
            y0=np.log(150)+rng.normal(0,.5,5)+np.array([0,0,rng.uniform(0,1.8),.5-rng.uniform(0,2.5),0])
            ok,y=shp(dl,phi,j,y0)
            if not ok: continue
            y,l,g,n1,D,L=fin(dl,phi,j,y)
            if l<best[0] and hes(dl,j,y,g,n1,D)>0: best=(l,phi,np.round(L))
    return j,dl,best
if __name__=='__main__':
    cases={1/6:[(4,2/3,1)],1/3:[(8,4/3,1)],1/2:[(12,2,1),(8,2,1.5)],2/3:[(16,4/3,1),(8,4/3,1)],5/6:[(4,2/3,1)],1.:[(24,4,1),(12,4,1),(16,4,1.5)]}
    rows = []
    with mp.Pool(int(os.environ.get("JOBS", min(8, os.cpu_count() or 2)))) as p:
        for j, dl, b in p.imap(job, [(j, d) for d in cases for j in (0, 1, 3)], chunksize=1):
            for N, n2, w in cases[dl]:
                lam = 1.382e-3 * b[0] * (N * N / 16) ** -15 * (n2 / (2 / 3)) ** 14 * w ** 7
                rows.append(dict(orientation="x-" + "uvfsz"[j], N=N, delta=dl, n2=n2, wall=w, phi=b[1], lam=lam))
    write_csv("wall_orientation.csv", rows, ["orientation", "N", "delta", "n2", "wall", "phi", "lam"])
    for N, dl in sorted({(r["N"], r["delta"]) for r in rows}):
        q = {r["orientation"]: r["lam"] for r in rows if (r["N"], r["delta"]) == (N, dl)}
        print("N=%2d delta=%.3f  " % (N, dl) + "  ".join("%s: %.2e" % kv for kv in q.items()))
        assert min(q, key=q.get) == "x-u"
    print("PASS  the paper's orientation x-u has the smallest Lambda in every sector")
