"""T1 2026-12-17: scalar-induced GWs from an early matter era (EMD) ending at eta_R, for a narrow
curvature peak at k*. Units k*=1. P_h = 4 int dv du K^2 I^2 P_z P_z ; I''+2H I'+k^2 I = k^2 f ,
f = 2 Phi Phi + sum_i 3 H^2 Om_i (1+w_i) v_i v_i, v = theta/k^2  (T per unit zeta, Phi_MD=3/5).
Omega_RD(k) = (1/24)(k/aH)^2 <P_h>  (per unit A^2, sub-horizon, radiation era)."""
import numpy as np
from scipy.integrate import solve_ivp
S3=np.sqrt(3.)
def j1(x): return np.sin(x)/x**2-np.cos(x)/x
def y1(x): return -np.cos(x)/x**2-np.sin(x)/x
def dj1(x): return 2*np.cos(x)/x**2-2*np.sin(x)/x**3+np.sin(x)/x
def dy1(x): return np.sin(x)/x**2*2+2*np.cos(x)/x**3-np.cos(x)/x
def rad_phi(y,y0,P0,dP0,k):
    """Phi,Phi' in RD (a~y) from data at y0"""
    z=k*y/S3; z0=k*y0/S3
    F=lambda z,g:g(z)/z; dF=lambda z,g,dg:(dg(z)/z-g(z)/z**2)*k/S3
    M=np.array([[F(z0,j1),F(z0,y1)],[dF(z0,j1,dj1),dF(z0,y1,dy1)]])
    A,B=np.linalg.solve(M,[P0,dP0])
    return A*F(z,j1)+B*F(z,y1), A*dF(z,j1,dj1)+B*dF(z,y1,dy1)
class Sudden:
    """MD a=(eta/eR)^2, then RD a=2eta/eR-1 ; Phi,Phi' continuous"""
    def __init__(s,xR,ymax=3000.,d=0.02):
        s.xR=xR; n1=int(xR/d)+1; e1=np.linspace(1e-6,xR,n1); e2=np.arange(xR,xR+ymax,d)
        s.parts=[(e1,(e1/xR)**2,None),(e2,2*e2/xR-1,e2-xR/2)]
        s.eta=np.r_[e1,e2]; s.a=np.r_[s.parts[0][1],s.parts[1][1]]
        s.w=np.r_[trapw(e1),trapw(e2)]
        s.yend=e2[-1]-xR/2
    def af(s,p,q,damp=None):
        e1,a1,_=s.parts[0]; e2,a2,y=s.parts[1]
        f1=np.full(e1.size,.36*(10/3))
        o=[rad_phi(y,s.xR/2,.6,0.,k) for k in (p,q)]
        if damp is not None: o=[(P*damp(k,y),dP*damp(k,y)) for (P,dP),k in zip(o,(p,q))]
        (P,dP),(Q,dQ)=o
        f2=2*P*Q+(P+y*dP)*(Q+y*dQ)
        return np.r_[a1*f1,a2*f2]
def trapw(x):
    w=np.zeros_like(x); d=np.diff(x); w[:-1]+=d/2; w[1:]+=d/2; return w
def amp2(bg,k,af):
    """a^2 <I^2> late = k^2/2 |int a f e^{ik eta}|^2, returned as (k/aH)^2<I^2> = (k y/a)^2 * ..."""
    J=np.exp(1j*np.outer(k,bg.eta))@(bg.w*af)
    r=bg.yend/bg.a[-1]             # y/a const in RD
    return (k*r)**2*k**2*np.abs(J)**2/2
def omega_delta(bg,k,af):
    """delta-function spectrum, per A^2"""
    g=np.clip(1-k**2/4,0,None)**2*(1/k**2)
    return 4*g*amp2(bg,k,af)/24
def omega_logn(bg,ks,D,n=13,damp=None):
    """lognormal P=A/(sqrt(2pi)D) exp(-ln^2/2D^2); midpoint in (ln p, ln q)"""
    l=np.linspace(-3*D,3*D,n); wl=np.exp(-l**2/2/D**2); wl/=wl.sum(); out=np.zeros(ks.size)
    for i in range(n):
        for j in range(i,n):
            p,q=np.exp(l[i]),np.exp(l[j]); m=2 if j>i else 1
            v,u=p/ks,q/ks
            Kk=np.where((ks<p+q)&(ks>abs(p-q)),(4*v**2-(1+v**2-u**2)**2)/(4*u*v),0)**2
            out+=m*wl[i]*wl[j]*4*Kk*u*v*amp2(bg,ks,bg.af(p,q,damp))/24
    return out
