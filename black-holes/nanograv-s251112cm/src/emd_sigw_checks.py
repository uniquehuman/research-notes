"""check vs fit Eq.(125) of 2511.07266: flat spectrum cut at kmax=1 -> Om/A^2 = 7e-7 x_R^7 for xmax^(5/6)<x_R<xmax"""
from emd_sigw import *
def flat(bg,ks,n,lmin=-3):
    l=lmin*(np.arange(n)+.5)/n; dl=-lmin/n; af={}
    out=np.zeros(ks.size)
    for i in range(n):
        for j in range(i,n):
            p,q=np.exp(l[i]),np.exp(l[j]); v,u=p/ks,q/ks
            K=np.where((ks<p+q)&(ks>abs(p-q)),(4*v*v-(1+v*v-u*u)**2)/(4*u*v),0)**2
            out+=(2 if j>i else 1)*dl*dl*4*K*u*v*amp2(bg,ks,bg.af(p,q))/24
    return out
ks=np.array([.3,.5,.6,.7,.8,.9,1.,1.1,1.3,1.6])
for x in (30.,60.):
  for n in (30,60):
    o=flat(Sudden(x,300,.05),ks,n); print('xmax',x,'n',n); print('  k/kmax',ks); print('  Om/A2 ',np.array2string(o,precision=3)); print('  /7e-7x^7',np.array2string(o/(7e-7*(ks*x)**7),precision=3),flush=True)

# ---- RD, delta spectrum, closed form
# validation: pure RD, delta spectrum, vs Kohri-Terada closed form
class RD:
    def __init__(s,Y=4000,d=.02):
        s.eta=np.arange(1e-3,Y,d); s.a=s.eta.copy(); s.w=trapw(s.eta); s.yend=s.eta[-1]
bg=RD(); z=bg.eta/S3
T=2/3*3*j1(z)/z; dT=2*(dj1(z)/z-j1(z)/z**2)/S3
T[z<.05]=2/3; dT[z<.05]=-(2/3)*z[z<.05]/5/S3
f=2*T**2+(T+bg.eta*dT)**2
k=np.array([.05,.2,.5,.8,1.,1.1,1.2,1.4,1.7,1.9])
num=omega_delta(bg,k,bg.a*f)
A=3*k**2-2
an=3/64*((4-k**2)/4)**2*k**2*A**2*(np.pi**2*A**2*(k<2/S3)+(4+A*np.log(abs(1-4/(3*k**2))))**2)
for r in zip(k,num,an,num/an): print('%.2f %.5g %.5g %.4f'%r)
