"""EMD ending by decay: 'exp' (constant Gamma) or 'pow' rho_m a^3 ~ (1-t/te)^n (n=1/3: PBH evaporation).
Linear two-fluid perturbations (MB95 + decay terms, Inomata+ 2020) ; rho_m a^3=1,a=1,H=1 initially.
xR = 2k/(aH)_eqv , equivalent sudden transition: extrapolated MD and RD asymptotes cross at a_eqv."""
from emd_sigw import *
class Decay:
    def __init__(s,kind,n,te=1e4):
        s.kind,s.n,s.te=kind,n,te
        s.u1=(22/n if kind=='pow' else 30.)
        s.u0=-np.log1p(-2/3/te) if kind=='pow' else 2/3/te
        b=s.solve(1e-6); s.aeqv=b['r'][-1]    # rho_r a^4 final = a_eqv
        s.b=b
    def step(s,u):
        if s.kind=='pow': return s.te*np.exp(-u), s.n      # dt/du, Gamma dt/du
        return s.te, 1.
    def rhs(s,u,Y,k):
        a,eta,lm,r,P,dm,tm,dr,tr=Y; D,g=s.step(u)
        rm=np.exp(lm)/a**3; rr=r/a**4; H=np.sqrt(rm+rr); cH=a*H; Om=rm/(rm+rr); Or=1-Om; de=D/a; R=rm/rr
        dP=(-cH*P+1.5*cH**2*(Om*tm+4/3*Or*tr)/k**2)*de
        return [a*H*D,de,-g,np.exp(lm)*a*g,dP,-tm*de+3*dP-g*P,(-cH*tm+k*k*P)*de,
                -4/3*tr*de+4*dP+g*R*(dm-dr+P),(k*k/4*dr+k*k*P)*de-g*R*.75*(4/3*tr-tm)]
    def solve(s,k,grid=None):
        P=.6; dm=-2*P-2/3*k*k*P; t=2/3*k*k*P
        Y0=[1.,2.,0.,.4*(s.n if s.kind=='pow' else 1.)/s.te,P,dm,t,dm,t]
        so=solve_ivp(s.rhs,(s.u0,s.u1),Y0,args=(k,),method='LSODA',rtol=1e-8,atol=1e-12,dense_output=grid is not None)
        Y=so.y if grid is None else so.sol(grid)
        return dict(zip('a eta lm r P dm tm dr tr'.split(),Y))
    def k_of(s,xR): return xR/2/np.sqrt(s.aeqv)      # (aH)_eqv = aeqv^-1/2
    def setup(s,xR,ymax=1500,d=.02):
        """units rescaled to k*=1"""
        s.ks=s.k_of(xR); s.xR=xR
        uu=np.linspace(s.u0,s.u1,20000) if s.kind=='exp' else np.r_[np.linspace(s.u0,1,8000)[:-1],np.linspace(1,s.u1,12000)]
        b=s.solve(1e-6,uu); e=b['eta']*s.ks
        m=int((e[-1]-e[0])/d); eg=np.linspace(e[0],e[-1],m); s.ug=np.interp(eg,e,uu)
        # add u-tail where eta saturates (pow): keep original nodes as well
        s.ug=np.unique(np.r_[s.ug,uu])
        bb=s.solve(1e-6,s.ug); s.e1=bb['eta']*s.ks; s.a1=bb['a']
        rf=bb['r'][-1]; s.ye=bb['a'][-1]/np.sqrt(rf)*s.ks    # y = a/(a^2 H)= a/sqrt(r)
        s.y=np.arange(s.ye,s.ye+ymax,d); a2=s.a1[-1]*s.y/s.ye
        s.eta=np.r_[s.e1,s.e1[-1]+s.y-s.ye]; s.a=np.r_[s.a1,a2]; s.w=np.r_[trapw(s.e1),trapw(s.y)]; s.yend=s.y[-1]; s.c={}
        return s
    def mode(s,p):
        p=float(p)
        if p not in s.c:
            b=s.solve(p*s.ks,s.ug); k=p*s.ks
            rm=np.exp(b['lm'])/b['a']**3; rr=b['r']/b['a']**4; cH=b['a']*np.sqrt(rm+rr); Om=rm/(rm+rr)
            dP=(-cH*b['P']+1.5*cH**2*(Om*b['tm']+4/3*(1-Om)*b['tr'])/k**2)/s.ks
            en=(-(k*k+3*cH**2)*b['P']-1.5*cH**2*(Om*b['dm']+(1-Om)*b['dr']))/(3*cH)/s.ks
            s.err=np.max(np.abs(en-dP)/(np.abs(dP)+.6))
            vm=cH*b['tm']/k**2*np.sqrt(3*Om); vr=cH*b['tr']/k**2*np.sqrt(4*(1-Om))
            s.c[p]=(b['P'],vm,vr,rad_phi(s.y,s.ye,b['P'][-1],dP[-1],p))
        return s.c[p]
    def af(s,p,q,damp=None):
        P,vm,vr,(F,dF)=s.mode(p); Q,wm,wr,(G,dG)=s.mode(q)
        f1=2*P*Q+vm*wm+vr*wr; f2=2*F*G+(F+s.y*dF)*(G+s.y*dG)
        return np.r_[s.a1*f1,s.a[s.e1.size:]*f2]
