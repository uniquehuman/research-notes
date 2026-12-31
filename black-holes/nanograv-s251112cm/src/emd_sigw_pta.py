"""Main table: SIGW power of the EMD channel that makes S251112cm-like PBH vs NANOGrav 15 yr.
Input ssm.csv = ssm_sigma_req_2026-12-16.csv. Statistic R: Om_eff = P f T_obs (all line power in one 1/T bin)
over the NANOGrav power law A=6.4e-15, gamma=3.2 (2306.16213)."""
from emd_decay import *
import csv
Tobs=16.03*3.156e7; H100=3.2408e-18; fyr=1/3.156e7
def om_pl(f,A=6.4e-15,g=3.2): return 2*np.pi**2/3/H100**2*f**2*A**2*(f/fyr)**(3-g)
gT=np.array([1e-3,2e-3,5e-3,1e-2,2e-2,3e-2,5e-2,.1]); gs=np.array([10.6,10.7,10.74,10.76,11.2,12.1,14.2,17.6])
g=lambda T:np.interp(np.log(T),np.log(gT),gs)
red=lambda T:2.47e-5*g(T)/2*(3.91/g(T))**(4/3)
def nu_damp(T):
    """viscous damping of sound by neutrinos: dlnPhi/dt=-(2/15)(rho_nu/rho) k_phys^2 tau ; tau^-1=1.04 G_F^2 T^5 (rough)"""
    G=1.04*(1.166e-5)**2*T**5; H=1.66*np.sqrt(g(T))*T**2/1.2209e19
    r0=H/G; fn=5.25/g(T)
    # rate/H=(2/15) fn (k/aH)^2 tauH, (k/aH)^2~y^2, tauH~y^3, dlna=dln y -> int = (2/15) fn (k/aH)_R^2 r0 (s^5-1)/5
    return lambda kk,y,yR: np.exp(-np.clip((2/15)*fn*(kk*yR)**2*r0*(np.maximum(y/yR,1)**5-1)/5,0,300)), G/H
ks=np.unique(np.r_[np.linspace(.05,1.1,60),np.linspace(1.1,1.2,60),np.linspace(1.2,1.98,40)])
def P(bg,damp=None): 
    return np.trapezoid(omega_delta(bg,ks,bg.af(1,1,damp)),np.log(ks))
if __name__=='__main__':
    rows=[r for r in csv.DictReader(open('ssm.csv')) if float(r['M_PBH'])==.5 and float(r['f_PBH'])==.01]
    Ds=(100,250,500); xr={D:2*np.sqrt(6)*D**(1/3) for D in Ds}
    laws=[('sudden',0)]+[('pow',n) for n in (.03,.1,.2,1/3,.45,.6,.8,1.,1.5,2.,3.)]+[('exp',1)]
    obj={}; Pw={}
    for kd,n in laws:
        B=None if kd=='sudden' else Decay(kd,n)
        for D in Ds:
            b=Sudden(xr[D],1000) if B is None else B.setup(xr[D],1000)
            Pw[kd,n,D]=P(b)
    print('# P=int Om_RD dlnk / A^2'); 
    for kd,n in laws: print(kd,'%.3f'%n,['%.4g'%Pw[kd,n,D] for D in Ds])
    print('# M=0.5, f=1%: gamma_M D T_RH f_line[nHz] fT A | Omh2_power(sudden) OmPL | R for each law | R sudden+nu damping (Gnu/H) | n(R=10) n(R=1)')
    out=[]
    for r in rows:
        gm,D,T,fs=float(r['gamma_M']),int(float(r['D_tH'])),float(r['T_RH_MeV'])/1e3,float(r['f_Hz'])
        A=float(r['var_zeta_NRfloor']); fl=1.155*fs; pl=om_pl(fl)
        c=A*A*red(T)*fl*Tobs/pl; R={(k,n):c*Pw[k,n,D] for k,n in laws}
        dm,gh=nu_damp(T); b=Sudden(xr[D],1000); Rd=c*P(b,lambda kk,y:dm(kk,y,xr[D]/2))
        ns=np.array([0]+[n for k,n in laws if k=='pow']); v=np.log([R['sudden',0]]+[R['pow',n] for k,n in laws if k=='pow'])
        cr=[np.interp(-np.log(q),-v,ns) if v[0]>np.log(q) else np.nan for q in (10,1)]
        print('%.2f %d %.1f %.2f %.1f %.3g | %.3g %.3g | '%(gm,D,T*1e3,fl*1e9,fl*Tobs,A,A*A*red(T)*Pw['sudden',0,D],pl)+' '.join('%.3g'%R[x] for x in laws)+' | %.3g (%.0f) | %.2f %.2f'%(Rd,gh,*cr))
        out.append([gm,D,T*1e3,fl*1e9,A,A*A*red(T)*Pw['sudden',0,D],pl]+[R[x] for x in laws]+[Rd]+cr)
    with open('sigw_pta_2026-12-17.csv','w',newline='') as fh:
        w=csv.writer(fh); w.writerow(['gamma_M','D','T_RH_MeV','f_line_nHz','A_zeta','Omh2_lineP_sudden','Omh2_NG15_PL']+['R_%s_%.3g'%x for x in laws]+['R_sudden_nudamp','n_R10','n_R1'])
        for o in out: w.writerow(['%.4g'%z for z in o])
