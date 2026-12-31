"""R = line power / NANOGrav-15 power law, all masses, plus f_PBH dependence (uses emd_sigw_pta.py)."""
from emd_sigw_pta import *
Pw={D:(P(Sudden(xr,1000)),P(Decay('pow',1/3).setup(xr,1000)),P(Decay('exp',1).setup(xr,1000))) for D in(100,250,500) for xr in [2*np.sqrt(6)*D**(1/3)]}
R=list(csv.DictReader(open('ssm.csv')))
print('# M gamma_M D | T_RH MeV, line nHz | R sudden, n=1/3, const Gamma | factor on R if PL is A=2.4e-15,13/3 | dlnR/dlnf')
for M in ('0.35','0.5','1'):
  for gm in ('1','0.2','0.05'):
    for D in (100,250,500):
      q=[r for r in R if r['M_PBH']==M and r['gamma_M']==gm and r['D_tH']==str(D)]
      f=np.array([float(r['f_PBH']) for r in q]); A=np.array([float(r['var_zeta_NRfloor']) for r in q]); s=2*np.polyfit(np.log(f),np.log(A),1)[0]
      i=2; T=float(q[i]['T_RH_MeV'])/1e3; fl=1.155*float(q[i]['f_Hz']); c=A[i]**2*red(T)*fl*Tobs/om_pl(fl)
      print(M,gm,D,'| %.1f %.1f | %.3g %.3g %.2g | %.2f | %.3f'%(T*1e3,fl*1e9,*[c*x for x in Pw[D]],om_pl(fl)/om_pl(fl,2.4e-15,13/3),s))
