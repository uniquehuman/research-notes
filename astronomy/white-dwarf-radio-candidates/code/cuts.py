import numpy as np, pandas as pd
xs=[0.8,1,1.2,1.4,1.6,1.8,2,2.2,2.4,2.6,2.8,3,3.2,3.5]; ys=[5,6,6.7,7.25,7.8,8.3,8.9,9.5,10.15,10.9,11.55,12.1,12.6,13.3]
def feats(d):
    d=d.copy(); G=d.phot_g_mean_mag; x=d.phot_bp_mean_mag-d.phot_rp_mean_mag
    d['bprp']=x; d['MG']=G+5*np.log10(np.clip(d.parallax,1e-6,None)/100); d['off']=d.MG-np.interp(x,xs,ys)
    f=np.where(x<0.5,1.154360+0.033772*x+0.032277*x**2,np.where(x<4,1.162004+0.011464*x+0.049255*x**2-0.005879*x**3,1.057572+0.140537*x))
    d['Cs']=(d.phot_bp_rp_excess_factor-f)/(0.0059898+8.817481e-12*G**7.618399)
    d['plxsn']=d.parallax/d.parallax_error; d['vt']=4.74*np.hypot(d.pmra,d.pmdec)/d.parallax
    d['var']=np.sqrt(d.phot_g_n_obs)/d.phot_g_mean_flux_over_error
    return d
def frozen(d,noC=False):
    m=(d.plxsn>=5)&(d.ruwe<1.6)&(d.bprp>.8)&(d.bprp<3.5)&(d.off>=1.2)&(d.MG<2.7*d.bprp+10.7)&(d.vt<200)
    return m if noC else m&((d.Cs.abs()<4)|((d.Cs<10)&(d['var']>0.1)))
