import sys; sys.path.insert(0,'/tmp/lpt'); from sed import *; import pandas as pd
def fitR(m,plx,R,err=.06):
    b=[k for k in 'grizy' if np.isfinite(m[k])]; f=10**(-.4*(np.array([m[k] for k in b])+48.6)); d=1000/plx*3.086e18; o=[]
    for s in np.arange(2,6.05,.1):
        c=dict(g=0); c['r']=c['g']-np.interp(s,SP,GR); c['i']=c['r']-np.interp(s,SP,RI); c['z']=c['i']-np.interp(s,SP,IZ); c['y']=c['z']-np.interp(s,SP,ZY); M=np.array([10**(-.4*c[k]) for k in b])
        for T in np.r_[3500:12001:125,12500:40001:500]:
            W=np.array([bb(lam[k],T) for k in b])*1e3*np.pi*(R*6.96e10/d)**2; a=((M/f)*(1-W/f)).sum()/((M/f)**2).sum()
            if a<0: continue
            o.append((float(((((a*M+W)/f-1)/err)**2).sum()),round(float(s),1),float(T),float((W/f)[0])))
    o.sort(); return o[0]
if __name__=='__main__':
    print('J1101 R=.0125',fitR(dict(g=21.8622,r=20.8839,i=19.2821,z=18.5129,y=18.1509),1/.504,.0125),'R=.009',fitR(dict(g=21.8622,r=20.8839,i=19.2821,z=18.5129,y=18.1509),1/.504,.009))
    H=pd.read_parquet('hits.parquet'); z=pd.concat([pd.read_parquet(f) for f in __import__('glob').glob('P/*.parquet')]) if 0 else None
    Q=pd.read_parquet('ps.parquet',columns=['source_id','gMeanPSFMag','rMeanPSFMag','iMeanPSFMag','yMeanPSFMag']).merge(H[['source_id']],on='source_id').set_index('source_id'); r=[]
    for h in H.itertuples():
        if h.source_id not in Q.index or not h.ri>.6: continue
        q=Q.loc[h.source_id]; m=dict(g=q.gMeanPSFMag,r=q.rMeanPSFMag,i=q.iMeanPSFMag,z=np.nan,y=q.yMeanPSFMag)
        a=fitR(m,h.parallax,.0125); b=fitR(m,h.parallax,.009); r.append(dict(source_id=h.source_id,ra=h.ra,dec=h.dec,d=1000/h.parallax,G=h.phot_g_mean_mag,ph=h.ph,P2=2*h.ph,a1=h.amp1,a2=h.amp2,a3=h.amp3,logfap=h.logfap,SpT=a[1],T125=a[2],T09=b[2],chi=a[0],fg=a[3],chen=h.chenT))
    r=pd.DataFrame(r).sort_values('T125'); r.to_parquet('sedhits.parquet'); print(r.round(3).to_string())
