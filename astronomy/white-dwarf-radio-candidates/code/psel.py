import glob,pandas as pd,numpy as np
P=pd.concat([pd.read_parquet(f) for f in glob.glob('P/*.parquet')]).drop_duplicates('source_id'); D=pd.read_parquet('sample.parquet').merge(P,on='source_id')
RI=[-1,.1,.2,.3,.4,.5,.6,.8,1,1.2,1.4,1.6,1.8,2.2,3]; GR=[-.3,.35,.58,.8,.95,1.06,1.13,1.19,1.18,1.18,1.18,1.22,1.28,1.35,1.4]
D['gr']=D.gMeanPSFMag-D.rMeanPSFMag; D['ri']=D.rMeanPSFMag-D.iMeanPSFMag; D['iy']=D.iMeanPSFMag-D.yMeanPSFMag; D['egr']=np.hypot(D.gMeanPSFMagErr,D.rMeanPSFMagErr)
D['dgr']=D.gr-np.interp(D.ri,RI,GR); D['blue']=(D.dgr<-.15)&(D.dgr<-2*D.egr); D['pmsn']=np.hypot(D.pmra/D.pmra_error,D.pmdec/D.pmdec_error)
D.to_parquet('ps.parquet')
print(len(P),len(D),D.gr.notna().sum(),D.blue.sum())
r=D[(D.ri>.5)&(D.nDetections>15)]; print('dgr percentiles',np.percentile(r.dgr.dropna(),[1,5,16,50,84,95]).round(3))
s=D[D.blue&(D.nDetections>15)&(D.dgr<-3*D.egr)&(D.pmsn>8)]; 
for a in [5,7,10]: 
    z=s[s.plxsn>a]; print(a,len(z),'ri>.8',(z.ri>.8).sum(),'ri<.8',(z.ri<=.8).sum(),'g<20.5',(z.gMeanPSFMag<20.5).sum())
print(s[s.source_id.isin([855784912471554176,6050296829033196032,1597621426298361216,1339851572390346880])][['source_id','gr','ri','dgr']])
