import pandas as pd,numpy as np; pd.set_option('display.width',250)
B=pd.read_parquet('ps.parquet'); O=pd.read_parquet('vm.parquet'); X=O.merge(B[['source_id','blue','gr','ri','dgr','egr','nDetections','pmsn','gMeanPSFMag']],on='source_id')
V=pd.read_parquet('vlass.parquet'); from scipy.spatial import cKDTree
def xyz(r,d): r,d=np.radians(r),np.radians(d); return np.c_[np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)]
T=cKDTree(xyz(V.ra.values,V.decl.values)); X['nb']=[len(q)-1 for q in T.query_ball_point(xyz(X.vra.values,X.vde.values),30/206265)]
X['sn']=X.peak_flux/X.isl_rms; X.to_parquet('bl.parquet')
for n,m in [('all',X.k>=0),('blue',X.blue),('blue sep<1',X.blue&(X.sepV<1)),('blue sep<1 nb=0 sn>5',X.blue&(X.sepV<1)&(X.nb<=0)),('blue ri>.8 pm',X.blue&(X.ri>.8)&(X.pmsn>8)),('pmsn>15 sep<1',(X.pmsn>15)&(X.sepV<1))]:
    print(n,'real',(m&(X.k==0)).sum(),'ctrl',round((m&(X.k>0)).sum()/8,1))
print(X[(X.k==0)&X.blue&(X.sepV<1.5)].sort_values('sepV')[['source_id','ra','dec','phot_g_mean_mag','bprp','off','plxsn','pmsn','vt','sepV','peak_flux','sn','nb','gr','ri','dgr','egr','dc_maj']].round(3).to_string())
