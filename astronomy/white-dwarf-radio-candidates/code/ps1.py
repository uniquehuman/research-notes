import s3fs,pyarrow.parquet as pq,pandas as pd,numpy as np,healpy as hp,io
from concurrent.futures import ThreadPoolExecutor as T
import pyarrow.fs as pfs,os
F=pfs.S3FileSystem(anonymous=True,region='us-east-1',proxy_options=os.environ.get('HTTPS_PROXY'))
S=s3fs.S3FileSystem(anon=True); B='stpubdata/panstarrs/ps1/public/hats/otmo/otmo/'
PI=pd.read_csv(io.BytesIO(S.cat(B+'partition_info.csv'))); H=set(map(tuple,PI[['Norder','Npix']].values.tolist()))
CC=['objID','raMean','decMean','nDetections']+[b+'MeanPSFMag'+s for b in 'grizy' for s in ['','Err']]
def part(ra,dec):
    for o in range(3,12):
        p=int(hp.ang2pix(2**o,ra,dec,nest=True,lonlat=True))
        if (o,p) in H: return o,p
def load(op,box=None):
    fl=[('raMean','>=',box[0]),('raMean','<=',box[1]),('decMean','>=',box[2]),('decMean','<=',box[3])] if box else None
    for k in range(4):
        try: return pq.read_table(f'{B}dataset/Norder={op[0]}/Dir={op[1]//10000*10000}/Npix={op[1]}.parquet',filesystem=F,columns=CC,filters=fl,partitioning=None).to_pandas().replace(-999,np.nan)
        except Exception as e: err=e
    print('PS1 fail',op,err)
def cone(ra,dec,r=5):
    p=part(ra,dec)
    if p is None: return None
    q=r/3600; c=np.cos(np.radians(dec)); d=load(p,(ra-q/c,ra+q/c,dec-q,dec+q))
    if d is None: return None
    d['sep']=3600*np.hypot((d.raMean-ra)*c,d.decMean-dec); return d[d.sep<r].sort_values('sep')
