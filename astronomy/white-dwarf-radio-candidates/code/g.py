import pyarrow.fs as fs, pyarrow.parquet as pq, pandas as pd, healpy as hp, numpy as np
S=fs.S3FileSystem(anonymous=True,region='us-east-1')
B='stpubdata/gaia/gaia_dr3/public/hats/gaia/dataset/'
PART=pd.read_csv('/tmp/lpt/part.csv')
C=['source_id','ra','dec','parallax','parallax_error','pmra','pmdec','pmra_error','pmdec_error','phot_g_mean_mag','phot_bp_mean_mag','phot_rp_mean_mag','phot_bp_rp_excess_factor','ruwe','phot_g_n_obs','phot_g_mean_flux_over_error']
def path(o,p): return f'{B}Norder={o}/Dir={p//10000*10000}/Npix={p}.parquet'
have=set(map(tuple,PART.values.tolist()))
def findpart(ra,dec):
    for o in range(0,12):
        p=int(hp.ang2pix(2**o,ra,dec,nest=True,lonlat=True))
        if (o,p) in have: return o,p
def cone(ra,dec,r=5):
    o,p=findpart(ra,dec); d=r/3600; c=np.cos(np.radians(dec))
    t=pq.read_table(path(o,p),filesystem=S,columns=C,filters=[('ra','>',ra-d/c),('ra','<',ra+d/c),('dec','>',dec-d),('dec','<',dec+d)]).to_pandas()
    return t
