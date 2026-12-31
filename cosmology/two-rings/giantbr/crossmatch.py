"""Match Lopez et al. Big Ring systems to the original Anand et al. DR16 FITS.
Run python crossmatch.py /path/to/SDSS_DR16_QSO_based_MgII_Absorber_Catalog.fits.
Only numpy and the standard library are required. No network access.
"""
from pathlib import Path
import numpy as np
import csv, json, hashlib, sys

base=Path(__file__).resolve().parent
name="SDSS_DR16_QSO_based_MgII_Absorber_Catalog.fits"
file=Path(sys.argv[1]) if len(sys.argv)>1 else base/name
sha=hashlib.sha256(file.read_bytes()).hexdigest()
if sha!="c833156aadfd7566a4122d1d9f5ec975fd1f41711c8ecddd380e6963dbfb49eb":
    raise ValueError("This is not the FITS file used in this analysis. Check the version and checksum.")
def header(f):
    fields={}
    while True:
        block=f.read(2880)
        if len(block)!=2880: raise ValueError("Incomplete header")
        for i in range(0,len(block),80):
            line=block[i:i+80].decode('ascii')
            key=line[:8].strip()
            if key=='END': return fields
            if line[8:10]=='= ':
                fields[key]=line[10:].split('/')[0].strip().strip("'").strip()
with file.open('rb') as f:
    primary,table=header(f),header(f)
    offset=f.tell()
assert primary['SIMPLE']=='T' and primary['NAXIS']=='0'
assert table['XTENSION']=='BINTABLE' and table['NAXIS1']=='224' and table['NAXIS2']=='159524'
assert table['TFIELDS']=='28' and table['PCOUNT']=='0'
dtype=np.dtype([(table[f'TTYPE{i}'], {'D':'>f8','K':'>i8'}[table[f'TFORM{i}']]) for i in range(1,29)])
assert dtype.itemsize==224
all_rows=np.memmap(file,mode='r',dtype=dtype,offset=offset,shape=(159524,))
field=(abs(all_rows['RA_QSO']-216)<8)&(abs(all_rows['DEC_QSO']-50)<6)&(abs(all_rows['Z_ABS']-.802)<.1)
idx=np.flatnonzero(field)
rows=all_rows[idx]
I,U,V,W=np.loadtxt(base/'inner.csv',delimiter=',',skiprows=1).T
ids,R,D,zlo,zhi=np.loadtxt(base/'inner_sky.csv',delimiter=',',skiprows=1).T
ids2,ew,serr=np.loadtxt(base/'ew5.csv',delimiter=',',skiprows=1).T
assert np.array_equal(I,ids) and np.array_equal(I,ids2)
# Flat FLRW, H0=70, Omega_m=0.27. Distances in comoving Mpc.
grid=np.linspace(0,1.5,150001)
invE=(.27*(1+grid)**3+.73)**(-.5)
chi=np.r_[0,np.cumsum((invE[1:]+invE[:-1])*.5*1e-5*299792.458/70)]
dc=np.interp(rows['Z_ABS'],grid,chi)
def rotate(ra0,dec0,roll):
    a0,d0,t=np.deg2rad([ra0,dec0,roll])
    a,d=np.deg2rad(rows['RA_QSO']),np.deg2rad(rows['DEC_QSO'])
    e=np.sin(a-a0)*np.cos(d)
    n=np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(a-a0)
    w=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a-a0)
    return np.c_[dc*(e*np.cos(t)+n*np.sin(t)),dc*(n*np.cos(t)-e*np.sin(t)),dc*w]
# Coarse alignment derived from the digitized axes and colour bins.
xyz=rotate(216.22662,49.79569,np.rad2deg(.292762367))
cost=np.linalg.norm(xyz[None,:,:]-np.c_[U,V,W+2846.15][:,None,:],axis=2)
same_ew=(np.abs(rows['REST_EW_MGII_2796'][None,:]-ew[:,None])<.005)
same_err=(np.abs(rows['ERR_REST_EW_MGII_2796'][None,:]-serr[:,None])<.005)
plausible=cost<4
sel=plausible & same_ew & same_err
assert np.all(sel.sum(1)==1)
j=sel.argmax(1)
assert len(np.unique(j))==51
s=rows[j]
# Cross-check using only Fig. 2 positions and Table 5, with a 0.05 degree
# tolerance for the raster scale. No redshift bins are used in this check.
ds=np.hypot((rows['RA_QSO'][None,:]-R[:,None])*np.cos(np.deg2rad(D[:,None])),rows['DEC_QSO'][None,:]-D[:,None])
check=(ds<.05)&same_ew&same_err
assert np.array_equal(check,sel)
q=rotate(214.57383,46.06251,6.3935)[j]
# Reconstruct the paper's original u0,v0,w0 directly from matched objects:
# w0 toward their centroid, u0 toward ID 1, v0 by right hand rule.
def norm(x): return x/np.linalg.norm(x)
w0=norm(q.mean(0))
u0=norm(q[0]-w0*(w0@q[0]))
v0=np.cross(w0,u0)
orig=(q-q.mean(0))@np.array([u0,v0,w0]).T
diff=orig-np.c_[U,V,W]
cols=['RA_QSO','DEC_QSO','Z_ABS','Z_ABS_ERR','Z_QSO','REST_EW_MGII_2796','ERR_REST_EW_MGII_2796','SNR_2796','SNR_2803','SNR_QSO_MEDIAN','PLATE','MJD','FIBER_ID','PARENT_QSO_ID']
with (base/'inner_matched.csv').open('w',newline='') as f:
    out=csv.writer(f)
    out.writerow(['id','fits_row_1_based',*cols,'chi_mpc','gr_u_mpc','gr_v_mpc','gr_w_mpc','br_u_mpc','br_v_mpc','br_w_relative_mpc','n_within_4mpc','offset_initial_mpc','sky_offset_deg'])
    for k,i in enumerate(j):
        out.writerow([k+1,idx[i]+1,*[rows[c][i] for c in cols],dc[i],*q[k],*orig[k],plausible[k].sum(),cost[k,i],ds[k,i]])
z=s['Z_ABS']
summary=dict(sha256=sha,rows=len(all_rows),candidate_rows=len(rows),unique_matches=len(np.unique(j)),
    max_initial_offset_mpc=cost[np.arange(51),j].max(),max_sky_offset_deg=ds[np.arange(51),j].max(),
    IDs_with_multiple_spectra_before_EW=I[plausible.sum(1)>1].astype(int).tolist(),
    max_rows_per_system=int(plausible.sum(1).max()), distinct_sightlines=len(np.unique(s['PARENT_QSO_ID'])),
    n_zbins_rounded=int(np.sum((z>=zlo-.0005)&(z<=zhi+.0005))),
    ids_outside_nominal_BR_z_range=I[(z<.742)|(z>.862)].astype(int).tolist(),
    zrange=[z.min(),z.max()], depth_radial_mpc=np.ptp(dc[j]),mean_GR_uvw_mpc=q.mean(0).tolist(),
    norm_centroid_mpc=np.linalg.norm(q.mean(0)),max_abs_final_marker_residual_mpc=np.max(np.abs(diff)),
    rms_final_marker_per_coordinate_mpc=np.sqrt(np.mean(diff**2)), median_z_err=np.median(s['Z_ABS_ERR']),
    ids_below_4_2_4=I[(s['SNR_2796']<4)|(s['SNR_2803']<2)|(s['SNR_QSO_MEDIAN']<4)].astype(int).tolist())
txt=json.dumps(summary,indent=2)
print(txt)
(base/'inner_match_audit.json').write_text(txt+'\n')
