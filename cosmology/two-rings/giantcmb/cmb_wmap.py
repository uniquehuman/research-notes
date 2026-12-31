"""Numerical WMAP DR5 ILC test. Requires only NumPy and Pillow (for companion imports).
Usage: python3 cmb_wmap.py /path/to/wmap_ilc_9yr_v5.fits
"""
import sys,time,hashlib
import numpy as np
from pathlib import Path
from cmb_apertures import *
from cmb_orientation import qmatch,quad_coeff
RA,DEC,ROLL,D=214.57383,46.06251,6.3935,2837.0478276
SHA256='4501090f824f9140e916339f9e8e490333f6ffe4257a6ee6a02526c8640099a9'
def load_file(path):
    raw=Path(path).read_bytes()
    digest=hashlib.sha256(raw).hexdigest()
    print('sha256',digest,'bytes',len(raw))
    if digest!=SHA256:raise ValueError("This program expects the exact WMAP9 file described in the notes")
    header={}
    for i in range(0,5760,80):
        s=raw[i:i+80].decode('ascii')
        if s[8:10]=='= ':header[s[:8].strip()]=s[10:].split('/')[0].strip().strip("'").strip()
    check=dict(TELESCOP='WMAP',RELEASE='DR5',SKYCOORD='Galactic',ORDERING='NESTED',NSIDE='512',NPIX='3145728',NAXIS1='8',NAXIS2='3145728',TTYPE1='TEMPERATURE',TFORM1='E',TUNIT1='mK, thermodynamic',TTYPE2='N_OBS',TFORM2='E')
    assert all(header[k]==v for k,v in check.items())
    print(check)
    data=np.frombuffer(raw,dtype='>f4',count=2*3145728,offset=5760).reshape(-1,2)
    assert np.all(data[:,1]==1) and np.isfinite(data[:,0]).all()
    sky=1000.*data[:,0].astype(float)
    print('min/mean/sd/max (microkelvin)',sky.min(),sky.mean(),sky.std(),sky.max())
    return sky
def nested_xyz(nside):
    """Vectorized inverse HEALPix NESTED pixel centres in Cartesian coordinates."""
    assert nside>0 and nside&(nside-1)==0
    m=nside*nside
    p=np.arange(m)
    ix,iy=np.zeros_like(p),np.zeros_like(p)
    for k in range(nside.bit_length()-1):
        ix+=((p>>(2*k))&1)<<k
        iy+=((p>>(2*k+1))&1)<<k
    v=np.empty((12,m,3))
    for f,ll in enumerate([1,3,5,7,0,2,4,6,1,3,5,7]):
        jr=(2+f//4)*nside-ix-iy-1
        nr=np.minimum(np.minimum(jr,4*nside-jr),nside)
        z=np.where(jr<nside,1.-nr**2/(3.*nside**2),np.where(jr>3*nside,-1.+nr**2/(3.*nside**2),(2*nside-jr)*(2./(3*nside))))
        phi=(np.pi/4.)*(ll+(ix-iy)/nr)
        t=np.sqrt((1-z)*(1+z))
        v[f,:,0]=t*np.cos(phi)
        v[f,:,1]=t*np.sin(phi)
        v[f,:,2]=z
    return v.reshape(-1,3)
def diagnostics(v,t):
    print('mean xyz',v.mean(0),'second moments',(v.T@v)/len(t))
    x,y,z=v.T
    q=4*np.pi*np.array([np.sqrt(5/(16*np.pi))*np.mean(t*(3*z*z-1)),
      -np.sqrt(15/(8*np.pi))*np.mean(t*z*(x-1j*y)),
      np.sqrt(15/(32*np.pi))*np.mean(t*(x-1j*y)**2)])
    print('WMAP9 a_2m (microkelvin)',q)
    print('quadrupole coherence with Planck 2013',qmatch(q),'mirrored',qmatch(q.conj()))
    for l,b in ((209,-57),(151,-57),(209,57),(151,57)):
        keep=(v@xyz(l,b))>np.cos(np.deg2rad(5))
        print('5 degree mean',l,b,t[keep].mean(),int(keep.sum()))
    # Check angular grouping and consistency of full-resolution pixel-centre vectors.
    p=v.reshape(-1,1024,3)
    c=nested_xyz(16)
    max_dist=np.arccos(np.clip(np.einsum('ijk,ik->ij',p,c).min(),-1,1))
    print('max child-centre distance at NSIDE 16, deg',np.rad2deg(max_dist))
    return max_dist
def tile_measure(frames,D,v,t,max_dist,verify=True):
    r,a,m=radius_info(D)
    cm=np.cos(np.deg2rad(m))
    c=nested_xyz(16); n=len(v)//len(c)
    points=v.reshape(-1,n,3); data=t.reshape(-1,n)
    margin=np.cos(np.deg2rad(m)+max_dist+1e-8)
    values=np.empty((len(frames),10,2))
    for j,f in enumerate(frames):
        near=(c@f[0])>margin
        p=points[near].reshape(-1,3)
        ok=(p@f[0])>cm
        values[j]=bins(f,D,p[ok],data[near].ravel()[ok],r,a)
        if j<3 and verify:
            whole=(v@f[0])>cm
            assert np.allclose(values[j],bins(f,D,v[whole],t[whole],r,a))
    return stats(values)
def run(path,n=5000,seed=20261230):
    start=time.monotonic()
    t=load_file(path)
    v=nested_xyz(512)
    dmax=diagnostics(v,t)
    frame=ellipse_axes(RA,DEC,ROLL)
    print('centre Galactic',from_sphere(sky_centre(frame,D)), 'ICRS',from_sphere(sky_centre(frame,D)@ICRS_GAL))
    r,outer,margin=radius_info(D)
    controls=control_frames(n,seed,margin)
    assert ok_area(frame,margin,30.,True)
    probes=[frame];names=['nominal']
    for off in (.5,1.):
        q,labels=variants(RA,DEC,ROLL,off)
        probes.extend(q);names.extend(labels)
    for off in (-5.,5.):
        probes.append(ellipse_axes(RA,DEC,ROLL+off));names.append(f'roll_{off:+.1f}deg')
    print('ready, seconds',time.monotonic()-start,flush=True)
    stats_all,means,counts=tile_measure(np.concatenate([np.asarray(probes),controls]),D,v,t,dmax)
    print('nominal values, microkelvin',stats_all[0],means[0],counts[0])
    out=BASE/'report_wmap';out.mkdir(exist_ok=True)
    design=dict(ra=RA,dec=DEC,roll=ROLL,distance=D,radius=r,outer_radius=outer,mask_margin=margin,seed=seed,n=n)
    (out/'inputs.json').write_text(json.dumps(design,indent=2))
    rows=[]
    vals=stats_all[len(probes):]
    cuts=dict(b20=np.ones(n,bool),b20clouds=ok_area(controls,margin,20.,True),b30clouds=ok_area(controls,margin,30.,True))
    for tag,use in cuts.items():
        sample=vals[use]
        z=(sample-sample.mean(0))/sample.std(0,ddof=1)
        zobs=(stats_all[0]-sample.mean(0))/sample.std(0,ddof=1)
        max_abs=np.max(np.abs(z),axis=1)
        for i,typ in enumerate(TYPES):
            s=summary(stats_all[0,i],sample[:,i])
            adj=np.count_nonzero(max_abs>=abs(zobs[i]))
            rows.append(dict(mask=tag,statistic=typ,**s,n_extreme_max3=adj,fraction_max3=adj/len(sample)))
            print(tag,typ,len(sample),f"raw={s['observed']:+.4f} SD={s['control_sd']:.4f} z={s['z']:+.4f} F={s['fraction']:.5f} Fmax3={adj/len(sample):.5f}")
    with (out/'statistics.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0].keys());writer.writeheader();writer.writerows(rows)
    with (out/'geometry.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        regions=['ellipse_in','ellipse_mid','ellipse_out','circle_in','circle_mid','circle_out','disc_inner','disc_outer']
        writer.writerow(['variant',*TYPES,'z_ellipse','z_circle','z_disc',*['mean_'+p for p in regions],*['pixels_'+p for p in regions]])
        sample=vals[cuts['b20clouds']]
        for j,name in enumerate(names):
            z=(stats_all[j]-sample.mean(0))/sample.std(0,ddof=1)
            writer.writerow([name,*stats_all[j],*z,*means[j],*counts[j]])
    np.savez_compressed(out/'controls.npz',stats=vals,frames=controls,**cuts)
    print('runtime',time.monotonic()-start)
if __name__=='__main__':run(sys.argv[1])
