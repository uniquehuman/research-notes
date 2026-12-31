"""Exploratory CMB morphology checks. All distances in Mpc and angles in degrees
except the published position angle of the ellipse, in radians.

Rendered images are colour proxies. Values from different maps do not constitute
independent experiments. Controls sample one observed sky, not a cosmological null.
"""
import argparse, csv, json
from pathlib import Path
import numpy as np
from cmb_orientation import xyz, icrs2gal, from_sphere, ICRS_GAL, BASE, FILES, projection, grid
from PIL import Image
A,B = 588.,442.
X0,Y0 = 5.12,52.2
PHI = .278
# Galactic foreground exclusion circles (analyst choices).
CLOUDS = [(280.5,-32.9,8.), (302.8,-44.3,5.)]
TYPES=['ellipse','circle','disc']

def axes(l,b,roll):
    """Right-handed rows [centre, first axis, second axis] in the given frame."""
    c=xyz(l,b)
    east=xyz(l+90.,b*0.)
    north=np.cross(c,east)
    r=np.deg2rad(roll)
    e=east*np.cos(r)[...,None]+north*np.sin(r)[...,None]
    return np.stack((c,e,np.cross(c,e)),axis=-2)
def ellipse_axes(ra,dec,roll):
    return axes(ra,dec,roll)@ICRS_GAL.T
def sky_centre(frame,D):
    return (np.sqrt(1-(X0*X0+Y0*Y0)/D**2)*frame[...,0,:]+
            (X0*frame[...,1,:]+Y0*frame[...,2,:])/D)
def radius_info(D):
    # The circle encloses approximately the projected area of the ellipse.
    radius=np.rad2deg(np.arcsin(np.sqrt(A*B)/D))
    outer=np.rad2deg(np.arccos(2*np.cos(np.deg2rad(radius))-1))
    extent=np.rad2deg(np.arcsin((A+60+np.hypot(X0,Y0))/D))
    offset=np.rad2deg(np.arcsin(np.hypot(X0,Y0)/D))
    return radius,outer,max(extent,max(outer,radius+3)+offset)
def ok_area(frame,margin,cut=20.,clouds=True):
    v=frame[...,0,:]
    ok=np.abs(v[...,2])>np.sin(np.deg2rad(cut+margin))
    if clouds:
        for l,b,r in CLOUDS:
            ok=ok&((v@xyz(l,b))<np.cos(np.deg2rad(r+margin)))
    return ok
def control_frames(n,seed,margin):
    rng=np.random.default_rng(seed)
    m=5*n
    l = rng.uniform(0,360,m)
    b = np.rad2deg(np.arcsin(rng.uniform(-1,1,m)))
    q=axes(l,b,rng.uniform(0,360,m))
    q=q[ok_area(q,margin,20.,False)]
    if len(q)<n: raise RuntimeError("Too few candidate controls")
    return q[:n]

def raster(filename,step=1):
    """Piecewise-constant pixel colours, optionally oversampled for quadrature."""
    mask,l,b,z=projection(filename)
    im=np.asarray(Image.open(BASE/filename),float)[:,:,:3]
    H,W=im.shape[:2]
    rb=im[:,:,0]-im[:,:,2]; rb=(rb-rb[mask].mean())/rb[mask].std()
    for sx in (np.arange(step)+.5)/step:
        for sy in (np.arange(step)+.5)/step:
            y,x=np.mgrid[:H,:W]
            inside,ll,bb=grid(1-(x+sx)/(W/2),1-(y+sy)/(H/2))
            yield xyz(ll,bb),rb[inside]
def bins(frame,D,points,weights,radius,outer):
    """Weights are standardized colours or true input temperatures.
    Restrict data to a cap within <90 degrees centred on frame[0] first.
    """
    u=(points@frame[1])*D-X0
    v=(points@frame[2])*D-Y0
    x2=(u*np.cos(PHI)+v*np.sin(PHI))**2
    y2=(v*np.cos(PHI)-u*np.sin(PHI))**2
    val=[]
    for diff in (-60.,-20.,20.,60.):
        ok=(x2/(A+diff)**2+y2/(B+diff)**2 < 1.)
        val.append((ok.sum(),weights[ok].sum()))
    cosine=points@sky_centre(frame,D)
    for r in (radius-3,radius-1,radius+1,radius+3,radius,outer):
        ok=cosine>np.cos(np.deg2rad(r))
        val.append((ok.sum(),weights[ok].sum()))
    return np.asarray(val)
def stats(vals):
    # Cumulative apertures => disjoint annuli.
    ann=np.diff(vals[:,:4,:],axis=1)
    circ=np.diff(vals[:,4:8,:],axis=1)
    disc=np.stack([vals[:,8,:],vals[:,9,:]-vals[:,8,:]],axis=1)
    counts=np.column_stack([ann[:,:,0],circ[:,:,0],disc[:,:,0]])
    if np.min(counts)<=0:raise ValueError("Empty region")
    means=np.column_stack([ann[:,:,1],circ[:,:,1],disc[:,:,1]])/counts
    diff=np.column_stack([means[:,1]-.5*(means[:,0]+means[:,2]),
                          means[:,4]-.5*(means[:,3]+means[:,5]),means[:,6]-means[:,7]])
    return diff,means,counts
def measure(frames,D,data):
    r,a,margin=radius_info(D)
    cap=np.cos(np.deg2rad(margin))
    total=np.zeros((len(frames),10,2))
    parts=0
    for v,z in data:
        parts+=1
        # Latitude sorting accelerates full-sky controls. Each raster element has equal area.
        limits=np.sort([np.rad2deg(np.arcsin(np.clip(frames[:,0,2],-1,1)))+s*margin for s in (-1,1)],axis=0)
        lo,hi=np.sin(np.deg2rad(np.clip(limits,-90,90)))
        use=(v[:,2]>=lo.min())&(v[:,2]<=hi.max())
        idx=np.argsort(v[use,2])
        pix,values=v[use][idx].copy(),z[use][idx]
        for j,(f,k0,k1) in enumerate(zip(frames,np.searchsorted(pix[:,2],lo),np.searchsorted(pix[:,2],hi,side="right"))):
            p=pix[k0:k1]
            inside=(p@f[0])>cap
            total[j]+=bins(f,D,p[inside],values[k0:k1][inside],r,a)
    return stats(total/parts)
def summary(stat,controls):
    mu,sd=np.mean(controls),np.std(controls,ddof=1)
    extreme=np.count_nonzero(np.abs(controls-mu)>=abs(stat-mu))
    return dict(observed=stat,control_mean=mu,control_sd=sd,z=(stat-mu)/sd,
                fraction=extreme/len(controls),n_control=len(controls),n_extreme=extreme)
def variants(ra,dec,roll,shift):
    frames=[]; tags=[]
    for angle in range(0,360,45):
        if angle>0 and not shift: continue
        d_ra=shift*np.cos(np.deg2rad(angle))/np.cos(np.deg2rad(dec))
        d_dec=shift*np.sin(np.deg2rad(angle))
        frames.append(ellipse_axes(ra+d_ra,dec+d_dec,roll))
        tags.append(f"offset_{shift:.2f}deg_pa_{angle}")
    return frames,tags
def analyse(args,datasets=None):
    D=args.distance
    frame=ellipse_axes(args.ra,args.dec,args.roll)
    r,a,m=radius_info(D)
    print(f"D={D:.3f}, equal-area proxy R={r:.4f}, disk outer={a:.4f}, margin={m:.4f}")
    print('centre Galactic',from_sphere(sky_centre(frame,D)), 'ICRS',from_sphere(sky_centre(frame,D)@ICRS_GAL))
    if not ok_area(frame,m,30.,True):raise ValueError("Target intersects strict foreground mask")
    control=control_frames(args.n,args.seed,m)
    cuts=dict(b20=np.ones(len(control),bool),b20clouds=ok_area(control,m,20.,True),b30clouds=ok_area(control,m,30.,True))
    # Fix radius and position independently of the sky maps.
    all_frames=[frame]; all_names=['nominal']
    for shift in (.5,1.):
        shifted,names=variants(args.ra,args.dec,args.roll,shift)
        all_frames.extend(shifted);all_names.extend(names)
    for roll_offset in [-5.,5.]:
        all_frames.append(ellipse_axes(args.ra,args.dec,args.roll+roll_offset))
        all_names.append(f'roll_{roll_offset:+.1f}deg')
    all_frames=np.array(all_frames)
    if not ok_area(all_frames,m,30.,True).all():raise ValueError("Shifted target intersects mask")
    directory=BASE/args.output
    directory.mkdir(exist_ok=True,parents=True)
    (directory/'inputs.json').write_text(json.dumps({**vars(args),'radius':r,'outer':a,'margin':m,
        'icrs_centre':from_sphere(sky_centre(frame,D)@ICRS_GAL),'gal_centre':from_sphere(sky_centre(frame,D))},indent=2))
    rows=[]; details=[]
    if datasets is None:
        datasets=[(name,lambda s,n=name:raster(n,s)) for name in FILES]
    for name,data in datasets:
        val,means,counts=measure(np.concatenate([all_frames[:1],control]),D,data(args.step))
        obs,average,count=measure(all_frames,D,data(args.step))
        raw=measure(all_frames[:1],D,data(1))[0][0]
        assert np.allclose(obs[0],val[0])
        print(name,'raw',raw,'subpixel',obs[0],'means',average[0],'n_pix',count[0],flush=True)
        for tag,values,means1,counts1 in zip(all_names,obs,average,count):
            details.append([name,tag,*values,*means1,*counts1])
        np.savez_compressed(directory/(name+'_controls.npz'),controls=val[1:],frames=control,
                            b20clouds=cuts['b20clouds'],b30clouds=cuts['b30clouds'])
        for c,accept in cuts.items():
            for i,typ in enumerate(TYPES):
                sky=val[1:,i][accept]
                s=summary(obs[0,i],sky)
                rows.append(dict(map=name,mask=c,statistic=typ,**s,pixel_centre=raw[i],
                                 offset05_lo=obs[1:9,i].min(),offset05_hi=obs[1:9,i].max(),
                                 offset10_lo=obs[9:17,i].min(),offset10_hi=obs[9:17,i].max(),
                                 roll5_lo=obs[17:,i].min(),roll5_hi=obs[17:,i].max()))
                if c=='b20clouds': print(c,typ,len(sky),f"z={s['z']:+.3f}, F={s['fraction']:.3f}")
    with (directory/'statistics.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
    with (directory/'geometry.csv').open('w',newline='') as f:
        parts=['ellipse_in','ellipse_mid','ellipse_out','circle_in','circle_mid','circle_out','disc_inner','disc_outer']
        w=csv.writer(f);w.writerow(['map','variant',*TYPES,*['mean_'+p for p in parts],*['pixels_'+p for p in parts]]);w.writerows(details)
def cli():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('ra','dec','roll','distance'):p.add_argument('--'+name,required=True,type=float)
    p.add_argument('--n',type=int,default=5000)
    p.add_argument('--seed',type=int,default=20261230)
    p.add_argument('--step',type=int,default=2)
    p.add_argument('--output',default='results')
    return p.parse_args()
if __name__=='__main__':analyse(cli())
