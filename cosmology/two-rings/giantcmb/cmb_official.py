"""Independent rendering and mask check based on the official Planck figures.
No FITS file, calibrated temperature, or significance against a cosmological null.
"""
import numpy as np
from PIL import Image
from cmb_apertures import *
from cmb_orientation import quad_coeff, qmatch
FIGURES={'pI6.jpeg':(367.13,232.10,361.07,180.80),
         'planck215.png':(202.53,100.07,194.88,97.84),
         'planck219.png':(197.79,100.08,195.34,97.78)}
def mask_value(x,y,name):
    cx,cy,a,b=FIGURES[name]
    mask=np.asarray(Image.open(BASE/name).convert('L'))
    return mask[np.floor(cy-y*b).astype(int),np.floor(cx-x*a).astype(int)]
def figure_data(step,dx=0.,dy=0.,masked=True):
    im=np.asarray(Image.open(BASE/'pI6.jpeg').convert('RGB'),float)
    H,W=im.shape[:2]; j,i=np.mgrid[:H,:W]
    cx,cy,a,b=FIGURES['pI6.jpeg']
    rb=im[:,:,0]-im[:,:,2]
    selected=((cx-i-.5)/a)**2+((cy-j-.5)/b)**2<.96
    rb=(rb-rb[selected].mean())/rb[selected].std()
    for sx in (np.arange(step)+.5)/step:
        for sy in (np.arange(step)+.5)/step:
            x=(cx+dx-i-sx)/a
            y=(cy+dy-j-sy)/b
            ok,l,lat=grid(x,y)
            m=(x[ok]**2+y[ok]**2)<.98
            if masked:
                for f in ('planck215.png','planck219.png'):
                    m &= mask_value(x[ok],y[ok],f)>=245
            yield xyz(l[m],lat[m]),rb[ok][m]
def ideal_counts(D):
    # Projected elliptical area on the unit sphere by Gaussian integration.
    u,w=np.polynomial.legendre.leggauss(40)
    t=np.pi*(1+u[:,None]); rr=.5*(1+u[None,:])
    s=[]
    for diff in (-60.,-20.,20.,60.):
        x=(A+diff)*rr*np.cos(t); y=(B+diff)*rr*np.sin(t)
        e=x*np.cos(PHI)-y*np.sin(PHI)+X0
        n=x*np.sin(PHI)+y*np.cos(PHI)+Y0
        jac=(A+diff)*(B+diff)/D**2*rr/np.sqrt(1-(e**2+n**2)/D**2)
        s.append((jac*w[:,None]*w[None,:]).sum()*np.pi*.5)
    r,o,_=radius_info(D)
    cap=lambda t: 2*np.pi*(1-np.cos(np.deg2rad(t)))
    return np.r_[np.diff(s),np.diff(cap(np.array([r-3,r-1,r+1,r+3]))),cap(r),cap(o)-cap(r)]*np.prod(FIGURES['pI6.jpeg'][2:])/4
def analysis(args):
    D=args.distance
    frame=ellipse_axes(args.ra,args.dec,args.roll)
    _,_,margin=radius_info(D)
    controls=control_frames(args.n,args.seed,margin)
    controls=controls[ok_area(controls,margin,20.,True)]
    dir=BASE/args.output
    dir.mkdir(exist_ok=True,parents=True)
    (dir/'inputs.json').write_text(json.dumps(vars(args),indent=2))
    ideal=ideal_counts(D)
    print('Ideal areas',ideal)
    for f in ['planck215.png','planck219.png']:
        cx,cy,a,b=FIGURES[f]; img=np.asarray(Image.open(BASE/f).convert('L'))
        jj,ii=np.mgrid[:img.shape[0],:img.shape[1]]
        keep=((ii+.5-cx)/a)**2+((jj+.5-cy)/b)**2<.98
        print(f,'threshold fraction',np.mean(img[keep]>=245),'grey-area fraction',np.mean(img[keep])/255)
    pts,values=next(figure_data(1,masked=False))
    l,b=from_sphere(pts)
    print('Quadrupole agreement',qmatch(quad_coeff(l,b,values)))
    for l,b in ((209,-57),(151,-57),(209,57),(151,57)):
        keep=(pts@xyz(l,b))>np.cos(np.deg2rad(5))
        print('5 degree mean',l,b,values[keep].mean())
    # Same geometric data and mask for target and controls, all eight regions.
    ims=[]
    for dx in [-.5,0,.5]:
        for dy in [-.5,0,.5]:
            obs,means,n=measure(frame[None,:,:],D,figure_data(args.step,dx,dy))
            ims.append([dx,dy,*obs[0],*(n[0]/ideal)])
    np.savetxt(dir/'registration_uncertainty.csv',ims,delimiter=',',header='dx,dy,ellipse,circle,disc,coverage_ellipse_in,coverage_ellipse_mid,coverage_ellipse_out,coverage_circle_in,coverage_circle_mid,coverage_circle_out,coverage_disc_in,coverage_disc_out',comments='')
    print('registration min,max',np.min(ims,axis=0)[2:5],np.max(ims,axis=0)[2:5],flush=True)
    data,means,n=measure(np.concatenate([frame[None,:,:],controls]),D,figure_data(args.step))
    coverage=n/ideal
    print('observed',data[0],'mean',means[0],'coverage',coverage[0])
    probe=[frame]
    tags=['nominal']
    for off in (.5,1.):
        q,labels=variants(args.ra,args.dec,args.roll,off)
        probe.extend(q)
        tags.extend(labels)
    for off in [-5.,5.]:
        probe.append(ellipse_axes(args.ra,args.dec,args.roll+off))
        tags.append(f'roll_{off:+.1f}deg')
    probe=np.asarray(probe)
    am,_,nn=measure(probe,D,figure_data(args.step))
    assert np.allclose(am[0],data[0])
    q=(coverage[1:].min(1)>=.90)&ok_area(controls,margin,20.,True)
    baseline=data[1:,:][q]
    with (dir/'geometry.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['variant','min_coverage','ellipse','circle','disc','z_ellipse','z_circle','z_disc'])
        for name,signal,area in zip(tags,am,nn/ideal):
            z=(signal-baseline.mean(0))/baseline.std(0,ddof=1)
            writer.writerow([name,area.min(),*signal,*z])

    out=[]
    np.savez_compressed(dir/'apertures.npz',data=data,means=means,n=n,coverage=coverage,frames=controls)
    for cut in (20.,30.):
        for floor in (.9,.8):
            c=(coverage[1:].min(1)>=floor)&ok_area(controls,margin,cut,True)
            if np.min(coverage[0])<floor: continue
            for i,typ in enumerate(TYPES):
                s=summary(data[0,i],data[1:,i][c])
                print(cut,floor,typ,len(data[1:,i][c]),f"z={s['z']:+.3f}, F={s['fraction']:.3f}")
                out.append(dict(mask_deg=cut,min_coverage=floor,statistic=typ,**s,
                    registration_lo=np.min(ims,axis=0)[2+i],registration_hi=np.max(ims,axis=0)[2+i]))
    if out:
        with (dir/'statistics.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=out[0].keys());w.writeheader();w.writerows(out)
if __name__=='__main__':analysis(cli())
