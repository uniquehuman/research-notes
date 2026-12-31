"""Sensitivity of WMAP contrasts to a second sky registration.
Run after cmb_wmap.py. All control contrasts are reused from report_wmap/controls.npz.
"""
from cmb_wmap import *
RA_ALT,DEC_ALT,ROLL_ALT,D_ALT=214.55686,46.09830,5.34558,2837.05
def compare(path):
    t=load_file(path)
    v=nested_xyz(512)
    frames=[ellipse_axes(*pars) for pars in [(RA,DEC,ROLL),(RA_ALT,DEC_ALT,ROLL_ALT)]]
    centres=np.stack([sky_centre(f,d) for f,d in zip(frames,[D,D_ALT])])
    print("centre separation deg",np.rad2deg(np.arccos(centres[0]@centres[1])))
    out=BASE/'report_wmap'
    cache=np.load(out/'controls.npz')
    controls=cache['stats']
    rows=[]
    for tag,f,c,d,pars in zip(['original','alternative'],frames,centres,[D,D_ALT],
                              [(RA,DEC,ROLL),(RA_ALT,DEC_ALT,ROLL_ALT)]):
        icrs=from_sphere(c@ICRS_GAL)
        gal=from_sphere(c)
        r,o,m=radius_info(d)
        assert ok_area(f,m,30.,True)
        cut=v@f[0]>np.cos(np.deg2rad(m))
        s,means,counts=stats(bins(f,d,v[cut],t[cut],r,o)[None,:,:])
        print(tag,"centre ICRS",icrs,"Galactic",gal,"radius",r,"contrast",s[0],"means",means[0],"counts",counts[0])
        for mask in ['b20','b20clouds','b30clouds']:
            a=controls[cache[mask]]
            maxi=np.max(np.abs((a-a.mean(0))/a.std(0,ddof=1)),axis=1)
            for i,typ in enumerate(TYPES):
                result=summary(s[0,i],a[:,i])
                adj=np.count_nonzero(maxi>=abs(result['z']))
                rows.append(dict(registration=tag,ra0=pars[0],dec0=pars[1],roll=pars[2],distance=d,
                    ra=icrs[0],dec=icrs[1],lon=gal[0],lat=gal[1],mask=mask,statistic=typ,**result,
                    n_extreme_max3=adj,fraction_max3=adj/len(a)))
                if mask=='b20clouds':
                    print(typ,'z',result['z'],'n',result['n_extreme'],len(a),'fraction',result['fraction'],'max3',adj,adj/len(a))
    with (out/'registration.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=rows[0].keys());writer.writeheader();writer.writerows(rows)
if __name__=='__main__':compare(sys.argv[1])
