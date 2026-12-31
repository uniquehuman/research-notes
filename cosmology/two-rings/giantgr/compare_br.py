"""Cross-check against the Big Ring positions digitized from arXiv:2402.07591."""
import sys
from pathlib import Path
import numpy as np
from register import project
from gr_fit import BASE, inverse, coords4, tiltp
def compare(path):
    data=np.loadtxt(path,delimiter=',',skiprows=1)
    # From the separate BR reconstruction in inner_sky.py and its distance-bin check.
    dist=np.linalg.norm(data[:,1:]+[0,0,2846.15],axis=1)
    br=inverse(data[:,1:3],216.22662,49.79569,np.rad2deg(.292762367),dist)
    peaks=coords4()
    p=np.array([214.57383,46.06251,6.3935,0.,2690.])
    xy=tiltp(br,p,dist)
    uv=project(br,*p[:3],dist[:,None])
    print('BR mean in the tilted and standard GR planes [Mpc]',xy.mean(0),uv.mean(0))
    def rho(params):
        diff=project(br,*params[:3],dist[:,None])-[5.12,52.2]
        x,y=diff.T
        c,s=np.cos(.278),np.sin(.278)
        r=np.sqrt(((x*c+y*s)/588)**2+((y*c-x*s)/442)**2)
        return r,np.linalg.norm(diff.mean(0))
    r,offset=rho(p)
    print('Smallest and largest normalized ellipse radius',r.min(),r.max())
    print('Projected centroid offset [Mpc]',offset)
    grid=np.array(np.meshgrid([-.3,0,.3],[-.3,0,.3],[-1.5,0,1.5])).reshape(3,-1).T
    variants=[rho(p[:3]+delta) for delta in grid]
    print('Largest normalized radius over a 3x3x3 perturbation grid',max(x.max() for x,d in variants))
    print('Range of projected offsets [Mpc]',min(d for x,d in variants),max(d for x,d in variants))
    nearest=np.min(np.linalg.norm(xy[:,None,:]-peaks[None,:,:],axis=2),axis=1)
    print('Fig. 4 nearest-peak counts <5 and <8 Mpc and median distance [Mpc]',
          np.sum(nearest<5),np.sum(nearest<8),np.median(nearest))
    np.savetxt(BASE/'br_in_gr.csv',np.column_stack([data[:,0],uv,xy,r,nearest]),delimiter=',',
               fmt=['%d']+['%.5f']*6,header='BR_id,u0,v0,u_tilt,v_tilt,rho,d_to_nearest_peak')
if __name__=='__main__':
    source=(Path(sys.argv[1]) if len(sys.argv)>1 else BASE.parent/'giantbr'/'inner.csv')
    compare(source)
