"""Diagnostic proxies from public rendered CMBMaps products, not a CMB/FITS estimator."""
from pathlib import Path
import numpy as np
from PIL import Image
BASE = Path(__file__).resolve().parent
FILES = ("cmap.jpeg","csmica.png","cwmap.png")
ICRS_GAL = np.array([
 [-0.0548755604162154, -0.8734370902348850,-0.4838350155487132],
 [ 0.4941094278755837, -0.4448296299600112, 0.7469822444972189],
 [-0.8676661490190047, -0.1980763734312015, 0.4559837761750669]])
def xyz(l,b):
    l,b=np.deg2rad(l),np.deg2rad(b)
    return np.stack(np.broadcast_arrays(np.cos(b)*np.cos(l),np.cos(b)*np.sin(l),np.sin(b)),axis=-1)
def from_sphere(v):
    x,y,z = np.moveaxis(v,-1,0)
    return np.rad2deg(np.arctan2(y,x))%360,np.rad2deg(np.arctan2(z,np.hypot(x,y)))
def icrs2gal(ra,dec):
    return from_sphere(xyz(ra,dec)@ICRS_GAL.T)
def mollweide(l,b,W=1000):
    """Return coordinates relative to upper left corner. Centres at i+0.5."""
    l=(l+180)%360-180
    theta0,theta1=-np.pi/2,np.pi/2
    for _ in range(60):
        theta=.5*(theta0+theta1)
        if 2*theta+np.sin(2*theta) < np.pi*np.sin(np.deg2rad(b)):
            theta0=theta
        else:
            theta1=theta
    return (W/2)*(1-l/180*np.cos(theta)),(W/4)*(1-np.sin(theta))
def grid(x,y):
    inside=x*x+y*y<1
    t=np.arcsin(y[inside]);s=np.cos(t)
    b=np.arcsin(2/np.pi*(t+s*np.sin(t)))
    l=np.pi*x[inside]/s
    return inside,np.rad2deg(l)%360,np.rad2deg(b)
def projection(f):
    im=np.asarray(Image.open(BASE/f),float)[:,:,:3]
    H,W=im.shape[:2]; y,x=np.mgrid[:H,:W]
    mask,l,b=grid(1-(x+.5)/(W/2),1-(y+.5)/(H/2))
    rb=im[:,:,0]-im[:,:,2]; rb=rb[mask]
    z=(rb-rb.mean())/rb.std()
    return mask,l,b,z
def quad_coeff(l,b,z):
    x,y,w=xyz(l,b).T
    # Complex orthonormal harmonics, Condon-Shortley phase.
    result=[]
    for Y in [np.sqrt(5/(16*np.pi))*(3*w*w-1),-np.sqrt(15/(8*np.pi))*w*(x+1j*y),np.sqrt(15/(32*np.pi))*(x+1j*y)**2]:
        result.append(4*np.pi*np.mean(z*Y.conj()))
    return np.array(result)
def qmatch(coeff):
    q=np.array([13.09, -1.53+2.50j, -15.50-17.09j]) # Copi et al. Table 3, 2013 SMICA
    def inner(a,b): return np.real(np.sum(a*np.conj(b)*[1,2,2]))
    return inner(coeff,q)/np.sqrt(inner(coeff,coeff)*inner(q,q))
def diagnostics():
    result={}
    for ra,dec in ((266.4049948,-28.936174), (192.85948,27.12825), (318.00439,48.32964)):
        l,b=icrs2gal(ra,dec)
        print(f'RA {ra:.6f} Dec {dec:.6f} => l {l:.5f} b {b:.5f} pixel {mollweide(l,b)}')
    for l,b in ((0,0),(0,90),(90,0),(270,0),(209,-57)):
        print(f'l {l} b {b} pixel {mollweide(l,b)}')
    for f in FILES:
        mask,l,b,z=projection(f)
        print(f,n:=len(l),'equivalent pixel width deg',np.sqrt(4*np.pi/n)*180/np.pi)
        a=quad_coeff(l,b,z)
        print('quadrupole in proxy units',a)
        print('coherence with published planck 2013 quadrupole',dict(zip(['correct','left-right','top-bottom','rotated'],[qmatch(v) for v in (a,a.conj(),a*[1,-1,1],a.conj()*[1,-1,1])])))
        v=xyz(l,b)
        cs=[]
        for ll,bb in ((209,-57),(-209,-57),(209,57),(-209,57)):
            keep=(v@xyz(ll,bb))>=np.cos(np.deg2rad(5))
            cs.append(z[keep].mean())
        print('5 degree mean at Cold Spot and reflections',cs)
        p=np.full(mask.shape,np.nan)
        p[mask]=z
        if p.shape[1]==1000:
            p=p.reshape(250,2,500,2).mean((1,3))
        result[f]=p
    for f in FILES[1:]:
        ref=result[FILES[0]]
        comp=result[f]
        good=np.isfinite(ref)&np.isfinite(comp)
        print('r Planck vs',f,[np.corrcoef(ref[good],v[good])[0,1] for v in (comp,comp[:,::-1],comp[::-1],comp[::-1,::-1])])
if __name__=="__main__":
    diagnostics()
