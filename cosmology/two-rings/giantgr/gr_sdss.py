"""Cross-register SDSS spectra against the two published Giant Ring maps.

Run with DATA set to the folder containing the Anand FITS file. The optional
f4.png and f9.png raw images are used together. In their absence the supplied
peak tables and per-spectrum pixel summaries give the same analysis.
"""
from pathlib import Path
import numpy as np
from PIL import Image
import sys, hashlib, csv
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'rings'))
from cat_io import read,sd,dist,sky,axes,root
from register import coords4,coords9
from gr_fit import inverse
initial=(214.57383,46.06251,6.3935)
expected='c833156aadfd7566a4122d1d9f5ec975fd1f41711c8ecddd380e6963dbfb49eb'
if hashlib.sha256((root/sd).read_bytes()).hexdigest()!=expected:
    raise ValueError('SDSS input checksum differs. Do not reuse the raster measurements with different row IDs.')
data=read(sd)
ids=np.flatnonzero((data['Z_ABS']>=.722)&(data['Z_ABS']<=.862)&
                   (data['RA_QSO']>160)&(data['RA_QSO']<270)&
                   (data['DEC_QSO']>10)&(data['DEC_QSO']<72))
a=data[ids]
rd=np.c_[a['RA_QSO'],a['DEC_QSO']]
chi=dist(a['Z_ABS'])
xyz=sky(*rd.T)*chi[:,None]
sig=(a['SNR_2796']>=6)&(a['SNR_2803']>=3)
peaks,skypeaks=coords4(),coords9()
field=(rd[:,0]>=180)&(rd[:,0]<=250)&(rd[:,1]>=30)&(rd[:,1]<=60)
east=np.flatnonzero(ids==6442)[0]
params=[*initial,0.,2690.]
def tilted(params):
 ra,dec,roll,droll,mu=params
 u,v,w=(xyz@axes(ra,dec,roll).T).T
 vv=(v-.1*(w-mu))/np.sqrt(1.01)
 t=np.deg2rad(droll)
 return np.c_[u*np.cos(t)+vv*np.sin(t),vv*np.cos(t)-u*np.sin(t)]
def ann(u,v,x=5.12,y=52.2,aa=588,b=442,t=.278):
 c=np.cos(t);s=np.sin(t)
 X=(u-x)*c+(v-y)*s
 Y=(v-y)*c-(u-x)*s
 def within(d): return (X/(aa+d))**2+(Y/(b+d))**2<1.
 return within(20)&~within(-20)


def nearest(xy,pts):
 j=[];dis=[]
 for r in range(0,len(xy),240):
  d=((xy[r:r+240,None,:]-pts[None,:,:])**2).sum(2)
  j.extend(d.argmin(1));dis.extend(d.min(1)**.5)
 return np.array(j),np.array(dis)
def solve():
 xy=tilted(params)
 basis=xyz@axes(*initial).T
 basis[:,2]-=2690.
 mat=np.c_[basis,np.ones(len(xyz))]
 for i in range(8):
  j,d=nearest(peaks,xy)
  keep=d<np.clip(8-i,3.8,8.)
  coeff=np.linalg.lstsq(mat[j[keep]],peaks[keep],rcond=None)[0]
  xy=mat@coeff
 return xy,coeff


def radec_of(v):return np.array([np.rad2deg(np.arctan2(v[1],v[0]))%360,np.rad2deg(np.arcsin(v[2]))])
def angles(mat):
 ra,dec=radec_of(mat[2])
 rel=mat@axes(ra,dec,0).T
 return ra,dec,np.rad2deg(np.arctan2(rel[0,1],rel[0,0]))


def unique(mask,ztol=.001,dtol=2):
 # Group repeat sightlines in a 2 arcsecond x 0.001 redshift window.
 ii=np.flatnonzero(mask)
 n=len(ii)
 parent=np.arange(n)
 order=np.argsort(rd[ii,1])
 for i,p in enumerate(order):
  k=i+1
  while k<n:
   o=order[k]
   if rd[ii[o],1]-rd[ii[p],1] > dtol/3600:break
   if abs(a['Z_ABS'][ii[o]]-a['Z_ABS'][ii[p]])<ztol and np.linalg.norm((rd[ii[o]]-rd[ii[p]])*[np.cos(np.deg2rad(rd[ii[p],1])),1])<dtol/3600:
    if a['SNR_QSO_MEDIAN'][ii[o]]>=a['SNR_QSO_MEDIAN'][ii[p]]:parent[p]=o
    else:parent[o]=p
   k+=1
 out=np.zeros(len(a),bool);out[ii[parent==np.arange(n)]]=True
 return out


def centered(coeff,mu=2690):
 # Invert the projected (0,0) intercept subject to fixed radial distance mu.
 B=coeff[:3].T
 origin=coeff[-1]-2690*coeff[2]
 proj=-B.T@np.linalg.solve(B@B.T,origin)
 normal=np.cross(B[0],B[1]);normal/=np.linalg.norm(normal)
 xyz0=proj+normal*np.sqrt(mu**2-proj@proj)
 w0=xyz0@axes(*initial)/mu
 u0=xyz[east]-w0*(w0@xyz[east]);u0/=np.linalg.norm(u0)
 v0=np.cross(w0,u0)
 e=xyz[east]@np.array([u0,v0,w0]).T
 ang=np.rad2deg(np.arctan2(-.1*(e[2]-mu)/np.sqrt(1.01),e[0]))
 return np.array([*angles(np.stack([u0,v0,w0])),ang,mu])


def regress():
 xy=origxy.copy()
 for _ in range(5):
  j,d=nearest(skyxy,xy)
  ok=d<2.1
  xy=np.c_[[*np.polyval(np.polyfit(origxy[j[ok],0],skyxy[ok,0],1),origxy[:,0])],[*np.polyval(np.polyfit(origxy[j[ok],1],skyxy[ok,1],1),origxy[:,1])]]
 return xy
def getmap(xy,img,rad=5,step=1):
 t=np.arange(-rad,rad+1,step)
 g=np.stack(np.meshgrid(t,t),2).reshape(-1,2)
 g=g[np.linalg.norm(g,axis=1)<=rad]
 z=np.round(xy[:,None]+g[None,:]).astype(int)
 return img[z[:,:,1].clip(0,len(img)-1),z[:,:,0].clip(0,img.shape[1]-1)]


def topixel(xy):return xy*np.array([1,-1])*129.43/500+np.array([521.8,349.8])

def photometry(xy):
    global skyxy,origxy
    fn=base/'sdss_marks.csv'
    if not ((base/'f9.png').exists() and (base/'f4.png').exists()):
        arr=np.loadtxt(fn,delimiter=',',skiprows=1)
        if not np.array_equal(arr[:,0],ids+1):raise ValueError('Mismatched FITS rows.')
        return arr[:,1],arr[:,2:]
    img=np.asarray(Image.open(base/'f9.png').convert('RGB')).astype('int16')
    stamp=(255-img.min(2))>65
    sx,sy=12.968,-20.197
    origxy=np.c_[(rd[:,0]-190)*sx+182.3,(rd[:,1]-60)*sy+66.5]
    skyxy=np.c_[(skypeaks[:,0]-190)*sx+182.3,(skypeaks[:,1]-60)*sy+66.5]
    sxy=regress()
    fraction=np.stack([getmap(sxy,stamp,r).mean(1) for r in (4,5,6)],1)
    g=255-np.asarray(Image.open(base/'f4.png').convert('L'))
    darkness=getmap(topixel(xy),g,1).mean(1)
    np.savetxt(fn,np.c_[ids+1,darkness,fraction],delimiter=',',fmt=['%d','%.2f']+['%.7f']*3,
               header='FITS_row_1_based,Fig4_darkness,Fig9_r4,Fig9_r5,Fig9_r6',comments='')
    return darkness,fraction

def main():
    xy,coef=solve()
    print('FITS slice, broad angular window',len(a))
    print('Affine transformation in the initial frame',coef)
    j,d=nearest(peaks,xy)
    print('Peak count and median residual Mpc',len(peaks),np.median(d))
    print('Observed within 4 and 8 Mpc',np.sum(d<4),np.sum(d<8))
    print('Distinct rows',len(np.unique(j[d<4])),len(np.unique(j[d<8])))
    for angle in range(0,360,45):
        phi=np.deg2rad(angle)
        d1=nearest(peaks+100*np.array([np.cos(phi),np.sin(phi)]),xy)[1]
        print('100 Mpc registration control',angle,int(np.sum(d1<4)),int(np.sum(d1<8)))
    phot,cover=photometry(xy)
    print('Assumed east reference row',ids[east]+1,rd[east],a['Z_ABS'][east],xy[east],phot[east])
    print('Parameters are RA, Dec, original roll, extra roll [deg], radial centroid [Mpc]')
    keep=unique(field)
    print('Field rows before/after merging repeated spectra',field.sum(),keep.sum())
    print('Slice selected by darkness >=130',np.sum(keep&(phot>=130)))
    both=(phot>=130)&(cover[:,1]>=.95)
    print('Dual marker filter including all usable map areas',np.sum(keep&both))
    p=centered(coef,2690.)
    print('Refined origin and roll',p)
    print('Refined sky center for z=0.802',inverse([[5.12,52.2]],*p[:3]))
    u,v,w=(xyz@axes(*p[:3]).T).T
    on=ann(u,v)
    print('Annular counts raw, raw SNR, merged, merged SNR, merged dual, merged dual SNR',
          *[int(np.sum(on&q)) for q in (field,field&sig,keep,keep&sig,keep&both,keep&both&sig)])
    print('Frame perturbation. Last four columns give merged, Fig4, Fig9 and dual counts.')
    for mu in [2670,2680,2690,2693,2700,2710]:
        pm=centered(coef,mu)
        ut,vt,wt=(xyz@axes(*pm[:3]).T).T
        shell=ann(ut,vt)&keep
        print('mu',*pm.round(5),shell.sum(),np.sum(shell&(phot>=130)),
              np.sum(shell&(cover[:,1]>=.95)),np.sum(shell&both))
    print('Pixel sensitivity. Radius, coverage, Fig9 only, dual cuts at 120 125 130 135 140')
    for r in [4,5,6]:
        for level in [.90,.95,.98]:
            mask=on&keep&(cover[:,r-4]>=level)
            print(r,level,mask.sum(),*[np.sum(mask&(phot>=thr)) for thr in [120,125,130,135,140]])
    # Held-out sky sectors evaluate registration, without using ellipse counts.
    coeffs=[]
    basis=xyz@axes(*initial).T
    basis[:,2]-=2690.
    mat=np.c_[basis,np.ones(len(xyz))]
    sectors=np.floor((np.arctan2(peaks[:,1],peaks[:,0])+np.pi)*4/np.pi).astype(int)%8
    for k in range(8):
        pred=tilted(params)
        for i in range(8):
            jj,dd=nearest(peaks,pred)
            train=(sectors!=k)&(dd<np.clip(8-i,3.8,8.))
            b=np.linalg.lstsq(mat[jj[train]],peaks[train],rcond=None)[0]
            pred=mat@b
        test=sectors==k
        dtest=nearest(peaks[test],pred)[1]
        pp=centered(b,2690.)
        print('Held out',k,len(dtest),int(np.sum(dtest<4)),int(np.sum(dtest<8)),*pp[:3].round(5))
        coeffs.append(pp)
    print('Ranges for 8 held-out fits',np.min(coeffs,0),np.max(coeffs,0))
    columns=['RA_QSO','DEC_QSO','Z_ABS','Z_ABS_ERR','Z_QSO','SNR_2796','SNR_2803','SNR_QSO_MEDIAN',
             'PLATE','MJD','FIBER_ID','PARENT_QSO_ID']
    with open(base/'gr_annulus_sdss.csv','w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['fits_row_1_based',*columns,'u_mpc','v_mpc','w_mpc','Fig4_darkness','Fig9_coverage',
                         'dual_filter','Anand_snr_6_3'])
        for k in np.flatnonzero(on&keep):
            writer.writerow([ids[k]+1,*[a[key][k] for key in columns],
                             *np.round([u[k],v[k],w[k],phot[k],cover[k,1]],6),int(both[k]),int(sig[k])])
if __name__=='__main__':main()
