from pathlib import Path
import numpy as np, re, os, hashlib
root=Path(os.environ.get("DATA",Path.home()/"Downloads"))
des='MgII-Absorbers-DR1.fits'
sd='SDSS_DR16_QSO_based_MgII_Absorber_Catalog.fits'
qso='DR16Q_v4.fits'
def read(path):
 p=root/path
 f=open(p,'rb')
 for i in range(2):
  h={}
  while True:
   b=f.read(2880)
   if len(b)<2880: raise EOFError
   for j in range(0,2880,80):
    k=b[j:j+8].decode().strip()
    if k=='END':break
    if b[j+8:j+10]==b'= ': h[k]=b[j+10:j+80].decode().split('/')[0].strip().strip("'").strip()
   else:continue
   break
  if i==0:assert int(h['NAXIS'])==0
 tab=[]
 for i in range(1,int(h['TFIELDS'])+1):
  fmt=h['TFORM'+str(i)]
  mult,c=re.match('([0-9]*)([A-Z])',fmt).groups()
  mult=int(mult or '1')
  dt={'A':'S','L':'S','J':'>i4','K':'>i8','D':'>f8','E':'>f4','B':'u1','I':'>i2'}[c]
  if dt=='S':dt+=str(mult)
  elif mult>1:dt=(dt,(mult,))
  tab.append((h['TTYPE'+str(i)],dt))
 assert np.dtype(tab).itemsize==int(h['NAXIS1']),(np.dtype(tab).itemsize,h['NAXIS1'])
 return np.memmap(p,mode='r',dtype=tab,offset=f.tell(),shape=(int(h['NAXIS2']),))
def sky(a,d):
 a,d=np.deg2rad(a),np.deg2rad(d)
 return np.stack((np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)),axis=-1)
initial=(214.57383,46.06251,6.3935)
def axes(a,d,t):
 w=sky(a,d); e=sky(a+90.,0.)
 n=np.cross(w,e); co,si=np.cos(np.deg2rad(t)),np.sin(np.deg2rad(t))
 return np.array([e*co+n*si,n*co-e*si,w])
def dist(z):
 grid=np.arange(0,2.00001,.00001)
 r=299792.458/70/np.sqrt(0.27*(1+grid)**3+.73)
 return np.interp(z,grid,np.r_[0,np.cumsum((r[1:]+r[:-1])*.000005)])
def match(a,d,ra,dec):
 # sorted declination exact spherical chord comparison inside +/- 2 arcsec
 o=np.argsort(dec)
 dec,ra=dec[o],ra[o]
 lo=np.searchsorted(dec,d-2/3600)
 hi=np.searchsorted(dec,d+2/3600,'right')
 out=np.zeros(len(a),bool)
 i=np.repeat(np.arange(len(a)),hi-lo)
 j=np.repeat(lo-np.r_[0,np.cumsum(hi-lo)[:-1]],hi-lo)+np.arange(len(i))
 delta=sky(a[i],d[i])-sky(ra[j],dec[j])
 out[i[(delta**2).sum(1)<=(2*np.sin(np.deg2rad(1/3600)))**2]]=True
 return out
if __name__=="__main__":
 for p in (des,sd,'wmap_ilc_9yr_v5.fits',qso):
  if not (root/p).exists(): continue
  v=read(p)
  print(p,len(v),v.dtype.itemsize,v.offset,(root/p).stat().st_size)
  print(str(v[:2].tolist())[:600])
  with open(root/p,'rb') as f: print(hashlib.file_digest(f,'sha256').hexdigest())
 print(dist([.722,.792,.802,.862]))
