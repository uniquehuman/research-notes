"""Pixel peak extraction and coarse alignment of Figs 9 and 4, arXiv:2604.17534v2.
The optional source rasters (f9.png, f4.png) can be re-downloaded as described in
README.txt. The accompanying peak tables suffice to rerun alignment.
"""
from pathlib import Path
BASE = Path(__file__).resolve().parent
from PIL import Image,ImageFilter
import numpy as np
from numpy import sin,cos,deg2rad,rad2deg
def peak(mask,n=7):
    orig=np.uint8(np.round(mask*255))
    s=np.asarray(Image.fromarray(orig).filter(ImageFilter.MaxFilter(2*n+1)))
    y,x=np.where((s==orig)&(s>80))
    xy=np.stack([x,y],axis=-1)
    out=[]
    avail=np.ones(len(x),bool)
    for i,pt in enumerate(xy):
        if not avail[i]:continue
        close=((xy-pt)**2).sum(1)<=n*n
        out.append(xy[close].mean(0))
        avail[close]=False
    return np.array(out)
def coords9():
    if not (BASE/'f9.png').exists():return np.loadtxt(BASE/'fig9_sky.csv',delimiter=',')
    a=np.asarray(Image.open(BASE/'f9.png').convert('RGB')).astype('int32')
    r,g,b=a.transpose(2,0,1)
    mask=np.abs(r-b)>55
    mask[:242,:340]=False
    sm=np.asarray(Image.fromarray(np.uint8(mask)*255).filter(ImageFilter.GaussianBlur(2.9)))
    xy=peak(sm/255,6)
    rx=np.polyfit([182.3,311.5,440.9,571.4,700.8,831.,960.5],np.arange(190,251,10),1)
    dy=np.polyfit([66.5,167.5,268.5,369.5,470.5,571.,672.5],np.arange(60,29,-5),1)
    return np.stack([np.polyval(rx,xy[:,0]),np.polyval(dy,xy[:,1])],1)
def coords4():
    if not (BASE/'f4.png').exists():return np.loadtxt(BASE/'fig4_uv.csv',delimiter=',')
    a=np.asarray(Image.open(BASE/'f4.png').convert('L'))
    mask=(255-a)/255
    mask[:105]=0;mask[575:]=0;mask[:,:132]=0;mask[:,906:]=0
    sm=np.asarray(Image.fromarray(np.uint8(mask*255)).filter(ImageFilter.GaussianBlur(1.0)))
    xy=peak(sm/255,3)
    return (xy-np.array([521.8,349.8]))*np.array([1,-1])*500/129.43
def project(radec,ra,dec,roll,dist=2820):
    a,d=deg2rad(radec).T
    r,s,t=deg2rad([ra,dec,roll])
    x=cos(d)*sin(a-r)
    y=sin(d)*cos(s)-cos(d)*sin(s)*cos(a-r)
    return dist*np.stack([x*cos(t)+y*sin(t),y*cos(t)-x*sin(t)],1)
def shiftcorr(ra,dec,rolls,ds,sigma,sky,points):
    size=512
    pix=8
    def grid(xy):
        z=xy/pix+size/2
        k=np.floor(z).astype(int)
        f=z-k
        out=np.zeros((size,size))
        for dx in range(2):
            for dy in range(2):
                np.add.at(out,((k[:,0]+dx)%size,(k[:,1]+dy)%size),np.abs(1-dx-f[:,0])*np.abs(1-dy-f[:,1]))
        return np.fft.rfft2(out)
    freq=np.fft.fftfreq(size,d=pix)*np.pi*2
    k2=freq[:,None]**2+freq[None,:size//2+1]**2
    fk=np.conjugate(grid(points))*(np.exp(-.5*k2*sigma**2)-np.exp(-.5*k2*(3*sigma)**2))
    results=[]
    for dist in ds:
        for t in rolls:
            xy=project(sky,ra,dec,t,dist)
            c=np.fft.irfft2(grid(xy)*fk)
            idx=np.array(np.unravel_index(c.argmax(),c.shape))
            delta=((idx+size//2)%size-size//2)*pix
            east=delta[0]*cos(deg2rad(t))-delta[1]*sin(deg2rad(t))
            north=delta[0]*sin(deg2rad(t))+delta[1]*cos(deg2rad(t))
            results.append((c.max(),ra+rad2deg(east/dist/cos(deg2rad(dec))),dec+rad2deg(north/dist),t,dist,*delta))
    return np.array(sorted(results,reverse=True))
if __name__=="__main__":
    sky,points=coords9(),coords4()
    print(len(sky),len(points),sky.mean(0),points.mean(0))
    if (BASE/'f9.png').exists():np.savetxt(BASE/'fig9_sky.csv',sky,fmt='%.6f',header='RAdeg,DECdeg',delimiter=',')
    if (BASE/'f4.png').exists():np.savetxt(BASE/'fig4_uv.csv',points,fmt='%.5f',header='u,v',delimiter=',')
    for s in [16,9]:
        res=shiftcorr(216,45,np.arange(-24,25,1),[2660,2730,2800,2870,2940],s,sky,points)
        print(res[:8].round(3))
