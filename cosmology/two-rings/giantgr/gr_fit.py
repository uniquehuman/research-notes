"""Estimate the orientation of a sky template, accounting for the viewing tilt.
See README.txt. No independent detection is possible by cross-registering these plots.
"""
import numpy as np
from register import BASE, coords4, coords9
from tilt import tiltp, fit

def inverse(xy,ra,dec,roll,dist=2837.0478276):
    """Inverse of the orthogonal (not tangent) projection at fixed distance in Mpc."""
    s,t = np.deg2rad([dec,roll])
    u,v = np.asarray(xy).T
    e = u*np.cos(t)-v*np.sin(t)
    n = u*np.sin(t)+v*np.cos(t)
    w = np.sqrt(dist*dist-u*u-v*v)
    return np.stack([ra+np.rad2deg(np.arctan2(e,w*np.cos(s)-n*np.sin(s))),
                     np.rad2deg(np.arcsin((n*np.cos(s)+w*np.sin(s))/dist))],-1)

def shell(n=360,offset=0):
    """Contour of the GA+NA ellipse in standard, untilted coordinates, section 5.1."""
    t=np.linspace(0,2*np.pi,n,endpoint=False)
    A=(588+offset)*np.cos(t)
    B=(442+offset)*np.sin(t)
    return np.stack([5.12+A*np.cos(.278)-B*np.sin(.278),
                     52.2+A*np.sin(.278)+B*np.cos(.278)],1)

def validate():
    sky,points=coords9(),coords4()
    print('Numbers of approximate peak centroids, Fig. 9 and Fig. 4',len(sky),len(points))
    print('RA Dec roll extra_rotation origin_distance score')
    p0=[214.55,46.56,6.,0.,2690.]
    pars,score=fit(p0,sky,points,[.18,.15,.4,0,0])
    print('Fit',*pars.round(5),round(score,2))
    print('Ellipse center',inverse([[5.12,52.2]],*pars[:3])[0].round(5))
    p=[214.57,46.06,6.4,0.,2690.]
    def refine(sk=sky,mu=2690.,tilt=.1,sig=5,shift=0.):
        x=p.copy()
        x[2]-=shift
        x[3]=shift
        x[4]=mu
        z,s=fit(x,sk,points,[.14,.12,.25,0.,0.],sigs=(8,sig),tilt=tilt)
        return np.r_[z,s]
    for mu in [2650,2690,2730,2770,2810,2850]:
        print('Origin',*refine(mu=mu).round(5))
    for delta in [-1,0,1]:
        print('Rotation',*refine(shift=delta).round(5))
    for t in [-.1,0,.1]:
        print('Tilt',t,*refine(tilt=t).round(5))
    sectors=((sky[:,0]-185)//16).astype(int)*2+(sky[:,1]>45).astype(int)
    for k in range(8):
        mask=sectors==k
        print('Sector',k,'count',mask.sum(),'only',*refine(sky[mask])[:3].round(5),
              'omitted',*refine(sky[~mask])[:3].round(5))
    contour=np.column_stack([inverse(shell(offset=off),*pars[:3]) for off in [-20,0,20]])
    np.savetxt(BASE/'gr_predicted_sky.csv',contour,delimiter=',',fmt='%.6f',
               header='RA_inner,Dec_inner,RA_central,Dec_central,RA_outer,Dec_outer')
if __name__=='__main__':validate()
