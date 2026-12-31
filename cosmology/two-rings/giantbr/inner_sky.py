"""Estimate sky coordinates of the Big Ring systems in inner.csv.

This is a digitization, not a spectroscopic catalogue. Source: Lopez, Clowes
& Williger, https://arxiv.org/pdf/2402.07591, Fig. 2 (blue points),
Figs. 20, 22, 23 (colour keys), Sections 1.1 and 4.2.
Run after measure.py. No network, requires NumPy only.
The redshifts in the output are coarse colour bins, not individual redshifts.
"""
from pathlib import Path
import io
import numpy as np
root=Path(__file__).parent
ids,u,v,w=np.loadtxt(root/'inner.csv',delimiter=',',skiprows=1).T
# Marker centers in Fig. 2 on 1191 x 1684 px page with printed number 5,
# 0-based from top left. Third column is the redshift colour index
# (top swatch 0). Colours were read across the three views by majority.
# Isolated positions from blue-channel centroids. Blends at 10/15 and
# 33/34/35 were separated by eye. Three duplicated lines of sight:
# IDs 5+6, 11+12 and 23+24. The match used positions, not just RA order.
x,y,k=np.loadtxt(io.StringIO("""
746.4 400.1 2
744.0 388.5 9
742.8 348.8 0
728.4 444.9 1
726.0 428.1 6
726.0 428.1 11
718.7 375.3 9
715.1 450.9 7
710.4 305.6 10
697.0 501.5 7
697.1 342.8 8
697.1 342.8 8
693.5 417.3 9
692.4 330.8 5
692.3 502.6 1
686.4 288.7 9
677.9 509.7 6
665.8 543.4 2
662.3 561.4 3
645.4 254.0 5
623.8 291.2 1
623.8 554.2 2
615.4 604.6 5
615.4 604.6 7
591.4 257.5 6
578.2 245.5 4
576.9 575.8 6
544.2 589.9 6
544.5 268.4 2
544.5 291.2 7
537.2 584.1 10
530.1 622.6 0
528.8 641.0 1
528.8 648.2 7
524.0 645.4 5
514.4 260.0 4
514.5 622.6 8
512.0 585.4 6
483.2 550.5 3
479.5 292.4 8
471.2 578.2 11
467.5 599.8 10
439.9 530.1 7
427.8 472.5 6
424.4 304.4 11
393.0 332.0 6
388.3 446.1 8
384.6 410.1 6
378.6 354.8 11
370.2 395.6 5
361.8 411.3 5
""")).T
k=k.astype(int)
# Linear fits to 61 and 106 axis tick positions.
ra=208+(x-306.17)/33.1186
dec=50+(432.899-y)/48.8271
z_edges=np.array([.740,.751,.761,.772,.782,.792,.803,.813,.824,.834,.844,.855,.865])
z_lo,z_hi=z_edges[k],z_edges[k+1]
assert np.unique(np.c_[x,y],axis=0).shape==(48,2)
np.savetxt(root/'inner_sky.csv', np.c_[ids,ra,dec,z_lo,z_hi], delimiter=',',
  fmt=['%d','%.3f','%.3f','%.3f','%.3f'],
  header='id,ra_deg_approx,dec_deg_approx,z_bin_lower_printed,z_bin_upper_printed', comments='')

def residual(p):
    ra0,dec0,r,angle=p
    east=u*np.cos(angle)-v*np.sin(angle)
    north=u*np.sin(angle)+v*np.cos(angle)
    d=np.deg2rad(dec0)
    equator=(w+r)*np.cos(d)-north*np.sin(d)
    pole=(w+r)*np.sin(d)+north*np.cos(d)
    ra_fit=ra0+np.rad2deg(np.arctan2(east,equator))
    dec_fit=np.rad2deg(np.arctan2(pole,np.hypot(equator,east)))
    return np.c_[(ra_fit-ra)*np.cos(np.deg2rad(dec)),dec_fit-dec]

# Unconstrained four-parameter fit to check alignment in the sky.
p=np.array([216.,50.,2850.,0.3])
for _ in range(8):
    r=residual(p)
    jac=np.column_stack([((residual(p+1e-5*ei)-r)/1e-5).ravel() for ei in np.eye(4)])
    p-=np.linalg.lstsq(jac,r.ravel(),rcond=None)[0]
print('Fitted sky centroid RA, Dec [deg], radial scale [Mpc], u from east toward north [rad]',p)
print('RMS match [deg] per tangent component', np.mean(residual(p)**2,axis=0)**.5)
print('Maximum angular discrepancy [deg]', np.max(np.linalg.norm(residual(p),axis=1)))
# Check the printed z bins using the adopted FLRW model, flat, Om=0.27, H0=70.
zg=np.linspace(0,1,100001)
invE=(.27*(1+zg)**3+.73)**(-.5)
chi=np.r_[0,np.cumsum((invE[1:]+invE[:-1])*.5*1e-5*299792.458/70)]
# R must meet all the distance bins, allowing rounding of printed labels.
def distance_bound(z):
    return np.sqrt(np.interp(z,zg,chi)**2-u*u-v*v)-w
print('Centroid distance compatible with z bins if rounded to 0.001 [Mpc]',
      np.max(distance_bound(z_lo-.0005)), np.min(distance_bound(z_hi+.0005)))
print('Nominal z cut implies centroid lower and upper bounds [Mpc]',
      np.max(distance_bound(.742)), np.min(distance_bound(.862)))
