from cat_io import *
import csv
v=read(des)
m=(sky(v['RA'],v['DEC'])@axes(*initial)[2]>np.cos(np.deg2rad(20)))&(v['Z_QSO']>1.10)&(v['Z_MGII']>=.6)&(v['Z_MGII']<=1.0)
d=v[m]
rows=np.flatnonzero(m)+1
s=read(sd)
k=match(d['RA'],d['DEC'],s['RA_QSO'],s['DEC_QSO'])
l=np.full(len(d),-1)
if (root/qso).exists() and not (root/"dr16subset.csv").exists():
 h=read(qso)
 assert len(h)==750414
 l=match(d['RA'],d['DEC'],h['RA'],h['DEC']).astype(int)
 print("overlap DR16Q, total and additional",l.sum(),(l.astype(bool)&~k).sum())
elif (root/'dr16subset.csv').exists():
 h=np.loadtxt(root/'dr16subset.csv',delimiter=',',skiprows=1,usecols=(0,1))
 assert len(h)==175484 and len(np.unique(h,axis=0))==len(h)
 assert np.allclose((h[:,0].min(),h[:,0].max(),h[:,1].min(),h[:,1].max()),(180.00063,248.9989682944758,25.000116930291657,66.99639322523939),rtol=0,atol=1.e-10)
 l=match(d['RA'],d['DEC'],h[:,0],h[:,1]).astype(int)
 print("overlap DR16Q, total and additional",l.sum(),(l.astype(bool)&~k).sum())
else:
 raise FileNotFoundError("Raw re-extraction requires dr16subset.csv or DR16Q_v4.fits. For a compact run skip prepare.py and use field.csv.")
print("rows, target ids, matches, matched target ids",len(d),len(set(d['TARGETID'])),sum(k),len(set(d['TARGETID'][k])))
print("SN >=3, matched, nunique",sum(d['LINE_SNR_MIN']>=3),sum((d['LINE_SNR_MIN']>=3)&k),len(set(d['TARGETID'][(d['LINE_SNR_MIN']>=3)&~k])))
names=['TARGETID','RA','DEC','Z_MGII','Z_QSO','TSNR2_QSO','LINE_SNR_MIN','ZWARN','EW_2796']
with open('field.csv','w') as f:
 w=csv.writer(f)
 w.writerow(['row1',*names,'sdss_mg','sdss_qso'])
 for i in range(len(d)):
  w.writerow([rows[i],*[d[n][i].item() for n in names],int(k[i]),l[i]])
