import sys,json;sys.path.insert(0,'/tmp/lpt')
from vz3 import *
R={r['name']:r for r in rows}
N=[n for n in P if '+' in P[n]]
def g(n):
    L,e=q('J/A+A/659/A1',P[n],900,'');return n,L,e
with ThreadPoolExecutor(5) as ex: Z=list(ex.map(g,N))
cov=[]
for n,L,e in Z:
    if len(L)>2:
        h=[x.strip() for x in L[0].split('\t')];i=h.index('Islrms');v=[float(l.split('\t')[i]) for l in L[2:]]
        cov.append(n);print(n,R[n]['P_2.0_3.3h'],R[n]['dist_pc'],'LoTSS n',len(L)-2,'rms',min(v),'mJy',e[:60])
    elif e.strip(): print(n,'ERR',e)
json.dump(cov,open('/tmp/lpt/viz/lotss_cov.json','w'));print(len(N),len(cov))
