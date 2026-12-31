import sys,json,os;sys.path.insert(0,'/tmp/lpt')
from vz3 import *
rad={'B/vsx/vsx':6,'J/A+A/699/A153':4,'J/A+A/704/A70':4,'J/A+A/659/A1':8,'J/other/PASA/38.58':12,'J/other/PASA/41.3':8,'VIII/65/nvss':20}
f='/tmp/lpt/viz/all68.json';D=json.load(open(f)) if os.path.exists(f) else {}
J=[(n,s) for s in rad for n in P if n+'|'+s not in D and not(s=='J/A+A/659/A1' and '-' in P[n][5:])  and not('PASA' in s and float(P[n][-8:].lstrip('0123456789.') or 0)>50)]
import time;t=time.time()
def g(j):
    if time.time()-t>95: return None
    return q(j[1],P[j[0]],rad[j[1]])
with ThreadPoolExecutor(6) as ex:
    for j,r in zip(J,ex.map(g,J)):
        if r and not r[1].strip(): D[j[0]+'|'+j[1]]=r[0]
        elif r: print(j,r[1])
json.dump(D,open(f,'w'));print(len(J),'todo',len(D),'done')
