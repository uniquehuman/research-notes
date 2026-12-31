import json,csv
D=json.load(open('/tmp/lpt/viz/all68.json'))
rows={r['name']:r for r in csv.DictReader(open('/mnt/project-files/lpt-search/binaries_with_periods.csv'))}
from collections import defaultdict
C=defaultdict(int)
for k,L in D.items():
    n,s=k.split('|');C[s]+=1
    if len(L)<3: continue
    h=[x.strip() for x in L[0].split('\t')];Po=float(rows[n]['Porb_h'])
    for l in L[2:]:
        d=dict(zip(h,[x.strip() for x in l.split('\t')]))
        if 'vsx' in s:
            p=d.get('Period') or '0';x=float(p)*24;print(n,rows[n]['P_2.0_3.3h'],'VSX',d['Name'],d['Type'],'P=%.4fh'%x,'mine',Po,'ratio %.4f'%(Po/x if x else 0),'|',rows[n]['known_in_checked_sources'][:30])
        elif '699' in s: print(n,'R25',d.get('Per'),d.get('Ref'))
        elif '704' in s: print(n,'A70',d.get('Cluster'),d.get('LitClass'),d.get('r_LitClass'))
        else: print(n,'RADIO',s,{a:b for a,b in d.items() if a in('_r','Speak','SpeakTot','Ftot','S1.4','Islrms')})
print(dict(C))
