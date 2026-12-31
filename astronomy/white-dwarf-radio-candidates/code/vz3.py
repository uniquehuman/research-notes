import csv,subprocess,sys
from concurrent.futures import ThreadPoolExecutor
rows=list(csv.DictReader(open('/mnt/project-files/lpt-search/binaries_with_periods.csv')))
P={r['name']:f"{float(r['ra']):.5f}{float(r['dec']):+.5f}" for r in rows}
main=['J2114-0729','J1435-1747','J1140-1645']
def q(src,pos,r,extra=''):
    u=f'https://vizier.idia.ac.za/viz-bin/asu-tsv?-source={src}&-c={pos}&-c.rs={r}&-out.max=20&-out.meta=h&-out.add=_r{extra}'
    p=subprocess.run(['curl','-sS','-g','-m','60',u],capture_output=True,text=True)
    L=[l for l in p.stdout.splitlines() if l and not l.startswith('#')]
    e=[l for l in p.stdout.splitlines() if 'INFO' in l and ('rror' in l or 'arning' in l) or '***' in l]
    return L,(p.stderr+' '.join(e))[:160]
if __name__=='__main__':
    C=[(s,8) for s in ['B/vsx/vsx','J/MNRAS/506/5201','J/A+A/699/A153','J/A+A/704/A70','J/A+A/486/843','J/A+A/698/A106','I/358/vclassre','I/358/vst','I/358/veb','J/MNRAS/508/3877','B/cb','B/wd']]+[('VIII/100/gleamegc',120),('VIII/113',90),('J/other/PASA/38.58',25),('J/other/PASA/41.3',25),('J/other/PASA/42.38',25),('VIII/97',80),('VIII/65/nvss',45)]
    jobs=[(n,s,r) for n in main for s,r in C]
    with ThreadPoolExecutor(5) as ex: R=list(ex.map(lambda j:q(j[1],P[j[0]],j[2]),jobs))
    for (n,s,r),(L,e) in zip(jobs,R):
        print(n,s,'rows',max(0,len(L)-3) if L else 0,e)
        for l in L[:1]+L[3:5]: print('     ',' | '.join(x.strip() for x in l.split('\t'))[:260])
