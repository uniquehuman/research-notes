import sys;sys.path.insert(0,'/tmp/lpt')
from vz3 import *
def show(t,L,e,n=6):
    print('##',t,len(L),e)
    for l in L[:n]: print('    ',' | '.join(x.strip() for x in l.split('\t'))[:330])
J=[('J1140 VSX','B/vsx/vsx',P[main[2]],8),('J1140 vst','I/358/vst',P[main[2]],8),('J2114 153','J/A+A/699/A153',P[main[0]],8),('J2114 A70','J/A+A/704/A70',P[main[0]],8),
# controls: 3C 283 (dec -22), 3C 298 near J1435 field, PKS 1127-14, 3C446
('ctl GLEAM PKS1127-14','VIII/100/gleamegc','172.52938-14.82427',90),('ctl GLEAMX 1127','VIII/113','172.52938-14.82427',60),('ctl GLEAMX PKS2356','VIII/113','359.7683-60.9164',200),('ctl RACSlow','J/other/PASA/38.58','172.52938-14.82427',25),('ctl RACSmid','J/other/PASA/41.3','172.52938-14.82427',25),('ctl RACShigh','J/other/PASA/42.38','172.52938-14.82427',25),('ctl VLSSr','VIII/97','172.52938-14.82427',80),('ctl NVSS','VIII/65/nvss','172.52938-14.82427',45),('ctl TGSS','J/A+A/598/A78/table3','172.52938-14.82427',30),('ctl LoTSS2','J/A+A/659/A1','180.0000+45.0000',600)]
with ThreadPoolExecutor(5) as ex: R=list(ex.map(lambda j:q(*j[1:]),J))
for j,(L,e) in zip(J,R): show(j[0],L,e,3)
