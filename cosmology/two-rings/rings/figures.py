from stats import *
import json
B=np.genfromtxt('../giantbr/inner_matched.csv',delimiter=',',names=True)
H=np.genfromtxt('../giantgr/gr_annulus_sdss.csv',delimiter=',',names=True)
bp=sky(B['RA_QSO'],B['DEC_QSO'])@axes(*refined).T*B['chi_mpc'][:,None]
hp=np.stack([H[n] for n in ('u_mpc','v_mpc','w_mpc')],axis=1)
hi=H['dual_filter']==1
def dot(x,y,c,size):
 return r'\fill['+c+'] ('+f'{x:.3f},{y:.3f}'+') circle ('+str(size)+'pt);'
def path(x,y,c):
 return r'\draw['+c+'] '+'--'.join(f'({a:.3f},{b:.3f})' for a,b in zip(x,y))+';'
def ellipse(t):
 return x0+a*np.cos(t)*np.cos(T)-b*np.sin(t)*np.sin(T),y0+a*np.cos(t)*np.sin(T)+b*np.sin(t)*np.cos(T)
t=np.linspace(0,2*np.pi,141)
LABELS={'':dict(view=['View from Earth','Side view'],mpc='Mpc',far='Farther from Earth',hits='Number of hits in the band'),
        '_ru':dict(view=['Вид с Земли','Вид сбоку'],mpc='Мпк',far='Дальше от Земли',hits='Число попаданий в полосу')}
for lang,proj in [('',0),('',1),('_ru',0),('_ru',1)]:
 scale=.0059; L=LABELS[lang]
 l=[r'\begin{tikzpicture}[x=1cm,y=1cm]','\\path[use as bounding box] (-4,-3.35) rectangle (4,3.55);']
 l+=[r'\node[font=\sffamily\bfseries\small,text=ink] at (0,3.35) {'+L['view'][proj]+'};']
 if not proj:
  ex,ey=ellipse(t)
  l+=[path(ex*scale,(ey-y0)*scale,'dim!70,dashed'),path((44.36+172.36*np.cos(t))*scale,(192.68-y0+172.36*np.sin(t))*scale,'brick!55')]
 for v,c in [(hp[hi],'sea'),(bp,'brick')]:
  for x,y,w in v:
   l+=[dot(x*scale,((w-2770) if proj else (y-y0))*scale,c,1.58)]
 l+=[r'\draw[ink,thick] (-3.65,-2.87)--(-2.47,-2.87) node[right,font=\sffamily\scriptsize]{200 '+L['mpc']+'};']
 if proj:l+=[r'\draw[->,dim] (-3.63,-1.7)--(-3.63,1.78) node[above right,font=\sffamily\scriptsize]{'+L['far']+'};']
 else:l+=[r'\draw[ink,thick] (-.105,0)--(.165,0) (.03,-.135)--(.03,.135);',r'\draw[brick,thick] (.13,.829)--(.39,.829) (.26,.7)--(.26,.958);']
 l+=[r'\end{tikzpicture}']
 Path('proj'+str(proj)+lang+'.tex').write_text('\n'.join(l))
d=select('all')
z=d['Z_MGII']; rr=dist(z); ok=(z>=.722)&(z<=.862)
x,y,w=project(d).T*rr
rim=band(*xy(x,y))&ok
new=(d['sdss_qso']==0)&(d['sdss_mg']==0)
l=[r'\begin{tikzpicture}[x=1cm,y=1cm]',r'\clip (-4.2,-3.25) rectangle (4.2,3.25);']
s=.0048
for i in np.flatnonzero(ok&new&~rim):l+=[dot(x[i]*s,(y[i]-y0)*s,'dim!55',1.0)]
for j in range(12):
 u,v=ellipse(np.linspace(np.pi*j/6,np.pi*(j+1)/6,23))
 l+=[path(u*s,(v-y0)*s,('sea!65' if j in [6,7,8,9] else 'dim!22')+',line width=4.9pt')]
 l+=[path(u*s,(v-y0)*s,'dim!80,dashed,very thin')]
for i in np.flatnonzero(rim&~new):l+=[dot(x[i]*s,(y[i]-y0)*s,'white',2.45),dot(x[i]*s,(y[i]-y0)*s,'ink',1.65)]
for i in np.flatnonzero(rim&new):l+=[dot(x[i]*s,(y[i]-y0)*s,'white',3.65),dot(x[i]*s,(y[i]-y0)*s,'brick',2.95)]
l+=[r'\end{tikzpicture}']
Path('exposure.tex').write_text('\n'.join(l))
l=[r'\begin{tikzpicture}[x=1cm,y=1cm]',r'\path[use as bounding box] (0,-.55) rectangle (7.4,4.85);']
for n,c in np.loadtxt('perm_hist.csv',delimiter=',',skiprows=1):
 xx=.65+.69*n; ht=c/19999*13
 l+=[r'\fill['+('brick' if n==2 else 'sea!70')+'] '+f'({xx-.26:.3f},0) rectangle ({xx+.26:.3f},{ht:.5f});']
 l+=[r'\node[below,font=\scriptsize\sffamily] at '+f'({xx:.3f},0)'+r'{'+str(int(n))+'};']
 if n<7:l+=[r'\node[above,font=\scriptsize\sffamily] at '+f'({xx:.3f},{ht:.5f})'+r'{'+f'{100*c/19999:.0f}'+r'\%};']
l+=[r'\draw[dim!60] (.22,0)--(7.25,0);',r'\node[font=\sffamily\scriptsize,text=dim] at (3.65,-.69){HITS};',r'\end{tikzpicture}']
for lang,L in LABELS.items():
 Path('hist'+lang+'.tex').write_text('\n'.join(l).replace('HITS',L['hits']))
v=[]
for i in range(len(hp)):
 v.append([*hp[i].round(5),int(not hi[i]),int(H['fits_row_1_based'][i]),round(float(H['Z_ABS'][i]),6)])
for i in range(len(bp)):
 v.append([*bp[i].round(5),2,int(B['id'][i]),round(float(B['Z_ABS'][i]),6)])
for lang in LABELS:
 html=Path('figure'+lang+'.template').read_text().replace('/*DATA*/[]',json.dumps(v,ensure_ascii=False,separators=(',',':')))
 Path('rings_3d'+lang+'.html').write_text(html)
