import sys; sys.path.insert(0,'/tmp/lpt'); sys.path.insert(0,'/tmp/chk'); import os; os.chdir('/tmp/lpt')
import pandas as pd,numpy as np,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from ztf import zpart
O='/mnt/project-files/lpt-search/zenodo-v1/'; m=pd.read_pickle('/tmp/chk/m.pkl')
P={6898681169253935488:(2.942087,2e-6),6285270400986331136:(2.334166,1e-6),3547540903713974912:(2.478062,3e-6)}
m['period_h']=[P[i][0] if i in P else round(p,4) for i,p in zip(m.source_id,m.Porb_h)]
t=pd.DataFrame(dict(name=m.name_,gaia_dr3_source_id=m.source_id,ra_deg_ep2016=m.ra.map('{:.6f}'.format) if m.ra.round(6).ne(m.ra.round(4)).any() else m.ra,dec_deg_ep2016=m.dec,g_mag=m.G.round(3),parallax_mas=m.parallax.round(3),parallax_error_mas=m.parallax_error.round(3),distance_pc=m.dist_pc.round(1),
 m_dwarf_subtype_photometric=m.Mdwarf_subtype,twd_k_if_radius_0p0125_rsun=m['Twd_R0.0125'].astype(int),twd_k_if_radius_0p009_rsun=m['Twd_R0.009'].astype(int),
 period_h=m.period_h,period_choice_basis=m.period_multiple,alias_unambiguous=m.period_unambiguous,log10_fap=m.logfap.round(1),alias_margin_log10=m.alias_margin_log10.round(1),
 signal_amplitude_g_mag=m.amp1,signal_amplitude_r_mag=m.amp2,signal_amplitude_i_mag=m.amp3,g_amplitude_once_per_orbit_mag=m.g_amp_once_per_orbit,
 in_period_range_2p0_3p3h=m['P_2.0_3.3h'],status=m.status,published_period_h=m.published_period_h,published_reference=m.published_reference,radio_tgss_racs_nvss=m.radio_TGSS_RACS_NVSS,radio_lotss_dr2=m.LoTSS_DR2))
g=pd.read_parquet('periodic_cool.parquet').set_index('source_id')
t['ra_deg_ep2016']=[round(g.loc[i].ra,6) for i in m.source_id]; t['dec_deg_ep2016']=[round(g.loc[i].dec,6) for i in m.source_id]
for n,(p,) in {'J1755-0359':(2.68,),'J0724-2004':(2.60,),'J1553+2809':(3.89,)}.items(): t.loc[t.name==n,'published_period_h']=p
t.to_csv(O+'table1_periodic_systems.csv',index=False)
c=pd.read_csv('/mnt/project-files/lpt-search/cool_wd_mdwarf_pairs_1206.csv').rename(columns=dict(source_id='gaia_dr3_source_id',ra='ra_deg_ep2016',dec='dec_deg_ep2016',phot_g_mean_mag='g_mag',bprp='bp_rp',d='distance_pc',SpT='m_dwarf_subtype_photometric',T125='twd_k_if_radius_0p0125_rsun',T09='twd_k_if_radius_0p009_rsun',chi='sed_fit_chi2',vr='gaia_g_scatter_ratio',period_searched='ztf_period_searched'))
c.to_csv(O+'table2_candidate_pairs.csv',index=False)
L=[]; X={}
for r in m.itertuples():
    q=g.loc[r.source_id]; op=zpart(q.ra,q.dec); x=pd.read_parquet(f'Z/{op[0]}_{op[1]}.parquet',filters=[('source_id','==',r.source_id)]); X[r.name_]=x
    L.append(pd.DataFrame(dict(name=r.name_,hmjd=x.t.round(6),mag=x.mag.round(4),mag_err=x.err.round(4),filter=x.filt.map({1:'g',2:'r',3:'i'}),ztf_oid=x.oid)))
L=pd.concat(L); L.to_csv(O+'ztf_light_curves.csv.gz',index=False,compression=dict(method='gzip',mtime=0)); print('lc rows',len(L),L.name.nunique())
ink,mut,grid='#0b0b0b','#52514e','#e1e0d9'; plt.rcParams.update({'font.family':'Liberation Sans','axes.edgecolor':'#8a8983'})
fig,ax=plt.subplots(2,3,figsize=(11,5.9),sharex=True); per=dict(zip(m.name_,m.period_h)); D=dict(zip(m.name_,m.dist_pc))
for a,(n,nt) in zip(ax.flat,[('J1435-1747','not found in the sources checked'),('J2114-0729','magnetic, Flanagan 2026'),('J1140-1645','VSX: half this period'),('J1452+2045','magnetic, Parsons+ 2021'),('J1516+7408','VSX: half this period'),('J1709+6754','not found in the sources checked')]):
    x=X[n]; p=per[n]/24; rr=x[x.filt==2]; y=(rr.mag-rr.groupby('oid').mag.transform('median')).clip(-.5,.5); th=4*np.pi*rr.t/p; k=np.linalg.lstsq(np.c_[np.cos(th),np.sin(th)],y,rcond=None)[0]; t0=np.arctan2(k[1],k[0])/(4*np.pi)*p
    for b,col,l in ((1,'#257de0','ZTF g'),(2,'#e8642a','ZTF r')):
        q=x[x.filt==b]
        if len(q)<30: continue
        y=q.mag-q.groupby('oid').mag.transform('median'); ok=y.abs()<.6; bi=((((q.t-t0)/p)%1)*20).astype(int)[ok]; z=y[ok].groupby(bi); md=z.median(); e=1.25*z.std()/np.sqrt(z.size()); xs=np.r_[md.index,md.index+20]/20+.025
        a.errorbar(xs,np.r_[md,md],np.r_[e,e],color=col,lw=1.8,elinewidth=1,marker='os'[b-1],ms=4,label=l)
    h=.42 if n=='J1140-1645' else .17 if n!='J1709+6754' else .17; a.set_ylim(h,-h); a.set_title(f'{n.replace("-","−")}   {D[n]:.0f} pc   P = {per[n]:.3f} h\n',fontsize=10,color=ink,loc='left'); a.text(0,1.03,nt,transform=a.transAxes,fontsize=8.5,color=mut)
    a.grid(axis='y',color=grid,lw=.8); [a.spines[s].set_visible(False) for s in ('top','right','left')]; a.tick_params(colors=mut,labelsize=8)
for a in ax[1]: a.set_xlabel('Orbital phase (two cycles)',color=mut)
for a in ax[:,0]: a.set_ylabel('Relative magnitude',color=mut)
ax[0,0].legend(frameon=False,fontsize=8.5,loc='lower center',ncol=2); plt.tight_layout(); plt.savefig(O+'figure1_light_curves.png',dpi=200)
s=m[m['P_2.0_3.3h']]; fig,a=plt.subplots(figsize=(9,4.6))
G=[('Not found in the sources checked',s.status=='not_found_in_checked_sources','o','#257de0'),('In VSX with another period',s.status.str.startswith('VSX'),'s','#e8642a'),('Orbital period already published',s.status.str.startswith('published'),'^','#52514e')]
for l,k,mk,col in G: a.scatter(s.period_h[k],s.dist_pc[k],marker=mk,s=46,color=col,edgecolor='white',lw=1,label=f'{l} ({k.sum()})',zorder=3)
a.errorbar([2.092,2.92],[300,380],[30,10],fmt='D',ms=8,color='#0b0b0b',mfc='white',mew=1.6,label='Radio-discovered LPTs (2)',zorder=4)
for x,y,l,dx in [(2.092,300,'ILT J1101+5521',8),(2.92,380,'GLEAM-X J0704−37',8)]+[(per[n],D[n],n.replace('-','−'),7) for n in('J1435-1747','J2114-0729','J1140-1645','J1452+2045')]: a.annotate(l,(x,y),xytext=(dx if 'J1140' not in l else -7,-3 if 'J1452' not in l else 6),ha='right' if 'J1140' in l else 'left',textcoords='offset points',fontsize=8.5,color=ink)
a.set_xlim(1.95,3.4); a.set_ylim(0,410); a.set_xlabel('Orbital period (hours)',color=mut); a.set_ylabel('Distance (pc)',color=mut); a.grid(color=grid,lw=.8); [a.spines[z].set_visible(False) for z in('top','right')]; a.tick_params(colors=mut); a.legend(frameon=False,fontsize=8.5,loc='upper center',bbox_to_anchor=(.5,1.14),ncol=4,columnspacing=1.2,handletextpad=.3); plt.tight_layout(); plt.savefig(O+'figure2_period_distance.png',dpi=200)
for l,k,_,_ in G: print(l,k.sum())
