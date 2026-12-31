import pandas as pd,numpy as np
D='/mnt/project-files/lpt-search/'
g=pd.read_parquet('/tmp/lpt/periodic_cool.parquet');d=pd.read_csv(D+'binaries_with_periods.csv')
m=d.merge(g[['source_id','ell','half','f0','parallax','parallax_error']],on='source_id')
S=[3,3.5,4,4.5,5,5.5,6];M=[.37,.27,.23,.184,.162,.123,.102];R=[.361,.3,.274,.217,.196,.156,.137]
Pm=np.interp(m.Mdwarf_subtype,S,8.85/np.sqrt(np.array(M)/np.array(R)**3*1.41))
gg=m['g_once_per_orbit_scaled_dchi2'].fillna(0)
m['period_multiple']=np.where(~m.ell,'single_signal_could_be_double',np.where((m.half<-4)|(gg>25),'light_curve',np.where(m.Porb_h/2<.8*Pm,'half_too_short_for_M_dwarf','unconfirmed_could_be_half')))
pub={'J1210+3347':(2.9878,'VSX; arXiv:1109.1171'),'J2114-0729':(2.94209,'Flanagan 2026, zenodo 25795582'),'J1642+0135':(2.3110,'VSX; arXiv:2204.05155'),'J0303+0054':(3.2265,'arXiv:2101.08792'),
'J1452+2045':(2.55037,'arXiv:2101.08792 (magnetic, 300 MG)'),'J0158+2823':(2.13145,'arXiv:2304.06749 (cataclysmic variable)'),'J1307+2156':(5.1917,'VSX; Ritter & Kolb'),
'J1239+7041':(3.75,'arXiv:2412.15153 (magnetic)'),'J0516+0354':(3.42,'arXiv:2412.15153 (magnetic)'),'J0542+0518':(2.55,'arXiv:2412.15153 (magnetic)')}
P26={'J1755-0359','J0724-2004','J1553+2809'}
def ref(r):
    if r.name_ in pub: return pub[r.name_]
    if r.name_ in P26: return (np.nan,'arXiv:2601.00439')
    if pd.notna(r.VSX_name): return (r.VSX_period_h,'VSX')
    return (np.nan,'')
m['name_']=m['name']; z=[ref(r) for r in m.itertuples()]; m['published_period_h']=[a for a,b in z]; m['published_reference']=[b for a,b in z]
def st(r):
    if not r.published_reference: return 'not_found_in_checked_sources'
    if r.published_reference=='VSX':
        q=r.published_period_h/r.Porb_h
        return 'VSX_half_of_ours' if abs(q-.5)<.002 else 'VSX_double_of_ours' if abs(q-2)<.01 else 'VSX_same' if abs(q-1)<.002 else 'VSX_different'
    q=r.published_period_h/r.Porb_h
    return 'published_half_of_ours' if abs(q-.5)<.01 else 'published'
m['status']=[st(r) for r in m.itertuples()]
m.to_pickle('/tmp/chk/m.pkl')
if __name__=='__main__':
    s=m[m['P_2.0_3.3h']]; print(len(m),len(s),s.period_unambiguous.sum()); print(pd.crosstab(m.status,[m['P_2.0_3.3h'],m.period_unambiguous]))
    n=s[(s.status=='not_found_in_checked_sources')&s.period_unambiguous]; print(len(n)); print(n[['name','dist_pc','Porb_h','period_multiple']].to_string()); print(m[m.status.str.startswith(('VSX','pub'))][['name','Porb_h','published_period_h','status']].to_string())
