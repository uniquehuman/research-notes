import pyarrow.fs as pfs,pyarrow.parquet as pq,s3fs,io,os,pandas as pd,numpy as np,healpy as hp
S=s3fs.S3FileSystem(anon=True); ZB='ipac-irsa-ztf/contributed/dr23/lc/hats/ztf_dr23_lc-hats/'
F=pfs.S3FileSystem(anonymous=True,region='us-east-1',proxy_options=os.environ.get('HTTPS_PROXY'))
import pyarrow as pa
from collections import defaultdict
from pgr import Col
ZI=pd.read_csv(io.BytesIO(S.cat(ZB+'partition_info.csv'))); HZ=set(map(tuple,ZI[['Norder','Npix']].values.tolist()))
def zpart(ra,dec):
    for o in range(0,12):
        p=int(hp.ang2pix(2**o,ra,dec,nest=True,lonlat=True))
        if (o,p) in HZ: return o,p
def lcs(op,targets,rad=1.5):
    """targets: list of (id,ra,dec); returns {id:DataFrame(t,mag,err,filt,oid)}"""
    d=f'{ZB}dataset/Norder={op[0]}/Dir={op[1]//10000*10000}/Npix={op[1]}'
    fl=[x.path for x in F.get_file_info(pfs.FileSelector(d)) if x.path.endswith('.parquet')] or [d+'.parquet']
    out=defaultdict(list)
    for q in fl:
        fh=F.open_input_file(q); f=pq.ParquetFile(fh,pre_buffer=False); m=f.metadata
        names=[m.row_group(0).column(j).path_in_schema for j in range(m.num_columns)]; jh=names.index('_healpix_29')
        for g in range(m.num_row_groups):
            st=m.row_group(g).column(jh).statistics; lo,hi=st.min,st.max; use=[]
            for t in targets:
                px=hp.query_disc(2**16,hp.ang2vec(t[1],t[2],lonlat=True),np.radians((rad+1)/3600),inclusive=True,nest=True).astype(np.int64)
                if ((px+1<<26)>lo).any() and any((int(x)<<26)<=hi and ((int(x)+1)<<26)>lo for x in px): use.append(t)
            if not use: continue
            h=f.read_row_group(g,columns=['objectid','filterid','objra','objdec','nepochs']).to_pandas(); keep={}
            for t in use:
                s=3600*np.hypot((h.objra-t[1])*np.cos(np.radians(t[2])),h.objdec-t[2]); 
                for i in np.where((s<rad)&(h.nepochs>=20))[0]: keep[i]=t[0]
            if not keep: continue
            jc={names[j].split('.')[1]:j for j in range(m.num_columns) if names[j].startswith('lightcurve.')}
            dbw={k:int(f.schema.column(jc[k]).max_definition_level).bit_length() for k in jc}
            def mk(k): c=Col(fh,m.row_group(g).column(jc[k])); c.dbw=dbw[k]; return c
            cf=mk('catflags'); st=cf.starts(); assert len(st)==len(h)+1,'row count'
            rg=[(st[i],st[i+1]) for i in keep]; V={'catflags':cf.get(rg)}
            for k in ('hmjd','mag','magerr'): V[k]=mk(k).get(rg)
            for q2,(i,tid) in enumerate(keep.items()):
                x=pd.DataFrame(dict(t=V['hmjd'][q2],mag=V['mag'][q2],err=V['magerr'][q2],cf=V['catflags'][q2])); x=x[x.cf==0]; x['filt']=h.filterid[i]; x['oid']=h.objectid[i]; out[tid].append(x)
    return {k:pd.concat(v) for k,v in out.items()}
def period(x,fmin=2.2,fmax=30,nt=1):
    from astropy.timeseries import LombScargle as LS
    ys=[];ts=[];es=[]
    for _,g in x.groupby('oid'):
        if len(g)<20: continue
        y=g.mag-g.mag.median(); s=1.4826*np.median(abs(y)); k=abs(y)<6*max(s,.02); ts.append(g.t[k]);ys.append(y[k]);es.append(np.hypot(g.err[k],.01))
    if not ts: return None
    t,y,e=map(np.concatenate,(ts,ys,es)); T=t.max()-t.min(); fr=np.arange(fmin,fmax,1/(4*T)); L=LS(t,y,e); p=L.power(fr,method='fast'); 
    i=p.argmax(); f=fr[i]; a=np.hypot(*L.model_parameters(f)[1:3]); M=(fmax-fmin)*T; N=len(t); fap=1-(1-(1-p[i])**((N-3)/2))**M if p[i]<1 else 0
    return dict(n=N,f=f,P_min=1440/f,power=p[i],amp=a,logfap=np.log10(max(M*(1-p[i])**((N-3)/2),1e-300)))
