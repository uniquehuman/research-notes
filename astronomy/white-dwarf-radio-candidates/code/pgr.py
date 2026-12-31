# read single rows of a list<...> parquet column by walking page headers (no page index in the files)
import numpy as np,struct,cramjam
def varint(b,p):
    r=s=0
    while 1:
        x=b[p]; p+=1; r|=(x&127)<<s; s+=7
        if x<128: return r,p
def tskip(b,p,t):
    if t in(1,2): return p
    if t==3: return p+1
    if t in(4,5,6): return varint(b,p)[1]
    if t==7: return p+8
    if t==8: n,p=varint(b,p); return p+n
    if t in(9,10):
        h=b[p]; p+=1; n=h>>4
        if n==15: n,p=varint(b,p)
        for _ in range(n): p=tskip(b,p,h&15)
        return p
    if t==12: return tstruct(b,p)[1]
    raise ValueError(t)
def tstruct(b,p):
    o={}; f=0
    while 1:
        h=b[p]; p+=1
        if h==0: return o,p
        t=h&15; d=h>>4
        if d: f+=d
        else: z,p=varint(b,p); f=(z>>1)^-(z&1)
        if t in(4,5,6): z,p=varint(b,p); o[f]=(z>>1)^-(z&1)
        elif t==12: o[f],p=tstruct(b,p)
        else: p=tskip(b,p,t)
def hybrid(b,p,end,bw,n):
    out=[];c=0;nb=(bw+7)//8
    while c<n and p<end:
        h,p=varint(b,p)
        if h&1:
            k=(h>>1)*8; m=(h>>1)*bw; a=np.unpackbits(np.frombuffer(b,np.uint8,min(m,end-p),p),bitorder='little'); a=a[:len(a)//bw*bw].reshape(-1,bw); out.append(a@(1<<np.arange(bw))); p+=m; c+=len(a)
        else: v=int.from_bytes(b[p:p+nb],'little'); p+=nb; out.append(np.full(h>>1,v)); c+=h>>1
    return np.concatenate(out)[:n]
DT={'DOUBLE':'<f8','FLOAT':'<f4','INT32':'<i4','INT64':'<i8'}
class Col:
    """one column chunk held as compressed bytes; pages are decompressed only on demand"""
    def __init__(z,fh,cc):
        st=cc.dictionary_page_offset if cc.has_dictionary_page and cc.dictionary_page_offset else cc.data_page_offset
        n=cc.total_compressed_size; z.b=bytes(fh.read_at(n,st)); z.dt=DT[cc.physical_type]; z.L=[]; z.dic=None; z.D=None; pos=seen=0
        while pos<n and seen<cc.num_values:
            h,p=tstruct(z.b,pos); d=(p,h[3])
            if h[1]==2: z.dic=d+(h[7][1],)
            elif h[1]==0: z.L.append(d+(h[5][1],h[5][2],seen)); seen+=h[5][1]
            else: raise ValueError('page type %s'%h[1])
            pos=p+h[3]
        assert seen==cc.num_values
    def raw(z,pg): return bytes(cramjam.snappy.decompress_raw(z.b[pg[0]:pg[0]+pg[1]]))
    def starts(z):
        o=[]
        for pg in z.L:
            u=z.raw(pg); n=struct.unpack_from('<i',u,0)[0]; o.append(np.flatnonzero(hybrid(u,4,4+n,1,pg[2])==0)+pg[4])
        return np.r_[np.concatenate(o),z.L[-1][4]+z.L[-1][2]]
    def page(z,pg):
        u=z.raw(pg); p=4+struct.unpack_from('<i',u,0)[0]; n=struct.unpack_from('<i',u,p)[0]; df=hybrid(u,p+4,p+4+n,max(1,int(u[p+4+n-1]).bit_length()) if 0 else z.dbw,pg[2]); assert df.min()==df.max(),'nulls'
        p+=4+n
        if pg[3]==0: return np.frombuffer(u,z.dt,pg[2],p)
        if z.D is None: z.D=np.frombuffer(z.raw(z.dic),z.dt,z.dic[2])
        bw=u[p]; return z.D[hybrid(u,p+1,len(u),bw,pg[2])] if bw else np.full(pg[2],z.D[0])
    def get(z,ranges):
        c={}; out=[]
        for a,b in ranges:
            q=[]
            for i,pg in enumerate(z.L):
                if pg[4]+pg[2]<=a or pg[4]>=b: continue
                if i not in c: c[i]=z.page(pg)
                q.append(c[i][max(a-pg[4],0):b-pg[4]])
            out.append(np.concatenate(q))
        return out
