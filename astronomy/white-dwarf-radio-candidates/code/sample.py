import glob,pandas as pd
from cuts import *
from multiprocessing import Pool
def one(f):
    d=feats(pd.read_parquet(f)); return d[frozen(d)]
if __name__=='__main__':
    with Pool(3) as p: D=pd.concat(p.map(one,sorted(glob.glob('A/*.parquet')),chunksize=20),ignore_index=True)
    D=D.drop_duplicates('source_id'); D.to_parquet('sample.parquet'); print(len(D))
