"""Survey-level negative control for the 10–25 d discovery band, using training data only."""
import os
os.environ['KEPLER_SAMPLE']='single'
import time
from concurrent.futures import ProcessPoolExecutor
import khunt
from kvets import stats,stack,events,refine,details
import pandas as pd
from khunt import R
khunt.bands=[(10,25,3.4)]
def one(k):
    a=[(q,t,-y,s) for q,t,y,s in khunt.curves(k)]
    out=[]
    if len(a)>=4:
        z=stack(a)
        for _,_,p,e,h,box,_,inv,*_ in khunt.search(k,a):
            dep,err,snr=stats(events(z,p,e,h))
            if snr>4.6:p,e,h=refine(z,p,e,h,dep)
            d=details(events(z,p,e,h))
            out.append(dict(kic=k,p=p,e=e,h=h,box=box,inv=inv,**d))
    path=R/'inverted'/f'{k}.csv'
    if out:pd.DataFrame(out).to_csv(path,index=False)
    else:path.write_text('kic\n')
def summary():
    def pairs(df):
        a=df.query('10<p<25 and snr>=7.95 and first>=1.5 and last>=1.5 and ne>=6 and abs(oe)<3.8 and loo>=4.3')
        rows=[]
        for k,g in a.groupby('kic'):
            for r in g.nlargest(1,'snr').itertuples():
                alt=g[(abs(g.p/r.p-1)>.01)&(abs(g.p/r.p-2)>.01)&(abs(r.p/g.p-2)>.01)].nlargest(1,'snr')
                if len(alt) and r.snr>8.55:rows.append([k,r.p,r.snr,alt.p.iloc[0],alt.snr.iloc[0],r.inv])
        return pd.DataFrame(rows,columns='kic p1 z1 p2 z2 inverted_peak'.split())
    ids={p.name for p in (R/'inverted').glob('*.csv')} & {p.name for p in (R/'vet').glob('*.csv')}
    for sub in ['inverted','vet']:
        f=pd.concat([a for name in ids if len(a:=pd.read_csv(R/sub/name))])
        g=pairs(f)
        print(len(ids),sub,len(g),len(g.query('inverted_peak<7')),flush=True)
        g.to_csv(R/f'pair_{sub}.csv',index=False)
if __name__=='__main__':
    (R/'inverted').mkdir(exist_ok=True)
    start=time.time()
    keys=[k for k in khunt.targets().kepid if (R/f'ready/{k}.txt').exists() and not (R/f'inverted/{k}.csv').exists()]
    with ProcessPoolExecutor(3) as pool:
        for i,_ in enumerate(pool.map(one,keys)):
            if i%100==0:print(i,len(keys),time.time()-start,flush=True)
    summary()
