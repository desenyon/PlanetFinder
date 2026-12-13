"""Search randomized quarter phases using the same 10–25 d band where both dips were found."""
import os
os.environ['KEPLER_SAMPLE']='single'
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import time
import numpy as np
import pandas as pd
import khunt
from kvets import stack,events,stats,refine,details
from kpair import K,dest
khunt.bands=[(10,25,3.4)]
@lru_cache
def obs():
    return khunt.curves(K),khunt.curves(K,True)
def scramble(records,rng,mode):
    out=[]
    for q,t,y,sig in records:
        if mode=='jitter':
            offset=rng.uniform(-6.,6.)
            y0=y
        elif mode=='rotate':
            offset=0
            y0=np.roll(y,rng.integers(len(y)))
        else:
            offset=0
            y0=y
        out.append((q,t+offset,y0,sig))
    return out
def score(i):
    mode='real' if i==0 else ('rotate' if i%2 else 'jitter')
    rng=np.random.default_rng(719003+i)
    learning,test=obs()
    a=scramble(learning,rng,mode)
    b=scramble(test,rng,mode)
    v=stack(a)
    w=stack(b)
    hyp=[]
    for _,_,p,e,h,box,bright,inv,*_ in khunt.search(K,a):
        aa=events(v,p,e,h)
        dep,err,snr=stats(aa)
        if snr>4.6:p,e,h=refine(v,p,e,h,dep)
        d=details(events(v,p,e,h))
        if not (d['snr']>=5.55 and d['first']>=1.5 and d['last']>=1.5 and d['ne']>=6 and abs(d['oe'])<3.8 and d['loo']>=4.3):continue
        hold=stats(events(w,p,e,h))[2]
        strength=stats(events(np.hstack([v,w]),p,e,h))[2]
        hyp.append((strength,p,d['snr'],hold))
    eligible=sorted([r for r in hyp if r[3]>=2.6],reverse=True)
    pairs=[(min(r[0],s[0]),r[1],s[1]) for j,r in enumerate(eligible) for s in eligible[j+1:] if abs(r[1]/s[1]-1)>.01 and abs(max(r[1]/s[1],s[1]/r[1])-2)>.01]
    return [i,mode,len(hyp),len(eligible),eligible[0][0] if eligible else 0,max(pairs)[0] if pairs else 0,repr(eligible) if eligible else '']
if __name__=='__main__':
    start=time.time()
    rows=[]
    with ProcessPoolExecutor(3) as pool:
        for row in pool.map(score,range(1001)):
            rows.append(row)
            if row[0]%50==0:
                print(row[0],round(time.time()-start,2),sum(r[4]>0 for r in rows),sum(r[5]>0 for r in rows),row[-1][:120],flush=True)
                pd.DataFrame(rows,columns='i method n_train n_test top pair fits'.split()).to_csv(dest/'randomized.csv',index=False)
