"""Compare Kepler-65 short cadence and TESS data against Kepler-only predictions."""
from pathlib import Path
from astropy.io import fits
import numpy as np
import pandas as pd
from khunt import D,phase,mad
from kvets import stats
r5=Path('results/k5/9412623')
r6=Path('results/k6')
def collect(paths,tess,params,known):
    data=[]
    for path in paths:
        with fits.open(path) as f:
            a=f[1].data
            t=a['TIME'].astype(float)+(2167 if tess else 0)
            y=a['PDCSAP_FLUX'].astype(float)
            q=f[0].header['SECTOR' if tess else 'QUARTER']
            ok=(a['QUALITY' if tess else 'SAP_QUALITY']==0)&np.isfinite(t+y)&(y>0)
            t,y=t[ok],y[ok]
        if len(t)<150:continue
        cad=np.median(np.diff(t))*24
        z=1e6*(y/np.median(y)-1)
        sig=mad(np.diff(z))/np.sqrt(2.)
        if not sig>0:continue
        for key,(p,e,h) in params.items():
            use=np.ones(len(t),bool)
            for other,(po,eo,ho) in known.items():
                if other!=key:use&=abs(phase(t,po,eo))*24>.7*ho+.7
            x=phase(t,p,e)*24
            n=np.rint((t-e)/p).astype(int)
            for c in np.unique(n[use&(abs(x)<h*.55)]):
                ix=use&(n==c)&(abs(x)<1.6*h)
                a,b=x[ix],z[ix]
                good=np.ones(len(a),bool)
                for _ in range(3):
                    out=good&(abs(a)>.67*h)
                    if min((a[out]<0).sum(),(a[out]>0).sum())*cad<.35*h or (abs(a[good])<.5*h).sum()*cad<.5*h:break
                    residual=b-np.polyval(np.polyfit(a[out],b[out],1),a)
                    good=abs(residual)<5*max(sig,mad(residual))
                else:
                    u,v=a[good],b[good]
                    temp=np.clip((h*.5-abs(u))/(.1*h),0,1)
                    temp-=np.polyval(np.polyfit(u,temp,1),u)
                    w=temp@temp/sig**2
                    dep=-(temp@v)/(temp@temp)
                    data.append([key,q,c,w,dep,good.sum()])
    return pd.DataFrame(data,columns='key quarter cycle w dep n'.split())
def save(a,path):
    a.to_csv(path,index=False)
    for key,g in a.groupby('key'):
        print(path.name,key,len(g),np.round(stats(g[['cycle','dep','w','quarter']].to_numpy().T),2),flush=True)
if __name__=='__main__':
    f=pd.read_csv(r5/'fits.csv').query('rs==1.65')
    params={r.key:(r.p,r.epoch,r.h) for r in f.itertuples()}
    save(collect(sorted(Path('data/lc').glob('271546110-*.fits')),True,params,params),r5/'tess.csv')
    r=pd.read_csv(r6/'frozen/extended1.csv').query('kic==5866724 and 106<p<107').iloc[0]
    params={'106d':(r.p,r.e,r.h)}
    known={a.kepler_name:(a.koi_period,a.koi_time0bk,a.koi_duration) for a in pd.read_csv(D/'koi.csv').query('kepid==5866724').itertuples()}
    sc=collect(sorted((D/'lc').glob('kplr005866724-*slc.fits')),False,params,known)
    save(sc,r6/'short65.csv')
    save(collect(sorted(Path('data/lc').glob('121731834-*.fits')),True,params,known),r6/'tess65.csv')
