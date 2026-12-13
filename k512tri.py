"""Astrophysical false-positive scenarios for the Kepler-512 field."""
import sys,pickle
import numpy as np
import pandas as pd
from pathlib import Path
from astropy.io import fits
D=Path('data/k4')
R=Path('results/k5')
def profile():
    r=pd.read_csv(R/'frozen/single6.csv').query('kic==11259686 and 18<p<19').iloc[0]
    rows=[]
    for q in range(1,18):
        path=D/f'lc/11259686-{q}.fits'
        if not path.exists():continue
        with fits.open(path) as hd:
            a=hd[1].data
            t=a['TIME'].astype(float)
            y=a['SAP_FLUX'].astype(float)
            ok=(a['SAP_QUALITY']==0)&np.isfinite(t+y)&(y>0)
        t,y=t[ok],y[ok]
        y=1.e6*(y/np.median(y)-1)
        medabs=np.median(abs(np.diff(y)))*1.4826/np.sqrt(2)
        n=np.rint((t-r.e)/r.p)
        x=(t-r.e-r.p*n)*24
        keep=abs((t-193.038+34.4359387/2)%34.4359387-34.4359387/2)*24>5.
        for j in np.unique(n):
            m=(abs(x)<5)&(n==j)&keep
            if (abs(x[m])<.65).sum()<2 or (x[m]<-1.5).sum()<3 or (x[m]>1.5).sum()<3:continue
            a,b=x[m],y[m]
            u=abs(a)>1.35
            z=b-np.polyval(np.polyfit(a[u],b[u],1),a)
            rows.extend([(j,h,f) for h,f in zip(a,z) if abs(f)<5*medabs])
    f=pd.DataFrame(rows,columns='cycle x y'.split())
    f.to_csv(R/'11259686/phase.csv',index=False)
    a=f[abs(f.x)<3.]
    b=a.groupby(np.floor(a.x/.25)).agg(t=('x','mean'),flux=('y','mean'),sem=('y','sem'),n=('y','size'))
    b.to_csv(R/'11259686/bins.csv',index=False)
    noise=max(np.sqrt(np.mean(b['sem']**2)),b.flux[abs(b.t)>1.].std())
    print('noise',noise,'n',f.cycle.nunique(),'period',r.p,flush=True)
    return r,b,noise
def main():
    r,b,noise=profile()
    with open(D/'11259686/trinputs.pkl','rb') as f:t=pickle.load(f)
    assert t.trilegal_fname and Path(t.trilegal_fname).exists()
    with fits.open(D/'pixels/11259686-3.fits.gz') as f:
        row,col=np.where((f[2].data&2)>0)
        ap=np.column_stack([col+f[1].header['1CRV4P'],row+f[1].header['2CRV4P']])
    t.calc_depths(tdepth=108.e-6,all_ap_pixels=[ap])
    print(t.stars[['ID','Tmag','mass','rad','Teff','fluxratio','tdepth']])
    for seed in [31,32,33]:
        np.random.seed(seed)
        t.calc_probs(time=b.t.values/24,flux_0=1+b.flux.values*1e-6,flux_err_0=noise*1e-6,P_orb=float(r.p),N=1000000,exptime=np.hypot(.25,.49043)/24,nsamples=7,parallel=True,dilution_corrected=False,verbose=0)
        print(seed,'FPP',t.FPP,'NFPP',t.NFPP,flush=True)
        t.probs.to_csv(R/f'11259686/sim_{seed}.csv',index=False)
        print(t.probs.nlargest(4,'prob')[['ID','scenario','prob']].to_string(index=False))
if __name__=='__main__':main()
