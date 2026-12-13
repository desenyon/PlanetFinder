"""Compare known and proposed periods with identical false-positive settings."""
from pathlib import Path
import pickle
import sys
import numpy as np
import pandas as pd
from astropy.io import fits
D=Path('data/k4')
R=Path('results/k5/9412623')
def binned(key):
    a=pd.read_csv(R/f'{key}.csv')
    f=pd.read_csv(R/'fits.csv')
    v=f[(f.key==key)&(f.rs==1.65)].iloc[0]
    eph={'known':(6.1082945,131.8756),'inner':(11.158663936274094,141.66950142821707),'outer':(18.61668252699095,146.1330053706273)}
    p,e=eph[key]
    time=e+p*a.n+a.x/24
    a['phase']=((time-v.epoch+.5*v.p)%v.p-.5*v.p)*24
    a=a[abs(a.phase)<6]
    b=a.groupby(np.floor(a.phase/.5)).agg(x=('phase','mean'),y=('y','mean'),sem=('y','sem'),n=('y','size'))
    b.to_csv(R/f'{key}_bins.csv',index=False)
    noise=max(np.sqrt(np.mean(b['sem']**2)),b.y[abs(b.x)>.65*v.h].std())
    return b,noise,v
def run(n,seed,keys):
    with open(D/'9412623/trinputs.pkl','rb') as f:t=pickle.load(f)
    assert t.trilegal_fname and Path(t.trilegal_fname).exists()
    with fits.open(D/'pixels/9412623-3.fits.gz') as f:
        row,col=np.where((f[2].data&2)>0)
        ap=np.column_stack([col+f[1].header['1CRV4P'],row+f[1].header['2CRV4P']])
    assert int(t.stars.iloc[0].ID)==271546110
    for key in keys:
        b,noise,v=binned(key)
        print(key,noise,v.p,v.depth,flush=True)
        t.calc_depths(tdepth=v.depth*1e-6,all_ap_pixels=[ap])
        print(t.stars[['ID','Tmag','mass','rad','Teff','fluxratio','tdepth']],flush=True)
        np.random.seed(seed)
        t.calc_probs(time=b.x.values/24,flux_0=1+b.y.values*1e-6,flux_err_0=noise*1e-6,P_orb=float(v.p),N=n,exptime=np.hypot(.5,.49043)/24,nsamples=7,parallel=True,dilution_corrected=False,verbose=0)
        print(key,seed,'FPP',t.FPP,'NFPP',t.NFPP,flush=True)
        t.probs.to_csv(R/f'{key}_{n}_{seed}.csv',index=False)
        print(t.probs.nlargest(4,'prob')[['ID','scenario','prob']].to_string(index=False))
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3:])
