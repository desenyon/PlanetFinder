"""Re-extract all three Kepler-1618 timings directly from unfiltered flux, omitting overlaps."""
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.optimize import least_squares
import batman
from khunt import phase,mad,D
from kvets import events,stats,stack,kernel
K=9412623
R=Path('results/k5')
dest=R/str(K)
dest.mkdir(exist_ok=True)
def times():
    f=pd.read_csv(R/'frozen/single4.csv').query('kic==@K')
    s={'known':(6.1082945,131.8756,3.493)}
    for key,p in [('inner',11.15866),('outer',18.61668)]:
        r=f[abs(f.p-p)<1.e-4].iloc[0]
        s[key]=(r.p,r.e,r.h)
    return s
def direct(key,order=1,col='SAP_FLUX'):
    s=times()
    p,e,h=s.pop(key)
    rows=[]
    for q in range(1,18):
        with fits.open(D/f'lc/{K}-{q}.fits') as f:
            a=f[1].data
            t,y=a['TIME'].astype(float),a[col].astype(float)
            ok=(a['SAP_QUALITY']==0)&np.isfinite(t+y)&(y>0)
        t,y=t[ok],y[ok]
        y=1.e6*(y/np.median(y)-1)
        sig=mad(np.diff(y))/np.sqrt(2)
        n=np.rint((t-e)/p).astype(int)
        x=(t-e-p*n)*24
        for j in np.unique(n):
            mid=e+p*j
            if any(abs(phase(mid,po,eo))*24<.8*(h+ho)+.5 for po,eo,ho in s.values()):continue
            good=(n==j)&(abs(x)<2.5*h)
            for po,eo,ho in s.values():good&=abs(phase(t,po,eo))*24>.85*ho+.6
            xx,yy=x[good],y[good]
            keep=np.ones(len(xx),bool)
            for _ in range(3):
                base=keep&(abs(xx)>.8*h)
                if min((xx[base]<0).sum(),(xx[base]>0).sum())<4 or (keep&(abs(xx)<.5*h)).sum()*.49<.55*h:break
                res=yy-np.polyval(np.polyfit(xx[base],yy[base],order),xx)
                keep=abs(res)<5*sig
            else:
                rows.extend([[q,j,x1,y1,sig] for x1,y1 in zip(xx[keep],res[keep])])
    return pd.DataFrame(rows,columns='q n x y sig'.split())
def depth(a,h):
    m=kernel(a.x.values,h)
    w=1/a.sig.values**2
    u=np.sum(w*m*m)
    dep=-np.sum(a.y.values*m*w)/u
    r=pd.Series((a.y.values+dep*m)*w*m).groupby(a.n.to_numpy()).sum()
    err=max(np.sqrt(1/u),np.sqrt(np.sum(r**2))/u)
    return len(r),dep,err,dep/err
def fit(a,key,rs=1.65,mass=1.41):
    p,e,h=times()[key]
    b=a[abs(a.x)<1.25*h]
    n,x,y,sig=b[['n','x','y','sig']].to_numpy().T
    n0=round(np.mean(n))
    span=np.ptp(n)
    z=batman.TransitParams()
    z.t0=0;z.per=p;z.a=4.2083*mass**(1/3)*p**(2/3)/rs;z.ecc=0;z.w=90
    z.limb_dark="quadratic";z.u=[.32,.28]
    def calc(v):
        shift,dr,k,impact=v
        z.inc=np.degrees(np.arccos(impact/z.a));z.rp=k
        grid=(x-shift-dr*(n-n0)/span)/24
        return 1.e6*(batman.TransitModel(z,grid,exp_time=.49043/24,supersample_factor=11).light_curve(z)-1)
    def cost(v):return (y-calc(v))/sig
    fits=[least_squares(cost,[0,0,.008,impact],bounds=([-.45*h,-h,.0001,0],[.45*h,h,.03,1]),x_scale='jac',max_nfev=50) for impact in [.2,.6,.83]]
    g=min(fits,key=lambda v:v.cost)
    err=np.sqrt(np.diag(np.linalg.pinv(g.jac.T@g.jac))*np.mean(g.fun**2))
    shift,dr,k,impact=g.x
    per=p+dr/span/24
    epoch=e+p*n0+shift/24
    dur=per*24/np.pi*np.arcsin(np.sqrt(((1+k)**2-impact**2)/(z.a**2-impact**2)))
    return dict(key=key,p=per,dp=err[1]/span/24,epoch=epoch,de=err[0]/24,h=dur,k=k,b=impact,rp=109.076*rs*k,rs=rs,depth=-calc(g.x).min(),dchi=np.sum((y/sig)**2)-2*g.cost)
if __name__=='__main__':
    depths=[]
    models=[]
    for key,(p,e,h) in times().items():
        for col,order in [('SAP_FLUX',1),('SAP_FLUX',2),('PDCSAP_FLUX',1)]:
            a=direct(key,order,col)
            for part,g in [('all',a),('early',a[a.q<14]),('late',a[a.q>=14]),('odd',a[a.n%2==1]),('even',a[a.n%2==0])]:
                depths.append([key,col,order,part,*depth(g,h)])
            if order==1 and col=='SAP_FLUX':
                a.to_csv(dest/f'{key}.csv',index=False)
                models.extend([fit(a,key),fit(a,key,1.289,1.261)])
    f=pd.DataFrame(depths,columns='key col order part ne dep err z'.split())
    f.to_csv(dest/'direct.csv',index=False)
    print(f.query('order==1 and col=="SAP_FLUX"').round(2).to_string(index=False))
    g=pd.DataFrame(models)
    g.to_csv(dest/'fits.csv',index=False)
    print(g.round(5).to_string(index=False))
