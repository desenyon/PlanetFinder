"""A fixed-shape timing diagnostic in independent blocks, using re-extracted Kepler-1618 observations."""
import pandas as pd
import numpy as np
from scipy.stats import chi2,pearsonr
from kpair import dest,times

def template(a,delta,h):
    return np.clip(.5+(.5*h-abs(a-delta))/.64,0.,1.)

def test():
    fit=pd.read_csv(dest/'fits.csv').query('rs==1.65')
    rows=[]
    for v in fit.itertuples():
        p,e,h=times()[v.key]
        a=pd.read_csv(dest/f'{v.key}.csv')
        t=e+p*a.n+a.x/24
        a['offset']=((t-v.epoch+v.p/2)%v.p-v.p/2)*24
        a['block']=np.floor((t-130)/245).astype(int)
        a=a[(abs(a.offset)<.95*v.h)&a.block.between(0,5)]
        x,y,w=a.offset.values,a.y.values,1/a.sig.values**2
        depth=max(0,-np.sum(y*w*template(x,0,v.h))/np.sum(w*template(x,0,v.h)**2))
        for block,b in a.groupby('block'):
            x,y,w=b.offset.to_numpy(),b.y.to_numpy(),1/b.sig.to_numpy()**2
            # Linear estimate of a small shift, marginalized over an amplitude change per block.
            m=template(x,0,v.h)
            delta=(template(x,.03,v.h)-template(x,-.03,v.h))/.06
            d=delta-m*np.sum(w*delta*m)/np.sum(w*m*m)
            shift=-np.sum(w*y*d)/(depth*np.sum(w*d*d))
            err=1/(depth*np.sqrt(np.sum(w*d*d)))
            rows.append([v.key,block,60*shift,60*err,b.n.nunique()])
    f=pd.DataFrame(rows,columns='signal block minutes error count'.split())
    f.to_csv(dest/'timing.csv',index=False)
    for key,s in f.groupby('signal'):
        x2=np.sum((s.minutes/s.error)**2)
        print(key,len(s),np.round(s.minutes.to_numpy(),1),np.round(s.error.to_numpy(),1),'formal chi2',x2,max(len(s)-2,1))
    mat=f.pivot(index='block',columns='signal',values='minutes').dropna()
    print('inner versus outer',pearsonr(mat.inner,mat.outer))
    print('known versus inner',pearsonr(mat.known,mat.inner))
    print('known versus outer',pearsonr(mat.known,mat.outer))
if __name__=='__main__':test()
