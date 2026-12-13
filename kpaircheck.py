"""Symmetric harmonic and opposite-phase checks for the 10-25 day training controls."""
import os
os.environ["KEPLER_SAMPLE"]="single"
import numpy as np
import pandas as pd
from khunt import R,curves
from kvets import events,stack,stats
def check(sub):
    out=[]
    for r in pd.read_csv(R/f'pair_{sub}.csv').itertuples():
        z=stack(curves(r.kic))
        if sub=='inverted':z[1]*=-1
        f=pd.read_csv(R/sub/f'{r.kic}.csv')
        t,y,s,q=z
        for per in (r.p1,r.p2):
            sig=f.loc[abs(f.p-per).idxmin()]
            p,e,h=sig.p,sig.e,sig.h
            opp=stats(events(z,p,e+p/2,h))[2]
            phase=((t-e)/p+.5)%1-.5
            m=(abs(phase)*24*p>1.15*h)&(abs(y)<5*s)
            w=1/s[m]**2
            yy=(y[m]-np.average(y[m],weights=w))*w
            angle=2j*np.pi*phase[m]
            peaks=np.array([abs(np.sum(yy*np.exp(i*angle)))*np.sqrt(2/w.sum()) for i in range(1,21)])
            out.append([r.kic,p,sig.snr,opp,peaks.max(),peaks.argmax()+1,abs(opp)<3 and peaks.max()<5])
    a=pd.DataFrame(out,columns='kic p z opposite zmax harmonic ok'.split())
    a.to_csv(R/f'compare_{sub}.csv',index=False)
    print(sub,len(a)//2,list(a.groupby('kic').ok.all().loc[lambda v:v].index))
if __name__=='__main__':
    check('vet')
    check('inverted')
