"""Estimate where a dimming of the nearest Gaia neighbor would appear inside each aperture."""
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.ndimage import map_coordinates
from astropy.coordinates import SkyCoord
def compare(k,root):
    stars=pd.read_csv(f'data/k4/gaia{k}.csv').sort_values('separation')
    coords=SkyCoord(stars.RA_ICRS.to_numpy(),stars.DE_ICRS.to_numpy(),unit='deg')
    dra,ddec=coords[0].spherical_offsets_to(coords[1])
    off=np.array([dra.arcsec,ddec.arcsec])
    print(k,off)
    f=pd.read_csv(root/'pixel_events.csv')
    rows=[]
    for q in sorted(f.q.unique()):
        a=pd.read_csv(root/f'pix-{q}.csv')
        x,y=a.col.to_numpy(),a.row.to_numpy()
        sky=a[['east','north']].to_numpy()
        A=np.linalg.lstsq(np.stack([x,y,np.ones(len(x))],axis=1),sky,rcond=None)[0]
        dx,dy=off@np.linalg.inv(A[:2])
        im=np.zeros((y.max()+1,x.max()+1))
        im[y,x]=a['mean'].to_numpy()
        sel=a.ap.to_numpy()
        center=np.average(sky[sel],axis=0,weights=im[y[sel],x[sel]])
        for order in [1,3]:
            flux=np.clip(map_coordinates(im,np.stack([y-dy,x-dx]),order=order,mode='grid-constant'),0,None)
            new=np.average(sky[sel],axis=0,weights=flux[sel])-center
            rows.append([q,order,*new,flux[sel].sum()/im[y[sel],x[sel]].sum()])
    v=pd.DataFrame(rows,columns=['q','order','east','north','fraction'])
    v.to_csv(root/'neighbor_model.csv',index=False)
    result=[]
    for name,g in f.groupby('name'):
        for order in (1,3):
            t=g.merge(v[v.order==order],on='q')
            w=t.w*t.fraction
            xy=np.average(t[['east','north']],weights=w,axis=0)
            # Project moments towards the neighbor, with a separate expected centroid per quarter.
            direction=off/np.linalg.norm(off)
            obs=t[['ex','ny']].to_numpy()@direction
            pred=t[['east','north']].to_numpy()@direction
            resid=obs-pred*t.amp
            gq=(t.w*resid).groupby(t.q).sum()
            result.append([name,order,*xy,np.average(obs,weights=t.w)/np.average(t.amp,weights=t.w),xy@direction,gq.sum()/np.linalg.norm(gq)])
    out=pd.DataFrame(result,columns='name interpolation expected_east expected_north observed_axis expected_axis quarter_score'.split())
    out.to_csv(root/'neighbor.csv',index=False)
    print(out.round(2).to_string(index=False))
if __name__=='__main__':
    compare(9412623,Path('results/k5/9412623'))
    compare(10130039,Path('results/k4'))
