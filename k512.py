"""Check the Kepler-512 transit at high cadence and against Gaia positions."""
from kepochs import collect,save
from kneighbor import compare
from kcatalog import D
from pathlib import Path
import pandas as pd
R=Path('results/k5')
r=pd.read_csv(R/'frozen/single6.csv').query('kic==11259686 and 18<p<19').iloc[0]
params={'18d':(r.p,r.e,r.h)}
known={'b':(34.4359387,193.038,5.82)}
a=collect(sorted((D/'lc').glob('kplr011259686-*slc.fits')),False,params,known)
save(a,R/'11259686/short.csv')
compare(11259686,R/'11259686')
