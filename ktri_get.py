"""Acquire TRICERATOPS inputs for the field."""

import pickle
import sys
from pathlib import Path

import numpy as np
import triceratops.triceratops as tr

d = Path("data/k4")
k=int(sys.argv[1]) if len(sys.argv)>1 else 10130039
if k!=10130039:
    d=d/str(k)
    d.mkdir(exist_ok=True)
from astropy.io import fits
hd=fits.getheader(f"data/k4/lc/{k}-3.fits")
t = tr.target(
    ID=k,
    sectors=np.array([3]),
    search_radius=4,
    mission="Kepler",
    ra=hd["RA_OBJ"],
    dec=hd["DEC_OBJ"],
)
t.stars.to_csv(d / "tic.csv", index=False)
print(t.stars[["ID", "mass", "rad", "Teff", "Tmag"]], t.trilegal_fname, flush=True)
with open(d / "trinputs.pkl", "wb") as f:
    pickle.dump(t, f)
