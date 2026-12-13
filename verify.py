"""Regression checks for the archived run. Run from the PlanetFinder directory."""

from pathlib import Path

import numpy as np
import pandas as pd

from inspect_lc import phase
from screen import catalogs
from vet import measure, windows

D = Path("data")
R = Path("results")
tic = 437259912
events = pd.read_csv(R / "events.csv")
assert len(events) == 343215 and events.ticid.nunique() == 68793
assert tic not in catalogs()
assert len(events.query("ticid==@tic")) == 1
for path in D.glob("raven-*.csv"):
    assert tic not in set(pd.read_csv(path).ticid)
for path in D.glob("exominer*.csv"):
    assert tic not in set(
        pd.read_csv(path, low_memory=False)[
            "target_id" if "labeled" in path.name else "TIC ID"
        ]
    )
assert "not in the catalog" in (D / f"{tic}-eb.html").read_text()
for k in ("TOIs", "Community Planet Candidates", "Planet Parameters"):
    assert f'{k} <span class="grid_badge">0' in (D / f"{tic}-exofop.html").read_text()
fit = np.load(R / f"{tic}_fit.npz")
p, e, h, d = [float(fit[k]) for k in "pehd"]
assert abs(p - 11.5377725) < 1e-6 and 800 < d < 880 and 2 < h < 2.4
q = pd.read_csv(R / f"{tic}_transits.csv")
assert len(q) == 9 and q.sector.nunique() == 4
assert np.max(abs(phase(q.btjd, p, e))) < 1e-7
obs = windows(tic=tic, sectors=[9, 63, 90])
assert measure(obs, p, e, h)[0] > 750
assert measure(obs, p, e, h, p / 2)[0] < 350
assert pd.read_csv(R / "binary.csv").deep_ppm.min() > 25000
assert pd.read_csv(R / "apertures.csv").adjusted_ppm.between(600, 1000).all()
sedna = np.load(R / "sedna_stack.npz")
for k in ["z", "z1", "z2"]:
    peak = np.unravel_index(np.nanargmax(sedna[k]), sedna[k].shape)[::-1]
    assert np.linalg.norm(peak - sedna["ref"]) < 1
for f in ["sedna", "test"]:
    a = pd.read_csv(R / f"{f}_trials.csv")
    assert a[a.scale > 0].max_weaker_half.max() < a[a.scale < 0].max_weaker_half.max()
print(
    "Catalog snapshot, signal, binary rejection, aperture, moving-object checks passed."
)
