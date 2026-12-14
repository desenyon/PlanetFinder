import numpy as np, pandas as pd
from pathlib import Path

a = pd.read_csv("raw/toi.csv").query("tid==306990399").iloc[0]
targets = {
    "outer": (13.3753291954661, 3102.810016495316, 3.79118),
    "inner": (4.70517250441672, 1633.1191927512534, 2.15393),
    "listed": (a.pl_orbper, a.pl_tranmid - 2457000, a.pl_trandurh),
}
targets["listed"] = (8.703977927280603, 2377.116481491397, 2.90858)
hip = {
    "short": (5.839272260605495, 1387.2586783357426, 3.311398),
    "b": (10.751014, 1393.0855, 2.858),
    "c": (19.6055, 1398.2917, 4.16),
}


def phase(t, p, e):
    return ((t - e + 0.5 * p) % p - 0.5 * p) * 24
