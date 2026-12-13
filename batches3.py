"""Apply identical training rules to each disjoint set of stars, then open its reserved sectors."""

import sys
from subprocess import run
from time import sleep

from gather3 import R
from hunt3 import plan

if __name__ == "__main__":
    a = plan()
    for lo, hi in [
        (80, 140),
        (140, 200),
        (200, 240),
        (240, 300),
        (300, 360),
        (360, 426),
    ]:
        batch = f"{lo}_{hi}"
        ids = a[(a["rank"] >= lo) & (a["rank"] < hi)].tic.unique()
        for _ in range(180):
            if all((R / f"fastpeaks/{tic}.csv").exists() for tic in ids):
                break
            sleep(5)
        else:
            raise TimeoutError(batch)
        print("Starting", batch, flush=True)
        with (R / f"stage_{batch}.log").open("w") as log:
            run([sys.executable, "assess3.py"], stdout=log, check=True)
        run([sys.executable, "verify3.py", batch], check=True)
