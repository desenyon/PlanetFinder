"""Query alternate reductions of TESS observations of the candidate."""

import ast
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from archive_dv import query
from fields import get


def collect():
    obs = ast.literal_eval(
        Path("results/round2/archive.log").read_text().splitlines()[0]
    )
    ids = [
        str(o["obsid"])
        for o in obs
        if o["obs_collection"] == "HLSP" or "fast" in o["obs_id"]
    ]
    data = query("Mast.Caom.Products", {"obsid": ",".join(ids)})
    jobs = []
    for a in data:
        name = a["productFilename"]
        print(name, a["dataURI"], flush=True)
        if (
            name.endswith(".fits")
            and "tp.fits" not in name
            and "_tp." not in name
            and "dvt" not in name
        ):
            jobs.append(
                (
                    "https://mast.stsci.edu/api/v0.1/Download/file?uri=" + a["dataURI"],
                    Path("data/alternate") / name,
                )
            )
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(get, jobs))


if __name__ == "__main__":
    Path("data/alternate").mkdir(exist_ok=True)
    collect()
