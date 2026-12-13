"""Retrieve earlier and later MIT quick-look observations for new leads."""

import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests
from astropy.io import fits

D = Path("data/qlp")
D.mkdir(exist_ok=True)


def fetch(pair):
    tic, sec = pair
    tid = f"{tic:016d}"
    d = "/".join(tid[i : i + 4] for i in range(0, 16, 4))
    path = D / f"{tic}-{sec}.fits"
    if path.exists():
        return
    uri = f"mast:HLSP/qlp/s{sec:04d}/{d}/hlsp_qlp_tess_ffi_s{sec:04d}-{tid}_tess_v01_llc.fits"
    for url in [
        "https://mast.stsci.edu/api/v0.1/Download/file?uri=" + uri,
        "https://archive.stsci.edu/hlsps/" + uri.split("/", 1)[1],
    ]:
        try:
            resp = requests.get(url, timeout=55)
            if resp.status_code == 200 and resp.content.startswith(b"SIMPLE"):
                with fits.HDUList.fromstring(resp.content) as hd:
                    assert int(hd[0].header["SECTOR"]) == sec
                path.write_bytes(resp.content)
                print("ok", tic, sec, flush=True)
                return
        except requests.RequestException:
            pass
    print("missing", tic, sec, flush=True)


if __name__ == "__main__":
    jobs = []
    for tic in [
        306990399,
        63898957,
        298070500,
        317597583,
        18018496,
        21745087,
        359271092,
    ]:
        sectors = json.loads(Path(f"data/{tic}-sectors.json").read_text())["results"]
        jobs.extend((tic, int(s["sector"])) for s in sectors)
    with ThreadPoolExecutor(6) as pool:
        list(pool.map(fetch, jobs))
