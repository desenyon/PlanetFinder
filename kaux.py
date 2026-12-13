import re
from concurrent.futures import ThreadPoolExecutor

import requests

from kgather import D, base, client, year


def eb():
    url = "https://keplerebs.villanova.edu/"
    s = requests.Session()
    r = s.get(url, timeout=25)
    token = re.search("name='csrfmiddlewaretoken' value='(.+?)'", r.text)[1]
    r = s.post(
        url,
        files={"format": (None, "file_csv"), "csrfmiddlewaretoken": (None, token)},
        headers={"Referer": url},
        timeout=50,
    )
    print(r.status_code, len(r.content), r.text[:120], flush=True)
    if r.ok and "<html" not in r.text and len(r.content) > 70000:
        (D / "eb.csv").write_bytes(r.content)


def tpf(k):
    name = f"{k:09d}"
    root = f"kepler/public/target_pixel_files/{name[:4]}/{name}/"
    r = client().get(
        base, params={"list-type": 2, "prefix": root, "max-keys": 500}, timeout=25
    )
    names = re.findall(r"<Key>([^<]+_lpd-targ.fits.gz)</Key>", r.text)
    print(len(names), r.text[:450], flush=True)
    (D / "pixels").mkdir(exist_ok=True)
    (D / f"pixels/{k}.txt").write_text("\n".join(names))

    def one(path):
        q = year(path.split("_lpd")[0])
        file = D / f"pixels/{k}-{q}.fits.gz"
        if file.exists() or q == 0:
            return
        r = client().get(base + path, timeout=90)
        r.raise_for_status()
        file.write_bytes(r.content)

    with ThreadPoolExecutor(5) as pool:
        list(pool.map(one, names))


if __name__ == "__main__":
    with ThreadPoolExecutor(2) as pool:
        job = pool.submit(eb)
        tpf(10130039)
        tpf(5289854)
        job.result()
