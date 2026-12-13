"""Select recent short-period, shallow TESS pipeline events for follow-up."""

import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests

D = Path("data")


def fetch(url):
    path = D / url.split("/")[-1]
    if path.exists():
        return
    for _ in range(3):
        try:
            r = requests.get("https://archive.stsci.edu" + url, timeout=75)
            r.raise_for_status()
            if b"tce_period" in r.content:
                path.write_bytes(r.content)
                return
        except requests.RequestException:
            pass
    print("Missing", url)


def catalogs():
    return (
        set(pd.read_csv(D / "toi.csv").tid)
        | set(pd.read_csv(D / "ps.csv").tic_id.dropna().str.split().str[-1].astype(int))
        | set(pd.read_csv(D / "exofop.csv", low_memory=False)["TIC ID"])
        | set(pd.read_csv(D / "ctoi.csv", low_memory=False)["TIC ID"])
    )


def screen():
    tables = []
    for path in sorted(D.glob("tess*tcestats.csv")):
        first, last = map(int, re.findall("-s(....)", path.name))
        f = pd.read_csv(path, comment="#", low_memory=False).copy()
        f.columns = [c.removeprefix("tce_") for c in f.columns]
        f = f.loc[:, ~f.columns.duplicated()].copy()
        f["first"] = first
        f["last"] = last
        tables.append(f)
    t = pd.concat(tables, ignore_index=True)
    print(len(tables), len(t), t.ticid.nunique())
    t["known"] = t.ticid.isin(catalogs())
    t["offset"] = t.ditco_msky / t.ditco_msky_err
    t["relative"] = t.duration / (1.82 * (t.period * 1.41 / t.sdensity) ** (1 / 3))
    t["sec"] = t.ws_maxmes / t.model_snr
    cols = "ticid first last period time0bt duration depth sradius steff model_snr prad num_transits impact relative ditco_msky offset ws_maxmes bin_oedp_stat robstat boot_fap".split()
    t[cols + ["known"]].to_csv("results/events.csv", index=False)
    s = t.query(
        "~known and 0.5 < period < 20 and 0 < prad < 9 and 0 < depth < 8000 and 0.42 < relative < 1.35 and num_transits >= 3 and model_snr >= 7 and 0 < sradius < 1.7 and impact < 0.95 and 0 <= ditco_msky < 18 and offset < 3.5 and ws_maxmes < 6 and abs(bin_oedp_stat) < 3.5"
    ).sort_values("model_snr", ascending=False)
    print(len(s))
    print(s[cols].head(32).round(3).to_string(index=False))
    s[cols].to_csv("results/shortlist.csv", index=False)


if __name__ == "__main__":
    import sys

    if "--download" in sys.argv:
        urls = re.findall(
            r'href="(/missions/[^"]*tcestats.csv)', (D / "tce.html").read_text()
        )
        with ThreadPoolExecutor(5) as pool:
            list(pool.map(fetch, urls))
    screen()
