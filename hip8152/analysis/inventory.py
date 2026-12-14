"""Refresh public observation IDs and literature. Snapshots live in ignored raw/."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import json, csv, hashlib, io
import xml.etree.ElementTree as ET
import requests
import pandas as pd
import numpy as np
from cheops import parse
from ground import hip, phase


def queries():
    urls = {}
    for f in ["sources.tsv", "followup.tsv"]:
        with open(f) as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                urls[row["file"]] = row["url"]
    for key in (
        "hipcheops",
        "hipobs.csv",
        "hip_ref.csv",
        "esoferos",
        "koa_hires2",
        "koa_kpf",
        "neidnames",
    ):
        yield key, urls[key], {}
    yield (
        "ESA_CHEOPS",
        "https://sky.esa.int/esasky-tap/tap/sync",
        dict(
            REQUEST="doQuery",
            LANG="ADQL",
            FORMAT="csv",
            QUERY="SELECT TOP 500 obs_id,targname,ra_deg,dec_deg,v_start_u,v_stop_u,sci_cor_lc_opt_link FROM observations.mv_cheops_obs_fdw WHERE ra_deg BETWEEN 25.68 AND 26.74 AND dec_deg BETWEEN -18.91 AND -17.90",
        ),
    )
    yield (
        "hires_pos",
        "https://koa.ipac.caltech.edu/TAP/sync",
        dict(
            request="doQuery",
            lang="ADQL",
            format="csv",
            query="select top 1000 koaid,targname,ra,dec,iodin,exptime from koa_hires where ra between 26.06 and 26.36 and dec between -18.55 and -18.25",
        ),
    )
    yield (
        "kpf_pos",
        "https://koa.ipac.caltech.edu/TAP/sync",
        dict(
            request="doQuery",
            lang="ADQL",
            format="csv",
            query="select top 500 koaid,object,ra,dec from koa_kpf where ra between 26.06 and 26.36 and dec between -18.55 and -18.25",
        ),
    )
    yield (
        "neid_pos",
        "https://neid.ipac.caltech.edu/TAP/sync",
        dict(
            request="doQuery",
            lang="ADQL",
            format="csv",
            query="select top 500 l2filename,object,qrad,qdecd,tcsrad,tcsdecd from neidl2 where (qrad between 26.06 and 26.36 and qdecd between -18.55 and -18.25) or (tcsrad between 26.06 and 26.36 and tcsdecd between -18.55 and -18.25)",
        ),
    )
    yield (
        "ESO_pos",
        "https://archive.eso.org/tap_obs/sync",
        dict(
            request="doQuery",
            lang="ADQL",
            format="csv",
            query="select top 200 dp_id,object,ra,dec,instrument from dbo.raw where ra between 26.16 and 26.26 and dec between -18.45 and -18.35 and dp_cat='SCIENCE'",
        ),
    )
    yield (
        "SkyPatrol",
        "https://asassn-v3.ifa.hawaii.edu/v3/stars/cone",
        dict(ra=26.2093, dec=-18.4014, r=60),
    )
    yield (
        "ExoFOP",
        "https://exofop.ipac.caltech.edu/tess/target.php",
        dict(id=164767175, json=""),
    )
    yield (
        "TESS",
        "https://mast.stsci.edu/tesscut/api/v0.1/sector",
        dict(ra=26.2093, dec=-18.4014),
    )
    yield (
        "Zenodo",
        "https://zenodo.org/api/records",
        dict(q='"HIP 8152" OR "HIP8152" OR "164767175" OR "TOI-266"', size=25),
    )
    yield (
        "DataCite",
        "https://api.datacite.org/dois",
        {"query": '"HIP 8152" OR "164767175" OR "TOI-266"', "page[size]": 80},
    )
    yield (
        "arXiv",
        "https://export.arxiv.org/api/query",
        {
            "search_query": 'all:"HIP 8152" OR all:"HIP8152" OR all:"TOI-266"',
            "max_results": 100,
        },
    )
    yield (
        "SIMBAD",
        "https://simbad.harvard.edu/simbad/sim-tap/sync",
        dict(
            request="doQuery",
            lang="ADQL",
            format="csv",
            query="select bibcode,title from ref join has_ref on ref.oidbib=has_ref.oidbibref join ident on has_ref.oidref=ident.oidref where ident.id='HIP 8152' order by bibcode desc",
        ),
    )


def unpack(key, data):
    if key == "hipcheops":
        d = {}
        for b in parse(data)[1]:
            a = parse(b)
            k = a[1][0].decode()
            if k in ("bjd_start", "bjd_end"):
                d[k] = np.frombuffer(a[8][0], "<f8")
        d = pd.DataFrame(d).drop_duplicates("bjd_start")
        p, e, h = hip["short"]
        mid = (d.bjd_start + d.bjd_end) / 2 - 2457000
        match = abs(phase(mid, p, e)) <= (d.bjd_end - d.bjd_start) * 12 + h / 2
        return [f"{v:.6f}" for v in d.bjd_start], f"{match.sum()} overlap"
    if key == "SkyPatrol":
        result = json.loads(data)
        if result["truncated"]:
            raise ValueError("incomplete cone search")
        # Keep the release and visit counts in the digest for each nearby source.
        ids = [
            f"{result['serve_id']}:{r['star_id']}:{r['n_epochs_g']}:{r['n_epochs_V']}"
            for r in result["rows"]
        ]
        return ids, "V3 sources, release and counts"
    if key == "ExoFOP":
        result = json.loads(data)
        if str(result["basic_info"]["tic_id"]) != "164767175":
            raise ValueError("TIC mismatch")
        return [str(r["fid"]) for r in result["files"]], "file IDs"
    if key == "TESS":
        return [r["sector"] for r in json.loads(data)["results"]], "sectors"
    if key == "Zenodo":
        hits = json.loads(data)["hits"]
        if len(hits["hits"]) < hits["total"]:
            raise ValueError("pagination required")
        return [str(r["id"]) for r in hits["hits"]], "records"
    if key == "DataCite":
        hits = json.loads(data)
        if len(hits["data"]) != hits["meta"]["total"]:
            raise ValueError("pagination required")
        return [r["id"] for r in hits["data"]], "DOIs"
    if key == "arXiv":
        root = ET.fromstring(data)
        ids = [r.text.split("/abs/")[-1] for r in root.findall("{*}entry/{*}id")]
        if any("error" in i for i in ids) or len(ids) != int(
            root.findtext("{*}totalResults")
        ):
            raise ValueError("incomplete response")
        return ids, "records"
    a = pd.read_csv(io.BytesIO(data))
    cap = {
        "hires_pos": 1000,
        "kpf_pos": 500,
        "neid_pos": 500,
        "ESO_pos": 200,
        "ESA_CHEOPS": 500,
        "koa_hires2": 500,
        "koa_kpf": 600,
        "neidnames": 100,
        "hipobs.csv": 3000,
        "esoferos": 500,
    }
    if len(a) >= cap.get(key, np.inf):
        raise ValueError("pagination required")
    if key == "koa_hires2":
        a = a.query("targname=='HIP8152' and iodin=='T' and exptime>10")
    field = {
        "hires_pos": "koaid",
        "kpf_pos": "koaid",
        "neid_pos": "l2filename",
        "ESO_pos": "dp_id",
        "ESA_CHEOPS": "obs_id",
        "hipobs.csv": "dp_id",
        "hip_ref.csv": "pl_name",
        "esoferos": "dp_id",
        "koa_hires2": "koaid",
        "koa_kpf": "koaid",
        "neidnames": "l2filename",
        "SIMBAD": "bibcode",
    }[key]
    ids = a[field].dropna().astype(str).unique().tolist()
    return ids, {"hip_ref.csv": ", ".join(sorted(ids)), "SIMBAD": "references"}.get(
        key, "observation IDs"
    )


def refresh(job):
    key, url, params = job
    folder = Path("raw/monitor")
    folder.mkdir(parents=True, exist_ok=True)
    try:
        r = requests.get(url, params=params, timeout=90, auth=lambda req: req)
        r.raise_for_status()
        ids, note = unpack(key, r.content)
        digest = hashlib.sha256("\n".join(sorted(ids)).encode()).hexdigest()
        (folder / key).write_bytes(r.content)
        return [key, "ok", len(ids), digest, note]
    except requests.HTTPError as exc:
        return [key, "unavailable", "", "", f"HTTP {exc.response.status_code}"]
    except Exception as exc:
        return [key, "unavailable", "", "", type(exc).__name__]


if __name__ == "__main__":
    with ThreadPoolExecutor(4) as pool:
        table = pd.DataFrame(
            pool.map(refresh, queries()),
            columns=["source", "status", "count", "ids_sha256", "scope"],
        )
    path = Path("inventory.csv")
    baseline = Path(__file__).resolve().parents[1] / "measurements" / "inventory.csv"
    if baseline.exists():
        prev = pd.read_csv(baseline, keep_default_na=False).set_index("source")
        for row in table.itertuples():
            if row.status == "ok" and (
                row.source not in prev.index
                or prev.loc[row.source, "ids_sha256"] != row.ids_sha256
            ):
                print("Review changed inventory:", row.source)
    table.to_csv(path, index=False)
    print(table.drop(columns="ids_sha256").to_string(index=False))
