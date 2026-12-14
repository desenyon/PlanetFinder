"""Fetch public commissioning products, a Gaia image row group and local comparison stars."""

import io
import tempfile
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq
import requests

RAW = Path("raw")
ROMAN = (
    "r0108701016001001005_0001_wfi11_f146_cal.asdf",
    "r0108701016001001005_0002_wfi02_f146_cal.asdf",
)
GAIA = (
    "https://cdn.gea.esac.esa.int/Gaia/gdr4/Golden_sample/"
    "EpochImageGoldenSample/data/region=32123/sector_001/"
    "EpochImageGoldenSample_32123_001_022.parquet"
)
QUERIES = {
    "near.csv": (
        "select top 90000 source_id,ra,dec,phot_g_mean_mag,ruwe,ipd_frac_multi_peak "
        "from gaiadr4.gaia_source where source_id between 2080032805827059456 and 2080068402516823296"
    ),
    "controls.csv": (
        "select top 10000 source_id,ra,dec,ruwe,phot_g_mean_mag,bp_rp,ipd_frac_multi_peak,"
        "ipd_gof_harmonic_amplitude,parallax,pmra,pmdec from gaiadr4.gaia_source where "
        "source_id between 2080032805827059456 and 2080068402516823296 and phot_g_mean_mag<16.1"
    ),
    "field.csv": (
        "select top 10000 source_id,ra,dec,pmra,pmdec,phot_g_mean_mag,phot_rp_mean_mag,bp_rp,ruwe "
        "from gaiadr4.gaia_source where 1=contains(point('ICRS',ra,dec),circle('ICRS',295.17536,45.93085,0.13))"
    ),
}


def gaia_image(path):
    # File 022, row group 1. Sparse staging keeps unrelated row groups off disk.
    size = 315070581
    end = 255066910
    chunk = 12_000_000
    ranges = [(a, min(a + chunk, end)) for a in range(126567481, end, chunk)]
    with tempfile.TemporaryFile() as tmp:
        tmp.write(b"PAR1")
        for a, b in ranges + [(size - 65536, size)]:
            headers = {"Range": f"bytes={a}-{b - 1}", "Accept-Encoding": "identity"}
            with requests.get(GAIA, headers=headers, stream=True, timeout=120) as r:
                r.raise_for_status()
                if (
                    r.headers.get("Content-Range") != f"bytes {a}-{b - 1}/{size}"
                    or len(r.content) != b - a
                ):
                    raise ValueError("Check the ESA archive layout and range headers")
                tmp.seek(a)
                tmp.write(r.content)
        t = pq.ParquetFile(tmp).read_row_group(
            1,
            columns=[
                "source_id",
                "transit_id",
                "g_class",
                "ccd_row",
                "ccd_proc_flags",
                "gates",
                "n_samp_al",
                "n_samp_ac",
                "sample_pos_al",
                "sample_size_al",
                "af19_samples",
                "background",
                "scan_pos_angle",
            ],
        )
        if len(t) != 70525:
            raise ValueError("Unexpected Gaia row group")
        pq.write_table(t, path)


def main():
    RAW.mkdir(exist_ok=True)
    for name, query in QUERIES.items():
        if (RAW / name).exists():
            continue
        params = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query}
        r = requests.get(
            "https://gea.esac.esa.int/tap-server/tap/sync", params=params, timeout=120
        )
        r.raise_for_status()
        if (
            2080067440445173760
            not in pd.read_csv(io.BytesIO(r.content)).source_id.values
        ):
            raise ValueError("Target absent in " + name)
        (RAW / name).write_bytes(r.content)
    if not (RAW / "field.parquet").exists():
        gaia_image(RAW / "field.parquet")
    for name in ROMAN:
        if (RAW / name).exists():
            continue
        url = (
            "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:ROMAN/product/"
            + name
        )
        tmp = RAW / (name + ".part")
        with requests.get(url, stream=True, timeout=180) as r, tmp.open("wb") as f:
            r.raise_for_status()
            for data in r.iter_content(1024 * 1024):
                if f.tell() == 0 and not data.startswith(b"#ASDF"):
                    raise ValueError("Invalid MAST response")
                f.write(data)
        tmp.replace(RAW / name)


if __name__ == "__main__":
    main()
