"""Recreate the Gaia DR4 all-source cross-check from the local crowding records."""

import requests
from independent_flux import gaia, raw


def crosscheck():
    d = gaia("xpq")
    ids = sorted(
        {
            int(i)
            for col in d
            if col.endswith("_sources")
            for values in d[col]
            if values is not None
            for i in values
        }
    )
    if not ids:
        return
    for table in (
        "all_source_astrometry",
        "all_source_photometry",
        "all_source_flags",
        "all_source_match",
        "spurious_signal",
    ):
        q = (
            f"select top 60 * from gaiadr4.{table} where source_id in ("
            + ",".join(map(str, ids))
            + ")"
        )
        params = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}
        with requests.get(
            "https://gea.esac.esa.int/tap-server/tap/sync",
            params=params,
            auth=lambda r: r,
            timeout=90,
        ) as r:
            r.raise_for_status()
            if "source_id" not in r.text.splitlines()[0]:
                raise ValueError(table)
            (raw / table).write_bytes(r.content)


if __name__ == "__main__":
    crosscheck()
