"""Rebuild the list of early-M candidates from SIMBAD positions and ESO pointings."""

import pandas as pd
from astropy.coordinates import SkyCoord
from south48_inputs import HERE, SIM, raw
from spacecraft_fetch import ESO, get, tap

GJ = "1 134 154 15A 176 179 180 182 185A 191 205 208 229 273 338A 357 358 367 380 382 393 402 410 411 433 436 465 480 49 514 526 536 570A 581 588 628 654 667C 674 676A 680 686 701 725A 752A 809 825 832 84 846 849 876 877 880 887 908".split()  # noqa: SIM905


def census():
    raw.mkdir(exist_ok=True)
    ids = ["GJ " + (v[:-1] + " " + v[-1] if v[-1].isalpha() else v) for v in GJ]
    names = ",".join("'" + s + "'" for s in ids + ["GJ 667", "HD 217897"])
    get(
        {
            "cool50_positions": tap(
                SIM,
                "select main_id,ra,dec,id,pmra,pmdec,sp_type,rvz_radvel from basic join ident on oid=oidref where id in ("
                + names
                + ")",
            )
        }
    )
    positions = pd.read_csv(raw / "cool50_positions").set_index("id")
    d = positions.loc[ids].reset_index()
    q = {}
    for i in range(0, len(d), 10):
        where = " or ".join(
            f"(s_ra between {a - 0.03:.6f} and {a + 0.03:.6f} and s_dec between {b - 0.03:.6f} and {b + 0.03:.6f})"
            for a, b in zip(d.ra[i : i + 10], d.dec[i : i + 10])
        )
        q["cool50_eso_" + str(i)] = tap(
            ESO,
            "select top 10000 obs_publisher_did,obs_id,target_name,s_ra,s_dec,t_min,t_exptime,snr,em_min,em_max,access_estsize from ivoa.obscore where instrument_name='FEROS' and dataproduct_type='spectrum' and ("
            + where
            + ")",
        )
    get(q)
    groups = [pd.read_csv(raw / key) for key in q]
    assert max(map(len, groups)) < 10000
    cats = pd.concat(groups, ignore_index=True).drop_duplicates("obs_publisher_did")
    j, _, _ = SkyCoord(cats.s_ra, cats.s_dec, unit="deg").match_to_catalog_sky(
        SkyCoord(d.ra, d.dec, unit="deg")
    )
    cats[["id", "sp_type"]] = d.iloc[j][["id", "sp_type"]].values
    choices = (
        cats[(cats.snr >= 65) & cats.sp_type.str.fullmatch(r"M[01](\.[05])?V|M2V")]
        .sort_values("snr", ascending=False)
        .drop_duplicates("id")
    )
    match = dict(zip(choices.id, choices.obs_publisher_did.str.split("?").str[-1]))
    pins = pd.read_csv(HERE / "cool50.tsv", sep="\t")
    assert match == dict(zip(pins.id, pins.url.str.split("/").str[-1]))
    print("FEROS products", len(cats), "positions", len(d), "pinned", len(match))
    return positions


if __name__ == "__main__":
    census()
