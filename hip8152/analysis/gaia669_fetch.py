"""Extract the matched Gaia DR4 field from the public release's Parquet groups."""

import csv
from pathlib import Path

import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from followup_fetch import read_group
from toi669_inputs import raw

STARS = {
    124573851: 3777506754255516800,
    124573854: 3777506749960345856,
    124573850: 3777506719895779200,
    124573853: 3777506548097130624,
    124573852: 3777506715600654336,
    124573861: 3777506440722254336,
    841755109: 3777506410658134144,
    124573859: 3777506376298395136,
    124573849: 3777506582456823808,
}
HOST = STARS[124573851]


def save(group, key):
    ids = list(STARS.values()) if key == "phot" else [HOST]
    selected = group.filter(pc.is_in(group["source_id"], value_set=pa.array(ids)))
    assert set(selected["source_id"].unique().to_pylist()) == set(ids)
    pq.write_table(selected, raw / f"gaia669_{key}.parquet")


def fetch(manifest="toi669_gaia.tsv"):
    raw.mkdir(exist_ok=True)
    with open(Path(__file__).resolve().with_name(manifest)) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            key = row["product"]
            if not (raw / f"gaia669_{key}.parquet").exists():
                save(read_group(row), key)


if __name__ == "__main__":
    fetch()
