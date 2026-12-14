"""Additional anonymous searches for transit timings. Report incomplete queries."""

import json
import re
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import requests
from ground import hip, phase
from retrieve import raw

URL = "https://www.exoclock.space/database/"
QUERY = {
    f"clock{k}": URL + k
    for k in ["planets", "observations", "etd", "literature", "space"]
}
QUERY.update(
    {
        "epw.json": "https://epw.ipac.caltech.edu/results/datasets/exoplanet_watch_results.json",
        "gem": "https://archive.gemini.edu/jsonsummary/ra=26.2093/dec=-18.4014/sr=180/NotFail/OBJECT",
    }
)
for key in [26005, 26006, 26008]:
    QUERY[f"file{key}"] = "https://exofop.ipac.caltech.edu/tess/get_file.php?id=" + str(
        key
    )
TARGET = re.compile(
    r"(?i)(?:HIP[ _-]*8152|TOI[ _-]*266|164767175|5140454049422547200|J01445032-1824032|5855-2286-1)(?!\d)"
)


def summary(name, s):
    if name.startswith("clock"):
        if not re.search(r"WASP[- ]?12b|CoRoT-5b", s, re.IGNORECASE):
            raise ValueError("positive control absent")
        entries = len(set(re.findall(r'/database/planets/([^"/<]+)', s)))
        return entries, len(TARGET.findall(s)), "unique planet links and alias mentions"
    if name == "epw.json":
        d = json.loads(s)
        rows = d["targets"]
        assert len(rows) == int(d["target_count"])
        names = [
            " ".join(str(r.get(k, "")) for k in ["name", "host", "identifier"])
            for r in rows
        ]
        assert any(re.search(r"WASP[- ]?12", x, re.IGNORECASE) for x in names)
        return (
            len(rows),
            sum(bool(TARGET.search(x)) for x in names),
            "target matches in " + d["timestamp"][:10] + " snapshot",
        )
    if name == "gem":
        rows = json.loads(s)
        return (
            len(rows),
            sum(r["instrument"] != "ALOPEKE" for r in rows),
            "other instruments in Gemini footprint",
        )
    if name == "file26008":
        assert "saturated" in s.lower() and "164767175" in s
        return 1, 0, "PEST target flagged saturated by observer"
    x = np.loadtxt(raw / name, usecols=0)
    assert np.all(np.diff(x) > 0)
    return (
        len(x),
        sum(np.any(abs(phase(x - 2457000, p, e)) < h / 2) for p, e, h in hip.values()),
        "nominal clocks touched by saturated series",
    )


def examine(name):
    try:
        f = raw / name
        if not f.exists():
            r = requests.get(QUERY[name], timeout=120, auth=lambda req: req)
            r.raise_for_status()
            f.write_bytes(r.content)
        n, h, note = summary(name, f.read_text())
        return name, "ok", n, h, note
    except (
        ValueError,
        AssertionError,
        requests.RequestException,
        KeyError,
        TypeError,
    ) as exc:
        return name, "unavailable", "", "", type(exc).__name__


def run():
    raw.mkdir(exist_ok=True)
    with ThreadPoolExecutor(3) as pool:
        results = pd.DataFrame(
            pool.map(examine, QUERY),
            columns=["source", "status", "records", "matches", "scope"],
        )
    if (
        results.query("source in ['file26005','file26006'] and status=='ok'").shape[0]
        == 2
    ):
        np.testing.assert_array_equal(
            np.loadtxt(raw / "file26005", usecols=0),
            np.loadtxt(raw / "file26006", usecols=0),
        )
    print(results.to_string(index=False))
    results.to_csv("timing_search.csv", index=False)


if __name__ == "__main__":
    run()
