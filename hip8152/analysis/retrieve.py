"""Retrieve public source products. No account, token or local credential lookup."""

from pathlib import Path
import requests, hashlib
from concurrent.futures import ThreadPoolExecutor
import csv

raw = Path("raw")


def retrieve(row):
    path = raw / row["file"]
    if path.exists():
        content = path.read_bytes()
    else:
        headers = {"Range": "bytes=0-399999"} if path.suffix == ".head" else {}
        with requests.get(
            row["url"], headers=headers, auth=lambda req: req, timeout=120
        ) as resp:
            resp.raise_for_status()
            content = resp.content
        if path.suffix == ".head":
            content = content[:400000]
        if path.suffix in [".fits", ".head"] and not content.startswith(b"SIMPLE"):
            raise ValueError(path)
        path.write_bytes(content)
    if hashlib.sha256(content).hexdigest() != row["sha256"]:
        print("Source changed since original retrieval. Review before comparing:", path)


if __name__ == "__main__":
    raw.mkdir(exist_ok=True)
    with open("sources.tsv") as f, ThreadPoolExecutor(4) as pool:
        list(pool.map(retrieve, csv.DictReader(f, delimiter="\t")))
