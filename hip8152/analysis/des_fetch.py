"""Public DES DR2 coadds and source catalog, anonymous HTTPS with integrity checks."""

import hashlib

import requests
from independent_flux import raw

ORIGIN = "https://desdr-server.ncsa.illinois.edu/despublic/dr2_tiles/DES0145-1832/"


def fetch():
    raw.mkdir(exist_ok=True)
    with open("des.sha256") as stream:
        for line in stream:
            digest, name = line.strip().split()
            dest = raw / name
            if not dest.exists():
                tmp = dest.with_suffix(".partial")
                with requests.get(
                    ORIGIN + name, auth=lambda x: x, stream=True, timeout=180
                ) as r:
                    r.raise_for_status()
                    with tmp.open("wb") as out:
                        for chunk in r.iter_content(1024 * 1024):
                            out.write(chunk)
                tmp.rename(dest)
            with dest.open("rb") as s:
                assert hashlib.file_digest(s, "sha256").hexdigest() == digest, name


if __name__ == "__main__":
    fetch()
