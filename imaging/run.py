"""Run from the repository root with python -m imaging.run [--fetch]."""

import os
import runpy
import sys
from pathlib import Path

from imaging import fetch


def main():
    root = Path(__file__).resolve().parents[1]
    work = root / "data" / "imaging"
    work.mkdir(parents=True, exist_ok=True)
    os.chdir(work)
    if "--fetch" in sys.argv:
        fetch.main()
    for name in [
        "calibrate",
        "recover",
        "profiles",
        "angles",
        "sample_test",
        "joint",
        "reserved",
    ]:
        runpy.run_module("imaging." + name, run_name="__main__")


if __name__ == "__main__":
    main()
