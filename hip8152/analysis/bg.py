from unittest.mock import patch
from astroquery.gaia import Gaia
from triceratops.funcs import query_gaia_background
from astropy.table import Table
import json

for key in ["hip", "5034"]:
    a = json.load(open("raw/" + key + "tic"))["data"][0]
    tbl = Table.read("raw/" + key + "g3.csv", format="ascii.csv")
    with (
        patch.object(Gaia, "launch_job") as sync,
        patch.object(Gaia, "launch_job_async") as async_job,
    ):
        sync.return_value.get_results.return_value = tbl
        async_job.return_value.get_results.return_value = tbl
        print(query_gaia_background(a["ra"], a["dec"], a["ID"]))
