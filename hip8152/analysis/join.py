from rv import *
from astropy.io import fits


def esps():
    rows = []
    for f in sorted(Path("raw").glob("*.head")):
        h = fits.getheader(f, 0)

        def val(k):
            return h["ESO QC " + k]

        rows.append(
            dict(
                BJD=val("BJD"),
                RVel=(val("CCF RV") - 41.45) * 1000,
                e_RVel=val("CCF RV ERROR") * 1000,
                Inst="ESPRESSO",
                mask=val("CCF MASK"),
                qc=val("SCIRED CHECK"),
                fwhm=val("CCF FWHM"),
                bis=val("CCF BIS SPAN"),
                exptime=h["EXPTIME"],
            )
        )
    return pd.DataFrame(rows).sort_values("BJD")


if __name__ == "__main__":
    a = esps()
    print(a.round(4).to_string(index=False))
    d = pd.concat([table(), a], ignore_index=True)
    for k in [a, d]:
        for tr in range(2):
            fit(k, tr)
        fit(k, free=True)
