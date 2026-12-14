import sys, json, time
from phot import *
from triceratops.triceratops import target
from astropy.wcs import WCS
from astropy.coordinates import SkyCoord


def setup(key, version):
    files = sorted(Path("raw").glob(key + "*tp.fits"))
    a = pd.DataFrame(json.load(open("raw/" + key + "tic"))["data"])
    a = (
        a[a.Tmag.notna() & (~a.disposition.isin(["DUPLICATE", "ARTIFACT", "SPLIT"]))]
        .copy()
        .reset_index(drop=True)
    )
    cc = SkyCoord(a.ra, a.dec, unit="deg")
    a["sep (arcsec)"] = cc[0].separation(cc).arcsec
    a["PA (E of N)"] = cc[0].position_angle(cc).deg
    t = target.__new__(target)
    t.ID = int(a.ID.iloc[0])
    t.mission = "TESS"
    t.background_population_source = "gaia"
    t.trilegal_fname = str(t.ID) + "_gaia_background.csv"
    assert Path(t.trilegal_fname).exists()
    t.trilegal_url = None
    t.pix_coords = []
    t.sectors = []
    aps = []
    for f in files:
        with fits.open(f) as h:
            assert h[0].header["TICID"] == t.ID
            t.sectors.append(h[0].header["SECTOR"])
            row, col = np.where(h[2].data & 2 != 0)
            aps.append(np.column_stack((col, row)))
            w = WCS(h[2].header)
            loc = w.all_world2pix(a.ra.values, a.dec.values, 0)
            t.pix_coords.append(np.array(loc).T)
            assert np.min(np.linalg.norm(aps[-1] - t.pix_coords[-1][0], axis=1)) < 1
    t.stars = a
    if key == "hip" and version != "tic":
        # independent spectroscopic stellar parameters from Hobson et al.
        t.stars.loc[0, ["mass", "rad"]] = [0.838, 0.958]
        if version == "hobson":
            t.stars.loc[0, ["Teff", "logg"]] = [5613.0, 4.38]
    t.estimate_stellar_params(verbose=0)
    fid = "79275" if key == "hip" else "962563"
    cc = np.loadtxt("raw/" + fid + ".dat", skiprows=29)
    if version == "palomar":
        cc = np.loadtxt("raw/6142.extra", skiprows=8, delimiter=",")[:, :2]
    if version == "wiyn":
        cc = np.loadtxt("raw/61273.extra", skiprows=19)
    cc = pd.DataFrame(cc).groupby(0, as_index=False).min().to_numpy()
    cc[:, 1] = np.minimum.accumulate(cc[::-1, 1])[::-1]
    assert cc.shape[1] == 2 and np.all(np.diff(cc[:, 0]) > 0)
    if version == "weak":
        cc[:, 1] = np.maximum(0, cc[:, 1] - 1)
    curve = key + version + ".cc"
    np.savetxt(curve, cc, delimiter=",")
    return t, aps, curve


def run(key, name, n, seed, runs, version):
    t, aps, cc = setup(key, version)
    b, noise, depth = folded(
        key, name, raw=version == "sap", exclude=(3,) if version == "no3" else ()
    )
    p = (hip if key == "hip" else targets)[name][0]
    if version == "red":
        noise *= 1.5
    if version == "no3":
        t.pix_coords = t.pix_coords[1:]
        aps = aps[1:]
        t.sectors = t.sectors[1:]
    corrected = version != "sap"
    t.calc_depths(tdepth=depth, all_ap_pixels=aps, dilution_corrected=corrected)
    stars = t.stars[t.stars.tdepth > 0][
        ["ID", "sep (arcsec)", "Tmag", "mass", "rad", "Teff", "fluxratio", "tdepth"]
    ]
    print(stars.round(6).to_string(index=False), flush=True)
    stars.to_csv(f"{key}{name}_{version}_stars.csv", index=False)
    for i in range(seed, seed + runs):
        np.random.seed(i)
        start = time.monotonic()
        t.calc_probs(
            time=b.x.values / 24,
            flux_0=1 + b.y.values,
            flux_err_0=float(noise),
            P_orb=float(p),
            contrast_curve_file=cc if version != "none" else None,
            filt="K" if version == "palomar" else "TESS",
            N=n,
            exptime=np.hypot(10, 2) / 1440,
            nsamples=7,
            parallel=True,
            dilution_corrected=corrected,
            verbose=0,
        )
        assert not t.FPP_degenerate and abs(t.probs.prob.sum() - 1) < 1e-6
        print(
            key,
            name,
            version,
            n,
            i,
            "fpp",
            t.FPP,
            "nfpp",
            t.NFPP,
            "time",
            round(time.monotonic() - start, 2),
            flush=True,
        )
        t.probs.to_csv(f"results/{key}_{name}_{version}_{n}_{i}.csv", index=False)


if __name__ == "__main__":
    run(sys.argv[1], sys.argv[2], *map(int, sys.argv[3:6]), sys.argv[6])
