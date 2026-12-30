# SPDX-License-Identifier: LicenseRef-MITNC-1.1
# Rights-Reserved: TDM reserved under EU 2019/790 Art. 4(3), subject to LICENSE
"""Check one meteor of the catalog against DESI's public files, starting from the calibrated spectra.

    python check_meteor.py 93478              the petals its trail crosses (about 100 MB per petal)
    python check_meteor.py 93478 --shift 9    the same search 9 Angstrom off the true wavelengths: should find nothing
    python check_meteor.py 93478 --petals all the whole field

Prints the fibers found and writes check_<expid>.png.
"""
import argparse
import csv
import gzip
import io
import os

import numpy as np
from astropy.io import fits
from scipy.ndimage import median_filter

import desi_meteors as dm

HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("expid", type=int)
    p.add_argument("--night", type=int, help="needed for exposures that are not in the catalog")
    p.add_argument("--petals", help="for example 3,4 or all")
    p.add_argument("--shift", type=float, default=0.0)
    a = p.parse_args()

    known = {int(r["expid"]): r for r in csv.DictReader(open(f"{HERE}/data/meteors.csv"))}
    if a.expid not in known and not (a.night and a.petals):
        p.error(f"exposure {a.expid} is not in data/meteors.csv; give --night and --petals to search it anyway")
    night = a.night or int(known[a.expid]["night"])
    if a.petals:
        petals = list(range(10)) if a.petals == "all" else [int(x) for x in a.petals.split(",")]
    else:
        lit = [r for r in csv.DictReader(open(f"{HERE}/data/fibers.csv")) if int(r["expid"]) == a.expid
               and sum(float(r["sn_" + n]) > 4 for n in dm.NAMES) >= 3]
        petals = sorted({int(r["fiber"]) // 500 for r in lit})

    fiber, ra, dec, sn, spectra = [], [], [], [], []
    for petal in petals:
        print(f"petal {petal}: downloading", flush=True)
        raw = dm.download(dm.cframe_path(night, a.expid, "z", petal))  # the whole file, for the fiber positions
        cams = [dm.read_spectra(dm.cframe_path(night, a.expid, c, petal)) for c in "br"]
        if raw is None or any(c is None for c in cams):
            print(f"petal {petal}: not published by DESI")
            continue
        with fits.open(io.BytesIO(gzip.decompress(raw))) as h:
            ivar = np.where(h["MASK"].data == 0, h["IVAR"].data, 0).astype("f8")
            cams.append((np.array(h["WAVELENGTH"].data, "f8"), np.array(h["FLUX"].data, "f8"), ivar))
            fm = h["FIBERMAP"].data
            kind = np.char.strip(fm["OBJTYPE"].astype(str))
            ok = np.isin(kind, ("SKY", "TGT")) & (fm["FIBERSTATUS"] & ~dm.FIBERSTATUS_OK == 0)
            ok &= np.isfinite(fm["FIBER_RA"]) & np.isfinite(fm["FIBER_DEC"])
            fiber.append(np.array(fm["FIBER"])[ok]); ra.append(np.array(fm["FIBER_RA"], "f8")[ok]); dec.append(np.array(fm["FIBER_DEC"], "f8")[ok])
        sn.append(dm.line_strength(*dm.windows(cams), shift=a.shift)[0][ok])
        spectra += [[(w, f[i], v[i]) for w, f, v in cams] for i in np.flatnonzero(ok)]
    fiber, ra, dec, sn = map(np.concatenate, (fiber, ra, dec, sn))
    n = (sn > 4).sum(1)

    lit = n >= 2
    print(f"\n{len(fiber)} fibers searched; {(n >= 3).sum()} show 3 or more lines, {lit.sum()} show 2 or more")
    if lit.sum() < 3:
        print("no track found")
        return
    xy = dm.tangent_plane(ra, dec, dm.center_of(ra[lit], dec[lit]))
    track = dm.find_track(xy, n)
    if track is None:
        print("no track found")
        return
    c = xy[track].mean(0)
    u = np.linalg.svd(xy[track] - c)[2][0]
    q = np.abs((xy - c) @ np.array([-u[1], u[0]]))
    on = q < dm.NEAR
    chance = dm.chance_bound(int((n >= 3).sum()), int((n[on] >= 3).sum()), on.mean())
    print(f"track: {(n[on] >= 3).sum()} of the {on.sum()} fibers on it show 3 or more lines; {(n[q > 3] >= 3).sum()} of {(q > 3).sum()} away from it do")
    print(f"chance of such an alignment: below {chance:.1e}")
    print("\nfiber  arcsec from track  S/N > 4 in")
    for i in np.flatnonzero(on & lit):
        print(f"{fiber[i]:5d}  {q[i] / dm.MM:8.1f}           {', '.join(m for m, s in zip(dm.NAMES, sn[i]) if s > 4)}")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, (top, low) = plt.subplots(2, 1, figsize=(11, 8), gridspec_kw=dict(height_ratios=(1, 1.3)))
    show = [spectra[i] for i in np.flatnonzero(on & (n >= 3))]
    peak = 0
    for k, color in enumerate(("#3b6fb6", "#3a8f5c", "#b4483c")):
        w = show[0][k][0]
        f, v = np.array([s[k][1] for s in show]), np.array([s[k][2] for s in show])
        f = np.where(v > 0, f, 0)
        f = f - median_filter(f, size=(1, 121))
        good = v.sum(0) > 0
        y, e = np.where(good, (f * v).sum(0) / np.maximum(v.sum(0), 1e-20), np.nan), np.where(good, np.maximum(v.sum(0), 1e-20) ** -.5, np.nan)
        y = np.where(e < 3 * np.nanmedian(e), y, np.nan)
        top.plot(w, y, lw=.7, color=color)
        peak = max(peak, *(np.nanmax(np.r_[y[np.abs(w - at) < 3], 0]) for at in dm.LINES.values()))
    for m, at in dm.LINES.items():
        top.axvline(at, color="#cccccc", lw=.6, zorder=0)
        if m in ("MgI5174", "NI8706"):  # too close to a neighbor to label
            continue
        top.text(at, 1.12 * peak, m, rotation=90, fontsize=7, ha="right", va="top", color="#555555")
    top.set(ylim=(-.12 * peak, 1.15 * peak), xlim=(3600, 9830), xlabel="vacuum wavelength (Å)", ylabel="flux (10$^{-17}$ erg s$^{-1}$ cm$^{-2}$ Å$^{-1}$)")
    top.set_title(f"DESI exposure {a.expid}: mean of the {len(show)} fibers on the track, continuum removed", loc="left", fontsize=10)
    d = xy / dm.MM / 3600
    low.scatter(-d[:, 0], d[:, 1], s=3, color="#c9c9c9", label="fibers searched")
    pts = low.scatter(-d[lit, 0], d[lit, 1], s=36, c=n[lit], cmap="viridis", edgecolor="white", lw=.5, label="fibers with meteor lines")
    fig.colorbar(pts, ax=low, label="meteor lines detected")
    low.set(xlabel="degrees west on the sky", ylabel="degrees north", aspect="equal")
    low.legend(fontsize=8, loc="upper right")
    fig.tight_layout()
    fig.savefig(f"check_{a.expid}.png", dpi=150)
    print(f"\nwrote check_{a.expid}.png")


if __name__ == "__main__":
    main()
