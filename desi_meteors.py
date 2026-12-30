# SPDX-License-Identifier: LicenseRef-MITNC-1.1
# Rights-Reserved: TDM reserved under EU 2019/790 Art. 4(3), subject to LICENSE
"""Find meteors in single exposures of the DESI spectrograph.

A meteor that crosses the field lights up the few fibers under its trail. In those fibers the spectrum shows
lines of magnesium and calcium (from the meteoroid) and of oxygen and nitrogen (from the air) at zero velocity.
A detection is three or more such fibers on one great circle in one exposure.
"""
import io
import itertools
import time
import urllib.error
import urllib.request
import zlib

import numpy as np
from astropy.io import fits
from scipy.stats import binom

BASE = "https://desidata.s3.us-west-2.amazonaws.com/dr1/spectro/redux/iron/"

# Vacuum wavelengths in Angstrom.
LINES = {"MgI3839": 3839.4, "CaI4228": 4227.9, "MgI5174": 5174.1, "MgI5185": 5185.05, "MgI5530": 5529.9,
         "OI7774": 7774.1, "NI8219": 8218.6, "OI8449": 8448.7, "NI8685": 8684.5, "NI8706": 8705.6,
         "MgI8809": 8809.2, "OI9268": 9268.0, "NI9395": 9395.4}
NAMES = list(LINES)

HALF = 24          # half-width in pixels (0.8 A each) of the window kept around each line
EDGE = 50          # pixels ignored at both ends of each camera
MM = 0.07          # mm in the focal plane per arcsec on the sky
TOL = 0.35         # mm: distance from the track allowed in the search (5 arcsec)
NEAR = 0.45        # mm: distance from the track counted as "on the track" when judging it
# Positioning flags that do not affect the spectrum: stuck, restricted reach, bad or poor position.
FIBERSTATUS_OK = (1 << 1) | (1 << 3) | (1 << 9) | (1 << 10)


def cframe_path(night, expid, camera, petal):
    return f"exposures/{night}/{expid:08d}/cframe-{camera}{petal}-{expid:08d}.fits.gz"


def download(path, start=None, stop=None, tries=5):
    """Bytes of a public DESI file, or None if DESI did not publish it."""
    headers = {} if start is None else {"Range": f"bytes={start}-{stop - 1}"}
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(BASE + path, headers=headers), timeout=90) as r:
                data = r.read()
                if r.length:
                    raise IOError("incomplete download")
                return data
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            error = e
        except Exception as e:
            error = e
        time.sleep(2 ** attempt)
    raise error


def read_spectra(path, step=4_000_000):
    """(wavelength, flux, ivar) of one cframe file; masked pixels get ivar 0.

    Only the start of the file is fetched, about 15%. The rest is the resolution matrix, which is not needed.
    """
    unzip, data, pos, found, at = zlib.decompressobj(31), b"", 0, {}, 0
    while "WAVELENGTH" not in found:
        chunk = download(path, pos, pos + step)
        if chunk is None:
            return None
        data += unzip.decompress(chunk)
        pos += len(chunk)
        while "WAVELENGTH" not in found:
            end = at
            while end + 2880 <= len(data) and not any(data[end + i:end + i + 8] == b"END     " for i in range(0, 2880, 80)):
                end += 2880
            if end + 2880 > len(data):
                break
            head = fits.Header.fromstring(data[at:end + 2880].decode("ascii"))
            size = abs(head["BITPIX"]) // 8 * head.get("GCOUNT", 1) * (
                head.get("PCOUNT", 0) + int(np.prod([head[f"NAXIS{k}"] for k in range(1, head["NAXIS"] + 1)])) if head["NAXIS"] else 0)
            stop = end + 2880 + -(-size // 2880) * 2880
            if stop > len(data):
                break
            block = data[at:stop]
            if head.get("XTENSION", "IMAGE").strip() == "IMAGE":
                with fits.open(io.BytesIO(block if at == 0 else fits.PrimaryHDU().header.tostring().encode() + block)) as h:
                    found[head.get("EXTNAME", "FLUX")] = np.array(h[-1].data)
            else:  # compressed image extension
                with fits.open(io.BytesIO(fits.PrimaryHDU().header.tostring().encode() + block)) as h:
                    found[head["EXTNAME"]] = np.array(h[1].data)
            at = stop
    ivar = np.where(found["MASK"] == 0, found["IVAR"], 0)
    return found["WAVELENGTH"].astype("f8"), found["FLUX"].astype("f8"), ivar.astype("f8")


def windows(spectra):
    """Cut the window around each line. spectra: list of (wavelength, flux, ivar), one per camera."""
    n = len(spectra[0][1])
    flux = np.zeros((n, len(NAMES), 2 * HALF + 1))
    ivar, offset = np.zeros_like(flux), np.zeros((len(NAMES), 2 * HALF + 1))
    for wave, f, v in spectra:
        for j, name in enumerate(NAMES):
            i = int(np.abs(wave - LINES[name]).argmin())
            if EDGE < i < len(wave) - EDGE:
                s = slice(i - HALF, i + HALF + 1)
                flux[:, j], ivar[:, j], offset[j] = f[:, s], v[:, s], wave[s] - LINES[name]
    return flux, ivar, offset


def line_strength(flux, ivar, offset, shift=0.0, sigma=1.2):
    """(S/N, flux) for each fiber and line after removing a straight local continuum.

    shift moves the measurement off the true wavelengths by that many Angstrom, as a test for false alarms.
    """
    sn, out = np.zeros(flux.shape[:2]), np.zeros(flux.shape[:2])
    for j in range(flux.shape[1]):
        x = offset[j] - shift
        side = (np.abs(x) > 5) & (np.abs(x) < 19)
        f, v = flux[:, j], ivar[:, j]
        w = v * side
        s0, s1, s2 = w.sum(1), (w * x).sum(1), (w * x * x).sum(1)
        t0, t1 = (w * f).sum(1), (w * x * f).sum(1)
        det = np.maximum(s0 * s2 - s1 ** 2, 1e-20)
        a, b = (s2 * t0 - s1 * t1) / det, (s0 * t1 - s1 * t0) / det
        r = f - a[:, None] - b[:, None] * x
        n = ((v > 0) & side).sum(1)
        rms = np.sqrt((w * r * r).sum(1) / np.maximum(n - 2, 1)).clip(1)
        k = np.exp(-0.5 * (x / sigma) ** 2) / (sigma * np.sqrt(2 * np.pi))
        core = np.abs(x) < 4
        d = (v * core * k * k).sum(1)
        ok = (n > 15) & (((v > 0) * core * k * k).sum(1) > 0.8 * (core * k * k).sum())
        out[:, j] = np.where(ok, (v * core * k * r).sum(1) / np.maximum(d, 1e-20), 0)
        sn[:, j] = np.where(ok, out[:, j] * np.sqrt(d) / rms, 0)
    return sn, out


def tangent_plane(ra, dec, center):
    """Position in mm on a plane where every great circle is a straight line.

    Focal-plane coordinates (FIBER_X, FIBER_Y) will not do: the optics bend long tracks.
    """
    r, d, r0, d0 = np.radians(ra), np.radians(dec), np.radians(center[0]), np.radians(center[1])
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(r - r0)
    k = np.degrees(1) * 3600 * MM
    return np.stack([k * np.cos(d) * np.sin(r - r0) / c,
                     k * (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(r - r0)) / c], -1)


def center_of(ra, dec):
    r, d = np.radians(ra), np.radians(dec)
    v = np.array([np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]).mean(1)
    return np.degrees(np.arctan2(v[1], v[0])) % 360, np.degrees(np.arcsin(v[2] / np.linalg.norm(v)))


def find_track(xy, nlines):
    """Indices of the largest set of fibers (each with 2+ lines) within TOL of one straight line, or None."""
    cand = np.flatnonzero(nlines >= 2)
    best, spread = np.array([], int), 0.0
    for i, j in itertools.combinations(cand, 2):
        u = xy[j] - xy[i]
        length = np.hypot(*u)
        if length < 8 or nlines[i] + nlines[j] < 6:
            continue
        q = np.abs((xy[cand] - xy[i]) @ np.array([-u[1], u[0]])) / length
        on = q < TOL
        if on.sum() > len(best) or (on.sum() == len(best) and q[on].sum() < spread):
            best, spread = cand[on], q[on].sum()
    return best if len(best) >= 3 else None


def chance_bound(n, k, band):
    """Upper limit on the chance that k of n scattered fibers share one track.

    Any two define a line; each other fiber falls on it with probability band, the share of all fibers on the track.
    """
    return float(min(1.0, n * (n - 1) / 2 * binom.sf(k - 3, n - 2, band))) if k >= 3 else 1.0
