"""NEOWISE census stage 1: decade-change prefilter for one sky tile.

Compares AllWISE (2010-2011) vs CatWISE2020 (2010-2018 mean) photometry in a box,
crossmatches positions, and flags sources with correlated two-band fading/brightening.

Noise properties measured on pilot tile (150, 55, 30 arcmin box, high galactic latitude):
- raw |dW|>0.5 flags ~14% of sources, dominated by faint-end (W1>15) systematic offsets
  and saturated bright end (W1<8)
- clean subsample (8.5<W1<14.5, S/N>20, cc_flags 00): 132/3214 sources
- requiring BOTH bands change same direction (|dW1|>0.4, |dW2|>0.3) yields ~2% of clean
  subsample -- mostly Mira/AGB variables, the expected astrophysical contamination,
  plus genuine transient candidates for stage-2 light curve classification

Usage: python3 src/neowise_census_stage1.py RA DEC SIZE_ARCSEC OUT.csv
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from neowise_lc import parse_ipac

GATOR = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"


def gator_box(cat, ra, dec, size_arcsec, cols):
    r = requests.get(
        GATOR,
        params=dict(catalog=cat, spatial="box", objstr=f"{ra} {dec}", size=size_arcsec,
                    radunits="arcsec", outfmt=1, selcols=cols),
        timeout=300,
    )
    r.raise_for_status()
    time.sleep(0.5)
    return parse_ipac(r.text)


def scan_tile(ra, dec, size_arcsec=1800):
    cols = "ra,dec,w1mpro,w2mpro,w1sigmpro,w2sigmpro"
    cw = gator_box("catwise_2020", ra, dec, size_arcsec, cols)
    aw = gator_box("allwise_p3as_psd", ra, dec, size_arcsec, cols + ",cc_flags")
    for c in ["ra", "dec", "w1mpro", "w2mpro", "w1sigmpro", "w2sigmpro"]:
        cw[c] = pd.to_numeric(cw[c], errors="coerce")
        aw[c] = pd.to_numeric(aw[c], errors="coerce")
    tree = cKDTree(cw[["ra", "dec"]].values)
    d, idx = tree.query(aw[["ra", "dec"]].values)
    ok = d < 2.0 / 3600.0
    m1 = aw[ok].reset_index(drop=True)
    m2 = cw.iloc[idx[ok]].reset_index(drop=True)
    dw1 = m2.w1mpro - m1.w1mpro
    dw2 = m2.w2mpro - m1.w2mpro
    snr1 = 1.086 / m1.w1sigmpro
    clean = (
        (m1.w1mpro > 8.5) & (m1.w1mpro < 14.5) & (m2.w1mpro > 8.0)
        & (snr1 > 20) & (m1.cc_flags.astype(str).str[:2] == "00")
    )
    sig = (np.sign(dw1) == np.sign(dw2)) & (np.abs(dw1) > 0.4) & (np.abs(dw2) > 0.3) & clean
    out = pd.DataFrame(dict(
        ra=m1.ra, dec=m1.dec, aw_w1=m1.w1mpro, cw_w1=m2.w1mpro, dw1=dw1,
        aw_w2=m1.w2mpro, cw_w2=m2.w2mpro, dw2=dw2, clean=clean, flagged=sig,
    ))
    return out


def main():
    ra, dec, size, outcsv = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    out = scan_tile(ra, dec, size)
    out.to_csv(outcsv, index=False)
    print(f"rows {len(out)}, clean {out.clean.sum()}, flagged {out.flagged.sum()} -> {outcsv}")


if __name__ == "__main__":
    main()
