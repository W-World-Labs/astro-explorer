"""Fetch and analyze NEOWISE single-exposure light curves via IRSA Gator.

Usage: python3 src/neowise_lc.py <ra> <dec> [--out DIR]
Caches raw IPAC tables under data/neowise_cache/ by position key.
"""
import argparse
import io
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

REPO_ROOT = Path(__file__).resolve().parent.parent
CACHE = REPO_ROOT / "data" / "neowise_cache"
GATOR = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
SELCOLS = "ra,dec,mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,w1snr,w2snr,qual_frame,qi_fact"


def parse_ipac(text: str) -> pd.DataFrame:
    lines = text.splitlines()
    bars = [i for i, l in enumerate(lines) if l.startswith("|")]
    names = [c.strip() for c in lines[bars[0]].strip().strip("|").split("|")]
    data_lines = [l for l in lines if not l.startswith("|") and not l.startswith("\\") and l.strip()]
    rows = [l.split() for l in data_lines]
    if not rows:
        return pd.DataFrame(columns=names)
    return pd.DataFrame(rows, columns=names[: len(rows[0])])


def fetch_neowise(ra: float, dec: float, radius: float = 3.0, use_cache: bool = True) -> pd.DataFrame:
    CACHE.mkdir(parents=True, exist_ok=True)
    key = f"{ra:.5f}_{dec:.5f}".replace("-", "m").replace(".", "p")
    cache_file = CACHE / f"{key}.tbl"
    if use_cache and cache_file.exists():
        text = cache_file.read_text()
    else:
        params = dict(
            catalog="neowiser_p1bs_psd", spatial="cone", radius=radius, radunits="arcsec",
            objstr=f"{ra} {dec}", outfmt=1, selcols=SELCOLS,
        )
        r = requests.get(GATOR, params=params, timeout=180)
        r.raise_for_status()
        text = r.text
        cache_file.write_text(text)
        time.sleep(0.5)
    df = parse_ipac(text)
    for c in ["mjd", "w1mpro", "w1sigmpro", "w2mpro", "w2sigmpro", "w1snr", "w2snr", "qual_frame", "qi_fact"]:
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def year_of(mjd):
    return 2000.0 + (mjd - 51544.0) / 365.25


def analyze(df: pd.DataFrame) -> dict:
    """Season-binned variability metrics for W1/W2."""
    df = df[(df.qual_frame > 0) & np.isfinite(df.w1mpro)]
    if len(df) < 10:
        return dict(n=len(df), note="too few detections")
    df = df.copy()
    df["yr"] = year_of(df.mjd)
    df["season"] = (df.yr * 2).round() / 2  # NEOWISE visits ~ twice/year
    seasons = df.groupby("season").agg(
        w1=("w1mpro", "median"), w2=("w2mpro", "median"), n=("w1mpro", "size")
    ).reset_index()
    w1s, w2s = seasons.w1.values, seasons.w2.values
    out = dict(
        n=len(df), n_seasons=len(seasons),
        yr_min=round(float(df.yr.min()), 2), yr_max=round(float(df.yr.max()), 2),
        w1_ptp=round(float(np.ptp(w1s)), 3), w2_ptp=round(float(np.ptp(w2s)), 3),
        w1_mean=round(float(np.mean(w1s)), 3), w2_mean=round(float(np.mean(w2s)), 3),
        w1w2_mean=round(float(np.mean(w1s - w2s)), 3),
    )
    # monotonic trend vs excursion
    if len(w1s) > 3:
        t = seasons.season.values
        slope = np.polyfit(t, w1s, 1)[0]
        out["w1_slope_mag_per_yr"] = round(float(slope), 4)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ra", type=float)
    ap.add_argument("dec", type=float)
    ap.add_argument("--radius", type=float, default=3.0)
    args = ap.parse_args()
    df = fetch_neowise(args.ra, args.dec, args.radius)
    print(f"detections: {len(df)}")
    print(analyze(df))


if __name__ == "__main__":
    main()
