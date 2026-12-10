#!/usr/bin/env python3
"""Multi-catalog novelty & reality vetting for Gaia DR4 extreme dimming candidates."""
import argparse
import glob
import os
import urllib.parse
from pathlib import Path

import pandas as pd
import requests

DEFAULT_CANDIDATES = [
    (3430894715854161408, 89.23841441648854, 27.764464653985975, 16.53, 3.37),
    (3045209156636885760, 108.63864104412903, -12.224253440695069, 17.69, 2.37),
    (2172315843236829312, 320.12598435596306, 51.87191540054962, 17.25, 2.14),
    (4239741678796540800, 295.8776249715022, 0.959761776975098, 17.87, 2.04),
    (4251817133979202048, 280.44357398222434, -7.929700750686488, 17.29, 1.99),
    (2171096317353221888, 320.6675141535189, 49.594193993963664, 17.38, 1.97),
    (4091104817869866752, 276.3598519496624, -21.184488726076324, 17.95, 1.91),
    (2031724044526120704, 297.1349140293023, 29.081105528645715, 16.88, 1.85),
    (4095620241563613440, 273.389649965127, -18.586977396243974, 16.22, 1.65),
]


def check_skydex(sid: int, skydex_dir: Path | None) -> str:
    if skydex_dir is None or not skydex_dir.exists():
        return "SKIPPED (no local skydex clone)"
    matches = []
    for p in glob.glob(str(skydex_dir / "findings" / "*.md")):
        if str(sid) in Path(p).read_text(errors="ignore"):
            matches.append(os.path.basename(p))
    return "NONE" if not matches else ", ".join(matches)


def check_simbad(ra: float, dec: float, radius_arcsec: float = 15.0) -> str:
    q = (
        f"SELECT TOP 3 main_id, otype, "
        f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra}, {dec}))*3600 AS d "
        f"FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), "
        f"CIRCLE('ICRS', {ra}, {dec}, {radius_arcsec/3600.0})) = 1 ORDER BY d ASC"
    )
    url = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync?" + urllib.parse.urlencode(
        {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}
    )
    try:
        r = requests.get(url, timeout=15)
        if r.status_code != 200:
            return f"QUERY_FAILED(HTTP {r.status_code})"
        lines = [l for l in r.text.strip().splitlines() if l]
        return "NONE" if len(lines) <= 1 else "; ".join(lines[1:4])
    except Exception as e:
        return f"QUERY_FAILED({e})"


def check_vsx(ra: float, dec: float, radius_arcsec: float = 15.0) -> str:
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(
        {
            "-source": "B/vsx/vsx",
            "-c": f"{ra} {dec}",
            "-c.rs": str(radius_arcsec),
            "-out": "Name,Type,Period,max,min",
            "-out.max": "3",
        }
    )
    try:
        r = requests.get(url, timeout=15)
        if r.status_code != 200:
            return f"QUERY_FAILED(HTTP {r.status_code})"
        lines = [l for l in r.text.splitlines() if l and not l.startswith("#") and not l.startswith("---")]
        data = [l for l in lines[2:] if l.strip()]
        return "NONE" if not data else "; ".join(data[:3])
    except Exception as e:
        return f"QUERY_FAILED({e})"


def check_ztf_snad(ra: float, dec: float, radius_arcsec: float = 2.0) -> str:
    url = (
        f"https://db.ztf.snad.space/api/v3/data/latest/circle/full/json"
        f"?ra={ra}&dec={dec}&radius_arcsec={radius_arcsec}"
    )
    try:
        r = requests.get(url, timeout=20)
        if r.status_code != 200:
            return f"QUERY_FAILED(HTTP {r.status_code})"
        raw = r.json()
        if not raw:
            return "0 objects"
        parts = []
        for oid, obj in raw.items():
            filt = obj.get("meta", {}).get("filter", "?")
            mags = [p["mag"] for p in obj.get("lc", []) if "mag" in p]
            if not mags:
                continue
            s = pd.Series(mags)
            med = s.median()
            parts.append(f"{filt}({oid}):n={len(s)},med={med:.2f},dip={s.max()-med:.2f},rise={med-s.min():.2f}")
        return " | ".join(parts) if parts else "0 pts"
    except Exception as e:
        return f"QUERY_FAILED({e})"


def check_allwise(ra: float, dec: float, radius_arcsec: float = 5.0) -> str:
    url = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + urllib.parse.urlencode(
        {
            "-source": "II/328/allwise",
            "-c": f"{ra} {dec}",
            "-c.rs": str(radius_arcsec),
            "-out": "AllWISE,W1mag,W2mag,W3mag,W4mag",
            "-out.max": "1",
        }
    )
    try:
        r = requests.get(url, timeout=15)
        if r.status_code != 200:
            return f"QUERY_FAILED(HTTP {r.status_code})"
        lines = [l for l in r.text.splitlines() if l and not l.startswith("#") and not l.startswith("---")]
        data = [l for l in lines[2:] if l.strip()]
        return "NONE" if not data else data[0]
    except Exception as e:
        return f"QUERY_FAILED({e})"


def main() -> None:
    parser = argparse.ArgumentParser(description="Vet Gaia DR4 extreme dimming candidates across public catalogs.")
    parser.add_argument("--csv", type=Path, default=None, help="Optional Gaia DR4 candidate CSV with source_id,ra,dec,phot_g_mean_mag,dip_g.")
    parser.add_argument("--skydex-dir", type=Path, default=None, help="Optional path to local macrogrants/skydex clone.")
    args = parser.parse_args()

    if args.csv:
        df = pd.read_csv(args.csv)
        # Scan exports carry median_mag_g_fov instead of phot_g_mean_mag and
        # store coordinates in the sibling astrometry file; merge when needed.
        if "ra" not in df.columns or "dec" not in df.columns:
            astro_path = args.csv.parent / "dipper_scan_astrometry.csv"
            if astro_path.exists():
                df = df.merge(pd.read_csv(astro_path), on="source_id", how="left")
        if "phot_g_mean_mag" not in df.columns and "median_mag_g_fov" in df.columns:
            df["phot_g_mean_mag"] = df["median_mag_g_fov"]
        if "dip_g" not in df.columns and {"max_mag_g_fov", "median_mag_g_fov"} <= set(df.columns):
            df["dip_g"] = df["max_mag_g_fov"] - df["median_mag_g_fov"]
        missing = {"ra", "dec", "phot_g_mean_mag", "dip_g"} - set(df.columns)
        if missing:
            raise SystemExit(
                f"CSV is missing required columns {sorted(missing)}; run src/fetch_astrometry.py first "
                "or provide a CSV with ra, dec, phot_g_mean_mag, dip_g."
            )
        unmatched = df[df["ra"].isna() | df["dec"].isna()]["source_id"].tolist()
        if unmatched:
            print(
                f"WARNING: skipping {len(unmatched)} candidates with no astrometry match: "
                + ", ".join(str(int(s)) for s in unmatched),
                flush=True,
            )
        df = df.dropna(subset=["ra", "dec"])
        candidates = [
            (int(r.source_id), float(r.ra), float(r.dec), float(r.phot_g_mean_mag), float(r.dip_g))
            for r in df.itertuples()
        ]
    else:
        candidates = DEFAULT_CANDIDATES

    for sid, ra, dec, gmag, dipg in candidates:
        print(f"\n=== Gaia DR4 {sid} (RA={ra:.5f}, Dec={dec:.5f}, G={gmag:.2f}, dip_G={dipg:.2f} mag) ===", flush=True)
        print("  Skydex :", check_skydex(sid, args.skydex_dir), flush=True)
        print("  SIMBAD :", check_simbad(ra, dec), flush=True)
        print("  VSX    :", check_vsx(ra, dec), flush=True)
        print("  ZTF    :", check_ztf_snad(ra, dec), flush=True)
        print("  AllWISE:", check_allwise(ra, dec), flush=True)


if __name__ == "__main__":
    main()
