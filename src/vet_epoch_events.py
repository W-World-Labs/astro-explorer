#!/usr/bin/env python3
"""Stage-2 verification of scan candidates using Gaia DR4 epoch photometry.

For each candidate from the VariSummary CDN scan:
1. Fetch full epoch photometry via the CDN Range client (src/fetch_gaia_ep.py).
2. Characterize the dimming event(s): deepest epoch, depth vs. baseline,
   number of deep epochs, event time span, ingress/egress symmetry,
   BP-RP color response, processing-flag anomalies.
3. Pull close-neighbor statistics from TAP (small per-candidate queries) as a
   blending-risk diagnostic.

Output: data/scans/epoch_vetting.csv with one row per candidate plus per-
candidate parquet files in data/scans/ep/.
"""
import argparse
import json
import time
import urllib.parse
from pathlib import Path

import numpy as np
import pandas as pd
import requests

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from fetch_gaia_ep import fetch_epoch_photometry

REPO_ROOT = Path(__file__).resolve().parent.parent
SCAN_DIR = REPO_ROOT / "data" / "scans"
EP_DIR = SCAN_DIR / "ep"
OUT_PATH = SCAN_DIR / "epoch_vetting.csv"

TAP_SYNC = "https://gea.esac.esa.int/tap-server/tap/sync"


def characterize_ep(df: pd.DataFrame) -> dict:
    df = df.sort_values("g_obs_time").reset_index(drop=True)
    df["year"] = 2010.0 + df["g_obs_time"] / 365.25
    g = df["g_mag"].values
    yr = df["year"].values
    med = np.median(g)
    deepest_i = int(np.argmax(g))
    depth = g[deepest_i] - med
    deep = g > med + 0.5 * depth  # epochs deeper than half-depth
    n_deep = int(deep.sum())

    # Group deep epochs into distinct events: a baseline-level epoch in between
    # proves two dips are separate events; gaps with no observations at all do
    # not (a long eclipse can be sparsely sampled).
    groups: list[list[int]] = []
    for i in np.argsort(yr):
        if not deep[i]:
            continue
        if groups:
            prev = groups[-1][-1]
            intervening = (yr > yr[prev]) & (yr < yr[i])
            if not intervening.any() or deep[intervening].all():
                groups[-1].append(int(i))
                continue
        groups.append([int(i)])
    n_events = len(groups)
    spans = [float(yr[gidx[-1]] - yr[gidx[0]]) if len(gidx) > 1 else 0.0 for gidx in groups]
    span = max(spans) if spans else 0.0
    deepest_group = next((gidx for gidx in groups if deepest_i in gidx), groups[-1] if groups else [])

    # baseline scatter excluding deep epochs
    base = g[~deep]
    base_std = float(np.std(base)) if len(base) > 3 else float("nan")

    # color response at deep epochs
    bprp = (df["bp_mag"] - df["rp_mag"]).values
    deep_valid = deep & np.isfinite(bprp)
    base_valid = (~deep) & np.isfinite(bprp)
    dcolor = float(np.nanmedian(bprp[deep_valid]) - np.nanmedian(bprp[base_valid])) if deep_valid.sum() >= 2 and base_valid.sum() >= 5 else float("nan")

    # processing-flag diversity at deep epochs
    flags = df["transit_proc_flags"].values
    deep_flags = sorted(set(int(x) for x in flags[deep]))
    base_flags = sorted(set(int(x) for x in flags[~deep]))
    flag_anomaly = any(f not in base_flags for f in deep_flags)

    # symmetry within the deepest event: time from first half-depth crossing to
    # deepest vs deepest to last. Only meaningful when baseline observations
    # bracket the event on both sides; if the series starts or ends inside the
    # event, ingress or egress was never observed and the ratio is a fabrication.
    if len(deepest_group) > 1:
        first_deep = deepest_group[0]
        last_deep = deepest_group[-1]
        ingress_observed = bool((yr < yr[first_deep]).any() and (~deep[yr < yr[first_deep]]).any())
        egress_observed = bool((yr > yr[last_deep]).any() and (~deep[yr > yr[last_deep]]).any())
        if ingress_observed and egress_observed:
            t_first = float(yr[first_deep]); t_last = float(yr[last_deep]); t_deep = float(yr[deepest_i])
            asym = (t_deep - t_first) / max(t_last - t_deep, 1e-6)
        else:
            asym = float("nan")
    else:
        asym = float("nan")

    return {
        "n_epochs": len(df),
        "depth_g": float(depth),
        "n_deep_half": n_deep,
        "n_events": n_events,
        "event_span_yr": span,
        "baseline_std": base_std,
        "deep_dcolor_bprp": dcolor,
        "deep_flag_anomaly": flag_anomaly,
        "ingress_egress_asym": asym,
        "deepest_year": float(yr[deepest_i]),
    }


def query_neighbors(ra: float, dec: float, radius_arcsec: float = 10.0) -> dict:
    # The cone contains the target itself, so per-row positions are required to
    # exclude it: an aggregate MIN(mag) would report the target as its own
    # brightest neighbor whenever nothing brighter is nearby.
    q = (
        f"SELECT ra, dec, phot_g_mean_mag "
        f"FROM gaiadr4.gaia_source "
        f"WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {radius_arcsec/3600.0})) = 1"
    )
    try:
        r = requests.post(TAP_SYNC, data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, timeout=30)
        if r.status_code == 200 and not r.text.startswith("<"):
            lines = r.text.strip().splitlines()
            if len(lines) >= 2:
                rows = [l.split(",") for l in lines[1:] if l.strip()]
                cosd = np.cos(np.radians(dec))
                keyed = []
                for rra, rdec, rmag in rows:
                    dra = (float(rra) - ra) * cosd
                    ddec = float(rdec) - dec
                    dist_as = 3600.0 * float(np.hypot(dra, ddec))
                    keyed.append((dist_as, float(rmag) if rmag else float("nan")))
                # exclude only the single nearest row (the target itself); any
                # additional close companion is a genuine blending risk and counts
                keyed.sort()
                neighbors = [m for _, m in keyed[1:]]
                brightest = float(np.nanmin(neighbors)) if neighbors else float("nan")
                return {"neighbors_10as": len(neighbors), "neighbor_brightest_g": brightest}
    except Exception:
        pass
    return {"neighbors_10as": -1, "neighbor_brightest_g": float("nan")}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidates", type=Path, default=SCAN_DIR / "dipper_scan_candidates.csv")
    parser.add_argument("--astrometry", type=Path, default=SCAN_DIR / "dipper_scan_astrometry.csv")
    parser.add_argument("--max-candidates", type=int, default=0)
    args = parser.parse_args()

    EP_DIR.mkdir(parents=True, exist_ok=True)
    cand = pd.read_csv(args.candidates)
    if args.astrometry.exists():
        astro = pd.read_csv(args.astrometry)
        # pandas renames overlapping columns to ra_x/ra_y on merge, which would
        # silently disable the neighbor check below; keep the candidate CSV's
        # own copy of any shared column instead.
        overlap = [c for c in astro.columns if c in cand.columns and c != "source_id"]
        cand = cand.merge(astro.drop(columns=overlap), on="source_id", how="left")
    if args.max_candidates:
        cand = cand.head(args.max_candidates)

    rows = []
    for rec in cand.itertuples():
        sid = int(rec.source_id)
        print(f"\n=== {sid} ===", flush=True)
        ep_path = EP_DIR / f"ep_{sid}.parquet"
        if ep_path.exists():
            df = pd.read_parquet(ep_path)
        else:
            try:
                df = fetch_epoch_photometry(sid)
            except Exception as e:
                print(f"  EP fetch failed: {e}", flush=True)
                continue
            if len(df) > 0:
                df.to_parquet(ep_path)
        if len(df) == 0:
            print("  no epoch photometry", flush=True)
            continue
        stats = characterize_ep(df)
        stats["source_id"] = sid
        for col in ["median_mag_g_fov", "dip_g", "ra", "dec", "ruwe", "phot_g_mean_mag", "bp_rp"]:
            if hasattr(rec, col):
                stats[col] = getattr(rec, col)
        if hasattr(rec, "ra") and hasattr(rec, "dec") and np.isfinite(getattr(rec, "ra", np.nan)):
            stats.update(query_neighbors(float(rec.ra), float(rec.dec)))
        rows.append(stats)
        print(" ", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in stats.items() if k != "source_id"}, flush=True)
        time.sleep(0.3)

    if rows:
        out = pd.DataFrame(rows)
        # Upsert into any existing report instead of overwriting it: partial
        # runs (--max-candidates, fetch failures) must not erase rows saved by
        # earlier runs.
        if OUT_PATH.exists():
            prev = pd.read_csv(OUT_PATH)
            prev = prev[~prev["source_id"].isin(out["source_id"])]
            out = pd.concat([prev, out], ignore_index=True)
        out.to_csv(OUT_PATH, index=False)
        print(f"\nSaved {len(out)} vetted candidates -> {OUT_PATH}", flush=True)


if __name__ == "__main__":
    main()
