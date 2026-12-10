"""Resumable batch driver for the NEOWISE census stage-1 tile scan.

Tiles the sky (or a declination/RA range) on a grid adjusted for cos(dec),
writes one parquet per tile to data/neowise_tiles/, skips completed tiles,
and throttles requests politely. Safe to interrupt and restart.

Usage: python3 src/neowise_batch_scan.py [--dec-min -30] [--dec-max 90] [--size 5400] [--limit N]
"""
import argparse
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from neowise_census_stage1 import scan_tile

REPO_ROOT = Path(__file__).resolve().parent.parent
TILE_DIR = REPO_ROOT / "data" / "neowise_tiles"


def tile_centers(dec_min=-30.0, dec_max=90.0, size_deg=1.5):
    centers = []
    dec = dec_min + size_deg / 2
    while dec < dec_max:
        ra_step = size_deg / max(np.cos(np.radians(dec)), 0.05)
        ra = ra_step / 2
        while ra < 360.0:
            centers.append((round(ra, 4), round(dec, 4)))
            ra += ra_step
        dec += size_deg
    return centers


def tile_path(ra, dec):
    return TILE_DIR / f"tile_ra{ra:.2f}_dec{dec:.2f}.parquet"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dec-min", type=float, default=-30.0)
    ap.add_argument("--dec-max", type=float, default=90.0)
    ap.add_argument("--size", type=float, default=1.5, help="tile size in degrees")
    ap.add_argument("--limit", type=int, default=0, help="max tiles this run (0=all)")
    ap.add_argument("--throttle", type=float, default=1.5, help="seconds between tiles")
    args = ap.parse_args()

    TILE_DIR.mkdir(parents=True, exist_ok=True)
    centers = tile_centers(args.dec_min, args.dec_max, args.size)
    todo = [c for c in centers if not tile_path(*c).exists()]
    print(f"tiles total {len(centers)}, remaining {len(todo)}", flush=True)
    done = 0
    for ra, dec in todo:
        if args.limit and done >= args.limit:
            print(f"limit {args.limit} reached", flush=True)
            break
        try:
            out = scan_tile(ra, dec, int(args.size * 3600))
            out.to_parquet(tile_path(ra, dec), index=False)
            done += 1
            if done % 10 == 0:
                print(f"[{done}/{len(todo)}] tile {ra},{dec}: rows {len(out)}, flagged {out.flagged.sum()}", flush=True)
        except Exception as e:
            print(f"tile {ra},{dec} ERROR: {e}", flush=True)
            traceback.print_exc()
        time.sleep(args.throttle)
    print(f"batch run finished: {done} tiles this run", flush=True)


if __name__ == "__main__":
    main()
