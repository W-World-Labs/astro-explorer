#!/usr/bin/env python3
"""Batch-fetch Gaia DR4 astrometry/photometry for scan candidates via small TAP IN-list queries."""
import argparse
import time
from io import StringIO
from pathlib import Path

import pandas as pd
import requests

REPO_ROOT = Path(__file__).resolve().parent.parent
SCAN_DIR = REPO_ROOT / "data" / "scans"

Q = """
SELECT source_id, ra, dec, l, b, parallax, parallax_over_error,
       phot_g_mean_mag, bp_rp, ruwe, pmra, pmdec
FROM gaiadr4.gaia_source
WHERE source_id IN ({ids})
"""


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--candidates", type=Path, default=SCAN_DIR / "dipper_scan_candidates.csv")
    parser.add_argument("--out", type=Path, default=SCAN_DIR / "dipper_scan_astrometry.csv")
    parser.add_argument("--batch", type=int, default=150)
    args = parser.parse_args()

    df = pd.read_csv(args.candidates)
    ids = df["source_id"].astype("int64").tolist()
    frames = []
    for i in range(0, len(ids), args.batch):
        chunk = ",".join(str(s) for s in ids[i : i + args.batch])
        for attempt in range(4):
            try:
                r = requests.post(
                    "https://gea.esac.esa.int/tap-server/tap/sync",
                    data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": Q.format(ids=chunk)},
                    timeout=90,
                )
                if r.status_code == 200 and not r.text.startswith("<"):
                    frames.append(pd.read_csv(StringIO(r.text)))
                    print(f"batch {i//args.batch}: ok ({len(frames[-1])} rows)", flush=True)
                    break
                print(f"batch {i//args.batch}: HTTP {r.status_code}, retrying", flush=True)
            except Exception as e:
                print(f"batch {i//args.batch}: {e}, retrying", flush=True)
            time.sleep(4 * (attempt + 1))
        time.sleep(0.6)
    if frames:
        out = pd.concat(frames, ignore_index=True)
        out.to_csv(args.out, index=False)
        print(f"saved {len(out)} rows -> {args.out}", flush=True)


if __name__ == "__main__":
    main()
