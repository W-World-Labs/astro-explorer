#!/usr/bin/env python3
"""Post-scan driver: re-filter scan output with final criteria, fetch astrometry,
and run catalog novelty checks (SIMBAD/VSX/AllWISE) for all surviving candidates.

Usage: python3 src/post_scan_pipeline.py
"""
import subprocess
import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
SCAN_DIR = REPO_ROOT / "data" / "scans"
CANDIDATES = SCAN_DIR / "dipper_scan_candidates.csv"
FILTERED = SCAN_DIR / "dipper_scan_multiband.csv"


def main() -> None:
    df = pd.read_csv(CANDIDATES).drop_duplicates(subset=["source_id"])
    df["dip_g"] = df["max_mag_g_fov"] - df["median_mag_g_fov"]
    df["dip_bp"] = df["max_mag_bp"] - df["median_mag_bp"]
    df["dip_rp"] = df["max_mag_rp"] - df["median_mag_rp"]
    multi = df[(df["dip_bp"] > 0.8) & (df["dip_rp"] > 0.8)].sort_values("dip_g", ascending=False)
    multi.to_csv(FILTERED, index=False)
    print(f"multi-band survivors: {len(multi)} of {len(df)} -> {FILTERED}", flush=True)

    print("\n-- fetching astrometry --", flush=True)
    r1 = subprocess.run(
        [sys.executable, str(REPO_ROOT / "src" / "fetch_astrometry.py"), "--candidates", str(FILTERED)],
        check=False,
    )

    print("\n-- catalog novelty vetting --", flush=True)
    r2 = subprocess.run(
        [sys.executable, str(REPO_ROOT / "src" / "vet_dippers.py"), "--csv", str(FILTERED)],
        check=False,
    )

    if r1.returncode != 0 or r2.returncode != 0:
        raise SystemExit(
            f"post-scan pipeline failed: fetch_astrometry rc={r1.returncode}, vet_dippers rc={r2.returncode}"
        )


if __name__ == "__main__":
    main()
