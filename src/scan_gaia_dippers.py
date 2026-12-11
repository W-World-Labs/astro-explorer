#!/usr/bin/env python3
"""Automated Gaia DR4 full-sky scan for extreme dimming (blackout/dipper) candidates.

Strategy
--------
The TAP service aborts full-table scans of `gaiadr4.vari_summary` and times out
on chunked sync queries (~67 s per HEALPix pixel), so we instead scan the bulk
ESA CDN77 Parquet archive directly. For each of the ~1,788 VariSummary shards
(~135 GB total), pyarrow's column projection over an HTTP-Range file object
fetches only the byte ranges of the ~14 columns we need (~10-15 GB effective).

Checkpointing: data/scans/scan_state.json tracks completed shards so the scan
resumes after interruption.

Output: data/scans/dipper_scan_candidates.csv (+ astrometry merge)
"""
import argparse
import csv
import json
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq
import requests

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from fetch_gaia_ep import HTTPRangeFile

REPO_ROOT = Path(__file__).resolve().parent.parent
CDN_INDEX_URL = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Variability/VariSummary/_data_file_sizes.txt"
CDN_BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Variability/VariSummary/"
SCAN_DIR = REPO_ROOT / "data" / "scans"
STATE_PATH = SCAN_DIR / "scan_state.json"
CANDIDATES_PATH = SCAN_DIR / "dipper_scan_candidates.csv"
FAILURES_PATH = SCAN_DIR / "scan_failures.json"

COLUMNS = [
    "source_id", "num_selected_g_fov",
    "median_mag_g_fov", "max_mag_g_fov", "min_mag_g_fov",
    "median_mag_bp", "max_mag_bp",
    "median_mag_rp", "max_mag_rp",
    "iqr_mag_g_fov", "abbe_mag_g_fov",
    "in_vari_eclipsing_binary", "in_vari_yso", "in_vari_long_period_variable",
]

# Selection: deep multi-band fading, quiescent baseline, no brightening,
# temporally coherent (low abbe), missed by Gaia EB/YSO/LPV classifiers.
# BP/RP dip requirements confirm the dimming is genuinely multi-band
# (astrophysical) rather than a G-band-only processing artifact; thresholds
# are looser than dip_g to allow color-dependent (non-gray) obscuration.
def select(df: pd.DataFrame) -> pd.DataFrame:
    dip_g = df["max_mag_g_fov"] - df["median_mag_g_fov"]
    dip_bp = df["max_mag_bp"] - df["median_mag_bp"]
    dip_rp = df["max_mag_rp"] - df["median_mag_rp"]
    rise_g = df["median_mag_g_fov"] - df["min_mag_g_fov"]
    mask = (
        df["median_mag_g_fov"].between(9.0, 18.5)
        & (df["num_selected_g_fov"] >= 35)
        & (dip_g > 1.4)
        & (dip_bp > 0.8)
        & (dip_rp > 0.8)
        & (rise_g < 0.35)
        & (df["iqr_mag_g_fov"] < 0.12)
        & (df["abbe_mag_g_fov"] < 0.65)
        & (~df["in_vari_eclipsing_binary"].astype(bool))
        & (~df["in_vari_yso"].astype(bool))
        & (~df["in_vari_long_period_variable"].astype(bool))
    )
    return df[mask]


def load_state() -> dict:
    if STATE_PATH.exists():
        return json.loads(STATE_PATH.read_text())
    return {"completed": [], "candidate_rows": 0}


def save_state(state: dict) -> None:
    SCAN_DIR.mkdir(parents=True, exist_ok=True)
    STATE_PATH.write_text(json.dumps(state))


def load_failures() -> dict:
    if FAILURES_PATH.exists():
        return json.loads(FAILURES_PATH.read_text())
    return {}


def get_file_list() -> list[tuple[str, int]]:
    r = requests.get(CDN_INDEX_URL, timeout=30)
    r.raise_for_status()
    out = []
    for line in r.text.strip().splitlines():
        if "region=" in line:
            rel, sz = line.split("\t")
            out.append((rel.lstrip("./"), int(sz)))
    return out


def scan_shard(rel_path: str, size: int) -> list[dict]:
    url = CDN_BASE + rel_path
    f = HTTPRangeFile(url, size=size)
    pf = pq.ParquetFile(f)
    tbl = pf.read(columns=COLUMNS)
    df = tbl.to_pandas()
    sel = select(df)
    return sel.to_dict("records")


def append_candidates(rows: list[dict]) -> None:
    if not rows:
        return
    write_header = not CANDIDATES_PATH.exists()
    with open(CANDIDATES_PATH, "a", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        if write_header:
            w.writeheader()
        w.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description="Full-sky Gaia DR4 VariSummary CDN scan for extreme dippers.")
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--limit", type=int, default=0, help="Scan only first N shards (0 = all).")
    args = parser.parse_args()

    SCAN_DIR.mkdir(parents=True, exist_ok=True)
    state = load_state()
    done = set(state.get("completed", []))
    files = get_file_list()
    if args.limit:
        files = files[: args.limit]
    todo = [(p, sz) for p, sz in files if p not in done]
    print(f"Scanning {len(todo)} of {len(files)} VariSummary shards with {args.workers} workers...", flush=True)

    failures = load_failures()
    n_scanned = 0
    t0 = time.time()
    interrupted = False
    pool = ThreadPoolExecutor(max_workers=args.workers)
    try:
        fut_map = {pool.submit(scan_shard, p, sz): p for p, sz in todo}
        for fut in as_completed(fut_map):
            rel = fut_map[fut]
            try:
                rows = fut.result()
            except Exception as e:
                failures[rel] = str(e)
                FAILURES_PATH.write_text(json.dumps(failures, indent=2))
                print(f"FAIL {rel}: {e}", flush=True)
                continue
            append_candidates(rows)
            state.setdefault("completed", []).append(rel)
            state["candidate_rows"] = state.get("candidate_rows", 0) + len(rows)
            n_scanned += 1
            if n_scanned % 25 == 0:
                save_state(state)
                rate = n_scanned / (time.time() - t0)
                eta = (len(todo) - n_scanned) / rate if rate > 0 else -1
                print(f"{n_scanned}/{len(todo)} shards, {state['candidate_rows']} candidates, ETA {eta/60:.1f} min", flush=True)
    except KeyboardInterrupt:
        # Cancel queued shards instead of letting the executor drain them
        # with no consumer left to save their results.
        interrupted = True
        print("\nInterrupted: cancelling queued shards, checkpointing progress...", flush=True)
        for fut in fut_map:
            fut.cancel()
        save_state(state)
    finally:
        pool.shutdown(wait=not interrupted, cancel_futures=True)
    save_state(state)
    completion = "partial (interrupted)" if interrupted else "complete"
    print(f"Scan pass {completion} in {(time.time()-t0)/60:.1f} min: {state['candidate_rows']} candidate rows, {len(failures)} failures", flush=True)

    if CANDIDATES_PATH.exists():
        df = pd.read_csv(CANDIDATES_PATH)
        # Shards rescanned after an interrupted checkpoint append duplicate
        # rows; collapse them here so every source appears exactly once.
        df = df.drop_duplicates(subset=["source_id"])
        df["dip_g"] = df["max_mag_g_fov"] - df["median_mag_g_fov"]
        df["dip_bp"] = df["max_mag_bp"] - df["median_mag_bp"]
        df["dip_rp"] = df["max_mag_rp"] - df["median_mag_rp"]
        df = df.sort_values("dip_g", ascending=False)
        # Atomic rewrite: a truncation here must not destroy the accumulated
        # candidates, since the checkpoint already marks those shards done.
        tmp_path = CANDIDATES_PATH.with_suffix(".csv.tmp")
        df.to_csv(tmp_path, index=False)
        tmp_path.replace(CANDIDATES_PATH)
        print(f"Final candidates sorted by depth: {len(df)} -> {CANDIDATES_PATH}", flush=True)
        print(df.head(15)[["source_id", "median_mag_g_fov", "dip_g", "iqr_mag_g_fov", "abbe_mag_g_fov"]].to_string(index=False), flush=True)

    if interrupted:
        # Salvaged results are exported above, but a partial scan must not
        # report success to calling scripts.
        raise SystemExit(130)


if __name__ == "__main__":
    main()
