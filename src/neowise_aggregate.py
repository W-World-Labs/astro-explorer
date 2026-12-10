"""Aggregate completed NEOWISE stage-1 tiles into a single candidate table.

Usage: python3 src/neowise_aggregate.py
Writes data/scans/neowise_decade_change_candidates.csv (flagged rows only).
"""
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
TILE_DIR = REPO_ROOT / "data" / "neowise_tiles"
OUT = REPO_ROOT / "data" / "scans" / "neowise_decade_change_candidates.csv"


def main():
    tiles = sorted(TILE_DIR.glob("tile_ra*.parquet"))
    rows, n_clean, n_rows = [], 0, 0
    for t in tiles:
        df = pd.read_parquet(t)
        n_rows += len(df)
        n_clean += int(df.clean.sum())
        rows.append(df[df.flagged])
    if rows:
        out = pd.concat(rows, ignore_index=True)
        out.to_csv(OUT, index=False)
    print(f"tiles {len(tiles)}, rows {n_rows}, clean {n_clean}, flagged {sum(len(r) for r in rows)}")
    print(f"written: {OUT}")


if __name__ == "__main__":
    main()
