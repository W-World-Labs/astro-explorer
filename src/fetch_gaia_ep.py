#!/usr/bin/env python3
"""Fetch Gaia DR4 EpochPhotometry directly from ESA CDN77 via HTTP Range requests on Parquet."""
import argparse
import io
import os
import re
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import requests

REPO_ROOT = Path(__file__).resolve().parent.parent
CDN_BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/"
DEFAULT_INDEX_CACHE = REPO_ROOT / ".cache" / "ep_file_index.txt"


class HTTPRangeFile(io.RawIOBase):
    def __init__(self, url: str, size: int | None = None):
        self.url = url
        self.pos = 0
        self.sess = requests.Session()
        if size is None:
            r = self.sess.head(url, timeout=15)
            r.raise_for_status()
            self.size = int(r.headers["Content-Length"])
        else:
            self.size = size

    def readable(self) -> bool:
        return True

    def seekable(self) -> bool:
        return True

    def tell(self) -> int:
        return self.pos

    def seek(self, offset: int, whence: int = io.SEEK_SET) -> int:
        if whence == io.SEEK_SET:
            self.pos = offset
        elif whence == io.SEEK_CUR:
            self.pos += offset
        elif whence == io.SEEK_END:
            self.pos = self.size + offset
        return self.pos

    def read(self, n: int = -1) -> bytes:
        if n == 0 or self.pos >= self.size:
            return b""
        end = self.size - 1 if n < 0 else min(self.pos + n - 1, self.size - 1)
        r = self.sess.get(self.url, headers={"Range": f"bytes={self.pos}-{end}"}, timeout=30)
        r.raise_for_status()
        data = r.content
        self.pos += len(data)
        return data


def get_file_index(index_cache: Path = DEFAULT_INDEX_CACHE) -> list[tuple[str, int]]:
    if not index_cache.exists():
        index_cache.parent.mkdir(parents=True, exist_ok=True)
        r = requests.get(CDN_BASE + "_data_file_sizes.txt", timeout=30)
        r.raise_for_status()
        index_cache.write_text(r.text)
    lines = index_cache.read_text().strip().splitlines()
    out: list[tuple[str, int]] = []
    for line in lines:
        if "region=" in line:
            rel_path, sz = line.split("\t")
            out.append((rel_path.lstrip("./"), int(sz)))
    return out


def sid_to_hp_str(sid: int) -> str:
    hp12 = sid >> 35
    face = hp12 >> 24
    rem = hp12 & ((1 << 24) - 1)
    digits = [str((rem >> (2 * i)) & 3) for i in range(11, -1, -1)]
    return f"{face:X}" + "".join(digits)


def fetch_epoch_photometry(sid: int, index_cache: Path = DEFAULT_INDEX_CACHE) -> pd.DataFrame:
    hp_str = sid_to_hp_str(sid)
    idx = get_file_index(index_cache)
    candidates = [
        (p, sz)
        for p, sz in idx
        if hp_str.startswith(re.search(r"region=([^/]+)", p).group(1))
    ]
    print(f"Searching {sid} (hp={hp_str}) across {len(candidates)} parquet shards...", flush=True)
    for rel_path, sz in candidates:
        url = CDN_BASE + rel_path
        f = HTTPRangeFile(url, size=sz)
        pf = pq.ParquetFile(f)
        meta = pf.metadata
        sid_col_idx = None
        for i in range(meta.num_columns):
            if meta.schema.column(i).name == "source_id":
                sid_col_idx = i
                break
        if sid_col_idx is None:
            continue
        matching_rgs = []
        for rg in range(meta.num_row_groups):
            st = meta.row_group(rg).column(sid_col_idx).statistics
            if st is None or (st.min <= sid <= st.max):
                matching_rgs.append(rg)
        for rg in matching_rgs:
            tbl = pf.read_row_group(rg, columns=["source_id"])
            if sid in tbl["source_id"].to_pylist():
                print(f"  FOUND in {rel_path} row_group={rg}!", flush=True)
                full_rg = pf.read_row_group(rg)
                mask = pa.compute.equal(full_rg["source_id"], sid)
                return full_rg.filter(mask).to_pandas()
    return pd.DataFrame()


def main() -> None:
    parser = argparse.ArgumentParser(description="Fetch Gaia DR4 EpochPhotometry via HTTP Range Parquet.")
    parser.add_argument("source_ids", nargs="+", type=int, help="One or more Gaia DR4 source_id values.")
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=REPO_ROOT / "data",
        help="Output directory for ep_<source_id>.parquet files.",
    )
    args = parser.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    for sid in args.source_ids:
        df = fetch_epoch_photometry(sid)
        print(f"Result for {sid}: shape={df.shape}")
        if len(df) > 0:
            out_path = args.out_dir / f"ep_{sid}.parquet"
            df.to_parquet(out_path)
            print("Saved to", out_path)


if __name__ == "__main__":
    main()
