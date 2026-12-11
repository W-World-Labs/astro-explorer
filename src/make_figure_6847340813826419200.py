#!/usr/bin/env python3
"""Crash-event figure for the uncatalogued RCB-like candidate Gaia DR4 6847340813826419200."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
EP_PATH = REPO_ROOT / "data" / "6847340813826419200" / "ep_6847340813826419200.parquet"
NEOWISE_PATH = REPO_ROOT / "data" / "6847340813826419200" / "neowise_single_epoch.tbl"
OUT = REPO_ROOT / "figures" / "gaia_crash_event_6847340813826419200.png"


def load_neowise():
    rows = []
    cols = None
    for line in NEOWISE_PATH.read_text().splitlines():
        if line.startswith("|") and cols is None:
            cols = [c.strip() for c in line.split("|")[1:-1]]
            continue
        if line.startswith("|") or line.startswith("\\") or not line.strip():
            continue
        rows.append(line.split())
    i_mjd, i_w1 = cols.index("mjd"), cols.index("w1mpro")
    out = []
    for r in rows:
        try:
            if r[i_w1] != "null":
                out.append((float(r[i_mjd]), float(r[i_w1])))
        except (ValueError, IndexError):
            pass
    mjd = np.array([x[0] for x in out]); w1 = np.array([x[1] for x in out])
    return 2000.0 + (mjd - 51544.0) / 365.25, w1  # MJD 51544 = 2000-01-01


def main() -> None:
    ep = pd.read_parquet(EP_PATH).sort_values("g_obs_time")
    year = 2010.0 + ep["g_obs_time"].values / 365.25
    g = ep["g_mag"].values
    bprp = ep["bp_mag"].values - ep["rp_mag"].values

    fig, axes = plt.subplots(3, 1, figsize=(10, 9), sharex=True,
                             gridspec_kw={"height_ratios": [3, 1.6, 1.6], "hspace": 0.08})

    ax = axes[0]
    ax.scatter(year, g, s=45, color="black", zorder=5)
    ax.axvspan(2019.85, 2020.0, color="gray", alpha=0.2)
    ax.annotate("2019.888: crash to G=19.7 (−3.4 mag)\nseries ends mid-event",
                xy=(2019.89, 19.6), xytext=(2017.0, 19.2), fontsize=9,
                arrowprops=dict(arrowstyle="->", color="black"))
    ax.annotate("pre-crash fading\n2019.28–2019.42", xy=(2019.35, 17.2), xytext=(2016.6, 17.9),
                fontsize=9, arrowprops=dict(arrowstyle="->", color="black"))
    ax.set_ylim(20.1, 15.9)
    ax.set_ylabel("Gaia DR4 G")
    ax.set_title("Gaia DR4 6847340813826419200 — uncatalogued RCB-like crash event\n"
                 "4.7 yr flat baseline (G=16.324±0.005), then a 3.4-mag reddened crash in late 2019")

    ax2 = axes[1]
    ok = np.isfinite(bprp) & (bprp > 0) & (bprp < 5)
    ax2.scatter(year[ok], bprp[ok], s=35, color="darkred")
    ax2.axhline(1.21, color="gray", lw=0.8, ls="--")
    ax2.set_ylabel("Gaia BP−RP")
    ax2.set_ylim(0.5, 4.2)

    ax3 = axes[2]
    ny, nw1 = load_neowise()
    ax3.scatter(ny, nw1, s=8, color="darkgreen", alpha=0.5)
    ax3.set_ylabel("NEOWISE W1")
    ax3.set_xlabel("year")
    ax3.set_ylim(14.6, 13.7)
    ax3.text(2014.1, 13.85, "W1 constant through the event — no IR echo", fontsize=9)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=150, bbox_inches="tight")
    print(f"saved -> {OUT}")


if __name__ == "__main__":
    main()
