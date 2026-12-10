#!/usr/bin/env python3
"""Two-eclipse figure for Gaia DR4 2062054034070717824 (Gaia 2014-15 + ZTF 2021)."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
EP_PATH = REPO_ROOT / "data" / "2062054034070717824" / "ep_2062054034070717824.parquet"
ZTF_PATH = REPO_ROOT / "data" / "2062054034070717824" / "ztf_snad_2062054034070717824.csv"
PS1_PATH = REPO_ROOT / "data" / "2062054034070717824" / "ps1_single_epoch.csv"
OUT = REPO_ROOT / "figures" / "gaia_ztf_two_eclipses_2062054034070717824.png"


def main() -> None:
    ep = pd.read_parquet(EP_PATH).sort_values("g_obs_time")
    ep_year = 2010.0 + ep["g_obs_time"].values / 365.25
    ep_g = ep["g_mag"].values

    ztf = pd.read_csv(ZTF_PATH)
    ztf["year"] = 2015.0 + (ztf["mjd"] - 57023.0) / 365.25
    zg = ztf[(ztf["filter"] == "zg") & (ztf["oid"] == 729107200072933)]
    zr = ztf[(ztf["filter"] == "zr") & (ztf["oid"] == 729207200074727)]
    ps1 = pd.read_csv(PS1_PATH)

    fig, axes = plt.subplots(
        2, 1, figsize=(11, 7.5), sharex=True,
        gridspec_kw={"height_ratios": [3, 1.3], "hspace": 0.08},
    )
    ax = axes[0]
    ax.scatter(ep_year, ep_g, s=42, color="black", zorder=5, label="Gaia DR4 G (92 epochs)")
    # PS1 r-band (offset-free: r baseline ~18.5 matches zr scale), single epochs 2010-2014
    ps1r = ps1[ps1["filter"] == "r"]
    ax.scatter(ps1r["year"], ps1r["mag"], s=55, marker="s", color="#9467bd", zorder=6, label="PS1 r single-epoch")
    ax.scatter(zg["year"], zg["mag"], s=3, color="#2ca02c", alpha=0.45, zorder=3, label="ZTF zg (n=802)")
    ax.scatter(zr["year"], zr["mag"], s=3, color="#d62728", alpha=0.45, zorder=2, label="ZTF zr (n=1045)")

    ax.axvspan(2012.55, 2012.85, color="purple", alpha=0.15, zorder=1)
    ax.axvspan(2014.84, 2015.55, color="gray", alpha=0.18, zorder=1)
    ax.axvspan(2021.27, 2021.85, color="gray", alpha=0.18, zorder=1)
    ax.annotate("Eclipse 1 (Gaia):\n≥ 0.34 yr deep, 2.14 mag\nfirst epoch already in eclipse",
                xy=(2015.0, 20.55), xytext=(2016.1, 20.55), fontsize=9,
                arrowprops=dict(arrowstyle="->", color="black", lw=1))
    ax.annotate("Eclipse 0 (PS1, 2012.6):\nr/i/y 1.0–1.4 mag deep\n3rd independent survey",
                xy=(2012.63, 19.6), xytext=(2010.6, 20.4), fontsize=9,
                arrowprops=dict(arrowstyle="->", color="purple", lw=1))
    ax.annotate("Eclipse 2 (ZTF):\n~0.6 yr, 0.6–1.2 mag\ndensely sampled",
                xy=(2021.55, 19.4), xytext=(2022.3, 20.1), fontsize=9,
                arrowprops=dict(arrowstyle="->", color="black", lw=1))

    ax.set_ylim(20.9, 17.7)
    ax.set_xlim(2010.2, 2026.0)
    ax.set_ylabel("magnitude (raw per-band zeropoints)")
    ax.legend(loc="upper right", fontsize=9, framealpha=0.9)
    ax.set_title(
        "Gaia DR4 2062054034070717824 — uncatalogued long-period eclipsing system\n"
        "three independent deep events (PS1 2012, Gaia 2015, ZTF 2021); next deep window ~2027–2028"
    )

    ax2 = axes[1]
    bprp = ep["bp_mag"].values - ep["rp_mag"].values
    ok = np.isfinite(bprp) & (bprp > 0.5) & (bprp < 2.5)
    ax2.scatter(ep_year[ok], bprp[ok], s=30, color="black")
    ax2.axvspan(2012.55, 2012.85, color="purple", alpha=0.15)
    ax2.axvspan(2014.84, 2015.55, color="gray", alpha=0.18)
    ax2.axvspan(2021.27, 2021.85, color="gray", alpha=0.18)
    ax2.set_ylabel("Gaia BP−RP")
    ax2.set_xlabel("year")
    ax2.set_xlim(2010.2, 2026.0)
    ax2.set_ylim(0.8, 2.4)

    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=150, bbox_inches="tight")
    print(f"saved -> {OUT}")


if __name__ == "__main__":
    main()
