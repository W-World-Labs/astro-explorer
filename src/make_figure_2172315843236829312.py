#!/usr/bin/env python3
"""Generate publication-grade 4-panel vetting figure for Gaia DR4 2172315843236829312."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import numpy as np
import pandas as pd
from PIL import Image

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data" / "2172315843236829312"
OUT_PNG = REPO_ROOT / "figures" / "figure_2172315843236829312.png"


def main() -> None:
    OUT_PNG.parent.mkdir(parents=True, exist_ok=True)

    # 1. Load Gaia DR4 epoch photometry
    gaia = pd.read_parquet(DATA_DIR / "ep_2172315843236829312.parquet").sort_values("g_obs_time")
    gaia["mjd"] = gaia["g_obs_time"] + 55197.0
    gaia["year"] = 2010.0 + gaia["g_obs_time"] / 365.25
    gaia["bp_rp"] = gaia["bp_mag"] - gaia["rp_mag"]
    base_g = gaia[gaia["year"] > 2016.0]["g_mag"].median()
    gaia["dmag"] = gaia["g_mag"] - base_g
    gaia["flux_pct"] = 100.0 * 10.0 ** (-0.4 * gaia["dmag"])

    # 2. Load Pan-STARRS1 DR2 (clean flags only: infoFlag == 102760517 or 102760453)
    ps = pd.read_csv(DATA_DIR / "ps1_2172315843236829312.csv")
    ps["mag"] = -2.5 * np.log10(ps["psfFlux"].clip(lower=1e-12)) + 8.9
    ps["year"] = 1858.879 + ps["obsTime"] / 365.25
    ps["band"] = ps["filterID"].map({1: "g", 2: "r", 3: "i", 4: "z", 5: "y"})
    ps_clean = ps[(ps["infoFlag"].isin([102760517, 102760453])) & (ps["mag"] < 21.0)].copy()
    ps_meds = ps_clean[ps_clean["year"] < 2014.0].groupby("band")["mag"].median().to_dict()
    ps_clean["dmag"] = ps_clean.apply(lambda r: r["mag"] - ps_meds.get(r["band"], r["mag"]), axis=1)
    ps_clean["flux_pct"] = 100.0 * 10.0 ** (-0.4 * ps_clean["dmag"])

    # 3. Load ZTF DR23 (SNAD)
    ztf_raw = json.loads((DATA_DIR / "ztf_snad_2172315843236829312.json").read_text())
    ztf_rows = []
    for oid, obj in ztf_raw.items():
        if obj["meta"]["filter"] != "zr":
            continue
        for p in obj["lc"]:
            ztf_rows.append({"mjd": p["mjd"], "year": 1858.879 + p["mjd"] / 365.25, "mag": p["mag"], "err": p["magerr"]})
    ztf = pd.DataFrame(ztf_rows).sort_values("mjd")
    ztf_med = ztf["mag"].median()
    ztf["dmag"] = ztf["mag"] - ztf_med
    ztf["flux_pct"] = 100.0 * 10.0 ** (-0.4 * ztf["dmag"])

    # 4. Build 4-panel figure
    plt.rcParams.update({"font.size": 9.5, "axes.edgecolor": "#334155", "axes.linewidth": 0.8})
    fig = plt.figure(figsize=(13.5, 8.8), dpi=180, facecolor="white")
    gs = GridSpec(2, 2, figure=fig, hspace=0.32, wspace=0.26, left=0.065, right=0.97, top=0.90, bottom=0.075)

    fig.suptitle(
        "Gaia DR4 2172315843236829312 (2MASS J21203024+5152190) — 520-Day 2.15 mag (86%) Blackout Candidate",
        fontsize=12.5, fontweight="bold", color="#0f172a", y=0.965,
    )
    fig.text(
        0.5, 0.932,
        "RA 320.1260°  Dec +51.8719°  |  d = 1.71 ± 0.13 kpc (ϖ = 0.585 ± 0.043 mas, RUWE = 1.015)  |  Teff = 4840 K  |  AllWISE W1−W4 = +6.72 mag (halo-contam.)",
        ha="center", fontsize=9.2, color="#475569",
    )

    # Panel A: 14-year multi-telescope light curve
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.axvspan(2014.40, 2015.88, color="#fef3c7", alpha=0.8, zorder=0, label="520-day blackout")
    ax1.axhline(100, color="#94a3b8", ls="--", lw=0.9, zorder=1)
    ax1.scatter(ps_clean["year"], ps_clean["flux_pct"], s=20, c="#059669", marker="^", alpha=0.85, zorder=3, label=f"Pan-STARRS1 DR2 (n={len(ps_clean)})")
    ax1.scatter(ztf["year"], ztf["flux_pct"], s=6, c="#cbd5e1", alpha=0.55, zorder=2, label=f"ZTF DR23 r-band (n={len(ztf)})")
    ax1.plot(gaia["year"], gaia["flux_pct"], color="#1d4ed8", lw=1.0, alpha=0.5, zorder=4)
    ax1.scatter(gaia["year"], gaia["flux_pct"], s=18, c="#1d4ed8", zorder=5, label=f"Gaia DR4 G-band (n={len(gaia)})")
    ax1.set_xlim(2010.2, 2024.8)
    ax1.set_ylim(0, 125)
    ax1.set_xlabel("Observation Year")
    ax1.set_ylabel("Relative Flux (% of Baseline)")
    ax1.set_title("A. 14-Year Multi-Telescope Light Curve (PS1 + Gaia DR4 + ZTF)", fontweight="bold", loc="left", fontsize=10)
    ax1.legend(loc="lower right", fontsize=8, frameon=True, facecolor="white", framealpha=0.9)
    ax1.grid(alpha=0.25)

    # Panel B: Zoom on 2014-2016 blackout
    ax2 = fig.add_subplot(gs[0, 1])
    ps_z = ps_clean[(ps_clean["band"] == "z") & (ps_clean["year"] > 2013.3)]
    ps_y = ps_clean[(ps_clean["band"] == "y") & (ps_clean["year"] > 2013.3)]
    gz = gaia[(gaia["year"] >= 2014.3) & (gaia["year"] <= 2016.3)]
    ax2.axhline(0, color="#94a3b8", ls="--", lw=0.9)
    ax2.scatter(ps_z["year"], ps_z["dmag"], s=45, c="#059669", marker="s", zorder=5, label="Pan-STARRS1 z-band")
    ax2.scatter(ps_y["year"], ps_y["dmag"], s=45, c="#10b981", marker="^", zorder=5, label="Pan-STARRS1 y-band")
    ax2.plot(gz["year"], gz["dmag"], color="#1d4ed8", lw=1.5, alpha=0.75, zorder=4)
    ax2.scatter(gz["year"], gz["dmag"], s=28, c="#1d4ed8", zorder=6, label="Gaia DR4 G (Δmag)")
    ax2.annotate(
        "PS1 z/y ingress\n(2014.46, +0.30–0.34 mag)", xy=(2014.459, 0.32), xytext=(2013.55, 1.05),
        arrowprops=dict(arrowstyle="->", color="#059669", lw=1.0), fontsize=8, color="#065f46", fontweight="bold",
    )
    ax2.annotate(
        "69-day flat totality\nΔG = +2.15 mag (13.8% flux)", xy=(2015.20, 2.16), xytext=(2014.38, 2.43),
        arrowprops=dict(arrowstyle="->", color="#1d4ed8", lw=1.0), fontsize=8, color="#1e3a8a", fontweight="bold",
    )
    ax2.invert_yaxis()
    ax2.set_xlim(2013.4, 2016.2)
    ax2.set_ylim(2.60, -0.25)
    ax2.set_xlabel("Observation Year")
    ax2.set_ylabel("Dimming Δmag (fainter ↓)")
    ax2.set_title("B. Zoom: 2014–2015 Blackout (PS1 Ingress → Gaia DR4 Totality)", fontweight="bold", loc="left", fontsize=10)
    ax2.legend(loc="lower left", fontsize=8, frameon=True, facecolor="white")
    ax2.grid(alpha=0.25)

    # Panel C: Color-Magnitude Diagram
    ax3 = fig.add_subplot(gs[1, 0])
    gcol = gaia.dropna(subset=["bp_rp"]).copy()
    gcol_clean = gcol[gcol["bp_rp"] < 3.1]
    sc = ax3.scatter(gcol_clean["bp_rp"], gcol_clean["g_mag"], c=gcol_clean["year"], cmap="viridis", s=30, edgecolors="#1e293b", linewidths=0.3, zorder=4)
    cbar = plt.colorbar(sc, ax=ax3, pad=0.02)
    cbar.set_label("Year", fontsize=8.5)
    ax3.annotate(
        "Baseline\nG = 17.22, BP−RP = 2.40", xy=(2.40, 17.22), xytext=(1.68, 17.35),
        arrowprops=dict(arrowstyle="->", color="#334155"), fontsize=8, color="#0f172a",
    )
    ax3.annotate(
        "UXOR 'Blueing' at Totality\n(BP−RP = 1.64–1.76, scattered light)", xy=(1.71, 19.34), xytext=(1.55, 18.68),
        arrowprops=dict(arrowstyle="->", color="#b91c1c", lw=1.2), fontsize=8, color="#991b1b", fontweight="bold",
    )
    ax3.invert_yaxis()
    ax3.set_xlim(1.50, 2.80)
    ax3.set_ylim(19.65, 16.95)
    ax3.set_xlabel("Gaia Color  BP − RP (mag)")
    ax3.set_ylabel("Gaia G Magnitude (fainter ↓)")
    ax3.set_title("C. Gaia DR4 Color–Magnitude Track (Classic UXOR Blueing)", fontweight="bold", loc="left", fontsize=10)
    ax3.grid(alpha=0.25)

    # Panel D: Multi-band SED (PS1 + 2MASS + AllWISE) + PS1 Cutout inset
    ax4 = fig.add_subplot(gs[1, 1])
    sed_pts = [
        ("PS1 g", 0.481, 19.032, 3631.0, "#2563eb"),
        ("PS1 r", 0.617, 17.448, 3631.0, "#2563eb"),
        ("PS1 i", 0.752, 16.555, 3631.0, "#2563eb"),
        ("PS1 z", 0.866, 16.074, 3631.0, "#2563eb"),
        ("PS1 y", 0.962, 15.718, 3631.0, "#2563eb"),
        ("2MASS J", 1.235, 14.247, 1594.0, "#059669"),
        ("2MASS H", 1.662, 13.210, 1024.0, "#059669"),
        ("2MASS Ks", 2.159, 12.685, 666.7, "#059669"),
        ("WISE W1", 3.353, 12.277, 309.54, "#d97706"),
        ("WISE W2", 4.603, 11.848, 171.787, "#d97706"),
        ("WISE W3", 11.561, 9.829, 31.674, "#dc2626"),
        ("WISE W4", 22.088, 5.558, 8.363, "#dc2626"),
    ]
    wls, lamFlams, cols = [], [], []
    for name, wl, mag, zp, col in sed_pts:
        f_jy = zp * 10.0 ** (-0.4 * mag)
        lf = 3.0e-9 * f_jy / wl
        wls.append(wl)
        lamFlams.append(lf)
        cols.append(col)

    wl_grid = np.logspace(np.log10(0.42), np.log10(26.0), 200)
    h_c_kT = 14388.0 / 4840.0
    bb = (wl_grid ** -4) / (np.exp(h_c_kT / wl_grid) - 1.0)
    ext = 10.0 ** (-0.4 * 2.8 * (0.55 / wl_grid) ** 1.25)
    bb_ext = bb * ext
    idx_j = np.argmin(np.abs(wl_grid - 1.235))
    bb_ext *= lamFlams[5] / bb_ext[idx_j]

    ax4.loglog(wl_grid, bb_ext, "--", color="#64748b", lw=1.2, label="Reddened 4840 K photosphere (A_V≈2.8)")
    ax4.loglog(wls, lamFlams, "-", color="#94a3b8", lw=0.9, alpha=0.7)
    for wl, lf, col in zip(wls, lamFlams, cols):
        ax4.scatter([wl], [lf], s=44, color=col, edgecolors="white", linewidths=0.5, zorder=5)
    ax4.annotate(
        "W3=9.83, W4=5.56 — ARTIFACT\ncc_flags=0hHH: no point source at\ntarget in W4 atlas image (halo of\nbright neighbor + cirrus)", xy=(22.09, lamFlams[-1]), xytext=(3.6, 2.2e-11),
        arrowprops=dict(arrowstyle="->", color="#dc2626", lw=1.2), fontsize=7.6, color="#991b1b", fontweight="bold",
    )
    # mark W3/W4 points as contaminated (hollow)
    ax4.scatter([wls[-2], wls[-1]], [lamFlams[-2], lamFlams[-1]], s=110, facecolors="none", edgecolors="#dc2626", linewidths=1.2, zorder=6)
    ax4.set_xlim(0.38, 30.0)
    ax4.set_ylim(2e-13, 1.2e-10)
    ax4.set_xlabel("Wavelength λ (μm)")
    ax4.set_ylabel("λ F_λ (erg s⁻¹ cm⁻²)")
    ax4.set_title("D. Optical–Mid-IR SED (PS1 + 2MASS + AllWISE) & PS1 Cutout", fontweight="bold", loc="left", fontsize=10)
    ax4.legend(loc="lower left", fontsize=7.8, frameon=True, facecolor="white")
    ax4.grid(alpha=0.25, which="both")

    inset = ax4.inset_axes([0.04, 0.56, 0.30, 0.39])
    img = Image.open(DATA_DIR / "cutout_ps1_2172315843236829312.jpg")
    inset.imshow(img)
    inset.axhline(90, color="#38bdf8", lw=0.6, alpha=0.6)
    inset.axvline(90, color="#38bdf8", lw=0.6, alpha=0.6)
    inset.set_xticks([])
    inset.set_yticks([])
    inset.set_title("PS1 gri (45\"×45\")", fontsize=7.5, pad=2, color="#0f172a")

    fig.savefig(OUT_PNG, dpi=180)
    print("Saved figure:", OUT_PNG)


if __name__ == "__main__":
    main()
