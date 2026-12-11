# astro-explorer

Open, reproducible citizen-science astronomy discovery and multi-survey vetting pipeline from **W-World-Labs**, inspired by [Skydex](https://skydex.org) (`macrogrants/skydex`).

We query public sky surveys (**Gaia DR4**, **Pan-STARRS1 DR2**, **ZTF DR23 / SNAD**, **2MASS**, **AllWISE**), cross-check candidates against **SIMBAD**, **AAVSO VSX**, **OpenAlex**, and **Skydex**, and publish structured, reproducible candidate dossiers with raw data and scripts.

## Current Findings

| Candidate | Coordinates (ICRS) | Status | Key Signal | Dossier |
| --- | --- | --- | --- | --- |
| **Gaia DR4 2172315843236829312** (`2MASS J21203024+5152190`) | `320.1260°, +51.8719°` | **Candidate (Unreported Event)** | 520-day, 2.15 mag (86.2% flux loss) symmetric blackout (2014–2015) seen in PS1 + Gaia DR4; UXOR blueing (`BP−RP` 2.40 → 1.64–1.76); `AllWISE W1−W4 = +6.72 mag` | [`findings/gaia-dr4-2172315843236829312.md`](findings/gaia-dr4-2172315843236829312.md) |
| **Gaia DR4 4251817133979202048** (`2MASS J18414645-0755469`) | `280.4436°, -7.9297°` | **Unverified / Needs Follow-up** | 0 hits in SIMBAD/VSX/OpenAlex/Skydex; 3 rapid 1.5–2.0 mag Gaia DR4 dips in 2014–2015; crowded field & sparse ZTF coverage require further verification | [`findings/gaia-dr4-4251817133979202048.md`](findings/gaia-dr4-4251817133979202048.md) |

![Gaia DR4 2172315843236829312 Vetting Figure](figures/figure_2172315843236829312.png)

## Repository Structure

```text
astro-explorer/
├── README.md                              # Project overview and findings index
├── PROTOCOL.md（发现协议总纲）与 METHODOLOGY.md                         # Vetting standards, provenance & artifact-rejection rules
├── requirements.txt                       # Python dependencies
├── src/
│   ├── fetch_gaia_ep.py                   # Gaia DR4 CDN77 HTTP-Range Parquet epoch photometry client
│   ├── vet_dippers.py                     # Multi-catalog novelty & light-curve vetting CLI
│   └── make_figure_2172315843236829312.py # Reproducible 4-panel vetting figure generator
├── findings/
│   ├── TEMPLATE.md                        # Standard finding dossier template
│   ├── gaia-dr4-2172315843236829312.md    # Flagship candidate dossier
│   └── gaia-dr4-4251817133979202048.md    # Secondary candidate dossier
├── data/
│   ├── gaia_dr4_dippers_allsky.csv        # Initial Gaia DR4 TAP screening output
│   ├── 2172315843236829312/               # Raw Gaia DR4, PS1, ZTF/SNAD data & cutout
│   └── 4251817133979202048/               # Raw Gaia DR4 (+ neighbor), PS1, ZTF/SNAD data & cutout
└── figures/
    └── figure_2172315843236829312.png     # Multi-survey 4-panel vetting figure
```

## Quickstart

```bash
pip install -r requirements.txt

# 1. Fetch Gaia DR4 epoch photometry directly from ESA CDN77 Parquet (via HTTP Range requests)
python3 src/fetch_gaia_ep.py 2172315843236829312 --out-dir data/2172315843236829312

# 2. Vet candidates across SIMBAD, AAVSO VSX, ZTF DR23 (SNAD), and AllWISE
python3 src/vet_dippers.py --csv data/gaia_dr4_dippers_allsky.csv

# 3. Reproduce the 4-panel vetting figure
python3 src/make_figure_2172315843236829312.py
```

## Scientific Standards

Every finding in this repository adheres to the discovery protocol in [`PROTOCOL.md`](PROTOCOL.md)（八环工作流+置信度阶梯）and the vetting rules in [`METHODOLOGY.md`](METHODOLOGY.md):
- **Distinguish claim types**: new catalog object vs. unreported event on a known variable vs. unverified candidate vs. rejected artifact.
- **No silent query failures**: timed-out or errored catalog lookups are logged explicitly and never treated as "no match".
- **Full reproducibility**: coordinates, query dates, public data sources, raw files, and plotting/analysis scripts are committed alongside each dossier.
