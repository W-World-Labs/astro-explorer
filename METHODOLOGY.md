# Methodology & Vetting Protocol

This document defines the scientific and reproducibility standards for all candidate discoveries recorded in `W-World-Labs/astro-explorer`.

## 1. Candidate Status Taxonomy

Every dossier under `findings/` must declare one explicit status:
- **Candidate (New Object)**: No prior match in SIMBAD, AAVSO VSX, NED, Skydex, or literature for the source itself, and multi-survey evidence rules out instrumental/crowding artifacts.
- **Candidate (Unreported Event)**: The host star appears in existing catalogs (e.g., as a low-amplitude periodic variable), but the specific transient/occultation event or physical interpretation has not been reported.
- **Unverified / Needs Follow-up**: Intriguing signal in one survey without sufficient independent survey confirmation, or with unresolved crowding/processing-flag caveats.
- **Rejected (Known / Artifact)**: Confirmed as a previously published object/event or a photometric/blending artifact.

## 2. Gaia DR4 Screening Query (Extreme Dimming / Blackout Stars)

We screen `gaiadr4.vari_summary` joined with `gaiadr4.gaia_source` for stars that are quiescent most of the time (`iqr_mag_g_fov` small, small brightening excursions) yet exhibit deep, multi-band, temporally coherent fading (`abbe_mag_g_fov` small) while missed by Gaia's built-in YSO/EB/LPV classifiers:

```sql
SELECT g.source_id, g.ra, g.dec, g.l, g.b,
       g.parallax, g.parallax_over_error,
       g.phot_g_mean_mag, g.bp_rp, g.ruwe,
       v.num_selected_g_fov, v.median_mag_g_fov,
       v.max_mag_g_fov, v.min_mag_g_fov,
       (v.max_mag_g_fov - v.median_mag_g_fov) AS dip_g,
       (v.max_mag_bp - v.median_mag_bp) AS dip_bp,
       (v.max_mag_rp - v.median_mag_rp) AS dip_rp,
       v.iqr_mag_g_fov, v.abbe_mag_g_fov
FROM gaiadr4.gaia_source AS g
JOIN gaiadr4.vari_summary AS v USING (source_id)
WHERE g.phot_g_mean_mag BETWEEN 9.0 AND 18.0
  AND v.num_selected_g_fov >= 35
  AND v.iqr_mag_g_fov < 0.08
  AND (v.max_mag_g_fov - v.median_mag_g_fov) > 1.6
  AND (v.median_mag_g_fov - v.min_mag_g_fov) < 0.30
  AND (v.max_mag_bp - v.median_mag_bp) > 1.2
  AND (v.max_mag_rp - v.median_mag_rp) > 1.2
  AND v.abbe_mag_g_fov < 0.50
  AND v.in_vari_eclipsing_binary = 'false'
  AND v.in_vari_yso = 'false'
  AND v.in_vari_long_period_variable = 'false'
```

## 3. Fast Epoch Photometry Retrieval

ESA Gaia DataLink frequently times out on individual epoch requests. `src/fetch_gaia_ep.py` instead queries the public **ESA Gaia DR4 CDN77 Parquet archive** (`https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/`) using HEALPix region mapping (`source_id >> 35`) and **HTTP Range requests** to read only the matching Parquet row group in ~2–3 seconds.

## 4. Mandatory Vetting Checklist

Before promoting any candidate beyond `Unverified`:
1. **Novelty & Literature Checks** (with exact query date recorded):
   - SIMBAD TAP (`simbad.cfa.harvard.edu/simbad/sim-tap/sync`)
   - AAVSO VSX via VizieR (`B/vsx/vsx`)
   - OpenAlex & NASA ADS (note: OpenAlex returning 0 is **not** proof of zero literature; SIMBAD bibcodes must be checked directly)
   - Skydex (`macrogrants/skydex/findings/*.md`)
2. **Failed Queries Rule**: Any HTTP error or timeout is recorded as `QUERY_FAILED` and never interpreted as a non-detection.
3. **Photometric & Crowding Integrity**:
   - Inspect Gaia `transit_proc_flags`, `phot_ccd_proc_flags`, `ruwe`, and nearby Gaia sources within 15″.
   - If a bright neighbor exists within ~5″, pull the neighbor's Gaia DR4 epoch photometry as a simultaneous control star.
   - Inspect Pan-STARRS1 `gri` image cutouts for blending or extended background emission.
4. **Independent Multi-Survey Verification**:
   - Pan-STARRS1 DR2 detections (MAST API; filter outlier/flagged detections explicitly).
   - ZTF DR23 light curves (SNAD API).
   - 2MASS (`J, H, Ks`) and AllWISE (`W1–W4`) cross-match for SED and circumstellar dust excess; verify WISE source isolation/contamination where W3/W4 excess is claimed.
   - NEOWISE single-exposure photometry where available.
