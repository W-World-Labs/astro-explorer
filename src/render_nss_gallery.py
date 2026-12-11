"""Render a self-contained HTML discovery gallery for NSS dark-companion candidates.

Reads data/scans/nss_dark_candidates_enriched.json and writes
docs/nss_dark_companion_gallery.html — no external JS dependencies, works offline.
"""
import json
import html

ROWS = json.load(open("data/scans/nss_dark_candidates_enriched.json"))


def esc(x):
    return html.escape(str(x))


def card(r):
    sim = r["simbad"]
    sim_html = esc(sim) if sim not in (None, "—") else "—"
    badge = ""
    if sim == "NONE":
        badge = '<span class="badge none">SIMBAD 无记录</span>'
    elif "SB*" in str(sim) or "EB*" in str(sim) or "LP*" in str(sim):
        badge = '<span class="badge known">已编录类型</span>'
    tier = '<span class="badge t1">Tier-1 矮星主星</span>' if r["tier1"] else '<span class="badge t2">Tier-2 大质量主星</span>'
    return f"""
<div class="card">
  <h3>Gaia DR4 {r['source_id']} {tier}{badge}</h3>
  <div class="grid">
    <div><b>位置</b> RA {r['ra']:.4f}°, Dec {r['dec']:.4f}°</div>
    <div><b>主星质量 m1</b> {r['m1']} M☉</div>
    <div><b>暗伴星质量 m2</b> {r['m2']} M☉（{r['m2lo']}–{r['m2hi']}）</div>
    <div><b>质量比 m2/m1</b> {r['ratio']}</div>
    <div><b>轨道周期</b> {r['P']} d，偏心率 {r['e']}</div>
    <div><b>通量比</b> {r['fr']}（上限 {r['fru']}）</div>
    <div><b>解类型</b> {r['sol']}，显著度 {r['sig']}σ</div>
    <div><b>测光</b> G={r['G']}，BP−RP={r['bprp']}，M<sub>G</sub>≈{r['MG']}（未消光改正）</div>
    <div><b>距离</b> ≈{r['dist']} pc（π={r['plx']} mas），E(BP−RP)={r['ebpminrp']}</div>
    <div><b>SIMBAD</b> {sim_html}</div>
  </div>
</div>"""


def table_rows(rows):
    out = []
    for r in rows:
        cls = ' class="t1"' if r["tier1"] else ""
        sim = esc(r["simbad"])[:60]
        out.append(
            f"<tr{cls}><td>{r['source_id']}</td><td>{r['m1']}</td><td>{r['m2lo']}–{r['m2hi']}</td>"
            f"<td>{r['ratio']}</td><td>{r['P']}</td><td>{r['e']}</td><td>{r['sig']}</td>"
            f"<td>{esc(r['sol'])}</td><td>{r['G']}</td><td>{r['dist']}</td><td>{sim}</td></tr>"
        )
    return "\n".join(out)


def scatter_svg(rows):
    pts = []
    W, H, pad = 900, 520, 60
    xmax = max(r["m1"] for r in rows) * 1.05
    ymax = max(r["m2hi"] for r in rows) * 1.02
    for r in rows:
        x = pad + (W - 2 * pad) * r["m1"] / xmax
        y = H - pad - (H - 2 * pad) * r["m2"] / ymax
        col = "#ffb347" if r["tier1"] else "#5aa9e6"
        if r["simbad"] == "NONE":
            col = "#ff5964" if r["tier1"] else "#c8ff4d"
        pts.append(
            f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4.5" fill="{col}" fill-opacity="0.75">'
            f"<title>DR4 {r['source_id']} m1={r['m1']} m2={r['m2']}±({r['m2lo']},{r['m2hi']}) P={r['P']}d</title></circle>"
        )
    axes = f"""
<line x1="{pad}" y1="{H-pad}" x2="{W-pad}" y2="{H-pad}" stroke="#888"/>
<line x1="{pad}" y1="{pad}" x2="{pad}" y2="{H-pad}" stroke="#888"/>
<text x="{W/2}" y="{H-12}" fill="#ccc" text-anchor="middle" font-size="14">主星质量 m1 (M☉)</text>
<text x="16" y="{H/2}" fill="#ccc" text-anchor="middle" font-size="14" transform="rotate(-90 16 {H/2})">伴星质量 m2 (M☉)</text>"""
    for mv in [1, 2, 3, 4, 5, 6]:
        x = pad + (W - 2 * pad) * mv / xmax
        axes += f'<text x="{x:.0f}" y="{H-pad+16}" fill="#999" font-size="11" text-anchor="middle">{mv}</text>'
    for mv in [2, 4, 6, 8]:
        y = H - pad - (H - 2 * pad) * mv / ymax
        if pad < y < H - pad:
            axes += f'<text x="{pad-6}" y="{y+4:.0f}" fill="#999" font-size="11" text-anchor="end">{mv}</text>'
            axes += f'<line x1="{pad}" y1="{y:.0f}" x2="{W-pad}" y2="{y:.0f}" stroke="#333"/>'
    wd = H - pad - (H - 2 * pad) * 1.4 / ymax
    axes += f'<line x1="{pad}" y1="{wd:.0f}" x2="{W-pad}" y2="{wd:.0f}" stroke="#ff5964" stroke-dasharray="6 4"/>'
    axes += f'<text x="{W-pad-4}" y="{wd-5:.0f}" fill="#ff5964" font-size="11" text-anchor="end">白矮星上限 1.4 M☉</text>'
    return f'<svg viewBox="0 0 {W} {H}" width="100%" style="max-width:900px;background:#141821;border-radius:8px">{axes}{"".join(pts)}</svg>'


def main():
    rows = sorted(ROWS, key=lambda r: -r["m2lo"])
    n_t1 = sum(1 for r in rows if r["tier1"])
    n_none = sum(1 for r in rows if r["simbad"] == "NONE")
    top = rows[:8] + sorted([r for r in rows if r["tier1"] and r["simbad"] == "NONE"], key=lambda r: -r["m2lo"])
    seen, cards = set(), []
    for r in top:
        if r["source_id"] in seen:
            continue
        seen.add(r["source_id"])
        cards.append(card(r))
        if len(cards) >= 10:
            break
    page = f"""<!DOCTYPE html>
<html lang="zh"><head><meta charset="utf-8"><title>Gaia DR4 暗伴星候选体画廊</title>
<style>
body{{background:#0d1117;color:#e6edf3;font-family:system-ui,sans-serif;margin:0;padding:24px;line-height:1.5}}
h1{{font-size:22px}} h2{{font-size:17px;margin-top:28px}} h3{{font-size:14px;margin:0 0 8px}}
.card{{background:#161b22;border:1px solid #30363d;border-radius:10px;padding:14px 16px;margin:12px 0}}
.grid{{display:grid;grid-template-columns:repeat(auto-fill,minmax(240px,1fr));gap:4px 18px;font-size:12.5px}}
.grid b{{color:#8b949e;display:block;font-size:11px}}
.badge{{font-size:10.5px;border-radius:8px;padding:1px 7px;margin-left:6px;vertical-align:2px}}
.badge.none{{background:#ff596433;color:#ff8a93;border:1px solid #ff5964}}
.badge.known{{background:#5aa9e622;color:#8ec8f5;border:1px solid #5aa9e6}}
.badge.t1{{background:#ffb34722;color:#ffcf87;border:1px solid #ffb347}}
.badge.t2{{background:#5aa9e622;color:#8ec8f5;border:1px solid #5aa9e6}}
table{{border-collapse:collapse;font-size:11.5px;width:100%}}
th,td{{border-bottom:1px solid #21262d;padding:4px 8px;text-align:right;white-space:nowrap}}
th{{color:#8b949e;position:sticky;top:0;background:#0d1117}}
td:first-child,th:first-child{{text-align:left}}
tr.t1 td{{background:#ffb34708}}
.note{{color:#8b949e;font-size:12px;max-width:900px}}
.legend span{{font-size:11.5px;margin-right:14px}}
.dot{{display:inline-block;width:9px;height:9px;border-radius:50%;margin-right:4px}}
</style></head><body>
<h1>Gaia DR4 暗伴星候选体画廊（首轮挖掘，2026-12-11）</h1>
<p class="note">来源：gaiadr4.nss_masses ⋈ nss_two_body_orbit ⋈ gaia_source。筛选：m2 下限 &gt; 2 M☉、通量比上限 &lt; 0.15、
轨道显著度 &gt; 20σ、m2 &gt; m1（伴星若是正常恒星应比主星更亮，但测光/光谱中不可见 → 暗）。已排除官方
bh_two_body_orbit 126 条。共 {len(rows)} 个候选（Tier-1 矮星主星 {n_t1} 个；SIMBAD 完全无记录 {n_none} 个）。
<b>诚实声明</b>：全部为候选级别，主星演化状态与消光是主要系统误差；光谱证认（SB1 复测 + 椭圆光变检验）是决定性的下一步。</p>
<h2>m1–m2 质量图</h2>
<div class="legend"><span><span class="dot" style="background:#ff5964"></span>Tier-1 且 SIMBAD 无记录</span>
<span><span class="dot" style="background:#ffb347"></span>Tier-1</span>
<span><span class="dot" style="background:#c8ff4d"></span>Tier-2 且 SIMBAD 无记录</span>
<span><span class="dot" style="background:#5aa9e6"></span>Tier-2</span></div>
{scatter_svg(rows)}
<h2>重点候选卡片</h2>
{''.join(cards)}
<h2>全部 {len(rows)} 个候选（按 m2 下限排序）</h2>
<div style="overflow-x:auto"><table>
<tr><th>source_id</th><th>m1</th><th>m2 范围</th><th>m2/m1</th><th>P(d)</th><th>e</th><th>sig</th><th>解类型</th><th>G</th><th>dist(pc)</th><th>SIMBAD</th></tr>
{table_rows(rows)}
</table></div>
<p class="note">生成脚本 src/render_nss_gallery.py · 数据 data/scans/nss_dark_candidates_enriched.json · astro-explorer 仓库</p>
</body></html>"""
    open("docs/nss_dark_companion_gallery.html", "w").write(page)
    print("gallery written:", len(page), "bytes")


if __name__ == "__main__":
    main()
