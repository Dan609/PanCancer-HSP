#!/usr/bin/env python3
"""HSP29: graphical abstract for Cell Stress and Chaperones (Elsevier: >= 531 x 1328 px (h x w), readable at 5 x 13 cm).
Renders manuscript/data/GraphicalAbstract.{png,tif,pdf} (2656 x 1062 px at 200 dpi).
Values are the counts reported in the manuscript; the sketches in panels 1, 3 and 4 are schematic (not data).
Font: set GA_FONT=Arial (or Liberation Sans) if installed; default DejaVu Sans.
Run from repo root: python3 scripts/HSP29_render_graphical_abstract.py
"""
import os
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle, Circle
from PIL import Image

ROOT = Path(os.environ.get("HSP_ROOT", Path(__file__).resolve().parents[1]))
OUT = Path(os.environ.get("GA_OUT", ROOT / "manuscript" / "data"))
FONT = os.environ.get("GA_FONT", "DejaVu Sans")
plt.rcParams.update({"font.family": FONT, "pdf.fonttype": 42, "ps.fonttype": 42})
W, H, DPI = 13.28, 5.31, 200
BLUE, ORANGE, GREY, GREEN, RED, DARK = "#0072B2", "#D55E00", "#BDBDBD", "#009E73", "#CC3311", "#222222"

fig = plt.figure(figsize=(W, H), dpi=DPI)
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
texts = []
def T(x, y, s, size=14, weight="normal", color=DARK, ha="left", va="center", **kw):
    t = ax.text(x, y, s, fontsize=size, fontweight=weight, color=color, ha=ha, va=va, **kw); texts.append(t); return t
def box(x, y, w, h, fc, ec="none", lw=1.2, r=0.08):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0,rounding_size={r}", fc=fc, ec=ec, lw=lw))
def arrow(x0, y0, x1, y1, color="#555555", lw=2.2, style="-|>", ms=14, ls="-"):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle=style, mutation_scale=ms, color=color, lw=lw, ls=ls))

cols = [0.2, 3.5, 6.8, 10.1]; CW = 3.0
titles = ["1  Paired design", "2  Scores diverge", "3  Reference matters", "4  Coordination"]
for x, t in zip(cols, titles):
    box(x, 4.55, CW, 0.55, "#EAF1F8", r=0.06); T(x + 0.12, 4.83, t, 16, "bold")
for x0 in (3.2, 6.5, 9.8):
    arrow(x0 + 0.02, 2.85, x0 + 0.28, 2.85, "#888888", 2.0, ms=12)

# panel 1: design
x = cols[0]
box(x + 0.15, 3.55, 2.7, 0.55, "#FDE9D9", ORANGE); T(x + 1.5, 3.83, "Primary tumor", 14.5, ha="center")
box(x + 0.15, 2.65, 2.7, 0.55, "#E3F0FA", BLUE); T(x + 1.5, 2.93, "Adjacent tissue, same patient", 12.5, ha="center")
arrow(x + 1.5, 3.5, x + 1.5, 3.25, DARK, 2.0, "<|-|>", 13)
T(x + 0.15, 2.2, "668 pairs, 15 TCGA cohorts", 14)
T(x + 0.15, 1.85, "108 chaperone / HSF genes", 14)
T(x + 0.15, 1.5, "paired limma-voom +", 14)
T(x + 0.15, 1.15, "3 separate rank scores", 14)

# panel 2: stacked bars with exact counts (n = 15 cohorts)
x = cols[1]; unit = 2.7 / 15
rows = [("ER/UPR", 14, 0, 1, 3.85), ("HSF1 response", 1, 12, 2, 3.0), ("HSP score", 3, 7, 5, 2.15)]
for name, up, dn, ot, y in rows:
    T(x + 0.15, y + 0.42, name, 14, "bold")
    cx = x + 0.15
    for n, col, tc in ((up, ORANGE, "white"), (dn, BLUE, "white"), (ot, GREY, DARK)):
        if n:
            ax.add_patch(Rectangle((cx, y - 0.2), n * unit, 0.5, fc=col, ec="white", lw=1.5))
            if n >= 1: T(cx + n * unit / 2, y + 0.05, str(n), 13, "bold", tc, ha="center")
            cx += n * unit
leg = [("higher in tumor", ORANGE, 0.0, 1.50), ("lower", BLUE, 1.75, 1.50), ("no clear direction", GREY, 0.0, 1.20)]
for lab, col, dx, yy in leg:
    ax.add_patch(Rectangle((x + 0.15 + dx, yy - 0.085), 0.17, 0.17, fc=col, ec="none"))
    T(x + 0.38 + dx, yy, lab, 11.5)
T(x + 0.15, 0.92, "number of 15 cohorts", 11.5, color="#555555")

# panel 3: reference dependence (schematic)
x = cols[2]
for k, up in enumerate((True, False)):
    cx = x + 0.75 + 1.5 * k
    ax.plot([cx - 0.5, cx + 0.5], [3.3, 3.3], color=DARK, lw=2.5)
    T(cx, 3.62 if not up else 2.9, "GTEx donors", 12.5, ha="center", color="#555555") if False else None
    dy = 0.45 if up else -0.45
    ax.add_patch(Circle((cx, 3.3 + dy), 0.14, fc=BLUE, ec="none"))
    arrow(cx, 3.3, cx, 3.3 + dy * 0.62, BLUE, 2.2, ms=12)
T(x + 1.5, 4.27, "GTEx baseline", 12.5, ha="center", color="#555555") if False else None
T(x + 0.75, 2.45, "thyroid: adjacent", 12.5, ha="center"); T(x + 0.75, 2.17, "above GTEx", 12.5, ha="center")
T(x + 2.25, 2.45, "liver: adjacent", 12.5, ha="center"); T(x + 2.25, 2.17, "below GTEx", 12.5, ha="center")
T(x + 0.15, 1.62, "GBM: cortical reference", 13)
T(x + 0.15, 1.27, "changes HSP effect size", 13)
T(x + 2.85, 4.2, "schematic", 10.5, ha="right", color="#777777", style="italic")

# panel 4: network sketch
x = cols[3]
nodes = {"HSPA": (x + 0.65, 3.4), "HSPC": (x + 1.75, 3.75), "HSPD/E": (x + 2.0, 2.95), "HSPB": (x + 0.65, 2.3)}
for a, b, col, ls, lw in (("HSPA", "HSPC", GREEN, "-", 3.5), ("HSPA", "HSPD/E", GREEN, "-", 3.5), ("HSPA", "HSPB", RED, "--", 2.5)):
    ax.plot([nodes[a][0], nodes[b][0]], [nodes[a][1], nodes[b][1]], color=col, ls=ls, lw=lw, zorder=1)
for n, (nx, ny) in nodes.items():
    ax.add_patch(Circle((nx, ny), 0.1, fc=DARK, ec="white", lw=1.2, zorder=3))
    T(nx + (0.16 if n != "HSPB" else 0.16), ny + (0.16 if n in ("HSPA", "HSPC") else -0.16 if n == "HSPB" else 0.0), n, 13, "bold")
T(x + 0.15, 1.78, "mean cross-family z: -0.061", 12.8)
T(x + 0.15, 1.45, "(95% CI -0.108 to -0.013)", 12.8)
T(x + 0.15, 1.12, "includes 0 without COAD", 12.8)
T(x + 2.85, 2.35, "schematic", 10.5, ha="right", color="#777777", style="italic")

# bottom band
box(0.2, 0.12, 12.9, 0.62, "#FFF4E5", "#E0A030", 1.2, 0.06)
T(0.38, 0.43, "Bulk RNA-seq shows relative rank shifts, not HSF1 activity, epichaperome assembly or transport. CGGA glioma check: non-confirmatory.", 13.2)

fig.canvas.draw()
rend = fig.canvas.get_renderer()
bad = []
bbs = [(t.get_text()[:30], t.get_window_extent(rend)) for t in texts if t.get_text()]
for i, (a, ba) in enumerate(bbs):
    if ba.x0 < 0 or ba.y0 < 0 or ba.x1 > W * DPI or ba.y1 > H * DPI:
        bad.append(("outside", a))
    for b, bb in bbs[i + 1:]:
        if ba.overlaps(bb): bad.append((a, b))
for name, bb in bbs:
    x0, x1, yc = bb.x0 / DPI, bb.x1 / DPI, (bb.y0 + bb.y1) / 2 / DPI
    if yc < 0.8:
        if x1 > 13.1: bad.append(("band overflow", name))
        continue
    c = max(i for i, cx in enumerate(cols) if x0 >= cx - 0.01)
    if x1 > cols[c] + CW + 0.01: bad.append(("column overflow", name, round(x1 - cols[c] - CW, 2)))
print("text overlaps/out-of-bounds:", bad)

OUT.mkdir(parents=True, exist_ok=True)
png = OUT / "GraphicalAbstract.png"
fig.savefig(png, dpi=DPI, facecolor="white")
fig.savefig(OUT / "GraphicalAbstract.pdf", facecolor="white")
Image.open(png).convert("RGB").save(OUT / "GraphicalAbstract.tif", compression="tiff_lzw", dpi=(DPI, DPI))
im = Image.open(png); print("pixels (w x h):", im.size)
