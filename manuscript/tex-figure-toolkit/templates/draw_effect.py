#!/usr/bin/env python3
"""Adapter: INPUT_TSV OUTPUT_PDF PLOTTED_TSV. Display only, no model fits."""
import csv
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'style'))
from plot_style import apply, BLUE, RED, DARK

src, dest, shown = map(Path,sys.argv[1:])
with src.open(newline='',encoding='utf-8-sig') as f:
    rows=list(csv.DictReader(f,delimiter='\t'))
assert rows and len({(r['cohort'],r['contrast']) for r in rows})==len(rows)
apply()
fig, ax=plt.subplots(figsize=(3.9,max(1.8,.3*len(rows)+.8)),layout='constrained')
for i,r in enumerate(rows):
    x,lo,hi = (float(r[c]) for c in ('estimate','lower','upper'))
    if not all(map(math.isfinite,(x,lo,hi))) or not lo<=x<=hi:
        raise ValueError(f'Invalid interval: {r}')
    ax.hlines(i,lo,hi,color=DARK,linewidth=.8)
    ax.scatter(x,i,s=18,color=RED if x>=0 else BLUE,zorder=3)
    # Record the actual numeric coordinates passed to the artist.
    r.update(estimate=x,lower=lo,upper=hi)
ax.axvline(0,color='#8390a0',linewidth=.7,linestyle='--')
ax.set_yticks(list(range(len(rows))),[f"{r['cohort']} · {r['contrast']}" for r in rows]); ax.invert_yaxis()
ax.set_xlabel('Effect (units from source table)')
fig.savefig(dest); plt.close(fig)
with shown.open('w',newline='',encoding='utf-8') as f:
    writer=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t'); writer.writeheader(); writer.writerows(rows)
