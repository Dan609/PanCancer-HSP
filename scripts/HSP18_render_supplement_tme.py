#!/usr/bin/env python3
"""Render Supplement Figure S10 from the saved pooled HSP10 table (no model fitting)."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
import numpy as np

root = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--preview', type=Path)
args = parser.parse_args()
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 10, 'pdf.fonttype': 42})
with (root/'manuscript/tables/HSP10_pooled_correlations.tsv').open(newline='') as f:
    data = list(csv.DictReader(f, delimiter='\t'))

rows = [('HSP_family_balanced', 'Overall HSP'), ('HSP_CCT', 'CCT'),
        ('HSP_Co_chaperone', 'Co-chaperones'), ('HSP_DNAJ', 'DNAJ'),
        ('HSP_HSPA', 'HSPA'), ('HSP_HSPB', 'HSPB'), ('HSP_HSPC', 'HSPC'),
        ('HSP_HSPD_HSPE', 'HSPD / HSPE'), ('HSP_HSPH', 'HSPH')]
cols = [('CD8_T', 'CD8 T cells'), ('T_exhaustion', 'T-cell exhaustion'), ('NK', 'NK cells'),
        ('Macrophage_TAM', 'Macrophages (TAMs)'), ('DC', 'Dendritic cells'),
        ('IFNg_response', 'IFN-γ response'), ('CAF', 'All CAF markers'),
        ('iCAF', 'Inflammatory CAF'), ('myCAF', 'Myofibroblastic CAF'),
        ('Endothelial', 'Endothelial cells'), ('Rho_GTPase_axis', 'Rho GTPases'),
        ('PP2A_core', 'PP2A core'), ('PP2A_regulatory', 'PP2A regulators')]
models = [('raw', 'All eligible tumors', 'Unadjusted rank correlations'),
          ('raw_CPE_subset', 'Tumors with a purity estimate', 'Unadjusted; tests the effect of changing the sample set'),
          ('CPE_adjusted', 'Same tumors, adjusted for purity', 'Both score ranks adjusted for the consensus purity estimate')]
lut = {(r['model'], r['HSP'], r['signature']): r for r in data}
assert len(lut)==len(data)==len(rows)*len(cols)*len(models)==351
assert all(int(r['k'])==3 and float(r['q'])>=.05 for r in data)
assert all(abs(float(r['rho']))<=.5 for r in data)

fig = plt.figure(figsize=(6.75, 6.8), facecolor='white')
# Negative and positive endpoints intentionally differ in luminance for print.
cmap = LinearSegmentedColormap.from_list('printdiv', ['#12457d','#fbfbf8','#bc482f'], N=128)
for i,(model,title,subtitle) in enumerate(models):
    top = .932 - .250*i
    fig.text(.027,top+.042,'ABC'[i],fontsize=17,fontweight='bold',va='center')
    fig.text(.080,top+.047,title,fontsize=13,fontweight='bold',va='center')
    fig.text(.080,top+.020,subtitle,fontsize=9.5,va='center',color='#232b35')
    a = fig.add_axes([.217, top-.184, .730, .184])
    matrix = np.array([[float(lut[model,r,c]['rho']) for c,_ in cols] for r,_ in rows])
    im = a.pcolormesh(np.arange(14)-.5,np.arange(10)-.5,matrix, cmap=cmap,
                      norm=TwoSlopeNorm(vmin=-.5,vcenter=0,vmax=.5),shading='flat',
                      edgecolors='#d7dce0',linewidth=.26,rasterized=False)
    a.invert_yaxis()
    a.set_yticks(np.arange(9),[t for _,t in rows],fontsize=9.5,fontweight='bold')
    a.set_xticks(np.arange(13))
    if i==2:
        a.set_xticklabels([t for _,t in cols],rotation=44,ha='right',rotation_mode='anchor',
                          fontsize=9.3,fontweight='bold')
    else:
        a.set_xticklabels([])
    a.tick_params(length=0,pad=3)
    a.spines[['left','right','top','bottom']].set_visible(False)
    a.axhline(.5,color='#536473',lw=.8)
    for boundary in (5.5,9.5): a.axvline(boundary,color='#536473',lw=.65)

ax = fig.add_axes([.340,.034,.380,.016]); ax.set_frame_on(False)
cbar = fig.colorbar(im,cax=ax,orientation='horizontal',ticks=[-.5,-.25,0,.25,.5],
                   format=matplotlib.ticker.FuncFormatter(lambda n,_: f'{n:g}'.replace('-','−')))
cbar.ax.tick_params(labelsize=9,pad=2,length=2.5)
cbar.outline.set_visible(False)
cbar.solids.set_rasterized(False)
fig.text(.327,.042,'Pooled Spearman ρ',ha='right',va='center',fontsize=9.5,fontweight='bold')
fig.text(.747,.042,'No pooled BH q < 0.05',ha='left',va='center',fontsize=9, fontweight='bold')

out = root/'manuscript/data/FigureS10_tme_print.pdf'
fig.savefig(out,metadata={'Title':'Supplementary Figure S10. Pooled HSP and marker score correlations'})
if args.preview: fig.savefig(args.preview,dpi=175)
print(out)
