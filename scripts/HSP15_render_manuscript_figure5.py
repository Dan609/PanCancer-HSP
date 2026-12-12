#!/usr/bin/env python3
"""Render manuscript Figure 5, from saved aggregate TSVs only.
Run: python scripts/HSP15_render_manuscript_figure5.py [--preview /path/to/preview.png]
Requires matplotlib and numpy. No statistical models are fitted.
"""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.ticker import MaxNLocator
import numpy as np

root = Path(__file__).resolve().parents[1]
cli = argparse.ArgumentParser(description=__doc__)
cli.add_argument('--output', type=Path, default=root/'manuscript/data/Figure5_compact.pdf')
cli.add_argument('--preview', type=Path)
args = cli.parse_args()

def read(name):
    with (root/'manuscript/tables'/f'{name}.tsv').open(newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))

def vals(rows, key):
    return np.array([float(r[key]) for r in rows])

def cohort(s):
    return s.removeprefix('TCGA-')

plt.rcParams.update({'font.family':'DejaVu Sans', 'font.size':8, 'axes.labelsize':8,
                     'xtick.labelsize':7.8, 'ytick.labelsize':7.8, 'axes.linewidth':.55,
                     'pdf.fonttype':42, 'xtick.major.size':2.5, 'ytick.major.size':2.5})
fig = plt.figure(figsize=(6.75, 7.5), facecolor='white')
blue, red, dark, grey = '#2563a5', '#ad3346', '#232b35', '#8390a0'
cmap = LinearSegmentedColormap.from_list('div', [blue, '#f9fafb', red]); cmap.set_bad('#e9edf2')

def axis(rect):
    a = fig.add_axes(rect)
    for s in ('top','right'):
        a.spines[s].set_visible(False)
    a.tick_params(pad=2)
    return a

def tag(letter, title, x, y):
    fig.text(x, y, letter, fontsize=15, fontweight='bold', ha='left', va='center')
    fig.text(x+.036, y, title, fontsize=8.5, fontweight='bold', ha='left', va='center')

def forest(a, y, x, lo, hi, colors, null=0, markers=None):
    a.axvline(null, color=grey, lw=.65, ls='--', zorder=0)
    a.hlines(y, lo, hi, color=colors, lw=.85)
    if markers is None:
        a.scatter(x, y, s=12, c=colors, zorder=3, linewidths=0)
    else:
        for mask, shape in markers:
            a.scatter(x[mask], y[mask], s=13, c=np.asarray(colors)[mask], marker=shape, zorder=3, linewidths=0)
    a.spines['left'].set_visible(False)
    a.tick_params(axis='y', length=0)

cb = read('HSP11_cohort_connectivity'); pooled, = read('HSP11_pooled_connectivity')
assert len(cb)==12
# A: exactly the saved point estimates and confidence intervals.
tag('A','Mean family-edge shift', .025,.975)
a=axis([.166,.770,.282,.178]); rows=cb+[pooled]; y=np.arange(len(rows))[::-1]
forest(a,y,vals(rows,'delta_z'),vals(rows,'lo'),vals(rows,'hi'),[dark]*len(cb)+[red]);
a.set_yticks(y,[cohort(r['project']) for r in cb]+['Pooled']); a.set_ylim(-.6,len(rows)-.4)
a.xaxis.set_major_locator(MaxNLocator(4)); a.set_xlabel('Tumor − adjacent (Fisher z)',labelpad=2)
# B: preserve one tile per unordered family pair and BH markers.
tag('B','Pooled family-edge shifts',.505,.975)
a=axis([.598,.772,.248,.177]); edges=read('HSP11_pooled_edges');
assert len(edges)==28
fam=list(dict.fromkeys([e['family1'] for e in edges]+[e['family2'] for e in edges])); short={'Co_chaperone':'Co-chap.', 'HSPD_HSPE':'HSPD/E'}
mat=np.full((8,8),np.nan)
for e in edges:
    mat[fam.index(e['family2']),fam.index(e['family1'])]=float(e['delta_z'])
lim=max(abs(vals(edges,'delta_z')))
im=a.pcolormesh(np.arange(9)-.5,np.arange(9)-.5,np.ma.masked_invalid(mat),cmap=cmap,norm=TwoSlopeNorm(0,-lim,lim),shading='flat',rasterized=False)
a.invert_yaxis()
for e in edges:
    if float(e['q'])<.05: a.plot(fam.index(e['family1']),fam.index(e['family2']),'k.',ms=4)
a.set_xticks(range(8),[short.get(k,k) for k in fam],rotation=48,ha='right',rotation_mode='anchor',fontsize=7.4)
a.set_yticks(range(8),[short.get(k,k) for k in fam],fontsize=7.4); a.tick_params(length=0)
c=fig.colorbar(im,cax=fig.add_axes([.866,.780,.013,.160]),ticks=[-.4,0,.4]); c.solids.set_rasterized(False); c.set_label('Δ Fisher z',labelpad=2); c.ax.tick_params(labelsize=7.4,pad=1)
# C: average the displayed cohort fractions for the descriptive overlay only.
tag('C','Positive-edge graph',.025,.683)
a=axis([.082,.515,.214,.135]); topo=read('HSP11_threshold_components')
for t, color in [('Adjacent',blue),('Tumor',red)]:
    r=[d for d in topo if d['condition']==t]; x=sorted(set(vals(r,'threshold')))
    yy=[]
    for proj in sorted({d['project'] for d in r}):
        v=sorted((float(d['threshold']),float(d['fraction'])) for d in r if d['project']==proj)
        assert [p for p,_ in v]==x
        yy.append([f for _,f in v]); a.plot(x,yy[-1],color=color,alpha=.18,lw=.55)
    a.plot(x,np.mean(yy,axis=0),'.-',color=color,lw=1.1,ms=3,label=t)
a.set(xticks=[.2,.4,.6,.8],yticks=[.25,.5,.75,1],ylim=(.07,1.06),xlabel='Spearman cutoff',ylabel='Largest component / 8')
a.legend(frameon=False,fontsize=7.4,loc='upper right',handlelength=1,borderpad=.1,labelspacing=.18)
# D/E: point labels use fixed, local offsets, never moved data points.
tag('D','HSP score vs. network',.345,.683)
a=axis([.420,.515,.225,.135]);
D={'BRCA':(-4,4),'LIHC':(3,-1),'LUSC':(-4,-7),'HNSC':(-3,-2),'KIRC':(-4,4),'KIRP':(5,-7),'PRAD':(-5,-2),'STAD':(1,8),'LUAD':(3,5),'KICH':(3,4),'COAD':(3,1),'THCA':(4,-1)}
a.axvline(0,color=grey,lw=.55,ls=':'); a.axhline(0,color=grey,lw=.55,ls=':')
a.set(xlabel='Mean HSP rank shift',ylabel='Mean edge shift',xlim=(-.030,.035),ylim=(-.335,.125),xticks=[-.02,0,.02],yticks=[-.3,-.2,-.1,0,.1]);
tag('E','Purity sensitivity',.685,.683)
b=axis([.769,.515,.211,.135]); b.plot([-.32,.15],[-.32,.15],ls='--',lw=.6,color=grey)
b.set(xlabel='Before CPE adjustment',ylabel='After CPE adjustment',xlim=(-.33,.15),ylim=(-.34,.16),xticks=[-.3,-.15,0,.15],yticks=[-.3,-.15,0,.15]);
E={'BRCA':(3,1),'LIHC':(-4,-2),'LUSC':(3,1),'HNSC':(-4,1),'KICH':(3,3),'COAD':(3,2)}
# Label the dense central cluster with leaders and keep each marker at its saved coordinate.
E_callouts={'PRAD':(.37,.91),'STAD':(.30,.76),'KIRC':(.23,.61),
            'THCA':(.76,.35),'LUAD':(.84,.48),'KIRP':(.93,.62)}
for ax,xk,yk,offsets in [(a,'HSP_delta','delta_z',D),(b,'delta_CPE_subset','delta_CPE_adjusted',E)]:
    for r in cb:
        if r[yk]=='NA' or r[xk]=='NA': continue
        x,y=float(r[xk]),float(r[yk]); n=cohort(r['project']); dx,dy=offsets.get(n,(4,2))
        ax.plot(x,y,'o',color=blue,ms=3)
        if ax is b and n in E_callouts:
            ax.annotate(n,(x,y),xytext=E_callouts[n],textcoords='axes fraction',fontsize=7.2,
                        ha='center',va='center',arrowprops={'arrowstyle':'-','lw':.45,'color':grey,'shrinkA':1.5,'shrinkB':1.5})
        else:
            ax.annotate(n,(x,y),xytext=(dx,dy),textcoords='offset points',fontsize=7.2,ha='right' if dx<0 else 'left',va='center')
# F: adjusted Cox forest with the original patient/event counts and pooled CI.
tag('F','Adjusted overall survival',.025,.454)
a=axis([.164,.271,.276,.158]); co=[r for r in read('HSP08_cox_score') if r['model']=='Adjusted']; mp,=[r for r in read('HSP08_pooled') if r['model']=='Adjusted'];
y=np.arange(len(co)+1)[::-1]; a.set_xscale('log')
forest(a,y,np.r_[vals(co,'HR'),float(mp['HR'])],np.r_[vals(co,'lo'),float(mp['HR_lo'])],np.r_[vals(co,'hi'),float(mp['HR_hi'])],[dark]*len(co)+[red],1)
a.set_yticks(y,[f"{r['cancer']} {r['n']}/{r['events']}" for r in co]+['Pooled']); a.set_ylim(-.6,len(y)-.4)
a.set_xticks([.75,1,1.25,1.5],['0.75','1','1.25','1.5']); a.minorticks_off(); a.set_xlabel('Hazard ratio per SD',labelpad=2)
# G: two saved RMST models aligned by cancer; filled/red symbols indicate BH q<.05.
tag('G','Five-year restricted mean survival',.49,.454)
r1=read('HSP09_rmst_by_cancer'); r2=read('HSP09_adjusted_by_cancer'); names=sorted({r['cancer'] for r in r1+r2}); bound=max(abs(float(r[k])) for r in r1+r2 for k in ('lo','hi'))
for left,label,rows in [(.56,'Unadjusted',r1),(.791,'Adjusted',r2)]:
    a=axis([left,.271,.190,.142]); y=np.array([names.index(r['cancer']) for r in rows]); sig=np.array([float(r['q'])<.05 for r in rows]); forest(a,y,vals(rows,'delta'),vals(rows,'lo'),vals(rows,'hi'),[red if s else dark for s in sig],markers=[(sig,'D'),(~sig,'o')]); a.set_title(label,fontsize=7.8,pad=2)
    a.set(yticks=range(len(names)),ylim=(len(names)-.5,-.5),xlim=(-bound*1.04,bound*1.04),xticks=[-1,0,1]); a.set_yticklabels(names if left<.7 else ['']*len(names));
fig.text(.767,.237,'High − low (years)',fontsize=8,ha='center')
# H: show the same global-score cells with model x cohort on rows rather than facets.
tag('H','Global HSP and bulk marker scores',.025,.200)
a=axis([.244,.070,.648,.120]); t=[r for r in read('HSP10_correlations_by_cancer') if r['HSP']=='HSP_family_balanced'];
models=['raw','raw_CPE_subset','CPE_adjusted']; projects=sorted(set(r['project'] for r in t)); markers=sorted(set(r['signature'] for r in t));
shortm={'B_cell':'B cell','CD8_T':'CD8 T','Endothelial':'Endoth.','IFNg_response':'IFNγ','Macrophage_TAM':'TAM','PD_axis':'PD axis','PP2A_core':'PP2A core','PP2A_regulatory':'PP2A reg.','Rho_GTPase_axis':'Rho','T_exhaustion':'T exhaust.'}
lookup={(r['model'],r['project'],r['signature']):r for r in t}; assert len(lookup)==len(t) and len(markers)==16 and len(projects)==3
ms=np.full((len(models)*len(projects),len(markers)),np.nan); sig=[]
for i,(m,p) in enumerate((m,p) for m in models for p in projects):
    for j,s in enumerate(markers):
        if (m,p,s) not in lookup: continue
        r=lookup[m,p,s]; ms[i,j]=float(r['rho']);
        if float(r['q'])<.05: sig.append((j,i))
im=a.pcolormesh(np.arange(ms.shape[1]+1)-.5,np.arange(ms.shape[0]+1)-.5,np.ma.masked_invalid(ms),cmap=cmap,vmin=-1,vmax=1,shading='flat',rasterized=False)
a.invert_yaxis()
if sig:
    xx,yy=zip(*sig); a.scatter(xx,yy,c='black',s=4,linewidths=0)
a.set_yticks(range(9),projects*3,fontsize=7.6); a.set_xticks(range(len(markers)),[shortm.get(s,s) for s in markers],rotation=47,ha='right',rotation_mode='anchor',fontsize=7.4); a.tick_params(length=0,pad=2)
for y in [2.5,5.5]: a.axhline(y,color='white',lw=1)
for y,text in zip([.170,.130,.090],['All tumors','CPE complete','CPE adjusted']): fig.text(.035,y,text,va='center',ha='left',fontsize=7.8)
c=fig.colorbar(im,cax=fig.add_axes([.907,.073,.013,.103]),ticks=[-1,0,1]); c.solids.set_rasterized(False); c.set_label('Spearman ρ',labelpad=2); c.ax.tick_params(labelsize=7.5,pad=1)

args.output.parent.mkdir(parents=True,exist_ok=True)
fig.savefig(args.output,metadata={'Title':'Figure 5. Chaperone-family coexpression and separate exploratory associations'})
if args.preview: fig.savefig(args.preview,dpi=190)
print(args.output)
