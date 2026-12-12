#!/usr/bin/env python3
"""Compose Supplement Figure S8 from saved HSP08/HSP09 aggregate tables only."""
import argparse
import csv
import math
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FormatStrFormatter, NullLocator

root = Path(__file__).resolve().parents[1]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--preview', type=Path)
args = parser.parse_args()
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.labelsize':8,
                     'xtick.labelsize':7.6,'ytick.labelsize':7.8,'axes.linewidth':.55,
                     'pdf.fonttype':42,'xtick.major.size':2.5})
blue, red, dark, grey = '#2563a5', '#ad3346', '#232b35', '#8390a0'
fig = plt.figure(figsize=(6.75,7.5),facecolor='white')

def load(name):
    with (root/'manuscript/tables'/f'{name}.tsv').open(newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))

def vals(r, keys, fun=float):
    x, lo, hi = (fun(r[k]) for k in keys)
    assert lo <= x <= hi
    return x, lo, hi

def exp(x): return math.exp(float(x))

def panel(letter, title, rect, labs, *, ticks, lim, xlabel, log=True):
    x,y,w,h = rect
    tx = .025 if x<.5 else .535
    fig.text(tx,y+h+.041,letter,fontsize=15,fontweight='bold',va='center')
    fig.text(tx+.036,y+h+.041,title,fontsize=8.5,fontweight='bold',va='center')
    a = fig.add_axes(rect)
    a.spines[['top','right','left']].set_visible(False)
    for j in range(len(labs)):
        if j%2==0: a.axhspan(j-.48,j+.48,color='#f1f4f8',lw=0)
    if log: a.set_xscale('log')
    a.set(ylim=(len(labs)-.49,-.51),xlim=lim,xlabel=xlabel)
    a.set_yticks(range(len(labs)),labs)
    a.xaxis.set_major_locator(FixedLocator(ticks))
    a.xaxis.set_major_formatter(FormatStrFormatter('%g'))
    a.xaxis.set_minor_locator(NullLocator())
    a.tick_params(axis='y',length=0,pad=3)
    a.tick_params(axis='x',pad=2)
    a.xaxis.labelpad=2
    a.axvline(1 if log else 0,color=grey,lw=.65,ls='--')
    return a

def point(a, y, triple, color=dark, marker='o', filled=True):
    x, lo, hi = triple
    assert a.get_xlim()[0]<=lo<=hi<=a.get_xlim()[1], triple
    a.hlines(y,lo,hi,color=color,lw=.8,zorder=2)
    a.plot(x,y,marker=marker,mfc=color if filled else 'white',mec=color,mew=.65,ms=3.3,zorder=3)

def legend(a, labels, colors):
    a.legend([Line2D([],[],color=c,marker='o',ms=3.2,lw=.8) for c in colors], labels,
             bbox_to_anchor=(0,1.005),loc='lower left',ncol=2,frameon=False,
             fontsize=7.4,borderaxespad=0,handlelength=1.1,handletextpad=.3,columnspacing=.8)

hr=('HR','lo','hi'); meta=('estimate','lo','hi')
rows=sorted((r for r in load('HSP08_cox_score') if r['model']=='Univariable'),key=lambda r:r['cancer'])
pooled, = (r for r in load('HSP08_pooled') if r['model']=='Univariable')
assert len(rows)==int(pooled['k'])==10
labs=[f"{r['cancer']} {r['n']}/{r['events']}" for r in rows]+['Pooled (k=10)']
a = panel('A','Univariable overall survival',[.187,.668,.304,.265],labs,ticks=[.6,.8,1,1.25,1.6,2],lim=(.57,2.14),xlabel='Hazard ratio per HSP score SD')
for j,r in enumerate(rows): point(a,j,vals(r,hr))
point(a,len(rows),vals(pooled,('HR','HR_lo','HR_hi')),red,'D')

rows=load('HSP08_leave_one_out'); names=sorted({r['excluded'] for r in rows})
assert len(rows)==19 and len(names)==10
b = panel('B','Leave-one-cancer-out Cox estimates',[.625,.668,.342,.265],names,ticks=[.95,1,1.1,1.2,1.3],lim=(.925,1.315),xlabel='Pooled hazard ratio per HSP score SD')
for r in rows:
    i=r['model']=='Adjusted'
    point(b,names.index(r['excluded'])+(.17 if i else -.17),vals(r,meta,exp),red if i else blue)
legend(b,['Univariable','Adjusted'],[blue,red])

genes=sorted(load('HSP08_critical_pooled'),key=lambda r:r['symbol'])
assert len(genes)==21 and all(int(r['k'])>=5 for r in genes)
a = panel('C','Exploratory gene-specific Cox estimates',[.187,.065,.304,.499],
          [f"{r['symbol']} ({r['k']})" for r in genes],ticks=[.75,1,1.25,1.5],lim=(.63,1.61),xlabel='Hazard ratio per expression SD')
for j,r in enumerate(genes):
    hit=float(r['q'])<.05
    point(a,j,vals(r,meta,exp),red if hit else dark,'D' if hit else 'o',hit)

rows=load('HSP09_period_HR'); names=sorted({r['cancer'] for r in rows})
assert len(rows)==19 and len(names)==10
b = panel('D','Period-specific HSP associations',[.625,.300,.342,.264],names,ticks=[.5,.75,1,1.5,2,3],lim=(.34,3.2),xlabel='Hazard ratio per HSP score SD')
for r in rows:
    i=r['period']=='>2 years'; hit=float(r['q'])<.05
    point(b,names.index(r['cancer'])+(.17 if i else -.17),vals(r,hr),red if i else blue,filled=hit)
legend(b,['0–2 years','>2 years'],[blue,red])

rows=load('HSP09_pooled')
assert [r['model'] for r in rows]==['unadjusted','adjusted']
b = panel('E','Pooled five-year RMST',[.705,.065,.262,.133],
          [f"{r['model'].capitalize()} (k={r['k']})" for r in rows],
          ticks=[-.6,-.4,-.2,0,.2],lim=(-.64,.235),xlabel='High − low HSP (years)',log=False)
for j,r in enumerate(rows): point(b,j,vals(r,meta),[blue,red][j],marker='D')

target = root/'manuscript/data/FigureS8_survival_compact.pdf'
fig.savefig(target,metadata={'Title':'Supplementary Figure S8. Cox and RMST survival sensitivity'})
if args.preview: fig.savefig(args.preview,dpi=175)
print(target)
