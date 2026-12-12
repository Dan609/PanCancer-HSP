#!/usr/bin/env python3
"""Render compact manuscript Figures 1–4 from saved aggregate TSVs; no model fitting.
Requires numpy and matplotlib. Run from any directory; optional --preview-dir PATH.
"""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import numpy as np

root=Path(__file__).resolve().parents[1]
cli=argparse.ArgumentParser(description=__doc__)
cli.add_argument('--preview-dir',type=Path)
opts=cli.parse_args()
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.labelsize':8,
                     'xtick.labelsize':7.8,'ytick.labelsize':7.8,'axes.linewidth':.55,
                     'pdf.fonttype':42,'xtick.major.size':2.5,'ytick.major.size':2.5})
blue,red,dark,grey='#2563a5','#ad3346','#232b35','#8390a0'
light='#d8dbe0'
cmap=LinearSegmentedColormap.from_list('div',[blue,'#f9fafb',red]); cmap.set_bad(light)
scores=['HSP_family_balanced','HSF1_curated','ER_UPR_Hallmark']
score_names=['HSP','HSF1 response','ER/UPR']
colors=dict(zip(scores,[blue,dark,red]))
pair='HSP_Paired_TCGA/'
pilot='HSP_GTEx_THCA_LIHC/'
ext='HSP_GTEx_Extension/'
external=['tumor_vs_GTEx','adjacent_vs_GTEx']
bridge=['tumor_vs_adjacent_paired_Toil','tumor_matched_subset_vs_GTEx']

def read(name):
    with (root/'manuscript/tables'/f'{name}.tsv').open(newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))

def v(r,k):
    s=r.get(k,'NA')
    return float(s) if s not in ('NA','') else np.nan

def cc(k): return k.removeprefix('TCGA-')

def name(k):
    return {'COAD_Sigmoid':'COAD sigmoid','COAD_Transverse':'COAD transverse',
            'GBM_Cortex':'GBM cortex','GBM_BA9':'GBM BA9','LGG_Cortex':'LGG cortex'}.get(k,cc(k))

def axis(rect):
    a=fig.add_axes(rect)
    a.spines[['top','right']].set_visible(False); a.tick_params(pad=2)
    return a

def tag(letter,title,x,y):
    fig.text(x,y,letter,fontsize=15,fontweight='bold',ha='left',va='center')
    fig.text(x+.036,y,title,fontsize=8.5,fontweight='bold',ha='left',va='center')

def legend(x,y,items,ncol):
    handles=[Line2D([],[],color=c,marker=m,markerfacecolor=c if fill else 'white',
                    markersize=4,linestyle='None',label=l) for l,c,m,fill in items]
    fig.legend(handles=handles,loc='center left',bbox_to_anchor=(x,y),ncol=ncol,
               frameon=False,fontsize=7.4,handletextpad=.28,columnspacing=.75,borderaxespad=0)

def ycat(a,names,labels):
    a.set(ylim=(len(names)-.48,-.52),yticks=np.arange(len(names)))
    a.set_yticklabels(labels); a.tick_params(axis='y',length=0)
    a.spines['left'].set_visible(False)
    for y in range(len(names)):
        if y%2==0: a.axhspan(y-.48,y+.48,color='#f1f4f8',lw=0,zorder=0)

def forest(a,rows,names,key,est,lo,hi,condition=None,levels=None,q=None,ylabs=None,limits=None):
    pos={k:i for i,k in enumerate(names)}
    ycat(a,names,[name(k) for k in names] if ylabs is None else ylabs)
    a.axvline(0,color=grey,lw=.65,ls='--',zorder=1)
    for r in rows:
        if r[key] not in pos or not np.isfinite(v(r,est)): continue
        y=pos[r[key]]; c=dark; m='o'; fill=True
        if condition:
            i=levels.index(r[condition]); y+=(-.16,.16)[i]; c=(blue,red)[i]
        if q:
            f=v(r,q); fill=np.isfinite(f) and f<.05
            if not np.isfinite(f): m='^'
        if np.isfinite(v(r,lo)) and np.isfinite(v(r,hi)):
            a.hlines(y,v(r,lo),v(r,hi),color=c,lw=.75,zorder=2)
        a.plot(v(r,est),y,marker=m,ms=3,mec=c,mfc=c if fill else 'white',mew=.65,zorder=3)
    if limits: a.set_xlim(limits)
    a.xaxis.set_major_locator(MaxNLocator(4))

def triples(rows,names,rect,est,lo,hi,condition=None,levels=None,q=None,labels=None):
    x,y,w,h=rect; gap=.022; ww=(w-2*gap)/3
    bound=max(abs(v(r,k)) for r in rows for k in (lo,hi) if np.isfinite(v(r,k)))
    for i,(score,s) in enumerate(zip(scores,score_names)):
        a=axis([x+i*(ww+gap),y,ww,h]); a.set_title(s,fontsize=8.4,pad=3,fontweight='bold')
        forest(a,[r for r in rows if r['score']==score],names,'project',est,lo,hi,
               condition,levels,q, (labels or [name(k) for k in names]) if i==0 else ['']*len(names),(-1.04*bound,1.04*bound))

def save(n):
    target=root/'manuscript/data'/f'Figure{n}_compact.pdf'
    fig.savefig(target,metadata={'Title':f'Manuscript Figure {n} — compact panels'})
    if opts.preview_dir:
        opts.preview_dir.mkdir(parents=True,exist_ok=True)
        fig.savefig(opts.preview_dir/f'Figure{n}_preview.png',dpi=175)
    plt.close(fig); print(target)

def canvas(): return plt.figure(figsize=(6.75,7.5),facecolor='white')

def img(a,mat,lim,aspect='auto'):
    return a.pcolormesh(np.arange(mat.shape[1]+1)-.5,np.arange(mat.shape[0]+1)-.5,
                        np.ma.masked_invalid(mat),cmap=cmap,vmin=-lim,vmax=lim,shading='flat',
                        edgecolors='none',rasterized=False)

def heat_axes(a,x,y,rot=0):
    a.set_xticks(range(len(x)),x,rotation=rot,ha='right' if rot else 'center',rotation_mode='anchor')
    a.set_yticks(range(len(y)),y); a.invert_yaxis(); a.tick_params(length=0)
    a.spines[['left','bottom']].set_visible(False)

def cb(im,rect,ticks,label):
    c=fig.colorbar(im,cax=fig.add_axes(rect),ticks=ticks); c.solids.set_rasterized(False)
    c.ax.tick_params(labelsize=7.4,pad=1); c.set_label(label,labelpad=2)

inv=read(pair+'tcga_paired_cohort_inventory')
test=read(pair+'tcga_score_paired_tests'); sens=read(pair+'tcga_score_sensitivity')
by_tier={r['project']:r['tier'] for r in test}
order=sorted((r['project'] for r in inv if r['project'] in by_tier),key=lambda p:(by_tier[p]!='primary',p))
primary=[p for p in order if by_tier[p]=='primary']
assert len(primary)==15 and len(order)==17 and len(test)==51

# FIGURE 1: cohort inventory, paired effects and promoted score sensitivity.
fig=canvas(); tag('A','Matched TCGA case inventory',.025,.974)
a=axis([.105,.751,.86,.164]); rows=sorted([r for r in inv if v(r,'candidate_pairs')>0],key=lambda r:(-v(r,'unambiguous_pairs'),r['project']))
y=np.arange(len(rows)); bottom=np.zeros(len(rows))
for status,c in [('primary',blue),('exploratory',red),('below',grey),('ambiguous','#b99371')]:
    count=np.array([v(r,'ambiguous_pairs') if status=='ambiguous' else v(r,'unambiguous_pairs') if by_tier.get(r['project'],'below')==status else 0 for r in rows])
    a.bar(y,count,width=.72,bottom=bottom,color=c,lw=0); bottom+=count
for j,n in enumerate(bottom): a.text(j,n+2.0,str(int(n)),ha='center',va='bottom',fontsize=7.2)
a.set(ylim=(0,max(bottom)*1.16),ylabel='Candidate cases',xlim=(-.6,len(y)-.4)); a.set_xticks(y,[cc(r['project']) for r in rows],rotation=48,ha='right',rotation_mode='anchor',fontsize=7.3)
legend(.105,.935,[('Primary',blue,'s',True),('Exploratory',red,'s',True),('Below cutoff',grey,'s',True),('Ambiguous','#b99371','s',True)],4)
fig.text(.105,.692,f'{len(inv)} projects indexed; {len(inv)-len(rows)} with no candidate pairs omitted.',fontsize=7.4)
tag('B','Paired score effects',.025,.652)
triples(test,order,[.117,.378,.851,.237],'mean_paired_delta','CI95_low','CI95_high',q='FDR_score_primary_pan')
fig.text(.57,.337,'Tumor − adjacent (rank units)',ha='center',fontsize=8)
legend(.103,.311,[('BH q < 0.05',dark,'o',True),('Not significant',dark,'o',False),('Exploratory',dark,'^',False)],3)
tag('C','Leave-one-pair-out sensitivity',.025,.274)
bound=1.05*max(abs(v(r,k)) for r in sens for k in ('LOO_min_mean','LOO_max_mean') if np.isfinite(v(r,k)))
for i,(score,title) in enumerate(zip(scores,score_names)):
    a=axis([.117+i*.291,.071,.269,.168]); rr=[r for r in sens if r['score']==score and r['project'] in order]
    zz={r['project']:r for r in rr}; ycat(a,order,[cc(k) for k in order] if i==0 else ['']*len(order))
    # One row per cohort, interval and mean from the saved sensitivity output.
    a.axvline(0,color=grey,lw=.65,ls='--'); a.set_title(title,fontsize=8.1,pad=2)
    for j,p in enumerate(order):
        r=zz[p]; c=blue if r['LOO_sign_stable']=='TRUE' else red
        a.hlines(j,v(r,'LOO_min_mean'),v(r,'LOO_max_mean'),color=c,lw=1); a.plot(v(r,'mean_delta'),j,'.',color=c,ms=2.5)
    if i==0: a.set_yticklabels([cc(k) for k in order],fontsize=7.1)
    a.set_xlim(-bound,bound); a.xaxis.set_major_locator(MaxNLocator(4))
fig.text(.57,.014,'Tumor − adjacent (rank units)  •  red: sign changes on omission',ha='center',fontsize=7.5)
save(1)

# FIGURE 2: all gene effects, breadth and the promoted family effect heatmap.
fig=canvas(); tag('A','Paired panel-wide expression shifts',.025,.974)
de=[r for r in read(pair+'tcga_de_HSP') if r['project'] in order]
assert sum(r['tested']=='TRUE' for r in de if r['project'] in primary)==1488
idx={r['ensembl_id']:(r['family'],r['symbol']) for r in de}; genes=sorted(idx,key=idx.get); assert len(genes)==108
lookup={(r['project'],r['ensembl_id']):r for r in de}; assert len(lookup)==108*17
mat=np.array([[v(lookup[p,g],'logFC') if lookup[p,g]['tested']=='TRUE' else np.nan for g in genes] for p in order]);
a=axis([.106,.664,.813,.265]); im=img(a,mat,2)
heat_axes(a,[],[cc(k) for k in order]); a.axhline(14.5,lw=.8,color=dark)
for i,p in enumerate(order):
    if p in primary:
        hit=[j for j,g in enumerate(genes) if v(lookup[p,g],'FDR_HSP_primary_pan')<.05]
        a.scatter(hit,np.full(len(hit),i),s=1.9,c='black',lw=0)
fam_names=[]; centers=[]
for f in dict.fromkeys(idx[g][0] for g in genes):
    js=[i for i,g in enumerate(genes) if idx[g][0]==f]; centers.append(np.mean(js)); fam_names.append({'Co_chaperone':'Co-chap.','HSPD_HSPE':'HSPD/E'}.get(f,f));
    if js[-1]<len(genes)-1: a.axvline(js[-1]+.5,color='white',lw=.7)
a.set_xticks(centers,fam_names,rotation=43,ha='right',rotation_mode='anchor',fontsize=7.5)
cb(im,[.936,.676,.011,.237],[-2,0,2],'log₂ fold change')

tag('B','Gene breadth across cohorts',.025,.553); tag('C','Family median effects',.544,.553)
a=axis([.104,.271,.384,.238]); summary=[r for r in read('HSP07_T5_gene_summary') if v(r,'n_tested')>0];
catc={'broad_down':blue,'broad_up':red,'context_dependent':'#9b527c','restricted':grey,'no_discovery':'#c2c9d0'}
a.axhline(0,color=grey,lw=.65);a.axvline(0,color=grey,lw=.65,ls='--')
for r in summary:
    x,y=v(r,'median_log2FC'),v(r,'n_up')-v(r,'n_down'); category=r['category']
    a.scatter(x,y,c=catc.get(category,grey),s=7+v(r,'n_tested')*.77,alpha=.76,lw=0)
call={'HSPB6':(.20,.055),'HSPB7':(.29,.18),'DNAJB4':(.63,.245)}
for r in summary:
    if r['symbol'] in call:
        a.annotate(r['symbol'],(v(r,'median_log2FC'),v(r,'n_up')-v(r,'n_down')),xytext=call[r['symbol']],textcoords='axes fraction',fontsize=7.6,arrowprops={'arrowstyle':'-','color':grey,'lw':.5})
a.set(xlabel='Median paired log₂ fold change',ylabel='Qualifying up − down calls');
legend(.098,.204,[('Broad down',blue,'o',True),('Context-dependent','#9b527c','o',True),('Restricted',grey,'o',True),('No qualifying call','#c2c9d0','o',True)],2); a.xaxis.set_major_locator(MaxNLocator(5)); a.yaxis.set_major_locator(MaxNLocator(5))
famtab=read('HSP05_family_effects'); ftypes=sorted({r['family'] for r in famtab}); lk={(r['project'],r['family']):r for r in famtab};
b=axis([.602,.271,.309,.238]); mm=np.array([[v(lk.get((p,f),{}),'median_log2FC') for f in ftypes] for p in order]); im=img(b,mm,2)
heat_axes(b,[{'Co_chaperone':'Co-chap.','HSPD_HSPE':'HSPD/E'}.get(f,f) for f in ftypes],[cc(k) for k in order],54); b.axhline(14.5,color=dark,lw=.8)
for i,p in enumerate(order):
    for j,f in enumerate(ftypes):
        if lk.get((p,f),{}).get('dot')=='TRUE': b.plot(j,i,'k.',ms=3)
cb(im,[.932,.278,.011,.222],[-2,0,2],'Median log₂ fold change')

tag('D','Selected transcripts across primary cohorts',.025,.164)
selected=['HSPA6','HSPA1A','HSPA5','HSP90AB1','HSPB1','HSPB6','HSPB7','DNAJB4']; chosen={(r['symbol'],cc(r['project'])):r for r in read('HSP12_selected_transcripts')}
a=axis([.151,.059,.766,.090]); mm=np.array([[v(chosen.get((g,cc(p)),{}),'logFC') for p in primary] for g in selected]); im=img(a,mm,2); heat_axes(a,[cc(p) for p in primary],selected,35)
a.set_yticklabels(selected,fontsize=7)
for i,g in enumerate(selected):
    for j,p in enumerate(primary):
        r=chosen.get((g,cc(p)),{});
        if r.get('direction') in ('Up','Down'): a.plot(j,i,'k.',ms=3)
cb(im,[.935,.061,.011,.086],[-2,0,2],'log₂ FC'); save(2)

# FIGURE 3: external foresters, promoted control inventory and sex sensitivity.
fig=canvas(); tag('A','TCGA versus external GTEx references',.025,.974)
ps=read(pilot+'toil_hsp_score_contrasts'); es=read(ext+'toil_hsp_score_contrasts');
projects=['THCA','LIHC']+sorted({r['project'] for r in es}); assert len(projects)==14
rr=[r for r in ps+es if r['contrast'] in external]; labs=[name(p) for p in projects];
triples(rr,projects,[.225,.530,.742,.362],'effect','CI95_low','CI95_high','contrast',external,'FDR_external',labs)
for a in fig.axes: a.axhline(1.5,color=grey,lw=.85)
fig.text(.60,.493,'TCGA group − GTEx (rank units)',ha='center')
legend(.215,.931,[('Tumor',blue,'o',True),('Adjacent',red,'o',True),('Open: BH q ≥ 0.05',dark,'o',False)],3)
tag('B','Toil sample inventory',.025,.448)
qcr={r['project']:r for r in read(pilot+'toil_hsp_qc')+read(ext+'toil_hsp_qc')};
a=axis([.207,.061,.251,.343]); keys=['n_tumor','n_adjacent','n_GTEx','n_pairs'];
mm=np.array([[v(qcr[p],key) for key in keys] for p in projects]);
a.pcolormesh(np.arange(5)-.5,np.arange(len(projects)+1)-.5,np.log1p(mm),cmap='Blues',vmin=0,vmax=np.log1p(mm.max())*1.30,edgecolors='white',linewidth=.45,rasterized=False)
heat_axes(a,['Tumor','Adjacent','GTEx','Pairs'],labs,45); a.axhline(1.5,color=grey,lw=.85)
for i in range(len(projects)):
    for j in range(4): a.text(j,i,f'{mm[i,j]:.0f}',fontsize=7.4,ha='center',va='center')

tag('C','Pilot: sex-standardization sensitivity',.504,.448)
a=axis([.597,.139,.367,.259]); sr=read(pilot+'toil_score_sex_sensitivity'); lu={(r['project'],r['contrast'],r['score']):r for r in ps};
lo,hi=-.038,.025
xy=[(v(lu[(r['project'],r['contrast'],r['score'])],'effect'),v(r,'effect_sex_standardized')) for r in sr]; lo=min(lo,min(min(p) for p in xy)-.002);hi=max(hi,max(max(p) for p in xy)+.002)
a.plot([lo,hi],[lo,hi],ls='--',lw=.65,c=grey);a.axhline(0,lw=.5,c=grey,ls=':');a.axvline(0,lw=.5,c=grey,ls=':')
for r,(x,y) in zip(sr,xy):
    a.scatter(x,y,marker='o' if r['project']=='THCA' else 's',s=19,facecolor=colors[r['score']] if r['contrast']==external[0] else 'white',edgecolor=colors[r['score']],lw=.8,zorder=3)
a.set(xlim=(lo,hi),ylim=(lo,hi),xlabel='Original contrast (rank units)',ylabel='Sex-standardized contrast'); a.xaxis.set_major_locator(MaxNLocator(4)); a.yaxis.set_major_locator(MaxNLocator(4))
legend(.515,.071,[('HSP',blue,'o',True),('HSF1',dark,'o',True),('ER/UPR',red,'o',True)],3)
fig.text(.516,.032,'Circle: THCA; square: LIHC. Filled: tumor; open: adjacent.',fontsize=7.3)
save(3)

# FIGURE 4: matched-tumor reference contrasts, high-purity effects and promoted concordance.
fig=canvas(); tag('A','Same tumors, different non-tumor comparators',.025,.974)
rr=[r for r in ps+es if r['contrast'] in bridge]; projects=sorted({r['project'] for r in rr}); assert len(projects)==10
triples(rr,projects,[.222,.587,.744,.305],'effect','CI95_low','CI95_high','contrast',bridge)
fig.text(.59,.548,'Mean rank-score difference',ha='center');legend(.209,.930,[('Tumor − paired adjacent',blue,'o',True),('Same tumors − GTEx',red,'o',True)],2)

tag('B','Paired effects in high-purity tumors',.025,.498)
a=axis([.104,.089,.412,.364]); pur=read('HSP06_purity_sensitivity'); pur=sorted(pur,key=lambda r:v(r,'delta_all')); ycat(a,pur,[cc(r['project']) for r in pur]);
a.axvline(0,color=grey,lw=.65,ls='--')
for j,r in enumerate(pur):
    a.plot(v(r,'delta_all'),j-.13,'o',c=grey,ms=3)
    if np.isfinite(v(r,'delta_high')):
        a.hlines(j+.13,v(r,'lo'),v(r,'hi'),color=blue,lw=.8); a.plot(v(r,'delta_high'),j+.13,'o',c=blue,ms=3)
a.set_xlabel('Tumor − adjacent HSP rank shift'); a.xaxis.set_major_locator(MaxNLocator(4))
legend(.084,.026,[('All pairs',grey,'o',True),('Tumor CPE ≥ 0.8',blue,'o',True)],2)

tag('C','Gene-level reference concordance',.547,.498)
a=axis([.609,.089,.351,.364]); conc=sorted(read('HSP06_control_concordance'),key=lambda r:v(r,'fraction_same_sign')); assert len(conc)==10
# Two aligned columns avoid overlapping names and leader lines for nearly coincident points.
ycat(a,conc,['']*len(conc)); a.set_xlim(0,1); a.set_xticks([]); a.spines['bottom'].set_visible(False)
for j,r in enumerate(conc):
    a.text(.0,j,name(r['project']),va='center',fontsize=7.6)
    a.text(.66,j,f"{100*v(r,'fraction_same_sign'):.1f}%",va='center',ha='center',color=blue,fontsize=8)
    a.text(.93,j,f"{v(r,'spearman'):.2f}",va='center',ha='center',color=dark,fontsize=8)
a.text(.66,1.015,'Same sign',transform=a.transAxes,ha='center',fontweight='bold',fontsize=7.6)
a.text(.93,1.015,'ρ',transform=a.transAxes,ha='center',fontweight='bold',fontsize=8.1)
fig.text(.607,.035,'Paired vs. matched-subset GTEx effects',fontsize=7.6)
save(4)
