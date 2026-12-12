#!/usr/bin/env python3
"""Print figures S1–S7 from archived tables; S9 from archived vector survival panels.
No statistical models are refit. Requires NumPy, Matplotlib, and PyMuPDF.
"""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import pymupdf as pdf

root=Path(__file__).resolve().parents[1]; base=root/'manuscript'; dest=base/'data'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9.2,'axes.labelsize':10,
 'axes.labelweight':'bold','axes.titleweight':'bold','xtick.labelsize':8.5,'ytick.labelsize':8.5,
 'axes.linewidth':.6,'pdf.fonttype':42,'xtick.major.size':2.5,'ytick.major.size':2.5})
blue,red,dark,grey='#2563a5','#ad3346','#232b35','#8390a0'
cmap=LinearSegmentedColormap.from_list('div',[blue,'#fbfaf8',red]); cmap.set_bad('#d5d9de')
score=['HSP_family_balanced','HSF1_curated','ER_UPR_Hallmark']; score_title=['Overall HSP','HSF1 response','ER / UPR']
pair='HSP_Paired_TCGA/'; pilot='HSP_GTEx_THCA_LIHC/'; ext='HSP_GTEx_Extension/'
external=['tumor_vs_GTEx','adjacent_vs_GTEx']; group=['GTEx','TCGA_adjacent','TCGA_tumor']; group_label=['GTEx','Adjacent','Tumor']
family={'Co_chaperone':'Co-chap.','HSPD_HSPE':'HSPD/E'}

def tab(s):
 with (base/'tables'/f'{s}.tsv').open(newline='') as f: return list(csv.DictReader(f,delimiter='\t'))
def n(r,k):
 try: return float(r[k])
 except (ValueError,KeyError): return np.nan
def nm(s): return s.removeprefix('TCGA-').replace('_',' ').replace('Sigmoid','sigmoid').replace('Transverse','transverse').replace('Cortex','cortex')
def fig(w=7.0,h=7.5): return plt.figure(figsize=(w,h),facecolor='white')
def ax(f,rect):
 a=f.add_axes(rect); a.spines[['top','right']].set_visible(False); a.tick_params(pad=2); return a

def tag(f,letter,title,x,y):
 f.text(x,y,letter,fontsize=16.5,weight='bold',va='center'); f.text(x+.037,y,title,fontsize=12,weight='bold',va='center')
def text(f,x,y,s,size=9,**kw): f.text(x,y,s,fontsize=size,**kw)
def yrows(a,labs,show=True):
 a.set_ylim(len(labs)-.5,-.5); a.set_yticks(range(len(labs)),labs if show else ['']*len(labs),fontweight='bold'); a.tick_params(axis='y',length=0); a.spines['left'].set_visible(False)
 for i in range(0,len(labs),2): a.axhspan(i-.49,i+.49,color='#f0f3f7',lw=0,zorder=0)
def save(f,i):
 out=dest/f'FigureS{i}_print.pdf'; f.savefig(out,metadata={'Title':f'Supplement Figure S{i}'}); plt.close(f); print(out)
def heat(a,m,lim):
 return a.pcolormesh(np.arange(m.shape[1]+1)-.5,np.arange(m.shape[0]+1)-.5,np.ma.masked_invalid(m),cmap=cmap,vmin=-lim,vmax=lim,shading='flat',rasterized=False)
def cb(f,im,rect,label,ticks):
 c=f.colorbar(im,cax=f.add_axes(rect),ticks=ticks,orientation='horizontal'); c.solids.set_rasterized(False); c.set_label(label); c.ax.tick_params(pad=1)
def whisk(a,x,y,lo,hi,c=dark,mark='o',filled=True):
 a.hlines(y,lo,hi,color=c,lw=.85,zorder=2); a.plot(x,y,mark,ms=3.8,mfc=c if filled else 'white',mec=c,mew=.65,zorder=3)

# S1: pairwise display arithmetic only, compared against saved aggregate means.
tests=tab(pair+'tcga_score_paired_tests'); sens=tab(pair+'tcga_score_sensitivity')
order=sorted({r['project'] for r in tests},key=lambda p:(next(r['tier'] for r in tests if r['project']==p)!='primary',p))
samples={(r['project'],r['case_id'],r['condition']):r for r in tab(pair+'tcga_score_samples')}
f=fig(); tag(f,'A','Changes within individual patients',.025,.967); tag(f,'B','Influence of omitting a single patient pair',.025,.490)
rng=np.random.default_rng(21); lim=.01+max(abs(n(r,s)-n(samples[(p,c,'normal')],s)) for (p,c,k),r in samples.items() if k=='tumor' for s in score)
for j,s in enumerate(score):
 x=.109+j*.290; a=ax(f,[x,.552,.265,.363]); b=ax(f,[x,.085,.265,.351]); rr={r['project']:r for r in sens if r['score']==s}
 for z,bound in [(a,lim),(b,.14)]:
  yrows(z,[nm(p) for p in order],j==0); z.axvline(0,color=grey,ls='--',lw=.65); z.set_xlim(-bound,bound); z.xaxis.set_major_locator(MaxNLocator(4)); z.set_title(score_title[j],fontsize=10,pad=2)
 for i,p in enumerate(order):
  d=np.array([n(r,s)-n(samples[(p,c,'normal')],s) for (pp,c,k),r in sorted(samples.items()) if p==pp and k=='tumor'])
  r=rr[p]; assert len(d)==int(r['n_pairs']) and abs(d.mean()-n(r,'mean_delta'))<1e-10
  a.boxplot([d],positions=[i],orientation='horizontal',widths=.52,showfliers=False,manage_ticks=False,patch_artist=True,boxprops={'fc':'white','ec':dark,'lw':.55},medianprops={'color':dark,'lw':.75},whiskerprops={'lw':.55},capprops={'lw':.55})
  a.scatter(d,i+rng.uniform(-.20,.20,len(d)),s=4,c=blue,alpha=.43,lw=0,zorder=3)
  q=n(r,'wilcoxon_q_primary_pan'); whisk(b,n(r,'mean_delta'),i,n(r,'LOO_min_mean'),n(r,'LOO_max_mean'),blue if r['LOO_sign_stable']=='TRUE' else red,'o' if np.isfinite(q) else '^',q<.05)
text(f,.54,.507,'Paired change: tumor − adjacent (rank units)',10,ha='center'); text(f,.54,.020,'Blue: sign retained   •   Red: sign changed   •   Filled: Wilcoxon BH q < 0.05   •   Triangle: exploratory',8.5,ha='center'); save(f,1)

# S2: pooled tissue means and contrasts shown side-by-side, then the family matrix.
f=fig(); tag(f,'A','Overall HSP score: tissue means and paired shifts',.025,.966); tag(f,'B','Median transcript changes by chaperone family',.025,.476)
means={(r['project'],r['condition']):r for r in tab('HSP05_group_means')}; rr={r['project']:r for r in tests if r['score']==score[0]}
a=ax(f,[.168,.549,.315,.354]); b=ax(f,[.590,.549,.366,.354]); yrows(a,[f"{nm(p)} ({rr[p]['n_pairs']})" for p in order]); yrows(b,order,False)
for i,p in enumerate(order):
 lo,hi=(n(means[p,k],'value') for k in ('normal','tumor')); a.hlines(i,min(lo,hi),max(lo,hi),color=grey,lw=.7); a.plot(lo,i,'o',c=blue,ms=3.5); a.plot(hi,i,'s',c=red,ms=3.5)
 r=rr[p]; q=n(r,'FDR_score_primary_pan'); whisk(b,n(r,'mean_paired_delta'),i,n(r,'CI95_low'),n(r,'CI95_high'),dark,'o' if np.isfinite(q) else '^',q<.05)
b.axvline(0,color=grey,ls='--',lw=.6); a.set_xlabel('Mean rank score'); b.set_xlabel('Tumor − adjacent (rank units)'); text(f,.169,.920,'● Adjacent (blue)   ■ Tumor (red)',9); text(f,.59,.920,'Filled: BH q < 0.05   •   Triangle: exploratory',8.5)
rows=tab('HSP05_family_effects'); fam=sorted({r['family'] for r in rows}); lu={(r['project'],r['family']):r for r in rows}; m=np.array([[n(lu.get((p,q),{}),'median_log2FC') for q in fam] for p in order]); c=ax(f,[.129,.112,.825,.323]); im=heat(c,m,2); c.invert_yaxis(); c.set_yticks(range(len(order)),[nm(p) for p in order],fontweight='bold'); c.set_xticks(range(len(fam)),[family.get(q,q) for q in fam],fontweight='bold'); c.tick_params(length=0); c.axhline(14.5,color=dark,lw=.8)
for i,p in enumerate(order):
 for j,q in enumerate(fam):
  if lu.get((p,q),{}).get('dot')=='TRUE': c.plot(j,i,'k.',ms=3.6)
cb(f,im,[.370,.060,.35,.014],'Median paired log₂ fold change',[-2,0,2]); save(f,2)

# S3: five callouts per cohort, in a dedicated rail outside each data area.
def marker_legend(f, items, loc, cols, size=8.8):
 handles=[Line2D([],[],marker=m,linestyle='none',color=c,markerfacecolor=fill,markersize=5.5,label=l) for m,c,fill,l in items]
 f.legend(handles=handles,loc='upper left',bbox_to_anchor=loc,frameon=False,ncol=cols,fontsize=size,handletextpad=.34,columnspacing=.8,borderaxespad=0)
f=fig(7.5,8.1); text(f,.028,.972,'Paired RNA expression across TCGA cohorts',14,weight='bold')
marker_legend(f,[('o',blue,blue,'Lower in tumor'),('o',red,red,'Higher in tumor'),('o','#9da6b0','#9da6b0','Does not meet both cutoffs'),('o',dark,'none','Prioritized transcript')],(.025,.949),4)
text(f,.036,.911,'Colored dots meet both: ≥2-fold change and BH q < 0.05.',8.6)
focus=['HSPA1A','HSPA6','HSPA5','HSP90AB1','HSPB1','HSPB6','HSPB7','DNAJB4']
rows=tab('HSP07_T1_HSP_DE_long');
with (root/'data/panels/panel_HSP_critical.tsv').open(newline='') as q: critical={r['symbol'] for r in csv.DictReader(q,delimiter='\t')}
data=[r for r in rows if r['tested']=='TRUE' and np.isfinite(n(r,'q'))]; lim=max(6.15,.15+max(abs(n(r,'logFC')) for r in data))
for i,p in enumerate(order):
 j,k=divmod(i,3); a=ax(f,[.074+k*.307,.771-j*.137,.222,.111]); a.set_title(nm(p)+(' (expl.)' if i>=15 else ''),fontsize=9.5,pad=2); a.set(xlim=(-lim,lim),ylim=(-.4,36)); a.set_xticks([-5,0,5]); a.set_yticks([0,15,30]); a.tick_params(labelbottom=j==5 or i==14,labelleft=k==0)
 for t in [-1,1]: a.axvline(t,ls=':',lw=.55,color=grey)
 a.axhline(-np.log10(.05),ls=':',lw=.6,color=grey)
 d=[r for r in data if r['project']==p]; x=np.array([n(r,'logFC') for r in d]); y=-np.log10(np.maximum(np.finfo(float).tiny,[n(r,'q') for r in d])); y=np.minimum(35,y); size=np.clip(np.array([n(r,'AveExpr') for r in d])+3,2,10); color=[{'Up':red,'Down':blue}.get(r['direction'],'#9da6b0') for r in d]; a.scatter(x,y,c=color,s=size,alpha=.79,lw=0); ring=[l for l,r in enumerate(d) if r['symbol'] in critical]; a.scatter(x[ring],y[ring],s=13,facecolors='none',edgecolors=dark,lw=.48)
 ix={r['symbol']:k for k,r in enumerate(d)}
 # Always include a manuscript-highlighted HSPA transcript when testable.
 anchor=next((ix[g] for g in focus[:3] if g in ix),None)
 pool=[ix[g] for g in focus if g in ix and ix[g]!=anchor]
 picked=([anchor] if anchor is not None else [])+sorted(pool,key=lambda h:(d[h]['direction']=='NS',-abs(x[h]),n(d[h],'q'),d[h]['symbol']))[:4 if anchor is not None else 5]
 assert 4<=len(picked)<=5, (p,len(picked))
 for h,ty in zip(sorted(picked,key=lambda h:(y[h],x[h])),np.linspace(.10,.91,len(picked))):
  a.annotate(d[h]['symbol'],xy=(x[h],y[h]),xytext=(1.06,ty),textcoords='axes fraction',ha='left',va='center',fontsize=6.55,weight='bold',annotation_clip=False,arrowprops={'arrowstyle':'-','color':'#586477','lw':.44,'shrinkA':1,'shrinkB':1.8},zorder=5)
text(f,.523,.024,'Paired log₂ fold change (tumor − adjacent)',10,ha='center',weight='bold'); text(f,.019,.51,'−log₁₀(BH q), capped at 35',10,rotation=90,va='center',weight='bold'); save(f,3)

# S4: paired presentation of the two analysis specifications, not a paired test.
f=fig(7,5.7); text(f,.028,.950,'Do estimates change after sex standardization?',14,weight='bold'); text(f,.095,.889,'Blue: original    •    Red: standardized    •    Filled: BH q < 0.05',9.5)
a0=[r for r in tab(pilot+'toil_hsp_score_contrasts') if r['contrast'] in external]; a1=tab(pilot+'toil_score_sex_sensitivity'); key=lambda r:(r['project'],r['contrast'],r['score']); l0={key(r):r for r in a0}; l1={key(r):r for r in a1}; assert l0.keys()==l1.keys()
lim=max(abs(n(r,k)) for r in a0+a1 for k in ('CI95_low','CI95_high'))*1.07
for j,s in enumerate(score):
 a=ax(f,[.196+j*.264,.220,.235,.575]); a.set_title(score_title[j],fontsize=11); labs=[f"{p} · {['Tumor','Adjacent'][i]}" for p in ('THCA','LIHC') for i in range(2)]; yrows(a,labs,j==0); a.set_xlim(-lim,lim); a.xaxis.set_major_locator(MaxNLocator(3, prune='both')); a.axvline(0,color=grey,lw=.75,ls='--')
 for i,(p,c) in enumerate((p,c) for p in ('THCA','LIHC') for c in external):
  for k,(r,col,d) in enumerate(((l0[p,c,s],blue,'effect'),(l1[p,c,s],red,'effect_sex_standardized'))): whisk(a,n(r,d),i+[-.15,.15][k],n(r,'CI95_low'),n(r,'CI95_high'),col,'o',n(r,'FDR_external')<.05)
text(f,.58,.105,'TCGA group − GTEx (rank units)',10,ha='center',weight='bold'); save(f,4)

# S5: 108 genes, grouped by family rather than squeezing gene labels into print margins.
f=fig(); q=tab(pilot+'toil_hsp_gene_contrasts')+tab(ext+'toil_hsp_gene_contrasts'); projects=['THCA','LIHC']+sorted({r['project'] for r in q}-{'THCA','LIHC'}); genes={r['ensembl_id']:(r['family'],r['symbol']) for r in q}; geneorder=sorted(genes,key=genes.get); assert len(geneorder)==108 and len(projects)==14; lu={(r['project'],r['contrast'],r['ensembl_id']):r for r in q}
for k,(c,title) in enumerate(zip(external,['Primary tumor versus GTEx','Adjacent tissue versus GTEx'])):
 y=.566-.447*k; tag(f,'AB'[k],title,.025,y+.39); a=ax(f,[.212,y,.760,.350]); z=np.full((14,108),np.nan)
 for i,p in enumerate(projects):
  hit=[]
  for j,g in enumerate(geneorder):
   r=lu.get((p,c,g),{});
   if r.get('tested')=='TRUE':
    z[i,j]=n(r,'effect')
    if n(r,'FDR_external')<.05: hit.append(j)
  a.scatter(hit,[i]*len(hit),s=1.5,color='black',lw=0,zorder=3)
 im=heat(a,z,2); a.invert_yaxis(); a.set_yticks(range(14),[nm(p) for p in projects],fontweight='bold'); a.axhline(1.5,color=dark,lw=.8); xs=[]; labels=[]
 for fam in dict.fromkeys(genes[g][0] for g in geneorder):
  jj=[j for j,g in enumerate(geneorder) if genes[g][0]==fam]; xs.append(np.mean(jj)); labels.append(family.get(fam,fam)); a.axvline(jj[-1]+.5,color='white',lw=.65)
 a.set_xticks(xs,labels if k else ['']*len(xs),rotation=42,ha='right',rotation_mode='anchor',fontweight='bold',fontsize=8); a.tick_params(length=0)
cb(f,im,[.405,.058,.35,.014],'Difference in mean log₂(TPM + 0.001)',[-2,0,2]); save(f,5)

# S6: exact counts and sample distributions; boxes have no additional outlier glyph.
f=fig(7,7.8); tag(f,'A','Sample counts by tissue reference',.025,.968)
qc={r['project']:r for r in tab(pilot+'toil_hsp_qc')+tab(ext+'toil_hsp_qc')}; projects=['THCA','LIHC']+sorted(set(qc)-{'THCA','LIHC'}); a=ax(f,[.254,.598,.56,.309]); mm=np.array([[n(qc[p],k) for k in ('n_GTEx','n_adjacent','n_tumor','n_pairs')] for p in projects]); a.pcolormesh(np.arange(5)-.5,np.arange(15)-.5,np.log1p(mm),cmap='Blues',vmin=0,vmax=1.42*np.log1p(mm.max()),edgecolors='white',lw=.5,rasterized=False); a.invert_yaxis(); a.set_yticks(range(14),[nm(p) for p in projects],fontweight='bold'); a.set_xticks(range(4),['GTEx donors','Adjacent','Primary tumor','Linked pairs'],fontweight='bold'); a.xaxis.tick_top(); a.tick_params(length=0)
for i in range(14):
 for j in range(4): a.text(j,i,str(int(mm[i,j])),ha='center',va='center',fontsize=8,weight='bold')
tag(f,'B','Distributions for selected tissue references',.025,.552)
d=[r for r in tab(pilot+'toil_hsp_scores_by_sample')+tab(ext+'toil_hsp_scores_by_sample') if r['unique_donor_group']=='1']; rng=np.random.default_rng(21)
for i,p in enumerate(['GBM_Cortex','GBM_BA9','THCA','LIHC']):
 text(f,.022,.453-.115*i,nm(p).replace('GBM ', 'GBM\n'),8.8,weight='bold',va='center');
 for j,s in enumerate(score):
  b=ax(f,[.182+j*.272,.411-.115*i,.235,.092]); b.yaxis.set_major_locator(MaxNLocator(3)); b.tick_params(labelsize=7.8); b.set(xlim=(-.5,2.5)); b.set_xticks(range(3),group_label if i==3 else ['']*3,fontsize=7.7); b.tick_params(axis='x',length=0)
  if i==0: b.set_title(score_title[j],fontsize=9.8,pad=2)
  for k,g in enumerate(group):
   y=[n(r,s) for r in d if r['project']==p and r['group']==g]; assert len(y)==mm[projects.index(p),k]
   b.boxplot([y],positions=[k],widths=.59,showfliers=False,manage_ticks=False,patch_artist=True,boxprops={'fc':'white','ec':dark,'lw':.5},medianprops={'color':dark,'lw':.7},whiskerprops={'lw':.5},capprops={'lw':.5}); b.scatter(k+rng.uniform(-.20,.20,len(y)),y,s=3,c=[blue,'#647482',red][k],alpha=.4,lw=0,zorder=3)
text(f,.017,.039,'Rank score (vertical axis in each panel)',8.7,weight='bold'); save(f,6)

# S7: preserve each gene, use common axes, report the saved sign-agreement summaries.
f=fig(); text(f,.025,.952,'Do the same tumor samples give the same gene-effect direction?',12.5,weight='bold'); marker_legend(f,[('o',blue,blue,'Same sign against both references'),('x',red,'none','Opposite signs against the two references')],(.075,.928),2,9.1); rows=tab('HSP06_lfc_by_control'); lk={r['project']:r for r in tab('HSP06_control_concordance')}; projects=sorted(lk); xlim=max(abs(n(r,'paired_Toil')) for r in rows)*1.05; ylim=max(abs(n(r,'external_Toil')) for r in rows)*1.05
for i,p in enumerate(projects):
 j,k=divmod(i,3); a=ax(f,[.104+k*.295,.719-j*.207,.245,.147]); a.set_title(f"{nm(p)}\n{100*n(lk[p],'fraction_same_sign'):.0f}% same sign",fontsize=8.4,pad=2); a.set(xlim=(-xlim,xlim),ylim=(-ylim,ylim)); a.xaxis.set_major_locator(MaxNLocator(3)); a.yaxis.set_major_locator(MaxNLocator(3)); a.tick_params(labelbottom=j>=2,labelleft=k==0)
 for fn in (a.axhline,a.axvline): fn(0,ls='--',lw=.65,color=grey)
 for same in (True,False):
  d=[r for r in rows if r['project']==p and (r['agree']=='TRUE')==same]; a.scatter([n(r,'paired_Toil') for r in d],[n(r,'external_Toil') for r in d],s=9,c=blue if same else red,marker='o' if same else 'x',lw=0 if same else .6,alpha=.72)
text(f,.532,.026,'Paired tumor − adjacent: difference in log₂(TPM + 0.001)',10,weight='bold',ha='center'); text(f,.022,.493,'Same tumors − GTEx: difference in log₂(TPM + 0.001)',10,weight='bold',rotation=90,va='center'); save(f,7)

# S9: reuse vector survival traces and diagnostic; replace frame, labels, and shorthand.
f=fig(7,6.5)
for letter,title,x,y in [('A','LIHC: overall survival',.025,.961),('B','LUAD: overall survival',.518,.961),('C','LIHC: five-year survival area',.025,.479),('D','LGG: proportional hazards check',.518,.479)]: tag(f,letter,title,x,y)
text(f,.256,.523,'Follow-up (years)',10,weight='bold',ha='center'); text(f,.740,.523,'Follow-up (years)',10,weight='bold',ha='center'); text(f,.025,.717,'Survival probability',10,weight='bold',rotation=90,va='center'); text(f,.518,.717,'Survival probability',10,weight='bold',rotation=90,va='center')
text(f,.256,.034,'Follow-up (years)',10,weight='bold',ha='center'); text(f,.740,.034,'Follow-up (years)',10,weight='bold',ha='center'); text(f,.025,.245,'Survival probability',10,weight='bold',rotation=90,va='center'); text(f,.514,.245,'Time-varying log hazard ratio',9.2,weight='bold',rotation=90,va='center'); text(f,.155,.407,'High HSP',9.6,weight='bold',ha='center'); text(f,.365,.407,'Low HSP',9.6,weight='bold',ha='center'); text(f,.157,.082,'RMST: 3.02 years',8.6,weight='bold',ha='center'); text(f,.363,.082,'RMST: 3.85 years',8.6,weight='bold',ha='center')
from io import BytesIO
buf=BytesIO(); f.savefig(buf,format='pdf',metadata={'Title':'Supplement Figure S9'}); plt.close(f)
out=pdf.open(stream=buf.getvalue(),filetype='pdf'); pg=out[0]; W,H=pg.rect.width,pg.rect.height
for name,x,y,w,h,clip in [('HSP08_KM_LIHC',.057,.553,.421,.365,(25,48,474,319)),('HSP08_KM_LUAD',.55,.553,.421,.365,(25,48,474,319)),('HSP09_RMST_LIHC',.057,.106,.426,.296,(25,48,490,318)),('HSP09_PH_LGG',.551,.067,.421,.346,(25,48,474,319))]:
 with pdf.open(dest/f'{name}.pdf') as src:
  pg.show_pdf_page(pdf.Rect(x*W,(1-y-h)*H,(x+w)*W,(1-y)*H),src,0,clip=pdf.Rect(*clip),keep_proportion=False,overlay=True)
out.save(dest/'FigureS9_print.pdf'); print(dest/'FigureS9_print.pdf')
