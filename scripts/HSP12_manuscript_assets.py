#!/usr/bin/env python3
"""Prepare verified figure assets and a short paired-DE table from the repository root."""
import csv
import hashlib
import re
import shutil
import subprocess
from tempfile import TemporaryDirectory
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
M = ROOT / 'manuscript'
G = ROOT / 'results/hsp_network'
SELECT = ['HSPA1A','HSPA1B','HSPA5','HSPA8','HSPA6','HSP90AA1','HSP90AB1','HSPB1','HSPB6','HSPB7','DNAJB4']

def read(path):
    with path.open(newline='') as h:
        return list(csv.DictReader(h, delimiter='\t'))

def copy(src,dst):
    if dst.is_file():
        if src.read_bytes() != dst.read_bytes():
            raise SystemExit(f'Refusing to overwrite a differing file: {dst}')
    else:
        shutil.copy2(src,dst)

def main():
    for kind in ('figures','tables'):
        for source in sorted((G/kind).glob('HSP11_*')):
            copy(source,M/kind/source.name)
    copy(G/'HSP11_provenance.txt',M/'tables/HSP11_provenance.txt')
    tools=lambda n: shutil.which(n) or '/opt/homebrew/bin/'+n
    for source,selector,out in [('HSP08_KM','LIHC','HSP08_KM_LIHC'),('HSP08_KM','LUAD','HSP08_KM_LUAD'),('HSP09_rmst_curves','LIHC','HSP09_RMST_LIHC'),('HSP09_Schoenfeld','LGG','HSP09_PH_LGG')]:
        pdf=M/'figures'/(source+'.pdf'); dest=M/'figures'/(out+'.pdf')
        text=subprocess.check_output([tools('pdftotext'),'-layout',str(pdf),'-'],text=True)
        [i]=[i for i,page in enumerate(text.split('\f'),1) if re.search(fr'\b{selector}\b',page)]
        if not dest.exists():
            with TemporaryDirectory() as d:
                tmp=Path(d)/'page.pdf'
                subprocess.run([tools('pdfseparate'),'-f',str(i),'-l',str(i),str(pdf),str(tmp)],check=True)
                copy(tmp,dest)
        assert selector in subprocess.check_output([tools('pdftotext'),str(dest),'-'],text=True)
    src=ROOT/'results/tables/HSP_Paired_TCGA/tcga_de_HSP.tsv'
    rows = [r for r in read(src) if r['symbol'] in SELECT and r['tier']=='primary' and r['tested']=='TRUE']
    for r in rows:
        r['project']=r['project'].removeprefix('TCGA-')
        x,q=float(r['logFC']),float(r['FDR_HSP_primary_pan'])
        r['direction']='Up' if q<.05 and x>=1 else 'Down' if q<.05 and x<=-1 else 'Neither'
    fields=('symbol','family','project','n_pairs','logFC','CI95_low','CI95_high','FDR_HSP_primary_pan','direction')
    target=M/'tables/HSP12_selected_transcripts.tsv'
    if not target.exists():
        with target.open('w',newline='') as fh:
            d=csv.DictWriter(fh,delimiter='\t',fieldnames=fields,extrasaction='ignore'); d.writeheader();d.writerows(rows)
    elif [{k:r[k] for k in fields} for r in rows]!=read(target):
        raise SystemExit(f'Table would change: {target}')
    for g in SELECT:
        rs=[r for r in rows if r['symbol']==g]
        print(g,len(rs),*[(s,[(r['project'],round(float(r['logFC']),2)) for r in rs if r['direction']==s]) for s in ('Up','Down')])
    tex='\n'.join(p.read_text() for p in (M/'PanCancer_HSP_manuscript.tex',M/'supplement/pancancer_hsp_appendix.tex'))
    # Graphics are named as bare PDF basenames and resolved by graphicspath{{data/}}.
    assets=set(re.findall(r'\{([A-Za-z0-9_.-]+\.pdf)\}',tex))
    if not assets: raise SystemExit('No PDF graphics were found in LaTeX')
    data=M/'data';data.mkdir(exist_ok=True)
    extras={p.name for p in data.iterdir()}-assets
    if extras: raise SystemExit(f'Stale assets in data/: {sorted(extras)}; move aside before rebuilding')
    for name in sorted(assets):copy(M/'figures'/name,data/name)
    assert assets=={p.name for p in data.iterdir()}
    for name in sorted(assets): print(hashlib.sha256((data/name).read_bytes()).hexdigest(),name)
    print(f'{len(assets)} unique figure PDFs')

if __name__=='__main__': main()
