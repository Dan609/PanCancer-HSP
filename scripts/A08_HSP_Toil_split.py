#!/usr/bin/env python3
"""Split Toil submatrix into bounded per-project inputs, retaining paired reference regions together."""
import csv,gzip,shutil,sys
from contextlib import ExitStack
from pathlib import Path
src,out=map(Path,sys.argv[1:]); out.mkdir(parents=True,exist_ok=True)
with (src/'toil_sample_manifest.tsv').open() as f:
    rr=csv.DictReader(f,delimiter='\t'); fields=rr.fieldnames; rows=list(rr)
keys=sorted({r['project'].split('_')[0] for r in rows})
with ExitStack() as stack:
    f=stack.enter_context(gzip.open(src/'toil_expression.tsv.gz','rt'))
    head=f.readline().rstrip('\n').split('\t'); ix={s:i for i,s in enumerate(head)}
    streams=[]
    for k in keys:
        pp=out/k; pp.mkdir()
        sel=[r for r in rows if r['project'].split('_')[0]==k]
        with (pp/'toil_sample_manifest.tsv').open('x') as ff:
            wr=csv.DictWriter(ff,fieldnames=fields,delimiter='\t',lineterminator='\n'); wr.writeheader(); wr.writerows(sel)
        for n in ('toil_features.tsv','toil_extraction_provenance.txt'): shutil.copyfile(src/n,pp/n)
        idx=[0]+sorted({ix[r['sample_id']] for r in sel if r['unique_donor_group']=='1'})
        of=stack.enter_context(gzip.open(pp/'toil_expression.tsv.gz','xt',compresslevel=2)); streams.append((of,idx)); of.write('\t'.join(head[i] for i in idx)+'\n')
    for line in f:
        xx=line.rstrip('\n').split('\t'); assert len(xx)==len(head)
        for of,idx in streams: of.write('\t'.join(xx[i] for i in idx)+'\n')
