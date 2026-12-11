#!/usr/bin/env python3
"""Fetch harmonized TCGA/GTEx Toil log2(TPM+.001) submatrix via public Xena queries."""
import argparse,csv,gzip,hashlib,json,re,time
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import Request,urlopen

HOST='https://toil.xenahubs.net/data/'
DATA='TcgaTargetGtex_rsem_gene_tpm'
PROJECTS={'THCA':('Thyroid Carcinoma','Thyroid'),'LIHC':('Liver Hepatocellular Carcinoma','Liver')}

def table(f):
    return list(csv.DictReader(f,delimiter='\t'))

def write_tsv(path, rows):
    with path.open('x',newline='') as f:
        csv.writer(f,delimiter='\t',lineterminator='\n').writerows(rows)

def stable(s): return re.sub(r'\.\d+$','',s)

def main():
    p=argparse.ArgumentParser()
    for field in ('phenotype','probe','reference','paired','panel','upr','out','cache'):
        p.add_argument('--'+field,type=Path,required=True)
    p.add_argument('--cohorts',type=Path,help='TSV: analysis_id, tcga_project, disease, tissue')
    a=p.parse_args()
    if a.cohorts:
        with a.cohorts.open() as infile: specs=[(r['analysis_id'],r['tcga_project'],r['disease'],r['tissue']) for r in table(infile)]
    else: specs=[(k,k,*v) for k,v in PROJECTS.items()]
    assert len({s[0] for s in specs})==len(specs)
    a.out.mkdir(parents=True,exist_ok=True); a.cache.mkdir(parents=True,exist_ok=True)
    with gzip.open(a.phenotype,'rt',encoding='latin1') as f: ph=table(f)
    with a.paired.open() as f: old=table(f)
    paired={(r['project'][5:],r['case_id']):set() for r in old if r['pair_selected']=='1'}
    for r in old:
        key=(r['project'][5:],r['case_id'])
        if key in paired and r['pair_selected']=='1': paired[key].add(r['sample_id'][:15])
    rows=[]
    for project,_,disease,tissue in specs:
        for r in ph:
            s=r['sample']; typ=r['_sample_type']; group=None; donor=''
            if r['_study']=='GTEX' and r['primary disease or tissue']==tissue and typ=='Normal Tissue' and s.startswith('GTEX-'):
                group='GTEx'; donor='-'.join(s.split('-')[:2])
            elif r['_study']=='TCGA' and r['primary disease or tissue']==disease and s.startswith('TCGA-'):
                donor=s[:12]
                if (typ,s[13:15])==('Primary Tumor','01'): group='TCGA_tumor'
                if (typ,s[13:15])==('Solid Tissue Normal','11'): group='TCGA_adjacent'
            if group: rows.append([project,s,donor,group,r['_gender'],0,0])
    assert len({(r[0],r[1]) for r in rows})==len(rows)
    rows.sort(key=lambda r:tuple(r[:4]))
    byunit=defaultdict(list)
    for r in rows: byunit[(r[0],r[2],r[3])].append(r)
    for rr in byunit.values():
        # Exclude all ambiguous donor-within-group units, do not choose using expression.
        if len(rr)==1: rr[0][5]=1
    proj_map=defaultdict(list)
    for analysis,tcga,_,_ in specs: proj_map[tcga].append(analysis)
    for (tcga,donor), paired_samples in paired.items():
        for proj in proj_map[tcga]:
            rr=[r[0] for g in ('TCGA_adjacent','TCGA_tumor') if len(r:=byunit[proj,donor,g])==1 and r[0][1] in paired_samples]
            if len(rr)==2:
                for r in rr: r[6]=1
    print(Counter((r[0],r[3],r[5],r[6]) for r in rows),flush=True)
    samples=list(dict.fromkeys(r[1] for r in rows if r[5]))
    with a.reference.open() as f:
        next(f); coding={stable(r['gene_id']) for r in table(f) if r['gene_type']=='protein_coding'}
    with a.panel.open() as f: hp={r['ensembl_id'] for r in table(f)}
    with a.probe.open() as f: pm=table(f)
    upr=set(a.upr.read_text().strip().split('\t')[2:])
    ids=Counter(stable(r['id']) for r in pm)
    sym=Counter(r['gene'] for r in pm if stable(r['id']) in coding)
    features=[(r['id'],stable(r['id']),r['gene'],int(stable(r['id']) in coding),int(sym[r['gene']]==1 and r['gene'] in upr))
              for r in pm if ids[stable(r['id'])]==1 and stable(r['id']) in coding|hp]
    assert len(features)>17000 and hp <= {r[1] for r in features}
    def fetch(ft):
        body=f'((fn [dataset samples probes] (fetch [{{:table dataset :columns probes :samples samples}}])) {json.dumps(DATA)} {json.dumps(samples)} {json.dumps([x[0] for x in ft])})'.replace(', ', ' ')
        name=a.cache/(hashlib.sha256(body.encode()).hexdigest()+'.json')
        if not name.exists():
            req=Request(HOST,data=body.encode(),headers={'Content-Type':'text/plain','Accept':'application/json'})
            for retry in range(4):
                try:
                    with urlopen(req,timeout=110) as r: response=r.read()
                    break
                except OSError:
                    if retry==3: raise
                    time.sleep(2**retry)
        else: response=name.read_bytes()
        data=json.loads(response)
        assert len(data)==len(ft) and all(len(x)==len(samples) for x in data)
        if not name.exists(): name.write_bytes(response)
        return data
    step=min(350,max(80,550000//len(samples)))
    chunks=[features[i:i+step] for i in range(0,len(features),step)]
    partial=a.out/'toil_expression.partial.gz'; final=a.out/'toil_expression.tsv.gz'
    assert not final.exists()
    with gzip.open(partial,'xt',newline='') as f, ThreadPoolExecutor(max_workers=5) as ex:
        w=csv.writer(f,delimiter='\t',lineterminator='\n'); w.writerow(['probe_id']+samples)
        for i,(ft,data) in enumerate(zip(chunks,ex.map(fetch,chunks)),1):
            w.writerows([r[0]]+x for r,x in zip(ft,data)); print(f'Xena {i}/{len(chunks)}',flush=True)
    partial.rename(final)
    write_tsv(a.out/'toil_sample_manifest.tsv',[['project','sample_id','donor_id','group','sex','unique_donor_group','paired_bridge']]+rows)
    write_tsv(a.out/'toil_features.tsv',[['probe_id','ensembl_id','toil_symbol','gencode36_protein_coding','hallmark_upr']]+features)
    with (a.out/'toil_extraction_provenance.txt').open('x') as f:
        print(HOST,DATA,'2016-09-03','log2(TPM+0.001)',sep='\n',file=f)
        for key in ('phenotype','probe','reference','paired','panel','upr','cohorts'):
            path=getattr(a,key)
            if path: print(key,hashlib.sha256(path.read_bytes()).hexdigest(),path.name,file=f)

if __name__=='__main__': main()
