#!/usr/bin/env python3
"""Map local GDC STAR files to aliquot/sample/case; no expression downloads."""
import argparse
import csv
import hashlib
import json
import re
import time
from collections import Counter, defaultdict
from pathlib import Path
from urllib.request import Request, urlopen

API = 'https://api.gdc.cancer.gov/files'
FIELDS = ('file_id,file_name,md5sum,file_size,data_type,analysis.workflow_type,'
          'cases.project.project_id,cases.submitter_id,cases.samples.submitter_id,'
          'cases.samples.sample_type,associated_entities.entity_submitter_id,'
          'associated_entities.entity_type')
UUID = re.compile(r'[a-f0-9-]{36}')


def fetch(ids, cache):
    for start in range(0, len(ids), 400):
        batch = ids[start:start+400]
        key = hashlib.sha256(','.join(batch).encode()).hexdigest()[:12]
        saved = cache / (key + '.json')
        if saved.exists():
            raw = saved.read_bytes()
        else:
            payload = {'filters': {'op': 'in', 'content': {'field': 'files.file_id', 'value': batch}},
                       'fields': FIELDS, 'format': 'JSON', 'size': len(batch)}
            req = Request(API, data=json.dumps(payload).encode(), headers={'Content-Type': 'application/json'})
            for retry in range(4):
                try:
                    with urlopen(req, timeout=40) as response:
                        raw = response.read()
                    break
                except OSError:
                    if retry == 3:
                        raise
                    time.sleep(2**retry)
        data = json.loads(raw)['data']
        hits = data['hits']
        assert data['pagination']['total'] == len(hits)
        assert len({h['file_id'] for h in hits}) == len(hits)
        assert all(h['file_id'] in batch for h in hits)
        if not saved.exists():
            saved.write_bytes(raw)
        yield from hits
        print(f'GDC {start+len(batch)}/{len(ids)}: {len(hits)}/{len(batch)}', flush=True)


def export(path, fields, rows):
    with path.open('x', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fields, delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--root', type=Path, default=Path.cwd(), help='PanCancer-HSP root')
    p.add_argument('--star-root', type=Path, help='Shared directory containing 06_Data (default: sibling PanCancerRPK)')
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--cache', type=Path, required=True)
    a = p.parse_args()
    root = a.root.resolve()
    a.cache.mkdir(exist_ok=True, parents=True)
    a.out.mkdir(exist_ok=True, parents=True)
    star_root = (a.star_root or root.parent/'PanCancerRPK').resolve()
    if not (star_root/'06_Data').is_dir():
        p.error(f'STAR directory missing: {star_root}/06_Data; supply --star-root')
    with (root/'data/gdc/tcga_file_index.tsv').open() as f:
        idx = [r for r in csv.DictReader(f, delimiter='\t') if r['data_type'] == 'STAR_counts']
    assert idx and all(UUID.fullmatch(r['uuid']) for r in idx)
    hits = {h['file_id']: h for h in fetch(sorted({r['uuid'] for r in idx}), a.cache)}
    rows = []
    for r in idx:
        u, project = r['uuid'], r['cancer_type']
        rel = Path('06_Data', r['file_path'].split('/06_Data/',1)[1])
        local = star_root/rel
        row = dict(project=project, file_id=u, file_path=str(rel), md5='', case_id='', sample_id='',
                   aliquot='', sample_type='', status='ok', pair_selected=0)
        rows.append(row)
        h = hits.get(u)
        if h is None:
            row['status'] = 'id_not_returned'; continue
        if not local.is_file():
            row['status'] = 'missing_local_file'; continue
        row['md5'] = h.get('md5sum','')
        if (h['file_name'] != r['file_name'] or local.name != r['file_name'] or
                local.stat().st_size != h.get('file_size') or
                h['analysis']['workflow_type'] != 'STAR - Counts' or not row['md5']):
            row['status'] = 'file_metadata_mismatch'; continue
        cases = h.get('cases', [])
        ent = [x.get('entity_submitter_id','') for x in h.get('associated_entities',[]) if x.get('entity_type') == 'aliquot']
        if len(cases) != 1 or len(ent) != 1 or cases[0]['project']['project_id'] != project:
            row['status'] = 'ambiguous_case_or_aliquot'; continue
        case = cases[0]['submitter_id']
        aliquot = ent[0]
        sample = aliquot[:16]
        st = [x['sample_type'] for x in cases[0].get('samples',[]) if x.get('submitter_id') == sample]
        if len(st) != 1 or case != aliquot[:12] or not re.fullmatch(r'TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-\d{2}[A-Z]-[A-Z0-9]{3}-[A-Z0-9]{4}-[A-Z0-9]{2}', aliquot):
            row['status'] = 'sample_barcode_mismatch'; continue
        row.update(case_id=case, sample_id=sample, aliquot=aliquot, sample_type=st[0])
    seen = set()
    eligible = defaultdict(list)
    by_project = defaultdict(list)
    for r in rows:
        by_project[r['project']].append(r)
        if r['status'] != 'ok':
            continue
        if r['file_id'] in seen:
            r['status'] = 'duplicate_index_file'; continue
        seen.add(r['file_id'])
        if (r['sample_id'][13:15],r['sample_type']) in [('01','Primary Tumor'),('11','Solid Tissue Normal')]:
            eligible[(r['project'], r['case_id'])].append(r)
    counts = defaultdict(Counter)
    for (proj, _), cr in eligible.items():
        t = [r for r in cr if r['sample_type'] == 'Primary Tumor']
        n = [r for r in cr if r['sample_type'] == 'Solid Tissue Normal']
        if t and n:
            counts[proj]['candidate_pairs'] += 1
            if len(t) == len(n) == 1:
                t[0]['pair_selected'] = n[0]['pair_selected'] = 1
                counts[proj]['unambiguous_pairs'] += 1
    cohort = []
    for proj, rr in sorted(by_project.items()):
        qc = [r for r in rr if r['status'] == 'ok']
        tn = [{r['sample_id'] for r in qc if r['sample_type']==st and r['sample_id'][13:15]==code}
              for code, st in [('01','Primary Tumor'),('11','Solid Tissue Normal')]]
        cc = counts[proj]
        cohort.append(dict(project=proj,index_rows=len(rr),resolved_files=len(qc),tumor_samples=len(tn[0]),
                           normal_samples=len(tn[1]),candidate_pairs=cc['candidate_pairs'],
                           ambiguous_pairs=cc['candidate_pairs']-cc['unambiguous_pairs'],
                           unambiguous_pairs=cc['unambiguous_pairs']))
    export(a.out/'tcga_file_sample_manifest.tsv', list(rows[0]), rows)
    export(a.out/'tcga_paired_cohort_inventory.tsv', list(cohort[0]), cohort)
    print(Counter(r['status'] for r in rows), flush=True)


if __name__ == '__main__':
    main()
