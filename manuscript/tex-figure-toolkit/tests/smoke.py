#!/usr/bin/env python3
"""Run positive and negative fixture tests; optional real PanCancer-HSP integration."""
import argparse
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import pymupdf as pdf
import yaml

kit=Path(__file__).resolve().parents[1]
suite=argparse.ArgumentParser()
suite.add_argument('--hsp',type=Path)
suite.add_argument('--latex')
suite.add_argument('--rscript')
a=suite.parse_args()


def write(p,text):
    p.parent.mkdir(parents=True,exist_ok=True); p.write_text(text,encoding='utf-8')


def run(*args,fail=None):
    r=subprocess.run([str(x) for x in args],text=True,capture_output=True)
    if fail:
        assert r.returncode and fail in r.stderr,(r.stdout,r.stderr)
    elif r.returncode:
        raise RuntimeError(r.stdout+r.stderr)
    return r.stdout


def call(action,root,tex,cfg,out,*extra,**kw):
    return run(sys.executable,kit/'figurekit.py',action,'--root',root,'--tex',tex,'--config',cfg,'--out',out,*extra,**kw)


def proof(out,original=None):
    if a.latex is None:
        return
    import re
    wrapper=(kit/'templates'/'poc-proof.tex').read_text()
    if original:
        preamble=original.read_text().split(r'\begin{document}',1)[0]
        wrapper=preamble+wrapper[wrapper.index(r'\begin{document}'):]
    write(out/'proof.tex',wrapper)
    r=subprocess.run([a.latex,'-interaction=nonstopmode','-halt-on-error','proof.tex'],cwd=out,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    assert not r.returncode,r.stdout[-3500:]
    assert 'Float too large' not in r.stdout, r.stdout[-2500:]
    with pdf.open(out/'proof.pdf') as d:
        assert len(d)==len(json.loads((out/'manifest.json').read_text())['quality'])
        assert all(re.search(r'Figure\s+\d',p.get_text()) for p in d)
    print('LaTeX proof passed for',out.name)


with tempfile.TemporaryDirectory(prefix='figurekit-smoke-') as wd:
    p=Path(wd); root=p/'project'; pairs=[]
    for i in range(1,7):
        path=root/'art'/f'p{i}.pdf'; path.parent.mkdir(parents=True,exist_ok=True)
        with pdf.open() as d:
            q=d.new_page(width=260,height=130)
            q.draw_line((20,105),(230,105)); q.draw_line((20,105),(20,10))
            q.insert_text((29,30),f'Original {i}',fontsize=11); d.save(path)
        pairs.append(f'\\begin{{figure}}\\includegraphics{{p{i}}}\\label{{fig:p{i}}}'+('' if i==2 else f'\\caption{{Original {i}.}}')+r'\end{figure}')
    write(root/'paper.tex',r'\documentclass{article}'+'\n'+r'\graphicspath{{art/}}'+'\n'+r'\begin{document}'+'\n'+r'\section{Design and effects} See \ref{fig:p1}.'+'\n'+'\n'.join(pairs[:5])+'\n'+r'\appendix\input{supp/extra}\end{document}')
    write(root/'supp'/'extra.tex',pairs[5]+'\n'+r'\begin{table}\caption{An inline table}\begin{tabular}{c}A\end{tabular}\end{table}'+'\n'+r'\datalink{results/effect.tsv}{Source data}')
    write(root/'results'/'effect.tsv','cohort\tcontrast\testimate\tlower\tupper\nA\ttumor-adjacent\t1.25\t0.5\t2.0\nB\ttumor-adjacent\t-0.5\t-1.0\t0.0\n')
    write(root/'results'/'additional.tsv','id\tx\na\t2\n')
    for name in ('draw_effect.py','draw_effect.R'):
        write(root/'arbitrary/subdir'/name,(kit/'templates'/name).read_text().replace("parents[1]","parents[2]").replace("'..', 'style'","'..', '..', 'style'"))
    for name in ('plot_style.py','plot_style.R'):
        write(root/'style'/name,(kit/'style'/name).read_text())
    write(p/'cfg.yml','main_count: 4\ntable_dirs: [results]\n')
    call('scan',root,'paper.tex',p/'cfg.yml',p/'scan')
    inv=json.loads((p/'scan'/'inventory.json').read_text())
    assert not inv['warnings'] and len(inv['files'])==8
    assert sum(f['tier']=='supplement' for f in inv['floats'])==2
    assert len(inv['scripts'])==4 and inv['references'][0]['label']=='fig:p1'
    plan=yaml.safe_load((p/'scan'/'plan.draft.yml').read_text()); plan['status']='approved'
    for g in plan['main']:
        g.update(question='What changes across conditions?',caption_tex=r'\textbf{Display fixture.} Values refer to synthetic aggregates.')
        for panel in g['panels']:
            panel['title']='Stored estimate'
    plan['main'][0]['panels'][0]['redraw']='cohort_effect'
    redraw=yaml.safe_load((kit/'templates'/'redraw.yml').read_text())['redraws']
    redraw['cohort_effect']['script']='arbitrary/subdir/draw_effect.py'
    plan['redraws']=redraw
    approved=p/'approved.yml'; write(approved,yaml.safe_dump(plan))
    extra=['--plan',approved,'--allow-redraw']
    call('build',root,'paper.tex',p/'cfg.yml',p/'blocked','--plan',approved,fail='--allow-redraw')
    call('build',root,'paper.tex',p/'cfg.yml',p/'built',*extra)
    manifest=json.loads((p/'built'/'manifest.json').read_text())
    assert len(manifest['quality'])==4 and manifest['redraws'][0]['verify'][0]['n_keys']==2
    assert len(manifest['reference_map'])==5 and len(manifest['float_tex'])==2
    assert (p/'built'/'data/original/art/p6.pdf').is_file()
    assert (p/'built'/'data/original/results/additional.tsv').is_file()
    proof(p/'built')
    if a.rscript:
        redraw['cohort_effect'].update(engine='r',script='arbitrary/subdir/draw_effect.R',rscript=a.rscript)
        write(approved,yaml.safe_dump(plan)); call('build',root,'paper.tex',p/'cfg.yml',p/'built-r',*extra)
        m=json.loads((p/'built-r'/'manifest.json').read_text())
        assert m['redraws'][0]['engine']=='r' and m['redraws'][0]['verify'][0]['max_abs']==0
        print('R redraw and keyed TSV validation passed.')
    redraw['cohort_effect']['verify'][0]['numeric']=['unavailable']
    write(approved,yaml.safe_dump(plan))
    call('build',root,'paper.tex',p/'cfg.yml',p/'mismatch',*extra,fail='TSV headers')
    assert not (p/'mismatch').exists()
    import importlib.util
    spec=importlib.util.spec_from_file_location('figurekit',kit/'figurekit.py')
    module=importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    verified=yaml.safe_load((kit/'templates'/'redraw.yml').read_text())['redraws']['cohort_effect']['verify'][0]
    write(p/'plotted.tsv',(root/verified['source']).read_text().replace('1.25','1.26'))
    try:
        module.verify_table(root,p,verified)
    except ValueError as error:
        assert 'TSV mismatch' in str(error)
    else:
        raise AssertionError('Changed number escaped verification')
    with (root/'paper.tex').open('a') as f:
        f.write('\n% Changed since approval\n')
    call('build',root,'paper.tex',p/'cfg.yml',p/'stale',*extra,fail='Inventory changed')
    print('Synthetic smoke tests passed (scan, redraw gate, render and compare, archive, negative checks).')

    if a.hsp:
        cfg=kit/'templates'/'pancancer-hsp.yml'; tex='manuscript/PanCancer_HSP_manuscript.tex'
        call('scan',a.hsp,tex,cfg,p/'hsp-scan')
        inv=json.loads((p/'hsp-scan'/'inventory.json').read_text())
        print('HSP scan:',len(inv['files']),'assets;',len(inv['floats']),'floats; warnings:',inv['warnings'][:15], 'total', len(inv['warnings']))
        d=yaml.safe_load((p/'hsp-scan'/'plan.draft.yml').read_text()); d['status']='approved'
        assert not inv['warnings'], inv['warnings']
        byasset={aid:f for f in inv['floats'] for aid in f['assets']}
        assert len(d['main'])==5 and all(len(g['panels'])==1 for g in d['main'])
        questions=['How were pairs selected and how stable are the scores?','Which transcripts and families shift?','How do external-reference contrasts compare?','What changes with comparator and purity?','What do the secondary analyses add?']
        for g,question in zip(d['main'],questions):
            panel=g['panels'][0]; panel['embedded']=True
            f=byasset[panel['asset']]; g.update(question=question,caption_tex=f['caption'],label=f['labels'][0])
        # Integration proof intentionally uses generic captions: the full original captions use manuscript macros and cross-references.
        for g in d['main']:
            g['caption_tex']='\\textbf{'+g['question']+'} Existing vector composite; see the source manuscript for the full caption.'
        write(p/'hsp-plan.yml',yaml.safe_dump(d)); call('build',a.hsp,tex,cfg,p/'hsp-build','--plan',p/'hsp-plan.yml')
        m=json.loads((p/'hsp-build'/'manifest.json').read_text())
        assert len(m['quality'])==5 and len(m['archive'])==sum(bool(x['path']) for x in inv['files'])
        assert any('fig:pipeline' in f['labels'] for f in m['float_tex'])
        print('HSP build:',len(m['quality']),'main;',len(m['archive']),'archived occurrences;',len(m['float_tex']),'archived TeX floats.')
        proof(p/'hsp-build')
