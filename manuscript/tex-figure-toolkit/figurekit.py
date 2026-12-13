#!/usr/bin/env python3
"""Static LaTeX inventory and reviewed, provenance-tracked figure assembly."""
import argparse
import csv
import hashlib
import json
import math
import re
import shutil
import string
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

import pymupdf as pdf
import yaml

IMAGES = ('.pdf', '.png', '.jpg', '.jpeg')
RESULTS = ('.tsv', '.csv', '.xlsx', '.xls', '.tex', '.md', '.txt', '.pdf')
SKIP = {'.git', '.venv', '__pycache__', 'node_modules', 'renv'}
LABEL = re.compile(r'[A-Za-z0-9:_.-]+\Z')


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def dump(p, obj):
    p.write_text(yaml.safe_dump(obj, allow_unicode=True, sort_keys=False), encoding='utf-8')


def jdump(p, obj):
    p.write_text(json.dumps(obj, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')


def inside(base, name):
    require(isinstance(name, str) and not Path(name).is_absolute(), f'Expected relative path: {name}')
    base = base.resolve()
    p = (base / name).resolve()
    require(p.is_relative_to(base), f'Path escapes {base}: {name}')
    return p


def walk(base, exclude):
    for p in sorted(base.iterdir()):
        if p.name in SKIP or p.name.startswith('.') or p.is_symlink() or any(p == q for q in exclude):
            continue
        if p.is_dir():
            yield from walk(p, exclude)
        elif p.is_file():
            yield p


def clean(s):
    return re.sub(r'(?<!\\)%[^\n]*', lambda m: ' ' * len(m[0]), s)


def args_after(s, i, count=1):
    result = []
    for _ in range(count):
        while i < len(s) and s[i].isspace():
            i += 1
        while i < len(s) and s[i] == '[':
            m = re.match(r'\[(?:[^\[\]]|\[[^\]]*\])*\]\s*', s[i:])
            if not m:
                return []
            i += m.end()
        if i >= len(s) or s[i] != '{':
            return []
        start, depth = i + 1, 1
        i += 1
        while i < len(s) and depth:
            if s[i] == '\\' and i + 1 < len(s) and s[i + 1] in '{}':
                i += 2
                continue
            depth += (s[i] == '{') - (s[i] == '}')
            i += 1
        if depth:
            return []
        result.append(s[start:i-1].strip())
    return result


def inventory(root, tex, cfg, out):
    assets, floats, warnings, refs, sections = [], [], [], [], []
    tex_sources = {}
    stack = []
    state = {'section': '', 'tier': 'main'}
    graphic_dirs = []
    commands = {'includegraphics': 1, **cfg.get('graphics_macros', {})}
    table_macros = cfg.get('table_macros', {'datalink': 1})
    excluded = [out, Path(__file__).resolve().parent, *[inside(root, x) for x in cfg.get('exclude_dirs', [])]]
    script_paths = [p for p in walk(root, excluded) if p.suffix.lower() in ('.r', '.py')]
    scripts = {p.relative_to(root).as_posix(): p.read_text(encoding='utf-8', errors='replace') for p in script_paths}
    cmd = re.compile(r'\\(' + '|'.join(map(re.escape, sorted(set(commands) | set(table_macros) | {'graphicspath','input','include','appendix','begin','end','section','subsection','caption','label','ref','autoref','cref','Cref','eqref','pageref'}, key=lambda x: (-len(x), x)))) + r')(?![A-Za-z@])\*?')

    def add_asset(cmdname, raw, src, line, tier, kind):
        source = src.relative_to(root).as_posix()
        candidates = []
        if raw and not any(c in raw for c in '\\#$%{}') and not Path(raw).is_absolute():
            bases = [tex.parent, src.parent, root] + (graphic_dirs if kind == 'image' else [])
            for b in bases:
                test = [b / raw] if Path(raw).suffix or kind == 'table' else [b / (raw + e) for e in IMAGES]
                for p in test:
                    p = p.resolve()
                    if p.is_relative_to(root) and p.is_file() and p not in candidates:
                        candidates.append(p)
        override = cfg.get('resolve', {}).get(f'{source}:{raw}', cfg.get('resolve', {}).get(raw))
        if override:
            p = inside(root, override)
            require(p.is_file(), f'Bad resolution override: {override}')
            candidates = [p]
        path = candidates[0].relative_to(root).as_posix() if len(candidates) == 1 else None
        if not path:
            warnings.append(f'{source}:{line}: {"ambiguous" if candidates else "unresolved"} {kind}: {raw}')
        item = dict(id=f'A{len(assets)+1:04}', kind=kind, command=cmdname, raw=raw, path=path, source=source, line=line, tier=tier, section=state['section'], float_id=stack[-1]['id'] if stack else None)
        if path:
            p = inside(root, path)
            item['sha256'] = sha(p)
            if kind == 'image':
                item['script_hints'] = [k for k, v in scripts.items() if p.name in v]
        assets.append(item)
        return item['id']

    def visit(src, chain, entry=False):
        rel = src.relative_to(root).as_posix()
        require(src not in chain, f'TeX include cycle: {rel}')
        tex_sources[rel] = sha(src)
        s = clean(src.read_text(encoding='utf-8'))
        body = re.search(r'\\begin\s*\{document\}', s)
        body_start = body.end() if entry and body else 0
        local_tier = cfg.get('tier_overrides', {}).get(rel)
        for m in cmd.finditer(s):
            name = m[1]
            # Ignore literal macro names used as the targets of common definitions.
            if re.search(r'\\(?:newcommand|renewcommand|providecommand|DeclareRobustCommand)\*?\s*\{?\s*$', s[max(0,m.start()-120):m.start()]):
                continue
            line = s.count('\n', 0, m.start()) + 1
            a = args_after(s, m.end(), max(commands.get(name, 1), table_macros.get(name, 1)))
            val = a[0] if a else ''
            if name == 'graphicspath':
                for d in re.findall(r'\{([^{}]+)\}', val):
                    for b in (tex.parent, src.parent):
                        g = (b / d).resolve()
                        if g.is_relative_to(root) and g not in graphic_dirs:
                            graphic_dirs.append(g)
                continue
            if m.start() < body_start:
                if name in ('input', 'include'):
                    warnings.append(f'{rel}:{line}: preamble include not expanded: {val}')
                continue
            tier = local_tier or state['tier']
            if name == 'appendix':
                state['tier'] = 'supplement'
            elif name in ('section','subsection') and val:
                state['section'] = val
                sections.append(dict(title=val, tier=tier, source=rel, line=line, excerpt=s[m.end():m.end()+1000].strip()))
            elif name in ('input','include'):
                if not val or any(c in val for c in '\\#$%{}') or Path(val).is_absolute():
                    warnings.append(f'{rel}:{line}: dynamic include: {val}')
                    continue
                q = Path(val) if Path(val).suffix else Path(val + '.tex')
                cand = list(dict.fromkeys((b / q).resolve() for b in (tex.parent, src.parent, root)))
                cand = [p for p in cand if p.is_relative_to(root) and p.is_file()]
                if len(cand) != 1:
                    warnings.append(f'{rel}:{line}: missing or ambiguous TeX include: {val}')
                else:
                    if cand[0].suffix.lower() in ('.tsv','.csv'):
                        add_asset(name, val, src, line, tier, 'table')
                    else:
                        visit(cand[0], [*chain, src])
            elif name == 'begin' and val in ('figure','figure*','table','table*','longtable','sidewaystable','sidewaysfigure'):
                f = dict(id=f'F{len(floats)+1:04}', env=val, tier=tier, section=state['section'], source=rel, line=line, labels=[], caption='', assets=[])
                f.update(start=m.start())
                floats.append(f)
                stack.append(f)
            elif name == 'end' and stack and stack[-1]['env'] == val:
                f = stack.pop()
                if f['source'] == rel:
                    stop = s.find('}', m.end()) + 1
                    f['tex'] = s[f.pop('start'):stop]
            elif name in ('ref','autoref','cref','Cref','eqref','pageref') and val:
                refs.extend(dict(label=l.strip(), source=rel, line=line, section=state['section'], context=' '.join(s[max(0,m.start()-160):m.end()+125].split())) for l in val.split(','))
            elif name in ('caption','label') and stack and val:
                if name == 'caption':
                    stack[-1]['caption'] = val
                else:
                    stack[-1]['labels'].append(val)
            elif name in commands or name in table_macros:
                idx = (commands[name] if name in commands else table_macros[name]) - 1
                aid = add_asset(name, a[idx] if a else '', src, line, tier, 'image' if name in commands else 'table')
                if stack:
                    stack[-1]['assets'].append(aid)

    visit(tex, [], True)
    for a in assets:
        if a['path'] and Path(a['path']).suffix.lower() not in (IMAGES if a['kind']=='image' else RESULTS):
            warnings.append(f'{a["source"]}:{a["line"]}: unsupported consumer format: {a["path"]}')
    if stack:
        warnings.extend(f'Unclosed float {f["id"]}' for f in stack)
    for directory in cfg.get('table_dirs', []):
        base = inside(root, directory)
        require(base.is_dir(), f'Missing table directory: {directory}')
        for p in walk(base, excluded):
            if p.suffix.lower() in ('.tsv','.csv'):
                rel = p.relative_to(root).as_posix()
                if not any(x['path'] == rel for x in assets):
                    assets.append(dict(id=f'A{len(assets)+1:04}', kind='table', command='table_dirs', raw=rel, path=rel, source=None, line=None, tier='unclassified', section='', float_id=None, sha256=sha(p)))
    return dict(entry=tex.relative_to(root).as_posix(), configuration=cfg, files=assets, floats=floats, sections=sections, references=refs, warnings=warnings, scripts={k:sha(inside(root,k)) for k in scripts}, tex_sources=tex_sources)


def draft(inv, count):
    """Order-preserving, section-aware placeholder. Meaning must be reviewed."""
    fs = {f['id']: f for f in inv['floats']}
    ids = [a for a in inv['files'] if a['tier']=='main' and a['kind']=='image' and a['path']]
    n = len(ids)
    cuts = []
    for k in range(1, min(count, n)):
        target = round(k*n/min(count,n))
        lo = (cuts[-1] if cuts else 0)+1
        hi = n-(min(count,n)-k)
        possible = [i for i in range(lo,hi+1) if ids[i-1]['section'] != ids[i]['section'] and abs(i-target)<=max(1,n//20)]
        cuts.append(min(possible, key=lambda i:abs(i-target)) if possible else min(hi,max(lo,target)))
    groups = []
    for i,(lo,hi) in enumerate(zip([0]+cuts,cuts+[n]),1):
        part = ids[lo:hi]
        if not part:
            continue
        old = list(dict.fromkeys(l for a in part for l in fs.get(a['float_id'],{}).get('labels',[])))
        groups.append(dict(id=f'Figure{i}', label=f'fig:assembled-{i}', question='', caption_tex='', sections=list(dict.fromkeys(a['section'] for a in part)), replace_labels=old, panels=[dict(asset=a['id'], title='', embedded=False) for a in part]))
    return dict(status='draft', inventory_entry=inv['entry'], main=groups, exclusions={}, approvals=dict(inventory_warnings=[]), redraws={})


def records(p, keys, columns):
    with p.open(encoding='utf-8-sig',newline='') as f:
        rd = csv.DictReader(f,delimiter='\t')
        require(rd.fieldnames and len(set(rd.fieldnames)) == len(rd.fieldnames) and set(keys+columns) <= set(rd.fieldnames), f'Missing or duplicate TSV headers: {p.name}')
        out = {}
        for r in rd:
            key = tuple(r[k] for k in keys)
            require(None not in r and all(v is not None for v in r.values()) and all(key) and key not in out, f'Malformed TSV row or duplicate key in {p.name}: {key}')
            out[key] = [r[c] for c in columns]
    require(out, f'Empty verification data: {p.name}')
    return out


def verify_table(root, work, spec):
    keys, cols = spec['keys'], spec['numeric']
    require(keys and cols and len(set(keys+cols)) == len(keys+cols), 'Distinct nonempty TSV keys and numeric columns required')
    original, plotted = inside(root, spec['source']), inside(work, spec['plotted'])
    a, b = records(original, keys, cols), records(plotted, keys, cols)
    require(a.keys()==b.keys(), f'Key set mismatch: {original.name} vs {plotted.name}')
    atol, rtol = float(spec.get('atol',0)), float(spec.get('rtol',0))
    require(math.isfinite(atol) and math.isfinite(rtol) and atol>=0 and rtol>=0, 'Invalid numeric tolerance')
    max_abs = 0.
    for key in a:
        for col, x, y in zip(cols,a[key],b[key]):
            x,y = float(x),float(y)
            require(math.isfinite(x) and math.isfinite(y) and math.isclose(x,y,rel_tol=rtol,abs_tol=atol), f'TSV mismatch {key}, {col}: {x} vs {y}')
            max_abs=max(max_abs,abs(x-y))
    return dict(source=spec['source'], source_sha256=sha(original), plotted=spec['plotted'], plotted_sha256=sha(plotted), n_keys=len(a), keys=keys, columns=cols, atol=atol, rtol=rtol, max_abs=max_abs)


def render(root, stage, r_id, spec, allow):
    require(allow, 'Plan requests redraws. Review the code before passing --allow-redraw.')
    require(re.fullmatch(r'[A-Za-z0-9_-]+',r_id),f'Bad redraw ID: {r_id}')
    cwd = stage/'data'/'redraw_provenance'/r_id
    cwd.mkdir(parents=True)
    script = inside(root, spec['script'])
    driver = {'r': [spec.get('rscript','Rscript'),'--vanilla'], 'python': [__import__('sys').executable]}[spec['engine']]
    require(script.is_file() and spec.get('verify'),f'Redraw needs an existing script and TSV checks: {r_id}')
    inputs = {k: sha(inside(root,k)) for k in spec['inputs']}
    require(set(v['source'] for v in spec['verify']) <= set(inputs), 'Verification source absent from declared inputs')
    command = driver+[str(script)]+[x.replace('{root}',str(root)).replace('{work}',str(cwd)) for x in spec.get('args',[])]
    with (cwd/'stdout.log').open('w') as stdout, (cwd/'stderr.log').open('w') as stderr:
        try:
            subprocess.run(command,cwd=cwd,check=True,timeout=int(spec.get('timeout',120)),stdout=stdout,stderr=stderr)
        except subprocess.SubprocessError as e:
            raise ValueError(f'Redraw {r_id}: {e}\n{(cwd/"stderr.log").read_text(errors="replace")[-2500:]}') from e
    require(all(sha(inside(root,k))==v for k,v in inputs.items()), 'A declared input changed during redraw')
    checks = [verify_table(root,cwd,v) for v in spec['verify']]
    image = inside(cwd, spec['output'])
    require(image.is_file() and image.suffix.lower() in IMAGES, f'Missing rendered image {image.name}')
    return image, dict(id=r_id, script=spec['script'], script_sha256=sha(script), inputs=inputs, verify=checks, output_sha256=sha(image), engine=spec['engine'], driver=driver, args=spec.get('args',[]))


def image_on(page, rect, p, index=1):
    if p.suffix.lower()=='.pdf':
        with pdf.open(p) as src:
            require(1<=index<=len(src),f'Invalid PDF page {index}: {p.name}')
            source = src[index-1]
            page.show_pdf_page(rect,src,index-1,keep_proportion=True)
            scale = min(rect.width/source.rect.width,rect.height/source.rect.height)
            sizes = [s['size']*scale for b in source.get_text('dict')['blocks'] if b['type']==0 for l in b['lines'] for s in l['spans'] if s['text'].strip()]
            return dict(pdf_page=index,scale=round(scale,3),minimum_text_pt=round(min(sizes),2) if sizes else None, image_objects=len(source.get_images()))
    require(index==1,f'Raster file only has one page: {p.name}')
    pix=pdf.Pixmap(p)
    dpi=72*max(pix.width/rect.width,pix.height/rect.height)
    page.insert_image(rect,filename=str(p),keep_proportion=True)
    return dict(raster_dpi_estimate=round(dpi))


def figure(stage, group, sources, style):
    w,h = style['width_in']*72,style['height_in']*72
    X,Y = style['margin_pt'],style['margin_pt']
    gap=style['gap_pt']; band=style['header_pt']
    n=len(group['panels']); c=int(group.get('columns', 1 if n==1 else 2)); rows=math.ceil(n/c)
    require(1<=c<=3 and 1<=n<=8 and rows<=4,'Use 1–8 panels and no more than four rows per figure')
    cw=(w-2*X-(c-1)*gap)/c; ch=(h-2*Y-(rows-1)*gap)/rows
    require(cw>60 and ch>band+45,'Invalid figure geometry')
    output=stage/'data'/f'{group["id"]}.pdf'
    d=pdf.open(); page=d.new_page(width=w,height=h)
    # Embed a Unicode OpenType font shipped with Matplotlib for layout headers.
    from matplotlib import get_data_path
    font=pdf.Font(fontfile=str(Path(get_data_path())/'fonts/ttf/DejaVuSans-Bold.ttf'))
    qc=[]
    for i,panel in enumerate(group['panels']):
        row,col=divmod(i,c); x,y=X+col*(cw+gap),Y+row*(ch+gap)
        p=sources[panel.get('redraw') or panel['asset']]
        tag=string.ascii_uppercase[i]; title=panel.get('title','')
        embedded=panel.get('embedded',False)
        require(not embedded or n==1, 'Precomposed/lettered PDF can be embedded only as sole panel')
        if embedded:
            require(not title,'Precomposed PDF must not acquire a second heading')
        if not embedded:
            require(title, f'Missing panel title for {group["id"]}/{tag}')
            writer=pdf.TextWriter(page.rect)
            writer.append((x,y+style['letter_pt']),tag,font=font,fontsize=style['letter_pt'])
            offset=style['letter_pt']+8
            require(font.text_length(title,fontsize=style['title_pt'])<=cw-offset,f'Panel title too long: {title}')
            writer.append((x+offset,y+style['letter_pt']),title,font=font,fontsize=style['title_pt'])
            writer.write_text(page,color=(.14,.17,.21))
        metrics=image_on(page,pdf.Rect(x,y+(0 if embedded else band),x+cw,y+ch),p,int(panel.get('page',1)))
        warnings=[]
        if metrics.get('minimum_text_pt') is not None and metrics['minimum_text_pt']<style['minimum_text_pt']:
            warnings.append('extractable text below threshold at PDF source size; LaTeX may shrink further')
        if metrics.get('raster_dpi_estimate',9999)<style['minimum_dpi']:
            warnings.append('effective raster DPI below threshold')
        if metrics.get('minimum_text_pt') is None and p.suffix.lower()=='.pdf':
            warnings.append('PDF text not measurable (raster, outlined, or text-free panel)')
        qc.append(dict(panel=tag,asset=panel['asset'],redraw=panel.get('redraw'),caption_status=panel.get('legend_status','reviewed in composite caption'),warnings=warnings,**metrics))
    d.save(output,garbage=4,deflate=True); d.close()
    return qc


def build(root, stage, inv, plan, cfg, allow):
    require(plan.get('status')=='approved' and plan.get('inventory_entry')==inv['entry'], 'Approve a plan for this inventory_entry before building')
    require(plan.get('inventory_sha256')==hashlib.sha256(json.dumps(inv,sort_keys=True,ensure_ascii=False).encode()).hexdigest(), 'Inventory changed: review fresh IDs, assets and text, then approve with the new hash')
    require(set(inv['warnings'])<=set(plan.get('approvals',{}).get('inventory_warnings',[])), 'Inventory warnings require explicit acknowledgment in the plan')
    groups=plan['main']; require(len(groups) in (4,5),'Plan must contain 4 or 5 main figures')
    require(len(set(g['id'] for g in groups))==len(groups),'Duplicate figure IDs')
    items = {a['id']:a for a in inv['files']}
    used = [p['asset'] for g in groups for p in g['panels']]
    require(len(set(used))==len(used),'Duplicate main assignment')
    unassigned=plan.get('exclusions',{})
    require(all(k in items and isinstance(v,str) and v.strip() and k not in used for k,v in unassigned.items()),'Exclusions must be known, unused asset IDs with reasons')
    main_ids={a['id'] for a in items.values() if a['kind']=='image' and a['tier']=='main'}
    require(set(used)<=main_ids and main_ids<=set(used)|set(unassigned),'Explicitly assign or exclude every main image occurrence')
    for p in used:
        require(items[p]['path'],'Assigned figure has no resolved input')
    redraws=plan.get('redraws',{})
    requested={p['redraw'] for g in groups for p in g['panels'] if p.get('redraw')}
    require(requested==set(redraws),'Unused or missing redraw specs')
    data=stage/'data'; data.mkdir()
    original=data/'original'; original.mkdir()
    copied={}; sources={}; archive={}
    for a in items.values():
        if not a['path']:
            continue
        p=inside(root,a['path']); require(sha(p)==a['sha256'],f'Input changed: {a["path"]}')
        if a['path'] not in copied:
            target=inside(original,a['path']); target.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(p,target); require(sha(target)==a['sha256'],f'Copy checksum mismatch: {target.name}')
            copied[a['path']]=target
        sources[a['id']]=copied[a['path']]
        archive[a['id']]=sources[a['id']].relative_to(stage).as_posix()
    for rel, digest in inv['tex_sources'].items():
        p=inside(root,rel); dest=inside(original,rel); dest.parent.mkdir(parents=True,exist_ok=True)
        require(sha(p)==digest,f'TeX source changed: {rel}'); shutil.copy2(p,dest)
    supplementary=[]
    for f in inv['floats']:
        if f.get('tex') and (f['tier']=='supplement' or 'table' in f['env']):
            folder='supplement_tex' if f['tier']=='supplement' else 'main_tables_tex'
            dest=data/folder/f'{f["id"]}.tex'; dest.parent.mkdir(exist_ok=True)
            dest.write_text(f['tex']+'\n',encoding='utf-8')
            supplementary.append(dict(float=f['id'], tier=f['tier'], labels=f['labels'], archive=dest.relative_to(stage).as_posix(), assets=f['assets']))
    provenance=[]
    for k,v in redraws.items():
        require(k not in sources,f'Redraw ID collides with asset: {k}')
        sources[k], audit=render(root,stage,k,v,allow); provenance.append(audit)
    style=dict(width_in=6.75,height_in=7.5,margin_pt=12,gap_pt=12,header_pt=22,letter_pt=15,title_pt=10,minimum_text_pt=6.5,minimum_dpi=300)
    style.update(cfg.get('style',{}))
    mapping={}; labels=set(); qc={}; tex=[]
    old_labels={l for f in inv['floats'] for l in f['labels']}
    for g in groups:
        require(re.fullmatch(r'Figure[1-5]',g['id']) and g.get('question','').strip() and g.get('caption_tex','').strip(), 'Each figure needs Figure1–5 ID, question and reviewed LaTeX caption')
        label=g['label']; require(LABEL.fullmatch(label) and label not in labels,'Invalid or duplicate figure label'); labels.add(label)
        for old in g.get('replace_labels',[]):
            require(old in old_labels and old not in mapping,f'Unknown or split label {old}: map by hand')
            mapping[old]=label
        qc[g['id']]=figure(stage,g,sources,style)
        tex.append('\\begin{figure}[!p]\n\\centering\n'+f'\\includegraphics[width=\\linewidth,height=.78\\textheight,keepaspectratio]{{data/{g["id"]}.pdf}}\n'+f'\\caption{{{g["caption_tex"]}}}\\label{{{label}}}\n'+'\\end{figure}\n')
    (stage/'main_figures.tex').write_text('\n'.join(tex),encoding='utf-8')
    jdump(stage/'manifest.json',dict(input=inv['entry'],archive=archive,float_tex=supplementary,redraws=provenance,quality=qc,reference_map=mapping,excluded_from_main=unassigned,outputs={p.relative_to(stage).as_posix():sha(p) for p in walk(stage,[])}))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('action',choices=['scan','build']); ap.add_argument('--root',required=True,type=Path)
    ap.add_argument('--tex',required=True); ap.add_argument('--config',required=True,type=Path)
    ap.add_argument('--out',required=True,type=Path); ap.add_argument('--plan',type=Path)
    ap.add_argument('--allow-redraw',action='store_true')
    a=ap.parse_args(); root=a.root.resolve(); out=a.out.resolve(); tex=inside(root,a.tex)
    require(root.is_dir() and tex.is_file(),'Project root or TeX file missing')
    require(not root.is_relative_to(out) and not out.exists(),'Output must be a new directory and must not contain the project')
    cfg=yaml.safe_load(a.config.read_text(encoding='utf-8')) or {}
    inv=inventory(root,tex,cfg,out)
    fingerprint=hashlib.sha256(json.dumps(inv,sort_keys=True,ensure_ascii=False).encode()).hexdigest()
    out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent,prefix='.figurekit-') as tmp:
        stage=Path(tmp)/'package'; stage.mkdir()
        jdump(stage/'inventory.json',inv)
        dump(stage/'project.yml',cfg)
        if a.action=='scan':
            n=int(cfg.get('main_count',5)); require(n in (4,5),'main_count must be 4 or 5')
            d=draft(inv,n); d['inventory_sha256']=fingerprint
            dump(stage/'plan.draft.yml',d)
        else:
            require(a.plan is not None,'build requires --plan')
            plan=yaml.safe_load(a.plan.read_text(encoding='utf-8'))
            dump(stage/'plan.approved.yml',plan)
            build(root,stage,inv,plan,cfg,a.allow_redraw)
        require(not out.exists(),'Output appeared during run')
        stage.rename(out)
    print(f'{a.action}: {len(inv["files"])} asset occurrences, {len(inv["floats"])} floats, {len(inv["warnings"])} inventory warnings → {out}')


if __name__=='__main__':
    try:
        main()
    except (ValueError,KeyError,OSError,subprocess.SubprocessError,yaml.YAMLError) as e:
        raise SystemExit(f'figurekit: {e}') from e
