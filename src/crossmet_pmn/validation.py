from pathlib import Path
import json,math,collections
from .io import table,jsonlines,local
from .scoring import SCENARIOS,METHODS,normalized_key
from . import crc,external

def snapshot_value(s):
    kind=s['transform'];rows=s['rows']
    if kind=='single':
        if len(rows)!=1:raise ValueError('source row cardinality')
        return rows[0]
    if kind=='list':return rows
    if kind=='AHCY':
        if not rows or any(r['gene_key']!='AHCY' or float(r['a'])!=0 for r in rows):raise ValueError('AHCY annotation mismatch')
        return {}
    if kind=='PA1_identity':
        if not s.get('annotation_rules') or any(r['profile']!='main' or r['admitted'].lower()!='true' for r in rows):raise ValueError('invalid identity evidence')
        pairs={(r['lineage'],r['donor']) for r in rows}
        if len(pairs)!=len(rows):raise ValueError('duplicate source donor')
        c=collections.Counter(x[0] for x in pairs)
        return {'main_fibroblast_donors':c['fibroblast'],'main_putative_malignant_donors':c['malignant_epithelial'],'source':'GSE155698'}
    raise ValueError('unknown source transform')

def load_recipe(path):
    path=Path(path).resolve();root=path.parent;r=json.loads(path.read_text(encoding='utf-8'))
    if r.get('schema_version')=='6D.1':
        from .intake import load
        return load(path)
    if r.get('schema_version')!='6A.1' or r.get('case_id') not in SCENARIOS:raise ValueError('unsupported recipe schema or case')
    family={'crc41258':'CRC','pdac62452-main':'PA1','op1-gse6988':'OP1'}[r['case_id']]
    if r.get('family')!=family or r.get('scenarios')!=SCENARIOS[r['case_id']] or r.get('methods')!=METHODS[family] or r.get('budgets')!=[10,20,50,100]:raise ValueError('recipe changes frozen task/method/budget')
    paths={k:local(root,r[k]) for k in ['components','facts','sources','labels']}
    rows=list(table(paths['components']));context={}
    if not rows or any(k.lower().startswith(('score','rank','hit','expected','w10','w20','w50','w100')) for k in rows[0]):raise ValueError('answers forbidden or empty components')
    if r['label_version']!=('PD1' if family=='PA1' else 'BC1'):raise ValueError('wrong frozen label version')
    if family=='CRC':
        cfg=json.loads(local(root,r['crc_config']).read_text(encoding='utf-8'));crc.validate(rows,cfg)
        if cfg.get('version')=='6A.1':
            for field,recipe_field in [('input','components'),('curated','facts'),('context','context')]:
                if cfg.get(field)!=r[recipe_field]:
                    raise ValueError('GSE41258 file differs from recipe: '+field)
        cc=list(table(local(root,r['context'])));context={(q['target'],q['gene_key']):q for q in cc}
        if len(context)!=len(rows) or set(context)!={(q['target'],q['gene_key']) for q in rows}:raise ValueError('context identity coverage')
        for q in rows:
            c=context[q['target'],q['gene_key']]
            if q['entrez_id']!=c['entrez_id']:raise ValueError('context stable ID mismatch')
            for prefix in ('primary','lesion'):
                for field in ('estimate','SE','df','CI_lower','CI_upper','P_two','P_up','BH','BY'):
                    v=float(c[prefix+'_'+field])
                    if not math.isfinite(v) or (field in ('SE','df') and v<=0) or (field in ('P_two','P_up','BH','BY') and not 0<=v<=1):raise ValueError('invalid formal context')
    else:
        if {q['scenario'] for q in rows}!=set(r['scenarios']):raise ValueError('wrong scenario set')
        for sc in r['scenarios']:external.method_values([q for q in rows if q['scenario']==sc])
        for q in rows:
            if q['eligibility_frozen'] not in ('E0','E1','E2','E3'):raise ValueError('unknown qualification')
            if q['eligibility_current_assessable'] not in ('True','False'):raise ValueError('invalid assessability')
            if q['a_state']=='mapping_ambiguous':
                if q['a_value']!='NA' or float(q['a_lower'])!=0 or float(q['a_upper'])!=1 or q['eligibility_current_assessable']!='False':raise ValueError('ambiguous annotation state')
            elif q['a_state'] in ('queried_supported','queried_no_qualifying_record'):
                v=1 if q['a_state']=='queried_supported' else 0
                if any(float(q[k])!=v for k in ('a_value','a_lower','a_upper')):raise ValueError('annotation support mismatch')
            else:raise ValueError('unknown annotation state')
            n,u=int(q['n_receivers']),int(q['n_unknown_receivers']);lo,hi=float(q['b_lower']),float(q['b_upper'])
            if not 0<=u<=n:raise ValueError('receiver denominator')
            state=q['b_state']
            if n==0:
                if (lo,hi)!=(0,1) or state!='no_known_receiver':raise ValueError('empty receiver semantics')
            elif u:
                if abs(hi-lo-u/n)>1e-12 or state!='partial_unknown_receiver':raise ValueError('partial receiver bounds')
            elif lo!=hi or state!=('measured_no_available_receiver' if hi==0 else 'measured_available_receiver'):raise ValueError('observed receiver state')
    nk={normalized_key(q,family):q for q in rows}
    if len(nk)!=len(rows):raise ValueError('duplicate normalized key')
    sources=list(jsonlines(paths['sources']));si={s['source_id']:s for s in sources}
    if len(si)!=len(sources):raise ValueError('duplicate source key')
    facts=list(jsonlines(paths['facts']));seen=set()
    for f in facts:
        key=(f['scenario'],f['candidate_id'],f['assertion_id'])
        if key in seen:raise ValueError('duplicate fact key')
        seen.add(key);n=nk.get((f['scenario'],f['gene']))
        if n is None:raise ValueError('fact outside scene')
        cid='NCBIGene:'+n['entrez_id'] if family=='CRC' else n['candidate_id']
        if cid!=f['candidate_id'] or f['target']!=n['target']:raise ValueError('fact identity/organ mismatch')
        if f['source_kind']=='file':
            if f['source_root_id']!='bundle' or f['source_relative_path']!=r['sources']:raise ValueError('wrong source root/path')
            sel=json.loads(f['source_selector_json'])
            if sel.get('type')!='source_id' or sel.get('value') not in si:raise ValueError('wrong source row key')
            s=si[sel['value']]
            if snapshot_value(s)!=json.loads(f['value_json']):raise ValueError('source projection mismatch')
        elif f['source_kind']=='primary_literature':
            if not f['source_path_or_doi'].startswith(('https://','http://')) or not f['source_locator']:raise ValueError('literature locator missing')
        else:raise ValueError('frozen facts cannot impersonate runtime rules')
    labels=list(table(paths['labels']));ls=set()
    for label in labels:
        key=(label['cancer'],label['target'],label['stable_factor_id'])
        if key in ls or label['cancer']!=('PDAC' if family=='PA1' else 'CRC') or label['role']!='source_export' or label['evidence_tier']!='strict':raise ValueError('wrong/duplicate benchmark label')
        ls.add(key)
    return root,r,rows,context,facts,si,labels
