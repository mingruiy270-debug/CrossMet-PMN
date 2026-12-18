"""Read-only, portable HTML reports. No calls to scoring or evaluation."""
from pathlib import Path
import collections, csv, gzip, json, math, re, shutil
from .io import table, jsonlines, local, write_json
from . import __version__

ASSETS=Path(__file__).parent/'report_assets'
PALETTE=json.loads((ASSETS/'palette.json').read_text(encoding='utf-8'))
BUDGETS=(10,20,50,100)
FIXED=('TIMP1','VEGFA','MXRA5','AHCY')

def dependencies():
    try:
        import jinja2, plotly, matplotlib
    except ImportError as ex:
        raise ValueError("HTML reports require crossmet-pmn[report]: Jinja2, Plotly, Matplotlib") from ex
    return {'jinja2':jinja2.__version__,'plotly':plotly.__version__,'matplotlib':matplotlib.__version__}

def safe_json(x):
    return json.dumps(x,ensure_ascii=False,allow_nan=False,separators=(',',':')).replace('<',r'\u003c').replace('>',r'\u003e').replace('&',r'\u0026').replace('\u2028',r'\u2028').replace('\u2029',r'\u2029')

def js(path,key,value):
    path.write_text('window.CM_DATA=window.CM_DATA||{};window.CM_DATA['+safe_json(key)+']='+safe_json(value)+';',encoding='utf-8')

def columnar(rows,fields):
    columns=[]
    for f in fields:
        vals=[r[f] for r in rows];unique=list(dict.fromkeys(vals))
        if len(unique)==1:columns.append({'constant':unique[0]})
        elif len(unique)<len(vals)/3:
            ix={v:i for i,v in enumerate(unique)};columns.append({'dictionary':unique,'codes':[ix[v] for v in vals]})
        else:columns.append({'values':vals})
    return {'fields':fields,'columns':columns,'count':len(rows),'encoding':'lossless_column_dictionary_v1'}

def finite(v):
    if v=='NA':return
    if not math.isfinite(float(v)):raise ValueError('nonfinite report number')

def key(r):return r['scenario'],r['method'],r['candidate_id']

def load_results(root):
    root=Path(root).resolve()
    run=json.loads((root/'run.json').read_text(encoding='utf-8'))
    if run.get('status')!='complete' or run.get('schema_version') not in ('6A.1','6D.1'):raise ValueError('report requires complete results (schema 6A.1 or 6D.1)')
    from .scoring import SCENARIOS, METHODS
    standard=run['schema_version']=='6D.1'
    if standard:
        from . import intake
        bundle=(root/run['input_bundle_relative_path']).resolve();_,recipe,_,_,_,_,_=intake.load(local(bundle,run['recipe_file']))
        if run['methods']!=recipe['methods'] or run['scenarios']!=recipe['scenarios'] or run['family']!=recipe['family'] or run['profile']!=recipe['profile'] or run['label_status']!=recipe['label_status'] or run['admission']!=json.loads((bundle/'admission.json').read_text(encoding='utf8')):raise ValueError('wrong standard task/admission')
        if recipe.get('analysis_scope'):
            from .specimen import SCOPE
            if any(run.get(k)!=v for k,v in SCOPE.items()):raise ValueError('missing/changed specimen scope in results')
    elif run['case_id'] not in SCENARIOS or run['scenarios']!=SCENARIOS[run['case_id']] or run['methods']!=METHODS[run['family']]:raise ValueError('wrong scenario/method contract')
    ranks=list(table(root/'rankings.tsv.gz'));facts=list(table(root/'evidence.tsv.gz'))
    dossiers=list(jsonlines(root/'dossiers.jsonl.gz'));index=list(table(root/'dossier_index.tsv'));ev=list(table(root/'evaluation.tsv'))
    for field,rows in [('ranking_rows',ranks),('evidence_rows',facts),('dossiers',dossiers),('evaluation_rows',ev)]:
        if run[field]!=len(rows):raise ValueError('result count mismatch '+field)
    ri={key(r):r for r in ranks}
    if len(ri)!=len(ranks):raise ValueError('duplicate ranking ID')
    sets=collections.defaultdict(set);identities={};refs={};shared={}
    numeric=['score_lower','score_upper','score_key','rank_all','rank_eligible','Primary','Lesion','D_lower','D_upper','S_lower','S_upper','K_lower','K_upper']+[f'w{k}_{t}' for k in BUDGETS for t in ('all','eligible')]
    for r in ranks:
        if r['scenario'] not in run['scenarios'] or r['method'] not in run['methods'] or r['family']!=run['family']:raise ValueError('ranking outside recipe')
        if r['target'] not in ('Lung','Liver') or r['target'].lower() not in r['scenario'].lower() and run['family']!='OP1':raise ValueError('wrong organ')
        for n in numeric:finite(r[n])
        if r['eligibility_frozen'] not in ('E0','E1','E2','E3'):raise ValueError('invalid eligibility')
        if r['eligibility_current_assessable'] not in ('True','False'):raise ValueError('invalid assessability')
        for k in BUDGETS:
            for t in ('all','eligible'):
                if not 0<=float(r[f'w{k}_{t}'])<=1:raise ValueError('invalid budget weight')
        if r['score_upper']!='NA' and float(r['score_upper'])+1e-12<float(r['score_lower']):raise ValueError('reversed bounds')
        expected_definition=r['method']+('_v2.1_frozen' if run['family']=='CRC' else ('_Borda_DSK' if run['family']=='OP1' else '_Borda_PSK') if r['method']=='domain_Borda' else '_'+run['family']+'_frozen')
        if standard:expected_definition=intake.definition(r['method'],run['profile'])
        if r['method_definition_id']!=expected_definition:raise ValueError('wrong method definition including Borda')
        sets[r['scenario'],r['method']].add(r['candidate_id'])
        ident=(r['gene'],r['target'],r['universe_id'],r['reference_id'])
        sk=(r['scenario'],r['candidate_id'])
        if sk in identities and identities[sk]!=ident:raise ValueError('cross-method identity/reference mismatch')
        identities[sk]=ident
        mr=(r['scenario'],r['method'])
        md=(r['method_definition_id'],r['universe_id'],r['reference_id'])
        if mr in refs and refs[mr]!=md:raise ValueError('mixed method or universe')
        refs[mr]=md
        for f in ('a_state','b_state','eligibility_frozen','eligibility_current_assessable'):
            q=sk+(f,)
            if q in shared and shared[q]!=r[f]:raise ValueError('inconsistent shared state')
            shared[q]=r[f]
    for sc in run['scenarios']:
        ss=[sets[sc,m] for m in run['methods']]
        if not ss[0] or any(s!=ss[0] for s in ss):raise ValueError('unequal method candidate universes')
    fi={f['evidence_id']:f for f in facts}
    if len(fi)!=len(facts):raise ValueError('duplicate evidence ID')
    di={(d['scenario'],d['candidate_id']):d for d in dossiers}
    selected={(r['scenario'],r['candidate_id']) for r in ranks if r['gene'] in FIXED or float(r['w20_eligible'])>0}
    if len(di)!=len(dossiers) or set(di)!=selected:raise ValueError('dossier selection inconsistent')
    used=set()
    for i,d in enumerate(dossiers,1):
        if len(d['ranking_contexts'])!=len(run['methods']) or {r['method'] for r in d['ranking_contexts']}!=set(run['methods']):raise ValueError('dossier method count/uniqueness')
        if (d['gene'],d['target'])!=identities.get((d['scenario'],d['candidate_id']),())[:2]:raise ValueError('dossier identity mismatch')
        if len(d['evidence_ids'])!=len(set(d['evidence_ids'])):raise ValueError('duplicate dossier fact reference')
        for r in d['ranking_contexts']:
            if (r['scenario'],r['candidate_id'])!=(d['scenario'],d['candidate_id']):raise ValueError('dossier cross-candidate ranking')
            actual=ri.get(key(r))
            if actual is None or any(str(v)!=str(actual.get(k)) for k,v in r.items()):raise ValueError('dossier ranking mismatch')
        for eid in d['evidence_ids']:
            f=fi.get(eid)
            if not f or (f['scenario'],f['candidate_id'])!=(d['scenario'],d['candidate_id']):raise ValueError('dangling/cross-scene evidence')
            used.add(eid)
        if i>len(index) or index[i-1]['jsonl_line']!=str(i) or index[i-1]['candidate_id']!=d['candidate_id'] or index[i-1]['scenario']!=d['scenario']:raise ValueError('dossier index mismatch')
    if used!=set(fi) or len(index)!=len(dossiers):raise ValueError('unlinked evidence/index')
    targets={sc:next(r['target'] for r in ranks if r['scenario']==sc) for sc in run['scenarios']}
    ek=set()
    for e in ev:
        k=(e['scenario'],e['method'],e['track'],e['budget'])
        if k in ek or e['scenario'] not in run['scenarios'] or e['method'] not in run['methods'] or e['track'] not in ('all_U0','E1_E2') or int(e['budget']) not in BUDGETS:raise ValueError('evaluation identity')
        ek.add(k)
        if (e['method_definition_id'],e['universe_id'])!=refs[e['scenario'],e['method']][:2]:raise ValueError('evaluation method/universe')
        for f in ('hits','qualified_hits','recall_all','recall_measured','recall_eligible','actual_budget'):finite(e[f])
        if e['label_version']!=(run['label_version'] if standard else 'PD1' if run['family']=='PA1' else 'BC1'):raise ValueError('wrong evaluation labels')
        if e['target']!=targets[e['scenario']]:raise ValueError('evaluation organ mismatch')
        a,m,q=(int(e[k]) for k in ('all_positives','measured_positives','eligible_positives'))
        h,hq,capacity=(float(e[k]) for k in ('hits','qualified_hits','actual_budget'))
        if not 0<=q<=m<=a or not 0<=capacity<=int(e['budget']) or not 0<=hq<=h+1e-12 or h>min(m,capacity)+1e-12 or hq>q+1e-12:raise ValueError('invalid evaluation denominators/hits')
        for field,numerator,den in (('recall_all',h,a),('recall_measured',h,m),('recall_eligible',hq,q)):
            if den==0:
                if e[field]!='NA':raise ValueError('undefined recall must be NA')
            elif e[field]=='NA' or abs(float(e[field])-numerator/den)>1e-12:raise ValueError('inconsistent recall arithmetic')
    if len(ek)!=(0 if standard and run['label_status']=='not_provided' else len(run['scenarios'])*len(run['methods'])*8):raise ValueError('incomplete evaluation grid')
    bundle=(root/run['input_bundle_relative_path']).resolve()
    recipe=json.loads(local(bundle,run['recipe_file']).read_text(encoding='utf-8'))
    if recipe['case_id']!=run['case_id'] or recipe['scenarios']!=run['scenarios'] or recipe['methods']!=run['methods']:raise ValueError('input/result mismatch')
    sources={s['source_id']:s for s in jsonlines(local(bundle,recipe['sources']))}
    components=list(table(local(bundle,recipe['components'])))
    contexts=list(table(local(bundle,recipe['context']))) if 'context' in recipe else []
    ci={(('CRC41258_'+c['target']) if run['family']=='CRC' else c['scenario'],c.get('gene_key',c.get('gene'))):c for c in components}
    if len(ci)!=len(components):raise ValueError('duplicate input identity')
    for r in ranks:
        c=ci.get((r['scenario'],r['gene']))
        if c is None:raise ValueError('ranking not in component universe')
        cid='NCBIGene:'+c['entrez_id'] if run['family']=='CRC' else c['candidate_id']
        if cid!=r['candidate_id']:raise ValueError('component stable ID mismatch')
        ref=json.dumps({k:c[k] for k in c if k.endswith('reference_id')},sort_keys=True,ensure_ascii=False) if run['family']=='CRC' else c['reference_id']
        if r['reference_id']!=ref or r['universe_id']!=c['universe_id']:raise ValueError('component reference/universe mismatch')
        for field in ('Primary','Lesion','D_lower','S_lower','S_upper','K_lower','K_upper','a_state','b_state','a_lower','a_upper','b_lower','b_upper','eligibility_frozen','eligibility_current_assessable'):
            if str(r[field])!=str(c.get(field,'NA')):raise ValueError('changed input projection '+field)
    context_index={(c['target'],c.get('gene_key',c.get('gene'))):c for c in contexts}
    source_preview={}
    for f in facts:
        sk=(f['scenario'],f['candidate_id'])
        if sk not in identities or identities[sk][:2]!=(f['gene'],f['target']):raise ValueError('fact identity mismatch')
        kind=f['source_kind'];val=json.loads(f['value_json'])
        if kind=='file':
            if f['source_root_id']!='input_bundle':raise ValueError('invalid source root')
            local(bundle,f['source_relative_path'])
            sel=json.loads(f['source_selector_json'])
            if sel['type']=='source_id':
                s=sources.get(sel['value'])
                if s is None:raise ValueError('missing source ID')
                from .validation import snapshot_value
                if snapshot_value(s)!=val:raise ValueError('source value mismatch')
                source_preview[f['evidence_id']]=s
            elif f['assertion_id'] in ('components','formal_context'):
                matched=ci.get((f['scenario'],f['gene'])) if f['assertion_id']=='components' else context_index.get((f['target'],f['gene']))
                matches=[] if matched is None else [matched]
                if len(matches)!=1 or matches[0]!=val:raise ValueError('component/context source mismatch')
                source_preview[f['evidence_id']]={'rows':matches,'file':f['source_relative_path'],'selector':sel,'scope':'loaded_input_projection'}
            else:raise ValueError('unsupported source selector')
        elif kind=='rule':
            schema=json.loads((Path(__file__).parent/'schema.json').read_text(encoding='utf-8'))
            if f['rule_id'] not in schema['rules']:raise ValueError('unknown rule')
            source_preview[f['evidence_id']]={'rule_id':f['rule_id'],**schema['rules'][f['rule_id']]}
        elif kind=='primary_literature':
            if not f['source_path_or_doi'].startswith(('https://','http://')):raise ValueError('invalid literature URL')
            source_preview[f['evidence_id']]={'url':f['source_path_or_doi'],'locator':f['source_locator'],'scope':'inherited_fact_not_new_original_review'}
        else:raise ValueError('unsupported source kind')
    return run,ranks,facts,dossiers,ev,source_preview

def load_context(path):
    if not path:return {'status':'not_loaded','records':[],'sources':{}}
    path=Path(path).resolve();cfg=json.loads(path.read_text(encoding='utf-8'))
    if cfg['schema_version']!='6B.context.1':raise ValueError('context schema')
    rows=list(table(local(path.parent,cfg['records'])))
    sources={s['context_id']:s for s in jsonlines(local(path.parent,cfg['sources']))}
    if len(rows)!=cfg['count'] or len({r['row_id'] for r in rows})!=len(rows):raise ValueError('context count/duplicates')
    for r in rows:
        if r['record_type']!='context' or r['row_id'] not in sources:raise ValueError('context row/source missing')
        if json.loads(r['payload_json'])!=sources[r['row_id']]['value']:raise ValueError('context projection mismatch')
    return {'status':'inherited_source_projection_checked_not_recomputed','records':rows,'sources':sources}

def contribution(r):
    m=r['method']
    defs={'D1':[('D','D_lower',1/3),('S','S_lower',1/3),('K','K_lower',1/3)],
          'source_D':[('P','Primary',1/3),('S','S_lower',1/3),('K','K_lower',1/3)],
          'S_K':[('S','S_lower',.5),('K','K_lower',.5)]}
    return [{'component':a,'field':b,'weight':w,'value':float(r[b])*w} for a,b,w in defs.get(m,[])]

def make_figures(out,sc,rows,ev,serial):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import plotly.graph_objects as go
    plt.rcParams.update({'font.size':10,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})
    primary='source_D' if rows[0]['family'] in ('PA1','LOCAL_source') else 'D1'
    chosen=sorted([r for r in rows if r['method']==primary and float(r['w20_eligible'])>0],key=lambda r:(float(r['rank_eligible']),r['candidate_id']))
    caption=rows[0]["study"]+" · "+rows[0]["target"]
    specs=[]
    for start in range(0,len(chosen),25):
        page=chosen[start:start+25]
        specs.append(dict(kind='components',title=caption+' · '+primary+' · extracellular Top20 (including ties)',rows=page))
    if ev:specs.append(dict(kind='recovery',title=caption+' · extracellular candidate budgets',rows=[e for e in ev if e['scenario']==sc and e['track']=='E1_E2']))
    for gene in FIXED:
        rr=[r for r in rows if r['gene']==gene]
        if rr:specs.append(dict(kind='fixed',title=caption+' · '+gene+' · candidate ranks (lower is earlier)',rows=rr))
    charts=[]
    for i,s in enumerate(specs):
        name=f's{serial}_fig{i+1}';rr=s['rows'];kind=s['kind'];fig,ax=plt.subplots(figsize=(10,max(3,len(rr)*.23 if kind=='components' else 4.5)),layout='constrained')
        traces=[]
        if kind=='components':
            labels=[r['gene'] for r in rr];bottom=[0.]*len(rr)
            for part,color in zip(('D','S','K'),tuple(PALETTE['domains'][k] for k in ('D','S','K'))):
                cc=[contribution(r) for r in rr];j=('D','S','K').index(part)
                vv=[c[j]['value'] for c in cc];display='P' if primary=='source_D' and part=='D' else part
                ax.barh(labels,vv,left=bottom,label=display,color=color);bottom=[a+b for a,b in zip(bottom,vv)]
                traces.append({'type':'bar','orientation':'h','name':display,'y':labels,'x':vv,'marker':{'color':color}})
            ax.invert_yaxis();ax.legend();ax.set_xlabel('Contribution to the ranking score')
        elif kind=='recovery':
            for mi,m in enumerate(dict.fromkeys(r['method'] for r in rr)):
                ee=sorted([r for r in rr if r['method']==m],key=lambda r:int(r['budget']))
                yy=[None if r['evaluation_status']=='not_evaluated_no_labels' or int(r['all_positives'])==0 else float(r['hits']) for r in ee]
                xx=[int(r['budget']) for r in ee]
                ax.plot(xx,[float('nan') if v is None else v for v in yy],marker=('o','s','^','D','v','P','X','<','>','h','*','p','8')[mi%13],linestyle='none',label=m,color=PALETTE['methods'][m])
                traces.append({'type':'scatter','mode':'markers','name':m,'x':xx,'y':yy,'marker':{'color':PALETTE['methods'][m],'symbol':mi%13,'size':9}})
            if not any(int(r['all_positives'])>0 for r in rr):ax.text(.5,.5,'Not evaluated — no strict labels',ha='center',transform=ax.transAxes)
            ax.set_xticks(BUDGETS);ax.set_xlabel('Candidate budget');ax.set_ylabel('Expected known-support hits');ax.legend(fontsize=7,ncol=2)
        else:
            yy=[None if r['rank_eligible']=='NA' else float(r['rank_eligible']) for r in rr];xx=[r['method'] for r in rr]
            ax.barh(xx,[float('nan') if v is None else v for v in yy],color=[PALETTE['methods'][r['method']] for r in rr]);ax.invert_yaxis();ax.set_xlabel('Extracellular-candidate rank; NA = outside scope')
            if all(v is None for v in yy):ax.text(.5,.5,'No eligible rank for this candidate',ha='center',transform=ax.transAxes)
            traces=[{'type':'bar','orientation':'h','name':'Extracellular-candidate rank','y':xx,'x':yy,'marker':{'color':[PALETTE['methods'][r['method']] for r in rr]}}]
        ax.set_title(s['title'],fontsize=10)
        for ext in ('svg','png'):fig.savefig(out/'figures'/f'{name}.{ext}',dpi=140)
        plt.close(fig)
        data={'id':name,**s,'traces':traces,'source_file':'evaluation.tsv' if kind=='recovery' else 'rankings.tsv.gz','source_keys':['scenario','method','candidate_id'] if kind!='recovery' else ['scenario','method','track','budget']}
        write_json(out/'figures'/f'{name}.json',data)
        charts.append(data)
    return charts

def build_report(results,out,context=None):
    versions=dependencies()
    results=Path(results).resolve();out=Path(out).resolve()
    run,ranks,facts,dossiers,ev,previews=load_results(results)
    bundle=(results/run['input_bundle_relative_path']).resolve()
    for src in (results,bundle):
        if out==src or out.is_relative_to(src) or src.is_relative_to(out):raise ValueError('report output must be separate from results/input')
    if out.exists() and (not out.is_dir() or any(out.iterdir())):raise ValueError('report output must be new or empty')
    ctx=load_context(context)
    out.mkdir(parents=True,exist_ok=True)
    state={'status':'rendering','report_schema':'6D.1' if run['schema_version']=='6D.1' else '6B.1','scientific_schema':run['schema_version'],'package_version':__version__,'case_id':run['case_id'],'redistribution_status':run['redistribution_status'],'dependencies':versions,'scientific_results_modified':False,'context_status':ctx['status']}
    write_json(out/'report.json',state)
    try:
        from jinja2 import Environment,FileSystemLoader,select_autoescape
        from plotly.offline import get_plotlyjs
        for d in ('assets','data','sources','figures'): (out/d).mkdir()
        for name in ('app.js','style.css','logo.svg','palette.json'):shutil.copyfile(ASSETS/name,out/'assets'/name)
        shutil.copyfile(ASSETS/'Plotly-LICENSE.txt',out/'assets/Plotly-LICENSE.txt')
        for name in ('THIRD_PARTY.md','CellChat-GPL-3.0.txt','Project-LICENSE.txt'):
            shutil.copyfile(ASSETS/name,out/'assets'/name)
        (out/'assets/plotly.min.js').write_text(get_plotlyjs(),encoding='utf-8')
        # Sources are explicit projections. No original author filesystem is needed by the viewer.
        write_json(out/'sources/evidence_sources.json',previews)
        if run['schema_version']=='6D.1':
            from .intake import read_config,background
            cfg=read_config(bundle/'source/config.json');bgpath=local(bundle/'source',cfg['background']);bg,br,_,refs=background(bgpath,cfg['cancer'],cfg['targets'])
            write_json(out/'sources/admission_background.json',dict(admission=run['admission'],coverage=list(table(bundle/'coverage.tsv')),background=bg,rows=br,references=refs))
        write_json(out/'sources/history_sources.json',ctx['sources'])
        write_json(out/'sources/history_records.json',ctx['records'])
        js(out/'data/history.js','history',ctx)
        scenes=[]
        fields=list(ranks[0])
        for n,sc in enumerate(run['scenarios']):
            rr=[r for r in ranks if r['scenario']==sc];ff=[f for f in facts if f['scenario']==sc];dd=[d for d in dossiers if d['scenario']==sc]
            per=[e for e in ev if e['scenario']==sc]
            scene=dict(id=sc,page=f'scene-{n+1}.html',target=rr[0]['target'],study=rr[0]['study'],family=run['family'],cancer=rr[0]['cancer'],methods=run['methods'],
                       n_candidates=len(rr)//len(run['methods']),n_dossiers=len(dd),universe=rr[0]['universe_id'],reference=rr[0]['reference_id'],method_files={},
                       evidence_file=f'data/evidence-{n}.js',figures_file=f'data/figures-{n}.js')
            for j,m in enumerate(run['methods']):
                filename=f'data/ranks-{n}-{j}.js';scene['method_files'][m]=filename
                js(out/filename,sc+'|'+m,columnar([r for r in rr if r['method']==m],fields))
            js(out/scene['evidence_file'],sc+'|evidence',{'facts':ff,'dossiers':dd,'sources':{f['evidence_id']:previews[f['evidence_id']] for f in ff}})
            charts=make_figures(out,sc,rr,ev,n)
            js(out/scene['figures_file'],sc+'|figures',charts)
            scene['evaluation']=per;scenes.append(scene)
            # Read-only display counts: deduplicate method rows, never recalculate S or ranks.
            scene['source_readout_missing_candidates']=len({r['candidate_id'] for r in rr if r.get('S_fibroblast') in ('NA','',None) or r.get('S_malignant') in ('NA','',None)})
        meta={'run':run,'scenes':scenes,'context_status':ctx['status'],'context_count':len(ctx['records']),'report_schema':state['report_schema'],'report_package_version':__version__,'palette':PALETTE}
        js(out/'data/meta.js','meta',meta)
        env=Environment(loader=FileSystemLoader(ASSETS),autoescape=select_autoescape(['html']))
        template=env.get_template('shell.html')
        (out/'index.html').write_text(template.render(title='CrossMet-PMN',initial_scene='',package_version=__version__),encoding='utf-8')
        for sc in scenes:(out/sc['page']).write_text(template.render(title='CrossMet-PMN · '+sc['study']+' · '+sc['target'],initial_scene=sc['id'],package_version=__version__),encoding='utf-8')
        state.update(status='complete',ranking_rows=len(ranks),dossiers=len(dossiers),evaluation_rows=len(ev),context_rows=len(ctx['records']),evidence_rows=len(facts),scene_pages=len(scenes),entry='index.html')
        write_json(out/'report.json',state)
        return state
    except Exception as ex:
        state.update(status='failed',error=type(ex).__name__+': '+str(ex))
        try:write_json(out/'report.json',state)
        except OSError:pass
        raise



def collection_index(root):
    """Build a local entry for already completed child reports; no scientific aggregation."""
    root=Path(root)
    cases={
        'crc41258': ('CRC','GSE41258','Lung · Liver','Primary and lesion expression'),
        'pdac62452-main': ('PDAC','GSE62452','Liver · Lung','Source ranking'),
        'op1-gse6988': ('CRC','GSE6988','Liver','13 methods, including ties'),
    }
    if (root/'reports').is_dir():
        cases=dict(zip(('reports/'+k for k in ('frozen_crc41258','frozen_pa1_main','frozen_op1_gse6988')),cases.values()))
        cases.update({
            'reports/raw_crc_rma':('CRC','GSE41258','Lung · Liver','CEL/RMA · Joint and source rankings'),
            'reports/raw_pdac_rma':('PDAC','GSE62452','Lung · Liver','CEL/RMA · Source ranking'),
            'reports/raw_brca_specimen':('Breast cancer','GSE42568','Lung','CEL/RMA · Specimen-level exploration'),
        })
    assets=next(iter(cases))+'/assets'
    cards=[]
    for case,(cancer,study,organs,methods) in cases.items():
        r=json.loads((root/case/'report.json').read_text(encoding='utf-8'))
        if r['status']!='complete' or not (root/case/'index.html').is_file():
            raise ValueError('Missing or incomplete report: '+case)
        cards.append(f"""<article class="panel study-card"><div class="kicker">{cancer} · {organs}</div>
        <h2>{study}</h2><p>{methods}</p><p>{r["ranking_rows"]:,} ranking records · {r["dossiers"]:,} dossiers</p>
        <div class="card-links"><a href="{case}/index.html">Open report / 打开报告 →</a></div></article>""")
    split='<h2 style="margin-top:32px">CEL/RMA expression data / 芯片数据重新拟合</h2><div class="cards">'+''.join(cards[3:])+'</div>' if len(cards)>3 else ''
    html=f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
    <meta name="viewport" content="width=device-width, initial-scale=1">
    <title>CrossMet-PMN · Study reports</title><link rel="stylesheet" href="{assets}/style.css">
    <style>body{{display:block;height:auto;overflow:auto}}main{{padding:24px;max-width:1220px;margin:auto}}.cards{{grid-template-columns:repeat(auto-fit,minmax(min(280px,100%),1fr))}}article a{{text-decoration:underline}}</style>
    </head><body><main><div class="kicker">CrossMet-PMN {__version__} · Offline / 离线</div>
    <h1>Study reports / 研究报告</h1><p>Choose a study, then select the organ to explore the rankings and evidence.<br>选择研究和靶器官，查看候选排序与证据。</p>
    <h2>Primary study examples / 论文分析示例</h2><div class="cards">{''.join(cards[:3])}</div>{split}
    </main></body></html>"""
    (root/'index.html').write_text(html,encoding='utf-8')
