from pathlib import Path
import argparse,json,sys,os
from . import __version__
from .io import write_json,write_table,write_jsonlines,table
from .validation import load_recipe
from .scoring import score
from .evidence import export,FIELDS
from .evaluation import evaluate

def run(recipe_path,out):
    bundle,recipe,rows,context,facts,sources,labels=load_recipe(recipe_path)
    out=Path(out).resolve()
    if out==bundle or out.is_relative_to(bundle) or bundle.is_relative_to(out):raise ValueError('output must be separate from input bundle')
    if out.exists() and (not out.is_dir() or any(out.iterdir())):raise ValueError('output must be new or empty')
    out.mkdir(parents=True,exist_ok=True)
    state=dict(status='running',package_version=__version__,schema_version=recipe['schema_version'],case_id=recipe['case_id'],family=recipe['family'],
       scenarios=recipe['scenarios'],methods=recipe['methods'],budgets=recipe['budgets'],input_layer='frozen_processed_components',
       input_bundle_relative_path=os.path.relpath(bundle,out).replace('\\','/'),recipe_file=Path(recipe_path).name,redistribution_status=recipe['redistribution_status'],
       limitations=['incomplete_labels','shared_frozen_resources','not_PMN_causality','processed_inputs_not_raw_reconstruction'],published=False)
    if recipe['schema_version']=='6D.1':
        state.update(profile=recipe['profile'],cancer=recipe['cancer'],label_version=recipe['label_version'],label_status=recipe['label_status'],admission=json.loads((bundle/'admission.json').read_text(encoding='utf8')),input_layer='admitted_processed_'+json.loads((bundle/'admission.json').read_text(encoding='utf8'))['input_kind'])
    if state.get('admission',{}).get('upstream_model_refitted'):
        state['input_layer']='GEO_CEL_fixed_RMA_R_fitted_statistics'
        state['limitations']=[v for v in state['limitations'] if v!='processed_inputs_not_raw_reconstruction']+['new_raw_preprocessing_does_not_replace_legacy_results']
    if recipe.get('analysis_scope'):
        from .specimen import SCOPE
        state.update(SCOPE);state['limitations']+=['unverified_specimen_independence_may_affect_ranking','formal_inference_withheld']
    write_json(out/'run.json',state)
    try:
        rankings=score(rows,recipe);ev,ds,di=export(rows,rankings,context,facts,recipe);evaluation=evaluate(rankings,labels,recipe['label_version']) if recipe.get('label_status')!='not_provided' else []
        if recipe['schema_version']=='6D.1':
            for q in evaluation:q.update(denominator_policy='frozen_labels_current_universe_background_eligibility',result_state='deterministic_recomputed_current_rankings_frozen_labels')
        write_table(out/'rankings.tsv.gz',rankings);write_table(out/'evidence.tsv.gz',ev,FIELDS)
        write_jsonlines(out/'dossiers.jsonl.gz',ds);write_table(out/'dossier_index.tsv',di,['scenario','candidate_id','gene','target','jsonl_line','n_methods','n_facts','manual_status'])
        from .intake import EVALUATION_FIELDS
        write_table(out/'evaluation.tsv',evaluation,EVALUATION_FIELDS if not evaluation else None)
        state.update(status='complete',ranking_rows=len(rankings),evidence_rows=len(ev),dossiers=len(ds),evaluation_rows=len(evaluation))
        write_json(out/'run.json',state);return state
    except Exception as ex:
        state.update(status='failed',error=type(ex).__name__+': '+str(ex))
        try:write_json(out/'run.json',state)
        except OSError:pass
        raise

def audit_inherited(inp,out):
    from .external import num
    inp=Path(inp).resolve();out=Path(out).resolve()
    if inp==out or out.exists():raise ValueError('refuse overwrite')
    rr=list(table(inp));seen=set()
    if not rr:raise ValueError('empty inherited input')
    for i,r in enumerate(rr):
        if not r.get('source_path') or not r.get('source_row_key'):raise ValueError('missing provenance fields')
        identity=r.get('row_id',str(i))
        if identity in seen:raise ValueError('duplicate inherited ID')
        seen.add(identity)
        for k in ('score','score_lower','hits','recall_all'):
            if k in r and r[k] not in ('','NA'):num(r[k])
        r.update(input_result_state=r.get('result_state','unknown'),result_state='imported_format_validated',format_validation_status='passed',source_verification_status='not_performed_by_this_command')
    write_table(out,rr);return dict(status='imported_format_validated',rows=len(rr),source_verified=False)

def main(argv=None):
    ap=argparse.ArgumentParser(prog='crossmet',description='Candidate prioritisation and evidence audit. Scores are not PMN probabilities. Frozen examples and new CEL/RMA runs have distinct result identities.')
    ap.add_argument('--version',action='version',version=__version__);sub=ap.add_subparsers(dest='command',required=True)
    descriptions={'validate': 'Check a declared input contract without scoring', 'run': 'Score admitted components and export evidence; labels do not affect ranking', 'audit-inherited': 'Import and format-check results; does not verify source tables', 'report': 'Browse completed results offline without recomputing scores', 'prepare': 'Join supported local inputs and fixed background; no ranking', 'inspect': 'Inspect GEO metadata and unresolved design; no expression fitting', 'fetch': 'Download only files declared in a supported fixed CEL recipe', 'doctor': 'Check R and required packages without installing them', 'fit-expression': 'Fit a supported fixed CEL recipe; keep new RMA results separate'}
    for name in ('validate','run'):
        p=sub.add_parser(name,help=descriptions[name],description=descriptions[name]);p.add_argument('--recipe',required=True)
        if name=='run':
            p.add_argument('--out',required=True);p.add_argument('--report',choices=['none','html'],default='none')
    p=sub.add_parser('audit-inherited',help=descriptions['audit-inherited'],description=descriptions['audit-inherited']);p.add_argument('--input',required=True);p.add_argument('--out',required=True)
    p=sub.add_parser('report',help=descriptions['report'],description=descriptions['report']);p.add_argument('--results',required=True);p.add_argument('--out',required=True);p.add_argument('--context')
    p=sub.add_parser('prepare',help=descriptions['prepare'],description=descriptions['prepare']);p.add_argument('--config',required=True);p.add_argument('--out',required=True)
    p=sub.add_parser('inspect',help=descriptions['inspect'],description=descriptions['inspect']);g=p.add_mutually_exclusive_group(required=True);g.add_argument('--gse');g.add_argument('--metadata');p.add_argument('--out',required=True)
    p=sub.add_parser('fetch',help=descriptions['fetch'],description=descriptions['fetch']);p.add_argument('--config',required=True);p.add_argument('--out',required=True)
    for name in ('doctor','fit-expression'):
        p=sub.add_parser(name,help=descriptions[name],description=descriptions[name]);p.add_argument('--rscript',required=True);p.add_argument('--r-library');p.add_argument('--r-temp')
        if name=='doctor':p.add_argument('--profile',choices=['all','brca'],default='all')
        if name=='fit-expression':p.add_argument('--config',required=True);p.add_argument('--raw',required=True);p.add_argument('--out',required=True)
    a=ap.parse_args(argv)
    try:
        if a.command=='doctor':
            from .raw_expression import doctor
            result=doctor(a.rscript,a.r_library,a.r_temp,a.profile)
        elif a.command=='fetch':
            from .raw_expression import fetch
            result=fetch(a.config,a.out)
        elif a.command=='fit-expression':
            from .raw_expression import fit_expression
            result=fit_expression(a.config,a.raw,a.out,a.rscript,a.r_library,a.r_temp)
        elif a.command=='prepare':
            from .intake import prepare
            result=prepare(a.config,a.out)
        elif a.command=='inspect':
            from .geo_inspect import inspect
            result=inspect(a.out,a.gse,a.metadata)
            result={k:result[k] for k in ('status','inspection_status','source','gse','declared_samples','retrieved_samples','missing_samples','errors','blocking_reasons','profile_admitted','expression_downloaded','scientific_outputs_written')}
        elif a.command=='validate':
            _,r,rows,_,facts,_,_=load_recipe(a.recipe);result=dict(status='validated_for_specimen_exploration' if r.get('analysis_scope') else ('validated_for_profile' if r['schema_version']=='6D.1' else 'validated_for_frozen_profile'),case_id=r['case_id'],rows=len(rows),facts=len(facts),scientific_outputs_written=False)
        elif a.command=='run':
            if a.report=='html':
                from .report import dependencies
                dependencies()
            result=run(a.recipe,a.out)
            if a.report=='html':
                from .report import build_report
                try:result={'analysis_status':'complete','report':build_report(a.out,str(a.out)+'_report')}
                except Exception as ex:raise ValueError('analysis_complete/report_failed: '+str(ex)) from ex
        elif a.command=='report':
            from .report import build_report
            result=build_report(a.results,a.out,a.context)
        else:result=audit_inherited(a.input,a.out)
        print(json.dumps(result,ensure_ascii=False));return 0
    except (ValueError,KeyError,TypeError,OSError,EOFError,OverflowError) as e:
        print('CrossMet error: '+str(e),file=sys.stderr);return 2
