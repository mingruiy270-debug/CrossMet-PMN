"""Explicit processed-input admission; no expression fitting or resource updates."""
from pathlib import Path
import collections,json,math,re,shutil
from .io import table,jsonlines,local,write_json,write_table,write_jsonlines
from . import crc,external

METHODS={'joint':['D1','source_D','S_K'],'source':['source_D','S_only','S_K','K_only','primary_only','primary_effect','domain_Borda']}
BUDGETS=[10,20,50,100]
BACKGROUND_FIELDS=['S_fibroblast','S_malignant','S_lower','S_upper','a_value','a_lower','a_upper','a_state','b_value','b_lower','b_upper','b_state','K_lower','K_upper','n_receivers','n_unknown_receivers','eligibility_frozen','eligibility_current_assessable','eligibility_reason_current']
EVALUATION_FIELDS=['scenario','method','method_definition_id','universe_id','target','track','budget','actual_budget','all_positives','measured_positives','eligible_positives','hits','qualified_hits','recall_all','recall_measured','recall_eligible','label_version','evaluation','evaluation_status','result_state','denominator_policy','limitation']
class AdmissionError(ValueError):
    def __init__(self,message,status='needs_design_resolution'):super().__init__(message);self.status=status

def require(ok,message,status='needs_design_resolution'):
    if not ok:raise AdmissionError(message,status)
def number(v):
    try:x=float(v)
    except (ValueError,TypeError):raise AdmissionError('invalid numeric value','failed')
    require(math.isfinite(x),'nonfinite numeric value','failed');return x
def read_config(path):return json.loads(Path(path).read_text(encoding='utf-8-sig'))
def unique(rows,keys):
    d={}
    for r in rows:
        k=tuple(r[z] for z in keys);require(k not in d and all(x not in ('','NA') for x in k),'duplicate/missing key: '+str(keys),'failed');d[k]=r
    return d
def reject_answers(rows):
    require(bool(rows),'empty input','failed')
    require(not any(k.lower().startswith(('score','rank','hit','expected','w10','w20','w50','w100')) for k in rows[0]),'answer columns forbidden','failed')
def background(path,cancer,targets):
    path=Path(path);cfg=read_config(path);root=path.parent
    require(cfg['schema_version']=='6D.background.1' and cfg['cancer']==cancer and cfg['species']=='Homo sapiens','wrong background/cancer/species','not_supported')
    require(set(targets)<=set(cfg['targets']),'background organ not supported','not_supported')
    rr=list(table(local(root,cfg['rows'])));reject_answers(rr);ix=unique(rr,['candidate_id','target'])
    refs=read_config(local(root,cfg['references']))
    for key,ref in refs.items():
        require(ref.get('source_locator') and len(ref['members'])==ref['N'] and len(set(ref['members']))==ref['N'],'invalid background reference membership')
    for r in rr:
        require(r['source_reference_id'] in refs and r['receiver_reference_id'] in refs,'unknown background reference')
        for k in BACKGROUND_FIELDS:require(k in r,'missing background field '+k)
        for k in ('S','K','a','b'):
            lo,hi=number(r[k+'_lower']),number(r[k+'_upper']);require(0<=lo<=hi<=1,'invalid background bounds')
        sv=[None if r[k]=='NA' else number(r[k]) for k in ('S_fibroblast','S_malignant')]
        require(all(v is None or 0<=v<=1 for v in sv),'invalid source percentile')
        require(abs(number(r['S_lower'])-sum(0 if v is None else v for v in sv)/2)<=1e-12 and abs(number(r['S_upper'])-sum(1 if v is None else v for v in sv)/2)<=1e-12,'source fixed denominator changed')
        for suffix in ('lower','upper'):require(abs(number(r['K_'+suffix])-(number(r['a_'+suffix])+number(r['b_'+suffix]))/2)<=1e-12,'K inconsistent')
        state=r['a_state']
        if state in ('mapping_ambiguous','unassessable_ambiguous_symbol'):
            require(r['a_value']=='NA' and (number(r['a_lower']),number(r['a_upper']))==(0,1) and r['eligibility_current_assessable']=='False','ambiguous HPA semantics')
        elif state in ('queried_supported','queried_no_qualifying_record'):
            v=int(state=='queried_supported');require(all(number(r[k])==v for k in ('a_value','a_lower','a_upper')),'HPA state/value mismatch')
        else:raise AdmissionError('unsupported/unavailable HPA resource','not_supported')
        n,u=int(r['n_receivers']),int(r['n_unknown_receivers']);lo,hi=number(r['b_lower']),number(r['b_upper'])
        require(0<=u<=n,'receiver denominator')
        if n==0:require((lo,hi)==(0,1) and r['b_state']=='no_known_receiver','empty receiver is not zero')
        elif u:require(abs(hi-lo-u/n)<=1e-12 and r['b_state']=='partial_unknown_receiver','receiver unknown mass mismatch')
        else:require(lo==hi and r['b_state']==('measured_no_available_receiver' if hi==0 else 'measured_available_receiver'),'receiver observed state mismatch')
        require(r['b_value']=='NA' if n==0 or u else number(r['b_value'])==lo,'receiver point-value state mismatch')
        require(r['eligibility_frozen'] in ('E0','E1','E2','E3') and r['eligibility_current_assessable'] in ('True','False'),'eligibility invalid')
    return cfg,rr,ix,refs

def design(cfg,root):
    if cfg.get('cancer')=='BRCA' or cfg.get('analysis_scope'):
        from .specimen import design as specimen_design
        return specimen_design(cfg,root)
    rev=cfg.get('design_review',{});require(rev.get('status')=='reviewed' and rev.get('reviewer') and rev.get('evidence'),'design review unresolved')
    m=cfg['model'];require(m.get('statistic_type') in ('moderated_t','CR2_t'),'only signed supported t statistics admitted','not_supported')
    require(m.get('scale') and m.get('source_locator') and m.get('donor_handling') and number(m.get('residual_df',0))>0,'model context incomplete')
    require(m['scale'] in ('log2','logCPM','author_VST','author_RMA_log2','log2_author_PLIER_plus1','log2_reference_ratio'),'unsupported/ambiguous expression scale','not_supported')
    require(number(m.get('design_rank',0)).is_integer() and number(m.get('design_columns',0)).is_integer(),'design dimensions must be integers')
    require(int(m.get('design_rank',0))==int(m.get('design_columns',-1))>0,'rank-deficient declared design')
    comp=cfg.get('completeness',{});require(comp.get('scope')=='full_measured_gene_universe' and comp.get('source_locator') and comp.get('selection')=='measurement_mapping_estimability_only','complete unselected universe not established')
    mapping=cfg.get('mapping',{});require(mapping.get('version') and mapping.get('source'),'mapping version/source required')
    ss=list(table(local(root,cfg['samples'])));unique(ss,['sample_id']);require(ss,'samples missing')
    allowed={'primary_tumor','normal_primary'}|{x+'_'+t for t in ('Lung','Liver') for x in ('metastasis','normal')}
    included=[];units={}
    for s in ss:
        require(s['include'] in ('True','False'),'invalid sample inclusion')
        if s['include']=='False':require(s.get('exclusion_reason'),'sample exclusion must be explained');continue
        require(s['role'] in allowed and all(s.get(k) not in ('',None,'NA','unknown') for k in ('donor_id','analysis_unit_id','platform','tissue')),'sample role/donor/unit/platform unresolved')
        organ=('colon' if cfg['cancer']=='CRC' else 'pancreas') if s['role'] in ('primary_tumor','normal_primary') else s['role'].rsplit('_',1)[1].lower()
        require(s['tissue'].lower()==organ,'sample tissue disagrees with declared role/normal organ')
        require(all(k in s for k in ('treatment','batch','replicate_handling')),'sample treatment/batch/replicate metadata missing')
        ident=(s['donor_id'],s['role']);unit=s['analysis_unit_id']
        require(unit not in units or units[unit]==ident,'analysis unit mixes donors/tissues');units[unit]=ident;included.append(s)
    for unit in units:
        q=[s for s in included if s['analysis_unit_id']==unit]
        if len(q)>1:require(all(s['replicate_handling']=='aggregated_upstream' for s in q),'technical repeats not resolved')
    expected={'primary':('primary_tumor','normal_primary')}
    if cfg['profile']=='joint':expected.update({'lesion_'+t:('metastasis_'+t,'normal_'+t) for t in cfg['targets']})
    cs={c['id']:c for c in cfg['contrasts']};require(len(cs)==len(cfg['contrasts']) and set(cs)==set(expected),'contrast requirements mismatch')
    for key,(case,control) in expected.items():
        c=cs[key];require((c.get('case_role'),c.get('control_role'))==(case,control),'wrong contrast direction or normal tissue')
        require(c.get('normal_tissue')==('Colon' if cfg['cancer']=='CRC' else 'Pancreas') if key=='primary' else c.get('normal_tissue')==key.split('_')[1],'normal tissue mismatch')
        groups=[[s for s in included if s['role']==role] for role in (case,control)]
        donors=[{s['donor_id'] for s in g} for g in groups];require(all(len(g)>=3 for g in donors),'fewer than three confirmed donors in contrast')
        require(c.get('pairing') in ('paired','partial','independent'),'pairing unresolved')
        if c['pairing']=='paired':require(donors[0]==donors[1],'declared pairing mismatch')
        if c['pairing']=='independent':require(not donors[0]&donors[1],'shared donors declared independent')
        if c['pairing']=='partial':require(bool(donors[0]&donors[1]) and m['donor_handling'] not in ('independent','none'),'partial pairing ignored')
        for field in ('batch','treatment'):
            sets=[{s[field] for s in g if s[field] not in ('unknown','NA','')} for g in groups]
            complete=all(s[field] not in ('unknown','NA','') for g in groups for s in g)
            if complete and all(sets) and not sets[0]&sets[1]:raise AdmissionError('contrast completely confounded by '+field)
    return included,cs

def assemble(config_path):
    path=Path(config_path).resolve();root=path.parent;cfg=read_config(path)
    exploratory=cfg.get('cancer')=='BRCA'
    require(cfg.get('schema_version')==('6D.config.2' if exploratory else '6D.config.1'),'unsupported intake schema','not_supported')
    fields={'schema_version','study_id','cancer','species','profile','targets','input_kind','data','universe','samples','background','label_set','design_review','model','mapping','completeness','contrasts','expression_references','formal_context','notes','upstream_expression'}
    if exploratory:
        from .specimen import SCOPE,check
        fields.update(SCOPE);check(cfg)
    require(set(cfg)<=fields,'unknown intake options: '+', '.join(sorted(set(cfg)-fields)),'not_supported')
    require(cfg.get('profile') in METHODS and cfg.get('cancer') in ('CRC','PDAC','BRCA') and cfg.get('species')=='Homo sapiens','unsupported task/species','not_supported')
    require(cfg['profile']!='joint' or cfg['cancer']=='CRC','PDAC joint is not supported','not_supported')
    require(cfg.get('targets') and len(set(cfg['targets']))==len(cfg['targets']) and set(cfg['targets'])<={'Lung','Liver'},'unsupported/duplicate organs','not_supported')
    study=cfg['study_id'];require(re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]{0,100}',study) is not None,'invalid study ID','failed')
    samples,contrasts=design(cfg,root)
    bgpath=local(root,cfg['background']);bg,br,bi,refs=background(bgpath,cfg['cancer'],cfg['targets'])
    uu=list(table(local(root,cfg['universe'])));reject_answers(uu);ui=unique(uu,['source_id'])
    mapped=[];seen=set();genes=set();coverage=[]
    for u in uu:
        status=u['mapping_status'];require(status in ('mapped','ambiguous','unmapped'),'mapping status invalid')
        reason='included'
        if status!='mapped':reason='mapping_'+status
        else:
            require(re.fullmatch(r'NCBIGene:[1-9][0-9]*',u['candidate_id']) is not None,'invalid stable gene ID')
            require(u['candidate_id'] not in seen and u['gene'] not in genes,'duplicate/ambiguous stable ID or symbol')
            require(not re.fullmatch(r'\d{1,2}[-/](Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)',u['gene'],re.I),'Excel-damaged gene symbol')
            seen.add(u['candidate_id']);genes.add(u['gene'])
            if any((u['candidate_id'],t) not in bi for t in cfg['targets']):reason='background_not_covered'
            elif any(bi[u['candidate_id'],t]['gene']!=u['gene'] for t in cfg['targets']):raise AdmissionError('symbol/ID disagrees with frozen background')
            else:mapped.append(u)
        coverage.append(dict(source_id=u['source_id'],candidate_id=u['candidate_id'],gene=u['gene'],status=reason))
    kind=cfg['input_kind'];require(kind in ('statistics','components'),'unsupported input layer','not_supported')
    inp=list(table(local(root,cfg['data'])));reject_answers(inp)
    if exploratory:
        forbidden={'p','p_value','p.value','p_two','p_up','bh','by','fdr','adj.p.val','se','ci_lower','ci_upper','p_iut'}
        require(not any(k.lower() in forbidden for k in inp[0]),'formal inference columns forbidden in specimen input')
    values={};keep=[]
    if kind=='statistics':
        ii=unique(inp,['source_id','contrast_id'])
        require(set(ii)=={(u['source_id'],c) for u in uu for c in contrasts},'statistics must cover declared universe and contrasts, including nonestimable rows')
        for q in inp:
            require(q['estimable'] in ('True','False'),'invalid estimability')
            if q['estimable']=='False':require(q.get('reason'),'nonestimability reason missing')
            else:
                t,e=number(q['statistic']),number(q['estimate']);require(t*e>=0,'signed statistic disagrees with effect direction')
        for u in mapped:
            if all(ii[u['source_id'],c]['estimable']=='True' for c in contrasts):keep.append(u)
            else:next(v for v in coverage if v['source_id']==u['source_id'])['status']='nonestimable_required_contrast'
        if not keep:
            ex=AdmissionError('no integrable genes');ex.coverage=coverage;raise ex
        for c in contrasts:values[c]=external.percentile({u['source_id']:number(ii[u['source_id'],c]['statistic']) for u in keep})
    else:
        ii=unique(inp,['source_id','target']);require(set(ii)=={(u['source_id'],t) for u in uu for t in cfg['targets']},'component universe/organ coverage mismatch')
        keep=mapped
        if not keep:
            ex=AdmissionError('no integrable genes');ex.coverage=coverage;raise ex
        ref=read_config(local(root,cfg['expression_references']))
        for c in contrasts:
            v=ref[c];require(len(set(v['members']))==v['N'] and v['source_locator'] and set(u['candidate_id'] for u in keep)==set(v['members']),'component expression reference must match full integrable universe')
    members=sorted(u['candidate_id'] for u in keep);n=len(keep);rows=[]
    for target in cfg['targets']:
        sc=study+'_'+target+'_'+cfg['profile'];universe=study+'|'+cfg['profile']+'|N='+str(n)
        for u in keep:
            b=bi[u['candidate_id'],target];q={k:b[k] for k in BACKGROUND_FIELDS}
            if kind=='statistics':
                P=values['primary'][u['source_id']];L=values['lesion_'+target][u['source_id']] if cfg['profile']=='joint' else 'NA';effect=number(ii[u['source_id'],'primary']['estimate']);lesion_effect=number(ii[u['source_id'],'lesion_'+target]['estimate']) if cfg['profile']=='joint' else 'NA'
            else:
                given=ii[u['source_id'],target];P=number(given['Primary']);L=number(given['Lesion']) if cfg['profile']=='joint' else 'NA';effect=number(given['primary_effect'])
                lesion_effect=given.get('lesion_effect','NA');lesion_effect=number(lesion_effect) if lesion_effect!='NA' else 'NA'
                require(0<=P<=1 and (L=='NA' or 0<=L<=1),'component percentile outside [0,1]')
                for k in BACKGROUND_FIELDS:require(given[k]==b[k],'component background mismatch '+k)
                require(given['source_reference_id']==b['source_reference_id'] and given['receiver_reference_id']==b['receiver_reference_id'],'component background reference mismatch')
            q.update(scenario=sc,candidate_id=u['candidate_id'],gene=u['gene'],source_id=u['source_id'],family='LOCAL_'+cfg['profile'],profile=cfg['profile'],study=study,cancer=cfg['cancer'],target=target,
                Primary=P,Lesion=L,D_lower=(P+L)/2 if L!='NA' else 'NA',D_upper=(P+L)/2 if L!='NA' else 'NA',primary_effect=effect,lesion_effect=lesion_effect,universe_id=universe,
                reference_id=json.dumps({'expression':universe,'S':b['source_reference_id'],'K':b['receiver_reference_id']},sort_keys=True),background_id=bg['background_id'],source_identity=bg['identity_limit'])
            rows.append(q)
    formal=[]
    if cfg.get('formal_context'):
        ff=list(table(local(root,cfg['formal_context'])));unique(ff,['candidate_id','target','contrast_id']);known={q['candidate_id']:q['gene'] for q in rows};grouped=collections.defaultdict(list)
        for f in ff:
            require(f['candidate_id'] in known and f['target'] in cfg['targets'] and f['contrast_id'] in contrasts,'formal context identity mismatch')
            require(f['contrast_id']=='primary' or f['contrast_id']=='lesion_'+f['target'],'formal context organ mismatch')
            require(f.get('source_locator') and f.get('correction_family'),'formal context provenance/test family missing')
            require(number(f['SE'])>0 and number(f['df'])>0 and number(f['CI_lower'])<=number(f['estimate'])<=number(f['CI_upper']),'formal pointwise interval invalid')
            for key in ('P_two','P_up','BH','BY'):
                if key in f:require(0<=number(f[key])<=1,'formal probability invalid')
            grouped[f['candidate_id'],f['target']].append(f)
        formal=[dict(candidate_id=cid,target=t,gene=known[cid],formal_records_json=json.dumps(v,sort_keys=True,ensure_ascii=False),verification_scope='provided_context_not_refit_or_recalibrated') for (cid,t),v in sorted(grouped.items())]
    lab=cfg.get('label_set');labels=[]
    if lab is not None:
        require(lab==('BC1' if cfg['cancer']=='CRC' else 'PD1'),'label set not applicable','not_supported')
        labels=list(table(local(bgpath.parent,bg['labels'])));unique(labels,['cancer','target','stable_factor_id'])
        require(all(q['cancer']==cfg['cancer'] and q['role']=='source_export' and q['evidence_tier']=='strict' for q in labels),'invalid frozen labels')
        registered=read_config(Path(__file__).with_name('benchmarks.json'))[lab]
        fields=list(registered[0]);project=lambda q:tuple(q[k] for k in fields)
        require({project(q) for q in labels}=={project(q) for q in registered},'unregistered changes to frozen benchmark labels','failed')
    recipe=dict(schema_version='6D.1',case_id='local_'+study,study_id=study,family='LOCAL_'+cfg['profile'],profile=cfg['profile'],cancer=cfg['cancer'],species=cfg['species'],
        scenarios=[study+'_'+t+'_'+cfg['profile'] for t in cfg['targets']],methods=METHODS[cfg['profile']],budgets=BUDGETS,components='inputs/components.tsv.gz',facts='inputs/facts.jsonl.gz',sources='inputs/source_records.jsonl.gz',
        config='source/config.json',labels='inputs/labels.tsv',label_version=lab or 'not_provided',label_status='provided_frozen' if lab else 'not_provided',redistribution_status='local_only')
    if formal:recipe['context']='inputs/context.tsv'
    admission=dict(status='validated_for_profile',schema_version='6D.admission.1',profile=cfg['profile'],input_kind=kind,study_id=study,cancer=cfg['cancer'],background_id=bg['background_id'],
        input_genes=len(uu),integrable_genes=n,excluded=dict(collections.Counter(q['status'] for q in coverage if q['status']!='included')),expression_reference_N=n,expression_reference_members_locator='coverage.tsv|status=included',
        source_background_reference='frozen_not_rescaled',structural_validation='passed',design_review=cfg['design_review'],model=cfg['model'],model_refitted=False,
        completeness='declared_complete_and_structurally_checked_not_independent_upstream_audit',formal_context='provided_context_not_refit_or_recalibrated' if formal else 'not_provided',label_status=recipe['label_status'],
        scientific_limit='fixed source/knowledge background; not all-input independent validation; not PMN causality')
    if exploratory:
        recipe.update(SCOPE)
        admission.update(SCOPE,status='validated_for_specimen_exploration',formal_context='withheld_unverified_donor_structure',scientific_limit='specimen working-model ranking; donor independence unverified; new BRCA source with frozen C1 lung K; not PMN causality',source_background_reference='BRCA_source_reference_and_frozen_C1_receiver_reference')
        population=list(table(local(bgpath.parent,'source_samples.tsv')))
        admission['source_population']={lin:dict(n_donors=len({q['donor'] for q in population if q['lineage']==lin}),clinical_subtype_counts=dict(collections.Counter(q.get('clinical_subtype','unknown') for q in population if q['lineage']==lin)),identity='author_Cancer_Epithelial_or_CAFs',treatment='individual_status_not_in_public_annotation') for lin in ('fibroblast','malignant_epithelial')}
    if cfg.get('upstream_expression'):
        upstream=read_config(local(root,cfg['upstream_expression']))
        require(upstream.get('schema_version')==('6R.provenance.2' if exploratory else '6R.provenance.1') and upstream.get('status')=='complete' and upstream.get('study_id')==study and upstream.get('model_refitted') is True and upstream.get('raw_origin')=='GEO_CEL','invalid upstream R provenance')
        require(upstream.get('preprocessing') in (('affy_RMA_hgu133plus2',) if exploratory else ('affy_RMA_hgu133a','oligo_RMA_hugene10st_core')) and upstream.get('source_locator'),'missing raw preprocessing provenance')
        if exploratory:require(all(upstream.get(k)==v for k,v in SCOPE.items()),'upstream specimen scope mismatch')
        admission.pop('model_refitted')
        admission.update(prepare_refits_expression=False,upstream_expression=upstream,upstream_model_refitted=True,upstream_verification='recorded_R_fit_receipt_not_independent_raw_reexecution_by_prepare')
    return cfg,recipe,rows,coverage,admission,labels,br,formal

def prepare(config_path,out):
    path=Path(config_path).resolve();out=Path(out).resolve()
    require(not (out==path.parent or out.is_relative_to(path.parent) or path.parent.is_relative_to(out)),'output overlaps input','failed')
    require(not out.exists() or out.is_dir() and not any(out.iterdir()),'output must be new/empty','failed');out.mkdir(parents=True,exist_ok=True)
    try:
        cfg,r,rows,coverage,admission,labels,bgrows,formal=assemble(path)
        (out/'source').mkdir();copy=dict(cfg)
        for field in ('universe','samples','data','expression_references','formal_context','upstream_expression'):
            if field in cfg:
                src=local(path.parent,cfg[field]);name=field+''.join(src.suffixes);shutil.copyfile(src,out/'source'/name);copy[field]=name
        bg=local(path.parent,cfg['background']);shutil.copytree(bg.parent,out/'source/background');copy['background']='background/'+bg.name
        if cfg.get('analysis_scope')=='specimen_exploratory':
            mapping_file=local(path.parent,cfg['mapping']['source'])
            shutil.copyfile(mapping_file,out/'source'/mapping_file.name)
            copy['mapping']=dict(cfg['mapping'],source=mapping_file.name)
        write_json(out/r['config'],copy);write_table(out/r['components'],rows)
        if formal:write_table(out/r['context'],formal)
        write_jsonlines(out/r['facts'],[]);write_jsonlines(out/r['sources'],[])
        write_table(out/r['labels'],labels,None if labels else ['stable_factor_id','gene','cancer','target','role','evidence_tier'])
        write_table(out/'coverage.tsv',coverage);write_json(out/'admission.json',admission);write_json(out/'recipe.json',r)
        load(out/'recipe.json');return admission
    except Exception as ex:
        if getattr(ex,'coverage',None):write_table(out/'coverage.tsv',ex.coverage)
        write_json(out/'admission.json',dict(status=getattr(ex,'status','failed'),error=str(ex),scientific_outputs_written=False));raise

def load(path):
    path=Path(path).resolve();root=path.parent;r=read_config(path)
    cfg,expected,rows,coverage,admission,labels,bgrows,formal=assemble(local(root,r['config']))
    # Lossless storage alternative for large formal-context tables. Scientific
    # content is still compared row-for-row below; all other fields stay exact.
    if expected.get('context') and r.get('context')==expected['context']+'.gz':
        expected=dict(expected,context=r['context'])
    # Recognise the original spelling on 0.7.0 inputs without changing their permissions.
    if r.get('redistribution_status')=='local_only_pending_upstream_and_author_rights_confirmation':
        expected=dict(expected,redistribution_status=r['redistribution_status'])
    require(r==expected,'prepared recipe differs from declared intake','failed')
    rr=list(table(local(root,r['components'])));require(len(rr)==len(rows),'prepared component count mismatch','failed')
    ix=unique(rr,['scenario','candidate_id'])
    for q in rows:
        require({k:str(v) for k,v in q.items()}==ix.get((q['scenario'],q['candidate_id'])),'prepared components inconsistent with source data/background','failed')
    require(read_config(local(root,'admission.json'))==admission,'admission state mismatch','failed')
    require(list(table(local(root,'coverage.tsv')))==coverage,'coverage changes not admitted','failed')
    require(list(table(local(root,r['labels'])))==labels,'labels changed after preparation','failed')
    require(not list(jsonlines(local(root,r['facts']))) and not list(jsonlines(local(root,r['sources']))),'new cohort cannot silently inherit old facts','failed')
    if formal:require(list(table(local(root,r['context'])))==formal,'formal context changed after preparation','failed')
    return root,r,rr,{(q['target'],q['gene']):q for q in formal},[],{},labels

def definition(method,profile):return method+('_Borda_PSK' if method=='domain_Borda' else '_'+profile+'_v2.1')
def score(rows,r):
    output=[]
    for sc in r['scenarios']:
        rr=sorted((x for x in rows if x['scenario']==sc),key=lambda q:q['candidate_id'])
        if r['profile']=='joint':v={m:{q['gene']:(crc.scores(q)['lower'][m],crc.scores(q)['upper'][m]) for q in rr} for m in r['methods']}
        else:v=external.component_values(rr,'PA1')
        for method in r['methods']:
            rk=external.rank({q['gene']:external.key(v[method][q['gene']][0]) for q in rr});ek=external.rank({q['gene']:external.key(v[method][q['gene']][0]) for q in rr if q['eligibility_frozen'] in ('E1','E2')})
            for q in rr:
                g=q['gene'];lower,upper=v[method][g];z=dict(q);z.update(method=method,method_definition_id=definition(method,r['profile']),score_lower=lower,score_upper=upper,score_key=external.key(lower),
                    rank_all=sum(rk[g])/2,rank_eligible=sum(ek[g])/2 if g in ek else 'NA',bound_status='not_applicable_to_rank_or_effect_scale' if upper=='NA' else 'reconstructed_conditional',
                    result_state='recomputed_from_admitted_processed_input',denominator_policy='frozen_background_membership_current_universe')
                for k in BUDGETS:z['w'+str(k)+'_all']=external.weight(rk[g],k);z['w'+str(k)+'_eligible']=external.weight(ek.get(g),k)
                output.append(z)
    return output
