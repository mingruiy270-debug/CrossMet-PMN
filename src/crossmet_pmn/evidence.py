import json,collections
FIXED={'TIMP1','VEGFA','MXRA5','AHCY'}
FIELDS=['evidence_id','candidate_id','gene','scenario','target','assertion_id','assertion_text','study_id','evidence_family_id','origin_type','source_path_or_doi','source_locator','independence_relative_to','independence_dimension','independence_status','independence_reason','role','species','timepoint','mechanism_type','edge_evidence_type','used_in_score','used_in_eligibility','used_in_benchmark','usage_methods','status','rule_id','supporting_evidence_ids','value_json','interpretation_limit','source_kind','source_root_id','source_relative_path','source_selector_json','source_verification_status','source_value_verification','study_entity_type','source_group_members_json','edge_interpretation_json','additional_sources_json','result_generation']

def export(rows,rankings,context,frozen,recipe):
    family=recipe['family'];idx={('CRC41258_'+r['target'],r['gene_key']) if family=='CRC' else (r['scenario'],r['gene']):r for r in rows}
    grouped=collections.defaultdict(list)
    for r in rankings:grouped[r['scenario'],r['gene']].append(r)
    selected={k for k,rr in grouped.items() if k[1] in FIXED or any(float(r['w20_eligible'])>0 for r in rr)}
    fi=collections.defaultdict(list)
    for f in frozen:fi[f['scenario'],f['gene']].append(f)
    allfacts=[];dossiers=[];directory=[]
    for sc,g in sorted(selected):
        rr=grouped[sc,g];r=rr[0];n=idx[sc,g];cid=r['candidate_id'];ff=[]
        def add(name,text,value,origin='computed',**kwargs):
            f={k:'not_applicable' for k in FIELDS};f.update(evidence_id=sc+'|'+cid+'|'+name,scenario=sc,gene=g,candidate_id=cid,target=r['target'],
             assertion_id=name,assertion_text=text,origin_type=origin,study_id=r['study'],evidence_family_id='shared_frozen_inputs_not_new_study',
             independence_status='shared',independence_relative_to=sc,independence_dimension='input_provenance',independence_reason='input used in this run',
             source_kind='file',source_root_id='input_bundle',source_relative_path=recipe['components'],source_path_or_doi=recipe['components'],source_locator=sc+'|'+g,
             source_selector_json=json.dumps({'type':'matching_rows','fields':{'target':r['target'],'gene_key':g} if family=='CRC' else {'scenario':sc,'gene':g}}),
             source_verification_status='loaded_input_projection',source_value_verification='runtime_computed',value_json=json.dumps(value,ensure_ascii=False,sort_keys=True),
             status='computed_current_run',result_generation='current_run',species='Homo sapiens',used_in_score='True',used_in_eligibility='False',used_in_benchmark='False',
             usage_methods=';'.join(x['method'] for x in rr),interpretation_limit='conditional bounds not CI; score not probability; not PMN causality',**kwargs)
            ff.append(f)
        add('components','Frozen input components; scores generated in this run',n)
        if family=='CRC' or (r['target'],g) in context:
            add('formal_context','Inherited formal expression statistics; display only',context[r['target'],g])
            ff[-1].update(source_relative_path=recipe['context'],source_path_or_doi=recipe['context'],used_in_score='False',result_generation='inherited_context_checked_not_refitted')
        for f0 in fi[sc,g]:
            f={k:f0.get(k,'not_applicable') for k in FIELDS};f['result_generation']='inherited_fact_projection_checked_not_new_original_review'
            if f['source_kind']=='file':f.update(source_root_id='input_bundle',source_verification_status='source_projection_verified',source_value_verification='specified_projection_verified')
            ff.append(f)
        curated=any(f['origin_type']=='curated' for f in ff)
        flags=[]
        if not curated:flags.append(('UNREVIEWED_NOT_NEGATIVE','No scoped manual candidate adjudication; not biological absence'))
        if n['a_state'] in ('unassessable_ambiguous_symbol','mapping_ambiguous'):flags.append(('HPA_AMBIGUOUS','Mapping unresolved; frozen eligibility unchanged'))
        if n['b_state']=='no_known_receiver':flags.append(('NO_RECEIVER','Unknown receiver does not automatically exclude E2'))
        if n['S_fibroblast']=='NA' or n['S_malignant']=='NA':flags.append(('PARTIAL_SOURCE','Two-source denominator and missing bounds retained'))
        if family=='PA1' or recipe.get('cancer')=='PDAC':flags.append(('PUTATIVE_NOT_DNA_CONFIRMED','Reference-informed source labels are putative'))
        if family=='CRC' and float(context[r['target'],g]['primary_estimate'])*float(context[r['target'],g]['lesion_estimate'])<0:flags.append(('DIRECTION_DISAGREEMENT','Primary and lesion effects have opposite directions'))
        if recipe.get('schema_version')=='6D.1' and n.get('lesion_effect','NA')!='NA' and float(n['primary_effect'])*float(n['lesion_effect'])<0:flags.append(('DIRECTION_DISAGREEMENT','Primary and lesion effects have opposite directions'))
        for rule,text in flags:
            add(rule,text,{},origin='rule_generated')
            ff[-1].update(source_kind='rule',source_root_id='installed_package',source_relative_path='schema.json',source_path_or_doi='crossmet_pmn/schema.json',
             source_selector_json=json.dumps({'type':'rule_id','value':rule}),source_locator='rules.'+rule,rule_id=rule,
             source_verification_status='runtime_rule_evaluated',source_value_verification='not_a_measurement',study_id='not_applicable',evidence_family_id='not_applicable',
             independence_status='not_applicable',used_in_score='False',used_in_eligibility='False')
        if len({f['assertion_id'] for f in ff})!=len(ff):raise ValueError('duplicate generated and inherited assertion')
        allfacts.extend(ff)
        if recipe.get('analysis_scope')=='specimen_exploratory':
            for f in ff:f['interpretation_limit']+='; specimen independence unverified; formal inference withheld; BRCA source S with frozen C1 lung K/eligibility; historical resource class is not BRCA PMN confirmation'
        d=dict(scenario=sc,candidate_id=cid,gene=g,target=r['target'],ranking_contexts=rr,evidence_ids=[f['evidence_id'] for f in ff],
         manual_status='partial_review' if curated else 'unreviewed',selection='qualified_top20_complete_boundary_union_plus_fixed_examples',scope='processed_input_evidence_audit_not_PMN_causal_validation')
        if recipe.get('analysis_scope'):
            from .specimen import SCOPE
            d.update(SCOPE,scope='specimen_working_model_evidence_audit_not_donor_inference')
        dossiers.append(d);directory.append(dict(scenario=sc,candidate_id=cid,gene=g,target=r['target'],jsonl_line=len(dossiers),n_methods=len(rr),n_facts=len(ff),manual_status=d['manual_status']))
    return allfacts,dossiers,directory
