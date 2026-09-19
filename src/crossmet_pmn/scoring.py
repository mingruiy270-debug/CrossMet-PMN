from . import crc,external
SCENARIOS={'crc41258':['CRC41258_Lung','CRC41258_Liver'],
 'pdac62452-main':['PDAC62452_Liver_PA1_main','PDAC62452_Lung_PA1_main'],
 'op1-gse6988':['GSE6988_available_moderated']}
METHODS={'CRC':['D1','source_D','S_K'],
 'PA1':['source_D','S_only','S_K','K_only','primary_only','primary_effect','domain_Borda'],
 'OP1':['D1','source_D','D_only','primary_only','S_only','K_only','S_K','D_S','primary_effect','simple_expression','secretome_only','domain_Borda','source_release']}
COMPONENTS=['Primary','Lesion','D_lower','D_upper','S_fibroblast','S_malignant','S_lower','S_upper','a_value','a_lower','a_upper','a_state','b_value','b_lower','b_upper','b_state','K_lower','K_upper','n_receivers','n_unknown_receivers']

def normalized_key(r,family):return ('CRC41258_'+r['target'],r['gene_key']) if family=='CRC' else (r['scenario'],r['gene'])

def score(rows,recipe):
    if recipe.get("schema_version")=="6D.1":
        from .intake import score as standard_score
        return standard_score(rows,recipe)
    family=recipe['family'];idx={normalized_key(r,family):r for r in rows}
    if family=='CRC':raw=crc.scoring(rows)
    else:
        raw=[]
        for sc in recipe['scenarios']:raw.extend(external.export_rankings([r for r in rows if r['scenario']==sc]))
    output=[]
    for r in raw:
        sc='CRC41258_'+r['target'] if family=='CRC' else r['scenario'];gene=r.get('gene_key',r.get('gene'));n=idx[sc,gene]
        z=dict(scenario=sc,candidate_id='NCBIGene:'+r['entrez_id'] if family=='CRC' else r['candidate_id'],gene=gene,
          family=family,study='GSE41258' if family=='CRC' else r['study'],cancer='PDAC' if family=='PA1' else 'CRC',target=r['target'],
          method=r['method'],method_definition_id=r['method_definition_id'],universe_id=r['universe_id'],
          reference_id=json_refs(n) if family=='CRC' else r['reference_id'],
          score_lower=r['score_lower'],score_upper=r['score_upper'],score_key=r.get('score_ranking_key',r.get('score_key')),
          rank_all=r['rank_all'],rank_eligible=r['rank_eligible'],eligibility_frozen=r['eligibility_frozen'],
          eligibility_current_assessable=r['eligibility_current_assessable'],eligibility_reason_current=r['eligibility_reason_current'],
          denominator_policy='historical_frozen',bound_status=r.get('bound_status','reconstructed_conditional'),result_state='recomputed_from_frozen_components')
        for c in COMPONENTS:z[c]=n.get(c,'NA')
        if family=='OP1':z['D_upper']=n['D_lower']
        for k in (10,20,50,100):
            for track in ('all','eligible'):z[f'w{k}_{track}']=r[f'w{k}_{track}']
        output.append(z)
    return output

def json_refs(r):
    import json
    return json.dumps({k:r[k] for k in r if k.endswith('reference_id')},sort_keys=True,ensure_ascii=False)
