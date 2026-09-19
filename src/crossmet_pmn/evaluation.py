from collections import defaultdict
def evaluate(rankings,labels,version):
    groups=defaultdict(list)
    for r in rankings:groups[r['scenario'],r['method']].append(r)
    out=[]
    for (sc,method),rr in groups.items():
        first=rr[0];positive={r['stable_factor_id'] for r in labels if r['cancer']==first['cancer'] and r['target']==first['target']}
        measured={r['candidate_id'] for r in rr};qualified={r['candidate_id'] for r in rr if r['eligibility_frozen'] in ('E1','E2')}
        for track,suffix in [('all_U0','all'),('E1_E2','eligible')]:
            for k in (10,20,50,100):
                h=sum(float(r[f'w{k}_{suffix}']) for r in rr if r['candidate_id'] in positive)
                qh=sum(float(r[f'w{k}_{suffix}']) for r in rr if r['candidate_id'] in positive&qualified)
                a,m,q=len(positive),len(positive&measured),len(positive&qualified)
                out.append(dict(scenario=sc,method=method,method_definition_id=first['method_definition_id'],universe_id=first['universe_id'],target=first['target'],
                 track=track,budget=k,actual_budget=min(k,len(rr) if track=='all_U0' else len(qualified)),all_positives=a,measured_positives=m,eligible_positives=q,
                 hits=h,qualified_hits=qh,recall_all=h/a if a else 'NA',recall_measured=h/m if m else 'NA',recall_eligible=qh/q if q else 'NA',
                 label_version=version,evaluation='strict_exact',evaluation_status='evaluated_incomplete_support_set' if a else 'not_evaluated_no_labels',
                 result_state='deterministic_recomputed_frozen_labels',denominator_policy='historical_frozen',limitation='known_support_recovery_not_accuracy_precision_or_candidate_FDR'))
    return out
