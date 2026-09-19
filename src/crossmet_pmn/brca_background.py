"""Freeze new BRCA source percentiles in the actual full integrable universe."""
from pathlib import Path
import json,math
from .io import table,write_table,write_json

def percentile(values):
 groups={}
 for gene,value in values.items():groups.setdefault(value,[]).append(gene)
 out={};n=len(values);offset=0
 if not n:raise ValueError('entire BRCA source lineage missing')
 for value,genes in sorted(groups.items()):
  u=(offset+(len(genes)+1)/2-.5)/n
  for gene in genes:out[gene]=u
  offset+=len(genes)
 return out

def build(root,estimable_ids):
 root=Path(root);rows=list(table(root/'frozen_K.tsv.gz'));U=sorted(set(estimable_ids)&{r['candidate_id'] for r in rows})
 if not U:raise ValueError('no BRCA genes covered by frozen C1 K')
 means=list(table(root/'source_means.tsv'));samples=list(table(root/'source_samples.tsv'))
 vals={};refs=json.loads((root/'receiver_references.json').read_text(encoding='utf8'));refid='BRCA_source_full_integrable_'+str(len(U))
 refs[refid]=dict(N=len(U),members=U,source_locator='source_means.tsv|donor_equal_logCPM',lineage_references={})
 for lin in ('fibroblast','malignant_epithelial'):
  ss=[s for s in samples if s['lineage']==lin]
  if len({s['donor'] for s in ss})!=len(ss) or len(ss)<3 or any(int(s['n_cells'])<50 for s in ss):raise ValueError('BRCA source donor/lineage threshold')
  records=[r for r in means if r['lineage']==lin];v={r['candidate_id']:float(r['mean_logCPM']) for r in records if r['candidate_id'] in U and int(r['n_donors'])>=3}
  if len({r['candidate_id'] for r in records})!=len(records) or not all(math.isfinite(a) for a in v.values()):raise ValueError('duplicate/nonfinite source means')
  vals[lin]=percentile(v);refs[refid]['lineage_references'][lin]=dict(N=len(v),members=sorted(v))
 for r in rows:
  values=[vals[lin].get(r['candidate_id']) for lin in ('fibroblast','malignant_epithelial')]
  r.update(S_fibroblast='NA' if values[0] is None else values[0],S_malignant='NA' if values[1] is None else values[1],S_lower=sum(0 if v is None else v for v in values)/2,S_upper=sum(1 if v is None else v for v in values)/2,source_reference_id=refid)
 write_table(root/'rows.tsv.gz',rows);write_json(root/'references.json',refs)
 write_json(root/'background.json',dict(schema_version='6D.background.1',background_id='BRCA_GSE176078_source_C1_Lung_K',species='Homo sapiens',cancer='BRCA',targets=['Lung'],rows='rows.tsv.gz',references='references.json',identity_limit='author Cancer Epithelial/CAFs, not reclassified; treatment unknown; C1 eligibility and K are resource priors not BRCA PMN validation',redistribution_status='local_only',source='new GSE176078 donor-level S with unchanged C1 Lung K',source_donors={lin:sum(s['lineage']==lin for s in samples) for lin in vals},source_count_provenance='source_samples.tsv;source_means.tsv',minimum_cells_per_donor_lineage=50))
 return U
