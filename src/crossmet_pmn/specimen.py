"""Explicitly bounded GSE42568 demonstration, never a donor-validation bypass."""
from .io import local,table

SCOPE=dict(analysis_contract='6F.1',analysis_scope='specimen_exploratory',statistical_unit='specimen',independence_status='unverified',formal_inference_status='withheld_unverified_donor_structure')
STUDY='GSE42568_CEL_RMA_specimen'
def check(cfg):
 if any(cfg.get(k)!=v for k,v in SCOPE.items()):raise ValueError('missing/changed specimen analysis contract')
 if cfg.get('cancer')!='BRCA' or cfg.get('profile')!='source' or cfg.get('targets')!=['Lung'] or cfg.get('label_set') is not None:raise ValueError('BRCA specimen mode only supports source/Lung without labels')
 if cfg.get('study_id',STUDY)!=STUDY or cfg.get('recipe_id',STUDY)!=STUDY or cfg.get('gse','GSE42568')!='GSE42568':raise ValueError('specimen exception is restricted to GSE42568')
 if 'formal_context' in cfg:raise ValueError('formal inference forbidden for unverified specimen design')
def design(cfg,root):
 check(cfg)
 m=cfg['model'];review=cfg.get('design_review',{})
 if review.get('status')!='reviewed_specimen_scope' or not review.get('evidence') or not review.get('reviewer'):raise ValueError('specimen scope review required')
 if m.get('statistic_type')!='moderated_t' or m.get('scale')!='log2' or m.get('donor_handling')!='not_estimated_specimen_working_model' or not m.get('source_locator'):raise ValueError('wrong specimen model')
 if m.get('design_rank')!=m.get('design_columns') or m.get('design_rank',0)<2 or m.get('residual_df',0)<=0:raise ValueError('nonestimable specimen model')
 if cfg.get('completeness',{}).get('scope')!='full_measured_gene_universe' or cfg['completeness'].get('selection')!='measurement_mapping_estimability_only' or not cfg['completeness'].get('source_locator'):raise ValueError('full unselected universe required')
 if not cfg.get('mapping',{}).get('source') or not cfg['mapping'].get('version'):raise ValueError('mapping provenance required')
 ss=list(table(local(root,cfg['samples'])));seen=set();units=set();groups={'primary_tumor':set(),'normal_primary':set()};included=[]
 for s in ss:
  if s['sample_id'] in seen:raise ValueError('duplicate sample ID')
  seen.add(s['sample_id'])
  if s['include']=='False':
   if not s.get('exclusion_reason'):raise ValueError('unexplained exclusion')
   continue
  if s['include']!='True' or s.get('donor_id')!='NA' or s.get('donor_identity_status')!='not_reported':raise ValueError('do not invent specimen donor IDs')
  if s.get('role') not in groups or s.get('tissue')!='Breast' or s.get('platform')!='GPL570':raise ValueError('specimen role/tissue/platform mismatch')
  if not s.get('specimen_id') or s['specimen_id'] in ('NA','unknown') or s['analysis_unit_id']!=s['specimen_id'] or s['analysis_unit_id'] in units:raise ValueError('duplicate/unresolved specimen or technical replication')
  if s.get('replicate_handling') not in ('one_array_per_declared_specimen','aggregated_upstream'):raise ValueError('unresolved specimen replicates')
  if not all(k in s for k in ('batch','treatment')):raise ValueError('missing specimen metadata fields')
  units.add(s['analysis_unit_id']);groups[s['role']].add(s['specimen_id']);included.append(s)
 if any(len(g)<3 for g in groups.values()):raise ValueError('fewer than three distinct specimens')
 expected=dict(id='primary',case_role='primary_tumor',control_role='normal_primary',pairing='unknown',normal_tissue='Breast')
 if cfg.get('contrasts')!=[expected]:raise ValueError('wrong specimen contrast or fabricated pairing')
 for field in ('batch','treatment'):
  vals=[{s[field] for s in included if s['role']==role} for role in groups]
  if all(v and not v&{'unknown','NA',''} for v in vals) and not vals[0]&vals[1]:raise ValueError('contrast completely confounded by '+field)
 return included,{'primary':expected}
