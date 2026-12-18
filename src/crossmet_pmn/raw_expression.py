"""Bounded GEO CEL acquisition and isolated R expression adapter."""
from pathlib import Path
import concurrent.futures,csv,gzip,json,os,platform,shutil,subprocess,tempfile,time,urllib.request,urllib.parse,zlib
from .io import local,table,write_json,write_table

ASSETS=Path(__file__).parent/'r_assets'
SUPPORTED={'GSE41258':('GPL96','CRC','joint','affy_RMA_hgu133a','affy','hgu133acdf','probeset','crc_six_group_gls','frozen_mean_variance_rule'),
 'GSE62452':('GPL6244','PDAC','source','oligo_RMA_hugene10st_core','oligo','pd.hugene.1.0.st.v1','core','pdac_group_batch_gls','TRUE'),
 'GSE42568':('GPL570','BRCA','source','affy_RMA_hgu133plus2','affy','hgu133plus2cdf','probeset','brca_specimen_working','frozen_mean_variance_rule')}

def config(path):
 path=Path(path).resolve();c=json.loads(path.read_text(encoding='utf-8-sig'));root=path.parent
 allowed={'schema_version','recipe_id','gse','platform','cancer','species','profile','targets','arrays','mapping','intake_template','background','preprocessing','engine','platform_package','summarization','model','trend_rule','robust','normalization_scope','gene_aggregation','replicate_aggregation','model_fit_universe','label_set','redistribution_status','raw_origin','raw_downloads','design_review'}
 specimen=c.get('gse')=='GSE42568'
 if specimen:
  from .specimen import SCOPE,check
  allowed.update(SCOPE);check(c)
 if set(c)-allowed:raise ValueError('unsupported raw options: '+', '.join(sorted(set(c)-allowed)))
 if c.get('schema_version')!=('6R.config.2' if specimen else '6R.config.1') or c.get('gse') not in SUPPORTED:raise ValueError('raw recipe/platform not supported')
 keys=('platform','cancer','profile','preprocessing','engine','platform_package','summarization','model','trend_rule')
 if tuple(c.get(k) for k in keys)!=SUPPORTED[c['gse']] or c.get('species')!='Homo sapiens' or c.get('robust') is not True:raise ValueError('raw model/preprocessing contract mismatch')
 if c.get('label_set') is not None:raise ValueError('raw runs do not select evaluation labels')
 if c.get('normalization_scope')!='included_arrays_within_study' or c.get('gene_aggregation')!='mean_log2_by_unique_NCBIGene' or c.get('model_fit_universe')!='all_finite_nonconstant_uniquely_mapped_genes_before_background':raise ValueError('raw universe/normalization contract mismatch')
 if c.get('replicate_aggregation')!=('one_array_per_declared_specimen' if specimen else 'equal_array_mean_within_frozen_donor_tissue_unit'):raise ValueError('raw replicate handling changed')
 if c.get('design_review',{}).get('status')!=('reviewed_specimen_scope' if specimen else 'reviewed'):raise ValueError('raw design unresolved')
 aa=list(table(local(root,c['arrays'])));mp=list(table(local(root,c['mapping'])))
 if not aa or len({q['gsm'] for q in aa})!=len(aa) or len({q['file'] for q in aa})!=len(aa):raise ValueError('duplicate/missing raw sample or filename')
 for q in aa:
  if q['include'] not in ('True','False') or q['platform']!=c['platform']:raise ValueError('array platform/inclusion mismatch')
  if Path(q['file']).name!=q['file'] or not q['file'].endswith('.CEL.gz'):raise ValueError('unsafe/non-CEL filename')
  u=urllib.parse.urlparse(q['url'])
  if u.scheme!='https' or u.hostname!='ftp.ncbi.nlm.nih.gov' or not u.path.startswith('/geo/samples/') or '/'+q['gsm']+'/' not in u.path or u.path.rsplit('/',1)[-1]!=q['file']:raise ValueError('raw downloads must be explicit official GEO CEL URLs')
  if q['include']=='True' and any(q[k] in ('','unknown','NA') for k in (('specimen_id','analysis_unit_id','role','tissue') if specimen else ('donor_id','analysis_unit_id','role','tissue'))):raise ValueError('unresolved raw donor/design')
  if specimen and (q.get('donor_id')!='NA' or q.get('donor_identity_status')!='not_reported'):raise ValueError('cannot invent donor identities')
  if q['include']=='False' and not q['exclusion_reason']:raise ValueError('unexplained array exclusion')
 if len({q['probe_id'] for q in mp})!=len(mp):raise ValueError('duplicate probe mapping')
 if any(q['mapping_status'] not in ('mapped','ambiguous','unmapped') for q in mp):raise ValueError('invalid probe mapping status')
 if sum(q['include']=='True' for q in aa)!=c['raw_downloads']:raise ValueError('raw inclusion count mismatch')
 template=json.loads(local(root,c['intake_template']).read_text(encoding='utf8'))
 if template['cancer']!=c['cancer'] or template['profile']!=c['profile'] or template['targets']!=c['targets']:raise ValueError('raw/intake profile mismatch')
 if specimen:check(template)
 return root,c,aa,mp,template

def cel_gzip(path):
 """Validate the complete gzip stream and CEL signature without loading arrays."""
 size=0;head=b''
 with gzip.open(path,'rb') as f:
  while b:=f.read(1024*1024):
   if not head:head=b[:20]
   size+=len(b)
   if size>1024**3:raise ValueError('unreasonable single CEL size')
 if not (head.startswith(b'[CEL]') or head.startswith(b'\x40\x00\x00\x00') or head[:1]==b'\x3b'):raise ValueError('not a recognized CEL file')
 return size

def fetch(path,out):
 root,c,aa,_,_=config(path);out=Path(out).resolve()
 if out==root or out.is_relative_to(root) or root.is_relative_to(out):raise ValueError('raw output overlaps recipe')
 out.mkdir(parents=True,exist_ok=True);selected=[q for q in aa if q['include']=='True']
 permitted={q['file'] for q in selected}|{q['file']+'.part' for q in selected}|{q['file']+'.damaged' for q in selected}|{'fetch.json','downloads.tsv'}
 if any(p.name not in permitted for p in out.iterdir()):raise ValueError('raw directory contains unrelated files')
 if (out/'fetch.json').exists() and json.loads((out/'fetch.json').read_text(encoding='utf8')).get('recipe_id')!=c['recipe_id']:raise ValueError('raw directory belongs to another recipe')
 if shutil.disk_usage(out).free<8*1024**3:raise ValueError('less than 8 GiB free before raw acquisition; resolve disk capacity')
 state=dict(status='downloading',recipe_id=c['recipe_id'],expected_files=len(selected),completed=0,raw_origin='official_GEO_CEL',hashes_computed=False);write_json(out/'fetch.json',state)
 def one(q):
  p=out/q['file'];result=dict(gsm=q['gsm'],file=q['file'],url=q['url'],status='',compressed_bytes=0,uncompressed_bytes=0,reported_bytes='unknown',error='')
  if p.exists():
   try:result.update(status='existing_validated',compressed_bytes=p.stat().st_size,uncompressed_bytes=cel_gzip(p));return result
   except (OSError,EOFError,ValueError,zlib.error):
    bad=p.with_name(p.name+'.damaged')
    if bad.exists():raise ValueError('multiple damaged copies: manual file check required')
    p.rename(bad)
  for attempt in range(3):
   try:
    with urllib.request.urlopen(urllib.request.Request(q['url'],headers={'User-Agent':'CrossMet-PMN local research CEL downloader'}),timeout=120) as response,p.with_name(p.name+'.part').open('wb') as f:
     n=response.headers.get('Content-Length');result['reported_bytes']=n or 'unknown'
     if n and int(n)*3>shutil.disk_usage(out).free:raise ValueError('insufficient free disk for declared download')
     shutil.copyfileobj(response,f,1024*1024)
    tmp=p.with_name(p.name+'.part');result['uncompressed_bytes']=cel_gzip(tmp)
    if n and tmp.stat().st_size!=int(n):raise ValueError('incomplete Content-Length')
    tmp.replace(p);result.update(status='downloaded_validated',compressed_bytes=p.stat().st_size);return result
   except (OSError,EOFError,ValueError,zlib.error) as ex:
    result['error']=str(ex)
    if attempt<2:time.sleep(2*(attempt+1))
  result['status']='failed';return result
 results=[]
 try:
  with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
   for q in pool.map(one,selected):
    results.append(q);state['completed']=sum(z['status']!='failed' for z in results)
    if len(results)%10==0:print(f"CEL files {len(results)}/{len(selected)}; validated {state['completed']}",flush=True)
    write_json(out/'fetch.json',state)
 except Exception as ex:
  state.update(status='failed',error=str(ex));write_json(out/'fetch.json',state);raise
 results.sort(key=lambda q:q['gsm']);write_table(out/'downloads.tsv',results);state.update(status='complete' if all(q['status']!='failed' for q in results) else 'failed',errors=[q for q in results if q['status']=='failed']);write_json(out/'fetch.json',state)
 if state['status']!='complete':raise ValueError('some CEL downloads failed; see downloads.tsv; rerun fetch to retry only missing/damaged files')
 return state

def runtime(rscript,rlib=None,rtemp=None):
 rscript=Path(rscript).resolve();lib=Path(rlib or os.environ.get('CROSSMET_R_LIBRARY','.Rlibrary')).resolve();tmp=Path(rtemp or os.environ.get('CROSSMET_R_TEMP',str(lib.parent/'tmp'))).resolve()
 if not rscript.is_file() or not lib.is_dir():raise ValueError('Rscript or isolated R library missing; specify --rscript and --r-library')
 if os.name=='nt' and ' ' in str(tmp):raise ValueError('Windows R temporary directory must not contain spaces; set --r-temp on your data drive')
 tmp.mkdir(parents=True,exist_ok=True)
 env=os.environ.copy();env.update(R_LIBS_USER=str(lib),R_LIBS_SITE='',TEMP=str(tmp),TMP=str(tmp),TMPDIR=str(tmp))
 for key in ('LC_ALL','LANG','R_PROFILE_USER','R_ENVIRON_USER'):env.pop(key,None)
 if os.name=='nt':
  env['LC_CTYPE']='English_United States.utf8'
  if not env.get('PROCESSOR_ARCHITECTURE'):
   native=platform.machine().upper();arch={'AMD64':'AMD64','X86_64':'AMD64','ARM64':'ARM64','AARCH64':'ARM64','X86':'x86','I386':'x86'}.get(native)
   if not arch:raise ValueError('cannot determine native Windows architecture for R subprocess')
   env['PROCESSOR_ARCHITECTURE']=arch
 return rscript,lib,tmp,env

def doctor(rscript,rlib=None,rtemp=None,profile='all'):
 profile='BRCA' if profile=='brca' else profile
 rscript,lib,tmp,env=runtime(rscript,rlib,rtemp)
 q=subprocess.run([str(rscript),'--vanilla',str(ASSETS/'doctor.R'),str(lib),profile],env=env,capture_output=True)
 def decode(data):
  try:return data.decode('utf8')
  except UnicodeDecodeError:
   if os.name=='nt':return data.decode('mbcs')
   raise
 q.stdout=decode(q.stdout);q.stderr=decode(q.stderr)
 if q.returncode:raise ValueError('R environment unavailable: '+(q.stdout+'\n'+q.stderr)[-3000:])
 try:return json.loads(q.stdout)
 except json.JSONDecodeError as ex:raise ValueError('invalid R doctor response: '+q.stdout[-1000:]) from ex

def fit_expression(path,raw,out,rscript,rlib=None,rtemp=None):
 root,c,aa,mp,template=config(path);raw=Path(raw).resolve();out=Path(out).resolve()
 specimen=c['cancer']=='BRCA'
 for p in (root,raw):
  if out==p or out.is_relative_to(p) or p.is_relative_to(out):raise ValueError('expression output overlaps inputs')
 if out.exists() and (not out.is_dir() or any(out.iterdir())):raise ValueError('expression output must be new/empty')
 # Validate declared donor/contrast design before any expensive R analysis.
 from .intake import design
 selected=[q for q in aa if q['include']=='True']
 for q in selected:
  if not (raw/q['file']).is_file():raise ValueError('required CEL missing: '+q['file'])
 envcheck=doctor(rscript,rlib,rtemp,c['cancer']);rscript,lib,tmp,env=runtime(rscript,rlib,rtemp)
 existing=out.parent
 while not existing.exists():existing=existing.parent
 if shutil.disk_usage(existing).free<8*1024**3:raise ValueError('less than 8 GiB free before CEL preprocessing')
 out.mkdir(parents=True,exist_ok=True);state=dict(status='validating_raw',recipe_id=c['recipe_id'],schema_version='6R.fit.1',upstream_model_refitted=False,raw_origin='GEO_CEL',R_environment=envcheck)
 write_json(out/'fit.json',state)
 try:
  for name in (c['arrays'],c['mapping'],c['intake_template']):shutil.copyfile(local(root,name),out/Path(name).name)
  shutil.copyfile(path,out/'raw_recipe.json');shutil.copytree(local(root,c['background']).parent,out/'background')
  fields=['sample_id','donor_id','analysis_unit_id','role','tissue','platform','treatment','batch','replicate_handling','include','exclusion_reason']
  if specimen:fields+=['specimen_id','donor_identity_status']
  design_rows=[dict(sample_id=q['gsm'],**{k:q[k] for k in fields if k!='sample_id'}) for q in selected]
  write_table(out/'samples.tsv',design_rows,fields);design(template,out)
  for q in selected:cel_gzip(raw/q['file'])
  write_json(out/'R_job.json',dict(config=str(out/'raw_recipe.json'),raw=str(raw),out=str(out)))
  state['status']='R_fitting';write_json(out/'fit.json',state)
  old_error_mode=None
  if os.name=='nt':
   import ctypes
   old_error_mode=ctypes.windll.kernel32.SetErrorMode(0x0002|0x8000)
  try:
   with (out/'R_execution.txt').open('w',encoding='utf8') as log:
    proc=subprocess.Popen([str(rscript),'--vanilla',str(ASSETS/'fit.R'),str(lib),str(out/'R_job.json')],env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,encoding='utf8',errors='replace')
    for line in proc.stdout:log.write(line);log.flush();print(line.rstrip(),flush=True)
    rc=proc.wait()
  finally:
   if old_error_mode is not None:ctypes.windll.kernel32.SetErrorMode(old_error_mode)
  if rc:raise ValueError(f'R fit failed (exit {rc}); see R_execution.txt; no successful intake was produced')
  summary=json.loads((out/'model_summary.json').read_text(encoding='utf8'))
  if summary.get('status')!='complete':raise ValueError('R completion record missing')
  state.update(upstream_model_refitted=True,expression_fit_status='complete')
  for k in ('design_rank','design_columns','residual_df'):template['model'][k]=summary[k]
  template['model'].update(scale='log2',source_locator='statistics.tsv.gz|CEL_RMA_actual_refit',donor_handling='not_estimated_specimen_working_model' if specimen else 'GLS donor block')
  if specimen:
   from .brca_background import build
   build(out/'background',{q['source_id'] for q in table(out/'statistics.tsv.gz') if q['estimable']=='True'})
  bg=list(table(out/'background/rows.tsv.gz'))
  bytarget={t:{q['candidate_id'] for q in bg if q['target']==t} for t in c['targets']};available=set.intersection(*bytarget.values())
  formal=[]
  for q in ([] if specimen else table(out/'expression_formal.tsv.gz')):
   if q['candidate_id'] not in available:continue
   for t in c['targets']:
    if q['contrast_id']=='primary' or q['contrast_id']=='lesion_'+t:formal.append(dict(q,target=t))
  if not specimen:write_table(out/'formal_context.tsv.gz',formal)
  provenance=dict(schema_version='6R.provenance.1',status='complete',model_refitted=True,raw_origin='GEO_CEL',preprocessing=c['preprocessing'],study_id=template['study_id'],summary=summary,R_environment=envcheck,source_locator='CEL files listed in arrays.tsv; expression_formal.tsv.gz; model_summary.json',independence='The study cohorts and source and organ references are shared with the processed examples.')
  if specimen:
   from .specimen import SCOPE
   provenance.update(SCOPE,schema_version='6R.provenance.2',source_locator='arrays.tsv; statistics.tsv.gz; model_summary.json',independence='bulk specimen independence unverified; new BRCA source; frozen C1 lung K')
   state.update(SCOPE)
  write_json(out/'upstream_expression.json',provenance);template['upstream_expression']='upstream_expression.json'
  write_json(out/'intake_config.json',template)
  from .intake import assemble
  _,_,rows,coverage,admission,_,_,_=assemble(out/'intake_config.json')
  state.update(status='complete',upstream_model_refitted=True,integrable_genes=admission['integrable_genes'],fit_genes=summary['fit_genes'],intake_config='intake_config.json',raw_results_replace_legacy=False);write_json(out/'fit.json',state)
  return state
 except Exception as ex:
  state.update(status='failed',error=str(ex));write_json(out/'fit.json',state)
  if (out/'intake_config.json').exists():(out/'intake_config.json').rename(out/'failed_intake_config.json')
  raise
