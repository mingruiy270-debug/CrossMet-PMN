"""Metadata-only GEO inspection. Never downloads expression/supplementary data."""
from pathlib import Path
import collections,gzip,json,re,urllib.request,urllib.parse,xml.etree.ElementTree as ET,time,threading,concurrent.futures
from .io import write_json,write_table

_lock=threading.Lock()
_last_request=0.
def fetch_metadata(accession):
    global _last_request
    with _lock:
        delay=.35-(time.monotonic()-_last_request)
        if delay>0:time.sleep(delay)
        _last_request=time.monotonic()
    url='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?'+urllib.parse.urlencode(dict(acc=accession,targ='self',form='text',view='quick'))
    lines=[];size=0
    with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'CrossMet-PMN/0.4 metadata inspection'}),timeout=45) as response:
        for raw in response:
            line=raw.decode('utf-8-sig');size+=len(raw)
            if size>2*1024*1024:raise ValueError('per-record metadata limit exceeded')
            if '_table_begin' in line or accession.startswith('GPL') and line.startswith('!Platform_sample_id'):break
            if line.startswith(('^','!','#')):lines.append(line)
    text=''.join(lines);records=soft(text)
    if not any(r['accession']==accession for r in records):raise ValueError('metadata accession mismatch')
    return text,records,url

def soft(text):
    records=[];record=None
    for line in text.splitlines():
        if line.startswith('^') and ' = ' in line:
            kind,acc=line[1:].split(' = ',1);record={'kind':kind,'accession':acc,'fields':{}};records.append(record)
        elif record is not None and line.startswith('!') and ' = ' in line:
            k,v=line[1:].split(' = ',1);record['fields'].setdefault(k,[]).append(v)
    if not records:raise ValueError('not GEO SOFT metadata (HTML/captcha/empty responses are not data)')
    return records

def miniml(text):
    if '<!DOCTYPE' in text.upper() or '<!ENTITY' in text.upper():raise ValueError('unsupported XML entity declaration')
    root=ET.fromstring(text);tag=lambda e:e.tag.split('}')[-1]
    if tag(root)!='MINiML':raise ValueError('not MINiML')
    rr=[]
    for node in root:
        kind=tag(node)
        if kind not in ('Series','Sample','Platform'):continue
        acc=node.attrib.get('iid');fields={}
        for e in node.iter():
            name=tag(e);value=(e.text or '').strip()
            if name=='Accession' and value:acc=value
            if name in ('Title','Source','Organism','Data-Processing','Treatment-Protocol','Technology','Summary','Overall-Design') and value:fields.setdefault(kind+'_'+name.lower().replace('-','_'),[]).append(value)
            if name=='Characteristics':fields.setdefault(kind+'_characteristics_ch1',[]).append(e.attrib.get('tag','unknown')+': '+value)
            if name in ('Sample-Ref','Platform-Ref'):fields.setdefault(kind+'_'+name.split('-')[0].lower()+'_id',[]).append(e.attrib.get('ref','unknown'))
            if name=='Relation':fields.setdefault(kind+'_relation',[]).append(e.attrib.get('type','')+': '+e.attrib.get('target',value))
            if name=='Supplementary-Data':fields.setdefault(kind+'_supplementary_file',[]).append(value)
        rr.append({'kind':kind.upper(),'accession':acc,'fields':fields})
    if not rr:raise ValueError('no GEO records in MINiML')
    return rr

def inspect(out,gse=None,metadata=None):
    out=Path(out).resolve()
    if out.exists() and (not out.is_dir() or any(out.iterdir())):raise ValueError('output must be new/empty')
    out.mkdir(parents=True,exist_ok=True);raw=out/'raw_data';raw.mkdir();source='local_metadata';errors=[]
    try:
        if gse:
            if not re.fullmatch('GSE[1-9][0-9]*',gse):raise ValueError('invalid GSE accession')
            source='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?'+urllib.parse.urlencode(dict(acc=gse,targ='self',form='text',view='quick'))
            text,records,source=fetch_metadata(gse)
            ids=list(dict.fromkeys(a for r in records for k in ('Series_sample_id','Series_platform_id') for a in r['fields'].get(k,[])))
            def one(acc):
                try:return acc,fetch_metadata(acc),None
                except Exception as ex:return acc,None,str(ex)
            with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
                for acc,result,error in pool.map(one,ids):
                    if error:errors.append(acc+': '+error)
                    else:
                        body,rr,_=result;text+='\n'+body;records.extend(rr)
            (raw/'geo_metadata.soft').write_text(text,encoding='utf8')
        else:
            p=Path(metadata).resolve()
            source='local_metadata:'+p.name
            if out==p.parent or p.parent.is_relative_to(out):raise ValueError('output overlaps source')
            with (gzip.open(p,'rt',encoding='utf-8-sig') if p.suffix=='.gz' else p.open(encoding='utf-8-sig')) as f:text=f.read(20*1024*1024+1)
            if len(text)>20*1024*1024:raise ValueError('metadata size limit exceeded')
            records=miniml(text) if text.lstrip().startswith('<') else soft(text)
            name='geo_metadata.xml' if text.lstrip().startswith('<') else 'geo_metadata.soft'
            (raw/name).write_text(text,encoding='utf8')
        series=[r for r in records if r['kind']=='SERIES'];sample_records=[r for r in records if r['kind']=='SAMPLE'];platforms=[r for r in records if r['kind']=='PLATFORM']
        if gse and not any(r['accession']==gse for r in series):raise ValueError('response accession mismatch')
        declared={s for r in series for s in r['fields'].get('Series_sample_id',[])};samples=[];supp=[];relations=[]
        for r in records:
            for k,vs in r['fields'].items():
                if 'supplementary_file' in k or 'supplementary_data' in k:
                    for v in vs:
                        if v.lower()!='none':supp.append(dict(accession=r['accession'],url=v,size_bytes='unknown',type_hint=Path(urllib.parse.urlparse(v).path).suffix,downloaded=False))
                if k.endswith('_relation'):relations.extend({'accession':r['accession'],'relation':v} for v in vs)
        for r in sample_records:
            f=r['fields'];chars={}
            for v in f.get('Sample_characteristics_ch1',[]):
                if ': ' in v:k,value=v.split(': ',1);chars.setdefault(k.lower(),[]).append(value)
            def take(keys):
                values=[v for k in keys for v in chars.get(k,[])];return '; '.join(values) if values else 'unknown'
            title='; '.join(f.get('Sample_title',[]));source_name='; '.join(f.get('Sample_source_name_ch1',f.get('Sample_source',[])))
            samples.append(dict(sample_id=r['accession'],title=title,platform=';'.join(f.get('Sample_platform_id',[])) or 'unknown',
                donor_id=take(['patient','patient id','patient_id','donor','donor id','subject id']),tissue=take(['tissue','tissue type','organ']),treatment=take(['treatment','neoadjuvant therapy','treatment status']),
                batch=take(['batch','batch id']),technical_replicate=take(['technical replicate','replicate']),organism=';'.join(f.get('Sample_organism_ch1',f.get('Sample_organism',[]))),
                source_name=source_name,data_processing='; '.join(v for k,vs in f.items() if 'data_processing' in k for v in vs) or 'unknown',
                suggested_role='unassigned',design_confirmed='False',original_characteristics=json.dumps(chars,ensure_ascii=False),source_locator=r['accession']))
        seen=[s['sample_id'] for s in samples]
        if len(set(seen))!=len(seen):errors.append('duplicate_sample_records')
        missing=sorted(declared-set(seen));extra=sorted(set(seen)-declared) if declared else []
        if missing:errors.append('sample_metadata_incomplete')
        if extra:errors.append('samples_not_declared_by_series')
        pids=sorted({s['platform'] for s in samples}|{r['accession'] for r in platforms})
        reasons=['metadata_inspection_is_not_profile_admission','sample_roles_and_upstream_processing_require_review']
        if any(s['donor_id']=='unknown' for s in samples):reasons.append('donor_relationships_unresolved')
        if len(pids)>1:reasons.append('multiple_platforms_do_not_pool')
        if any('superseries' in q['relation'].lower() or 'subseries' in q['relation'].lower() for q in relations):reasons.append('series_hierarchy_requires_explicit_selection')
        result=dict(status='needs_design_resolution' if errors or reasons else 'inspected',inspection_status='partial' if errors else 'inspected',source=source,
            gse=gse or [r['accession'] for r in series],declared_samples=len(declared),retrieved_samples=len(samples),platforms=pids,relations=relations,supplementary_files=supp,
            missing_samples=missing,extra_samples=extra,errors=errors,blocking_reasons=reasons,
            upstream_metadata=[r for r in records if r['kind']!='SAMPLE'],profile_admitted=False,expression_downloaded=False,scientific_outputs_written=False)
        write_table(out/'samples_design_draft.tsv',samples,['sample_id','title','platform','donor_id','tissue','treatment','batch','technical_replicate','organism','source_name','data_processing','suggested_role','design_confirmed','original_characteristics','source_locator'])
        write_json(out/'inspection.json',result);return result
    except Exception as ex:
        write_json(out/'inspection.json',dict(status='failed',source=source,gse=gse,error=type(ex).__name__+': '+str(ex),profile_admitted=False,expression_downloaded=False,scientific_outputs_written=False));raise
