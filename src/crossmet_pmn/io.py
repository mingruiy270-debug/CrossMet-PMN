from pathlib import Path
import csv,gzip,json,os,tempfile

def table(path):
    op=gzip.open if Path(path).suffix=='.gz' else open
    with op(path,'rt',encoding='utf-8-sig',newline='') as f:
        rr=csv.DictReader(f,delimiter='\t')
        if not rr.fieldnames or len(set(rr.fieldnames))!=len(rr.fieldnames):raise ValueError('missing/duplicate table columns')
        for r in rr:
            if None in r or None in r.values():raise ValueError('malformed table row')
            yield r

def jsonlines(path):
    op=gzip.open if Path(path).suffix=='.gz' else open
    with op(path,'rt',encoding='utf-8') as f:
        for line in f:
            if line.strip():yield json.loads(line)

def atomic(path,writer):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    fd,tmp=tempfile.mkstemp(prefix='.crossmet_',dir=path.parent);os.close(fd)
    try:
        op=gzip.open if path.suffix=='.gz' else open
        with op(tmp,'wt',encoding='utf-8',newline='') as f:writer(f)
        os.replace(tmp,path)
    finally:
        if os.path.exists(tmp):os.unlink(tmp)

def write_table(path,rows,fields=None):
    rows=list(rows);fields=fields or (list(rows[0]) if rows else None)
    if not fields:raise ValueError('empty table needs explicit fields')
    def emit(f):
        w=csv.DictWriter(f,fields,delimiter='\t');w.writeheader();w.writerows(rows)
    atomic(path,emit)

def write_json(path,obj):atomic(path,lambda f:json.dump(obj,f,ensure_ascii=False,indent=2,allow_nan=False))
def write_jsonlines(path,rows):
    def emit(f):
        for r in rows:f.write(json.dumps(r,ensure_ascii=False,allow_nan=False)+'\n')
    atomic(path,emit)

def local(root,name):
    p=Path(name)
    if p.is_absolute() or ':' in name or '\\' in name:raise ValueError('bundle path must be portable relative POSIX path')
    target=(root/p).resolve()
    if not target.is_relative_to(root.resolve()) or not target.is_file():raise ValueError('missing or escaping bundle file: '+name)
    return target
