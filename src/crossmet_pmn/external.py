"""Frozen external-family adapters. Recompute components or explicitly audit inheritance."""
from pathlib import Path
import csv,gzip,json,math,collections,argparse,tempfile,os
BUDGETS=(10,20,50,100)
def rows(path):
    op=gzip.open if Path(path).suffix==".gz" else open
    with op(path,"rt",encoding="utf-8-sig",newline="") as f:
        reader=csv.DictReader(f,delimiter="\t")
        if not reader.fieldnames or len(set(reader.fieldnames))!=len(reader.fieldnames):raise ValueError("missing/duplicate TSV columns")
        for r in reader:
            if None in r or None in r.values():raise ValueError("malformed TSV row")
            yield r
def read(path):return list(rows(path))
def write(path,records):
    it=iter(records);first=next(it);Path(path).parent.mkdir(parents=True,exist_ok=True)
    op=gzip.open if Path(path).suffix==".gz" else open
    fd,tmp=tempfile.mkstemp(prefix=".crossmet_write_",dir=Path(path).parent);os.close(fd)
    try:
        with op(tmp,"wt",encoding="utf-8",newline="") as f:
            w=csv.DictWriter(f,list(first),delimiter="\t");w.writeheader();w.writerow(first);w.writerows(it)
        os.replace(tmp,path)
    finally:
        if os.path.exists(tmp):os.unlink(tmp)
def num(x,nullable=False):
    if nullable and str(x)=="NA":return None
    v=float(x)
    if not math.isfinite(v):raise ValueError("nonfinite numeric "+str(x))
    return v
def boolean(x):
    if str(x).lower() not in ("true","false"):raise ValueError("invalid boolean")
    return str(x).lower()=="true"
def key(v):return round(v*1e12)/1e12
def rank(values,ascending=False):
    grouped=collections.defaultdict(list)
    for g,v in values.items():
        if v is not None:grouped[v].append(g)
    ans={};before=0
    for v in sorted(grouped,reverse=not ascending):
        size=len(grouped[v])
        for g in grouped[v]:ans[g]=(before+1,before+size)
        before+=size
    return ans
def percentile(values):
    ranked=rank(values,True);n=len(ranked)
    return {g:((ranked[g][0]+ranked[g][1])/2-.5)/n if g in ranked else None for g in values}
def weight(interval,budget):
    if interval is None:return 0.
    lo,hi=interval
    return max(0.,min(1.,(budget-lo+1)/(hi-lo+1)))
def enabled(r,track):
    if track=="all_U0":return True
    if track=="E1_E2":return r["eligibility_frozen"] in ("E1","E2")
    if track in ("release","release_2study"):return boolean(r[track])
    raise ValueError("unknown track")
def method_values(records):
    if not records:raise ValueError("empty input")
    family=records[0]["family"];scenarios={r["scenario"] for r in records}
    if len(scenarios)!=1 or len({r["gene"] for r in records})!=len(records):raise ValueError("mixed/duplicate scenario keys")
    if any(k.lower().startswith(("score", "rank", "hits")) for k in records[0]):raise ValueError("answers forbidden in recompute input")
    if len({(r["family"],r["target"],r["study"],r["universe_id"],r["reference_id"]) for r in records})!=1:raise ValueError("mixed scene/reference")
    if int(records[0]["universe_id"].rsplit("|N=",1)[1])!=len(records):raise ValueError("incomplete declared universe")
    if len({r["candidate_id"] for r in records})!=len(records) or any(not r["candidate_id"] for r in records):raise ValueError("duplicate/missing stable candidate ID")
    for r in records:
        if family=="OP1":
            if r["target"]!="Liver" or r["study"] not in ("GSE14297","GSE6988") or r["scenario"] not in (r["study"]+"_"+r["profile"]+"_moderated",r["study"]+"_"+r["profile"]+"_CR2"):raise ValueError("wrong OP1 task context")
            if r['profile'] not in ('available','complete','available_common'):raise ValueError('unknown OP1 profile')
            expected_ref=r['scenario']+'|source_CDF_on_scenario_measurable_genes'
            expected_n=13611 if r['study']=='GSE14297' else 9055 if r['profile']=='available' else 7508
        elif family=="PA1":
            if r["study"]!="GSE62452" or r["target"] not in ("Lung","Liver") or r["profile"] not in ("main","conservative") or r["scenario"]!="PDAC62452_"+r["target"]+"_PA1_"+r["profile"]:raise ValueError("wrong PA1 task context")
            expected_ref=r['scenario']+'|PA1_'+r['profile']+'_native_source_CDF';expected_n=18359
        else:raise ValueError('unsupported component family')
        if r['reference_id']!=expected_ref or r['universe_id']!=r['scenario']+'|N='+str(expected_n):raise ValueError('incorrect frozen reference or universe')
        expected_borda="Borda_DSK" if family=="OP1" else "Borda_PSK"
        if r.get("borda_definition",expected_borda)!=expected_borda:raise ValueError("wrong Borda definition")
    return component_values(records,family)

def component_values(records,family):
    """Shared arithmetic kernel; identity/admission is checked by its caller."""
    p={r["gene"]:num(r["Primary"]) for r in records}
    s={r["gene"]:num(r["S_lower"]) for r in records};k={r["gene"]:num(r["K_lower"]) for r in records}
    if family=="OP1":
        d={r["gene"]:num(r["D_lower"]) for r in records}
        channels=[d,s,k];methods=["D1","source_D","D_only","primary_only","S_only","K_only","S_K","D_S","primary_effect","simple_expression","secretome_only","domain_Borda","source_release"]
    elif family=="PA1":
        d=None;channels=[p,s,k];methods=["source_D","S_only","S_K","K_only","primary_only","primary_effect","domain_Borda"]
    else:raise ValueError("unsupported component family")
    br=[rank({g:-key(v) for g,v in ch.items()},True) for ch in channels]
    result={m:{} for m in methods}
    for r in records:
        g=r["gene"]
        for field in ("Primary","S_lower","S_upper","a_lower","a_upper","b_lower","b_upper","K_lower","K_upper"):
            if not 0<=num(r[field])<=1:raise ValueError("invalid component range")
        for domain in ("S","K","a","b"):
            if num(r[domain+"_lower"])>num(r[domain+"_upper"]):raise ValueError("inverted bound")
        if family=="OP1" and (r["Lesion"]=="NA" or abs(num(r["D_lower"])-(p[g]+num(r["Lesion"]))/2)>1e-12):raise ValueError("joint D requires lesion")
        if abs(k[g]-(num(r["a_lower"])+num(r["b_lower"]))/2)>1e-12:raise ValueError("K inconsistent")
        if abs(num(r["K_upper"])-(num(r["a_upper"])+num(r["b_upper"]))/2)>1e-12:raise ValueError("K upper inconsistent")
        sv=[num(r[f],True) for f in ("S_fibroblast","S_malignant")]
        if abs(s[g]-sum(0 if x is None else x for x in sv)/2)>1e-12 or abs(num(r["S_upper"])-sum(1 if x is None else x for x in sv)/2)>1e-12:raise ValueError("source fixed denominator inconsistent")
        S=s[g];K=k[g];P=p[g];Su=num(r["S_upper"]);Ku=num(r["K_upper"])
        v={"source_D":((P+S+K)/3,(P+Su+Ku)/3),"S_only":(S,Su),"K_only":(K,Ku),"S_K":((S+K)/2,(Su+Ku)/2),
           "primary_only":(P,P),"primary_effect":(num(r["primary_effect"]),"NA"),
           "domain_Borda":(-sum((a[g][0]+a[g][1])/2 for a in br)/3,"NA")}
        if d is not None:
            D=d[g]
            v.update(D1=((D+S+K)/3,(D+Su+Ku)/3),D_only=(D,D),D_S=((D+S)/2,(D+Su)/2),
                     simple_expression=(num(r["lesion_effect"]),"NA"),secretome_only=(num(r["a_lower"]),num(r["a_upper"])),
                     source_release=((P+S)/2,(P+Su)/2))
        for m in methods:result[m][g]=v[m]
    return result
def export_rankings(records):
    records=sorted(records,key=lambda r:r["gene"]);v=method_values(records)
    for method,sc in v.items():
        ranks=rank({g:key(x[0]) for g,x in sc.items()})
        erank=rank({r["gene"]:key(sc[r["gene"]][0]) for r in records if enabled(r,"E1_E2")})
        for r in records:
            g=r["gene"];lo,hi=ranks[g];e=erank.get(g)
            row={f:r[f] for f in ("scenario","family","study","target","profile","universe_id","reference_id","candidate_id","gene","identity_status",
                "eligibility_frozen","eligibility_current_assessable","eligibility_reason_current","release","release_2study","scope")}
            row.update(method=method,method_definition_id=method+("_Borda_DSK" if method=="domain_Borda" and r["family"]=="OP1" else "_Borda_PSK" if method=="domain_Borda" else "_"+r["family"]+"_frozen"),
                       score_lower=sc[g][0],score_upper=sc[g][1],bound_status="not_applicable_to_rank_or_effect_scale" if sc[g][1]=="NA" else "reconstructed_conditional",
                       score_key=key(sc[g][0]),rank_all=(lo+hi)/2,rank_eligible=sum(e)/2 if e else "NA",
                       result_state="recomputed_from_frozen_components",denominator_policy="historical_frozen",
                       source_row_key=r["source_row_key"],source_path=r["source_path"])
            for b in BUDGETS:row["w"+str(b)+"_all"]=weight((lo,hi),b);row["w"+str(b)+"_eligible"]=weight(e,b)
            yield row
