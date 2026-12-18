"""Processed-input CRC evidence integration, stdlib only; no network or fitting."""
from pathlib import Path
import argparse, collections, csv, gzip, json, math, tempfile, os
from . import __version__ as VERSION
METHODS = ("D1", "source_D", "S_K")
BUDGETS = (10, 20, 50, 100)
FIXED = ("TIMP1", "VEGFA", "MXRA5", "AHCY")

def read(path):
    op = gzip.open if Path(path).suffix == ".gz" else open
    with op(path, "rt", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError("missing/duplicate columns")
        rows = list(reader)
        if any(None in r or None in r.values() for r in rows):
            raise ValueError("malformed row")
        return rows

def write(path, rows):
    if not rows:
        raise ValueError("empty output without schema")
    op = gzip.open if Path(path).suffix == ".gz" else open
    fd,tmp=tempfile.mkstemp(prefix=".crossmet_write_",dir=Path(path).parent);os.close(fd)
    try:
        with op(tmp, "wt", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
        os.replace(tmp,path)
    finally:
        if os.path.exists(tmp):os.unlink(tmp)

def index(rows, keys):
    out = {}
    for r in rows:
        k = tuple(r[x] for x in keys)
        if any(x in ("", "NA", None) for x in k) or k in out:
            raise ValueError("missing/duplicate identity: " + str(k))
        out[k] = r
    return out

def number(v, nullable=False):
    if nullable and v == "NA":
        return None
    x = float(v)
    if not math.isfinite(x):
        raise ValueError("nonfinite value")
    return x

def truth(v):
    if v not in ("True", "False"):
        raise ValueError("boolean must be True or False")
    return v == "True"

def parts(r):
    p, l = number(r["Primary"]), number(r["Lesion"])
    s = [number(r[f], True) for f in ("S_fibroblast", "S_malignant")]
    result = {"D_lower": (p+l)/2, "D_upper": (p+l)/2,
              "S_lower": sum(0 if x is None else x for x in s)/2,
              "S_upper": sum(1 if x is None else x for x in s)/2,
              "K_lower": (number(r["a_lower"])+number(r["b_lower"]))/2,
              "K_upper": (number(r["a_upper"])+number(r["b_upper"]))/2}
    for f, v in result.items():
        if abs(v-number(r[f])) > 1e-12:
            raise ValueError("inconsistent inherited component: "+f)
    return result

def scores(r):
    q = parts(r)
    out = {}
    for suffix in ("lower", "upper"):
        d,s,k = (q[x+"_"+suffix] for x in ("D","S","K"))
        out[suffix] = {"D1": d*(1/3)+s*(1/3)+k*(1/3),
                       "source_D": (number(r["Primary"])+s+k)/3,
                       "S_K": (s+k)/2}
    return out

def key(x):
    return round(x*1e12)/1e12

def ranks_weights(items):
    """items=(gene, round12 key). Entire tie retained; expected budget membership."""
    groups = collections.defaultdict(list)
    for gene, value in items:
        groups[value].append(gene)
    out, before = {}, 0
    for value in sorted(groups, reverse=True):
        genes = groups[value]
        n = len(genes)
        avg = before+(n+1)/2
        weights = {k: max(0., min(1., (k-before)/n)) for k in BUDGETS}
        for gene in genes:
            out[gene] = (avg, weights)
        before += n
    return out

def validate(rows, cfg):
    if cfg["methods"] != list(METHODS) or cfg["budgets"] != list(BUDGETS):
        raise ValueError("GSE41258 requires D1, source_D and S_K with budgets 10, 20, 50 and 100")
    if len(rows) != 25004 or cfg["N_U0"] != 12502:
        raise ValueError("GSE41258 requires 12,502 genes for each of two organs")
    if set(rows[0]) != set(cfg["input_columns"]):
        raise ValueError("input whitelist mismatch")
    if any(f.lower().startswith(("score", "rank", "hit")) for f in rows[0]):
        raise ValueError("expected results forbidden in runtime input")
    idx = index(rows, ("target","gene_key"))
    genes = {}
    for target in ("Lung","Liver"):
        rr = [r for r in rows if r["target"] == target]
        if len(rr) != 12502 or len({r["entrez_id"] for r in rr}) != 12502:
            raise ValueError("incomplete or ambiguous target identities")
        genes[target] = {r["gene_key"]:r["entrez_id"] for r in rr}
    if genes["Lung"] != genes["Liver"]:
        raise ValueError("organ gene-key mismatch")
    corrections = set()
    for r in rows:
        for f,v in (("case_id","E2E_CRC41258_C1"), ("universe_id","CRC41258_C1_U0_12502"),
                    ("resource_snapshot","C1_reviewed"),("receiver_profile","GTEx_bulk_main"),
                    ("denominator_policy","historical_frozen")):
            if r[f] != v:
                raise ValueError("Mismatched GSE41258 reference: "+f)
        for f in cfg["nonnullable_numeric_columns"]+cfg["nullable_numeric_columns"]:
            x = number(r[f], f in cfg["nullable_numeric_columns"])
            if x is not None and not 0 <= x <= 1:
                raise ValueError("component outside [0,1]")
        for f in cfg["integer_columns"]:
            if int(r[f]) < 0:
                raise ValueError("negative count")
        for f in cfg["boolean_columns"]:
            truth(r[f])
        for domain in ("D","S","K","a","b"):
            if number(r[domain+"_lower"]) > number(r[domain+"_upper"]):
                raise ValueError("inverted bounds")
        if r["eligibility_frozen"] not in ("E0","E1","E2","E3") or truth(r["eligible_for_frozen_budget"]) != (r["eligibility_frozen"] in ("E1","E2")):
            raise ValueError("eligibility budget mismatch")
        if truth(r["correction_applied"]):
            corrections.add((r["target"],r["gene_key"]))
        if r["a_state"] == "unassessable_ambiguous_symbol":
            if (r["a_value"] != "NA" or number(r["a_lower"]) != 0 or number(r["a_upper"]) != 1
                or truth(r["eligibility_current_assessable"])):
                raise ValueError("ambiguous HPA state lost")
        elif r["a_state"] in ("queried_supported","queried_no_qualifying_record"):
            a = 1 if r["a_state"] == "queried_supported" else 0
            if any(number(r[f]) != a for f in ("a_value","a_lower","a_upper")):
                raise ValueError("HPA supported/unsupported mismatch")
        else:
            raise ValueError("unexpected HPA state for frozen case")
        n,unknown = int(r["n_receivers"]),int(r["n_unknown_receivers"])
        lo,hi = number(r["b_lower"]),number(r["b_upper"])
        state = r["b_state"]
        if not 0 <= unknown <= n:
            raise ValueError("receiver count mismatch")
        if n == 0:
            if state != "no_known_receiver" or r["b_value"] != "NA" or (lo,hi)!=(0,1):
                raise ValueError("empty receiver semantics")
        elif unknown:
            if state != "partial_unknown_receiver" or r["b_value"] != "NA" or abs((hi-lo)-unknown/n)>1e-12:
                raise ValueError("unknown receiver denominator")
        else:
            if lo != hi or number(r["b_value"]) != lo or state != ("measured_no_available_receiver" if hi==0 else "measured_available_receiver"):
                raise ValueError("observed receiver semantics")
        parts(r)
    if corrections != {(t,g) for t in ("Lung","Liver") for g in ("MKKS","NOX5","TBCE")}:
        raise ValueError("wrong correction scope")
    return idx

def scoring(rows):
    result=[]
    for target in ("Lung","Liver"):
        rr=sorted((r for r in rows if r["target"]==target),key=lambda r:r["gene_key"])
        sc={r["gene_key"]:scores(r) for r in rr}
        for method in METHODS:
            allrank=ranks_weights((r["gene_key"],key(sc[r["gene_key"]]["lower"][method])) for r in rr)
            erank=ranks_weights((r["gene_key"],key(sc[r["gene_key"]]["lower"][method])) for r in rr if truth(r["eligible_for_frozen_budget"]))
            for r in rr:
                g=r["gene_key"]; ar,aw=allrank[g]
                er,ew=erank.get(g,("NA",{k:0. for k in BUDGETS}))
                row={f:r[f] for f in ("case_id","gene_key","entrez_id","target","universe_id","resource_snapshot","receiver_profile",
                     "eligibility_frozen","eligibility_current_assessable","eligibility_reason_current","eligible_for_frozen_budget","denominator_policy")}
                row.update(run_id=r["case_id"],method=method,method_definition_id=method+"_v2.1_frozen",
                           profile="source_expression_plus_organ_resource_context" if method=="source_D" else "joint_DSK" if method=="D1" else "source_knowledge_baseline",
                           score_lower=sc[g]["lower"][method],score_upper=sc[g]["upper"][method],
                           score_ranking_key=key(sc[g]["lower"][method]),rank_all=ar,rank_eligible=er,
                           evaluation_id="ranking_only",label_version="not_used_for_scoring",
                           source_path="inputs/components.tsv.gz",source_row_key=target+"|"+g,
                           study_id="GSE41258",evidence_family_id="not_an_independent_evaluation",
                           row_id=target+"|"+method+"|"+r["entrez_id"])
                for k in BUDGETS:
                    row["w"+str(k)+"_all"]=aw[k];row["w"+str(k)+"_eligible"]=ew[k]
                result.append(row)
    return result

