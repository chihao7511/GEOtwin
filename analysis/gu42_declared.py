#!/usr/bin/env python
"""gu42 U4a: public declaration of overlap for all twin series pairs."""
import sys,json,re,collections,pandas as pd
P=sys.argv[1];txt=collections.defaultdict(str);sup=collections.defaultdict(set);srel=collections.defaultdict(str);own=collections.defaultdict(set)
for l in open(f"{P}/data/hdr.jsonl"):
    h=json.loads(l);g=h["gse"]
    txt[g]+=" ".join(" ".join(v) for k,v in h["ser"].items() if k in("relation","summary","overall_design","title"))+" "
    sup[g]|=set(re.findall(r"SubSeries of:\s*(GSE\d+)"," ".join(h["ser"].get("relation",[]))))
    for k,v in h["sam"]:
        if k=="geo_accession": own[g]|=set(v)
        elif k in("relation","description","source_name_ch1") or k.startswith("characteristics"): srel[g]+=" ".join(v)+" "
T=pd.read_csv(f"{P}/results/u4_twin_pairs_papers.tsv",sep="\t");ids={g:set(re.findall(r"GS[EM]\d+",txt[g]+srel[g])) for g in set(T.g1)|set(T.g2)}
rows=[]
for r in T.itertuples():
    a,b=r.g1,r.g2;s=b in ids[a] or a in ids[b];m=bool(ids[a]&(own[b]-own[a]) or ids[b]&(own[a]-own[b]));ss=bool(sup[a]&sup[b]) or a in sup[b] or b in sup[a]
    rows.append((s,m,bool(r.same_pmid),ss,bool(own[a]) and bool(own[b])))
T[["gse_mention","gsm_relation","same_pmid2","shared_super","hdr_ok"]]=rows;T["declared"]=T.gse_mention|T.gsm_relation|T.same_pmid;T.to_csv(f"{P}/results/u4a_declared.tsv",sep="\t",index=False)
f=lambda d:{"n":len(d),**{c:round(float(d[c].mean()),4) for c in("declared","gse_mention","gsm_relation","same_pmid","shared_super")}, "declared_or_super":round(float((d.declared|d.shared_super).mean()),4)}
O={"all":f(T),"papers>=5":f(T[T.papers>=5]),"papers>=1":f(T[T.papers>=1]),"hdr_ok":float(T.hdr_ok.mean()),"ov>=.5":f(T[T.ov>=.5])}
D=pd.read_csv(f"{P}/results/a1_papers.tsv",sep="\t",dtype=str);D=D[D.N=="True"];dec=dict(zip(T.g1+"|"+T.g2,T.declared));O["papers_hit_any_undeclared_pair"]=float(D.pairs.map(lambda s:any(not dec[z] for z in s.split(";"))).mean())
json.dump(O,open(f"{P}/results/u4a_summary.json","w"),indent=1);print(json.dumps(O,indent=1));print("U4A_DONE")
