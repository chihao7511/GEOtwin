#!/usr/bin/env python
"""gu69 B4: public declaration rate for archive-wide twin series pairs (same rules as U4a)."""
import sys,json,re,collections,pandas as pd
P=sys.argv[1];txt=collections.defaultdict(str);sup=collections.defaultdict(set);srel=collections.defaultdict(str);own=collections.defaultdict(set)
for fn in ("hdr.jsonl","hdr_b4.jsonl"):
    for l in open(f"{P}/data/{fn}"):
        h=json.loads(l);g=h["gse"]
        txt[g]+=" ".join(" ".join(v) for k,v in h["ser"].items() if k in("relation","summary","overall_design","title"))+" "
        sup[g]|=set(re.findall(r"SubSeries of:\s*(GSE\d+)"," ".join(h["ser"].get("relation",[]))))
        for k,v in h["sam"]:
            if k=="geo_accession": own[g]|=set(v)
            elif k in("relation","description","source_name_ch1") or k.startswith("characteristics"): srel[g]+=" ".join(v)+" "
T=pd.read_csv(f"{P}/results/b4_twin_series_pairs.tsv",sep="\t");ids={g:set(re.findall(r"GS[EM]\d+",txt[g]+srel[g])) for g in set(T.g1)|set(T.g2)}
rows=[]
for r in T.itertuples():
    a,b=r.g1,r.g2;s=b in ids[a] or a in ids[b];m=bool(ids[a]&(own[b]-own[a]) or ids[b]&(own[a]-own[b]));ss=bool(sup[a]&sup[b]) or a in sup[b] or b in sup[a]
    rows.append((s,m,ss,bool(own[a]) and bool(own[b])))
T[["gse_mention","gsm_relation","shared_super","hdr_ok"]]=rows;T["declared"]=T.gse_mention|T.gsm_relation|T.same_pmid;T.to_csv(f"{P}/results/b4_declared.tsv",sep="\t",index=False)
f=lambda d:{"n":len(d),**{c:round(float(d[c].mean()),4) for c in("declared","gse_mention","gsm_relation","same_pmid","shared_super")}}
K=T[T.hdr_ok];A1=pd.read_csv(f"{P}/results/a1_twin_series_pairs.tsv",sep="\t");old=set(zip(A1.g1,A1.g2));K=K.assign(old=[(a,b) in old for a,b in zip(K.g1,K.g2)])
O={"hdr_ok":float(T.hdr_ok.mean()),"all":f(K),"ov>=.5":f(K[K.ov>=.5]),"in_A1":f(K[K.old]),"new":f(K[~K.old]),"by_later_year":{int(y):[int(d.declared.sum()),len(d)] for y,d in K.assign(y=K[["y1","y2"]].max(axis=1)).groupby("y")}}
json.dump(O,open(f"{P}/results/b4_declared_summary.json","w"),indent=1);print(json.dumps(O,indent=1));print("B4DECL_DONE")
