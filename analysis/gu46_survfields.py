import sys,json,re,collections,pandas as pd
P=sys.argv[1];K=collections.defaultdict(lambda:collections.defaultdict(list));N={}
for l in open(f"{P}/data/hdr.jsonl"):
    h=json.loads(l);n=0
    for k,v in h["sam"]:
        if k=="geo_accession": n=len(v)
        if k.startswith("characteristics") or k in("description","title","source_name_ch1"):
            for x in v:
                for part in (re.split(r";\s*|\|",x) if x.count(":")>1 or x.count("=")>1 else [x]):
                    m=re.match(r"\s*([^:=]{2,70})\s*[:=]\s*(.*)",part)
                    if m: K[h["file"]][m[1].strip()].append(m[2][:14])
    N[h["file"]]=n
rx=re.compile(r"surviv|death|dead|alive|vital|follow|month|relapse|recurr|\bOS\b|\bDFS|\bRFS|\bDSS|\bDMFS|\bPFS|event|status|time|\bt\.|\be\.|censor|days|years",re.I)
T=pd.read_csv(f"{P}/results/u4_twin_pairs_papers.tsv",sep="\t");T=T[(T.papers>=1)&(T[["n1","n2"]].min(axis=1)>=40)&(T.ov>=.2)];G=set(T.g1)|set(T.g2);hit={}
for f in sorted(K):
    g=f.split("-")[0]
    if g not in G: continue
    c={k:v for k,v in K[f].items() if rx.search(k) and len(v)>=.3*N[f]}
    if any(re.search(r"surviv|death|follow|relapse|recurr|OS|DFS|RFS|DSS|DMFS|PFS|t\.|censor|month",k) for k in c): hit[f]=c
gh={f.split("-")[0] for f in hit};pp=T[T.g1.isin(gh)&T.g2.isin(gh)];S=set(pp.g1)|set(pp.g2)
print("pairs both",len(pp));print(pp[["g1","g2","n","n1","n2","ov","papers"]].sort_values("papers",ascending=False).to_string())
for f in sorted(hit):
    if f.split("-")[0] in S: print("\n",f,N[f]);[print("   ",k[:60],"|",v[:4],len(v)) for k,v in list(hit[f].items())[:14]]
