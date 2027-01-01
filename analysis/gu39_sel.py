import sys,itertools,collections,json,pandas as pd,numpy as np
P=sys.argv[1];T=pd.read_csv(f"{P}/results/a1_twin_series_pairs.tsv",sep="\t");D=pd.read_csv(f"{P}/results/a1_papers.tsv",sep="\t",dtype=str)
u=D[D.N=="True"].pairs.str.split(";").explode().value_counts();T["papers"]=(T.g1+"|"+T.g2).map(u).fillna(0).astype(int);T.to_csv(f"{P}/results/u4_twin_pairs_papers.tsv",sep="\t",index=False)
F={}
for l in open(f"{P}/data/a1_fp.jsonl"):
    x=json.loads(l)
    if "h" in x and x["nu"]>=50: F[x["gsm"]]=x["h"]
H={};G={}
for l in open(f"{P}/data/a1_filelist.jsonl"):
    x=json.loads(l);G[x["gse"]]={q[0] for q in x.get("cel",[]) if q[0] in F};H[x["gse"]]={F[g] for g in G[x["gse"]]}
gpl={}
for l in open(f"{P}/data/gse_info.jsonl"):
    x=json.loads(l);gpl[x["gse"]]=set(str(x["gpl"]).split(";"))
ev=set(T.g1)|set(T.g2);C=pd.read_csv(f"{P}/data/a1_cites.tsv",sep="\t",dtype=str);k=collections.Counter()
for _,L in C.groupby("ext").acc:
    for z in itertools.combinations(sorted(set(L)),2): k[z]+=1
neg=[(a,b,n) for (a,b),n in k.items() if n>=5 and min(len(H.get(a,())),len(H.get(b,())))>=15 and not H[a]&H[b] and gpl[a]&gpl[b]]
neg=sorted(neg);r=np.random.default_rng(20261222);sel=[neg[i] for i in sorted(r.permutation(len(neg))[:60])];pd.DataFrame(sel,columns=["g1","g2","papers"]).to_csv(f"{P}/results/u4_neg_pairs.tsv",sep="\t",index=False)
S=sorted(ev|{x for a,b,_ in sel for x in (a,b)});open(f"{P}/data/matrix_series.txt","w").write("\n".join(S)+"\n");print("neg pool",len(neg),"series",len(S),"pos>=5",(T.papers>=5).sum())
