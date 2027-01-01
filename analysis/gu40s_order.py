import sys,pandas as pd
P=sys.argv[1];T=pd.read_csv(f"{P}/results/u4_twin_pairs_papers.tsv",sep="\t").sort_values("papers",ascending=False,kind="stable");N=pd.read_csv(f"{P}/results/u4_neg_pairs.tsv",sep="\t")
T=T[(T.papers>=1)&(T[["n1","n2"]].min(axis=1)>=15)];a=T[T.papers>=5];b=T[(T.papers<5)&(T.ov>=.2)&(T[["n1","n2"]].min(axis=1)>=40)]
L=[]
for d in(a,N,b):
    for r in d.itertuples(): L+=[r.g1,r.g2]
L=list(dict.fromkeys(L));open(f"{P}/data/matrix_need.txt","w").write("\n".join(L)+"\n");print(len(L),len(a),len(b))
