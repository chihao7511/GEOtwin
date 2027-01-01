#!/usr/bin/env python
"""gu41: parse series-matrix headers (all) and matrices (needed) -> data/hdr_full.jsonl, data/mat/*.npz"""
import sys,gzip,glob,json,os,re,numpy as np,pandas as pd,csv
from multiprocessing import Pool
P,W=sys.argv[1],int(sys.argv[2]);os.makedirs(f"{P}/data/mat",exist_ok=True)
T=pd.read_csv(f"{P}/results/u4_twin_pairs_papers.tsv",sep="\t");N=pd.read_csv(f"{P}/results/u4_neg_pairs.tsv",sep="\t")
x=pd.DataFrame({"g1":[l.strip() for l in open(f"{P}/data/matrix_need.txt")]});need=set(x.g1)
def one(f):
    b=os.path.basename(f)[:-len("_series_matrix.txt.gz")];g=b.split("-")[0];h={"file":b,"gse":g,"ser":{},"sam":[]}
    try:
        with gzip.open(f,"rt",errors="replace") as o:
            for l in o:
                if l.startswith("!series_matrix_table_begin"): break
                if l[0]!="!": continue
                r=next(csv.reader([l.rstrip("\n")],delimiter="\t"))
                if l.startswith("!Series_"): h["ser"].setdefault(r[0][8:],[]).append(" ".join(r[1:]))
                elif l.startswith("!Sample_") and re.match(r"!Sample_(geo_accession|title|source|characteristics|relation|platform_id|description|data_processing)",l): h["sam"].append([r[0][8:],r[1:] if not l.startswith("!Sample_data_processing") else r[1:2]])
            out=f"{P}/data/mat/{b}.bin"
            if g in need and not os.path.exists(out):
                d=pd.read_csv(o,sep="\t",index_col=0,comment="!",low_memory=False)
                if len(d)>1000:
                    X=d.apply(pd.to_numeric,errors="coerce").to_numpy("float64");X=X[:,:];ok=np.isfinite(X).mean(1)>=.8;X=X[ok];pr=d.index.astype(str).to_numpy()[ok];q=np.nanquantile(X[:: max(1,len(X)//5000)],.99);lg=bool(q>50)
                    if lg: X=np.log2(np.maximum(X,0)+1)
                    m=np.nanmean(X,1);i=np.where(~np.isfinite(X));X[i]=m[i[0]];X.T.astype("<f4").tofile(out);open(out[:-4]+".probe","w").write("\n".join(pr)+"\n");open(out[:-4]+".gsm","w").write("\n".join(c.strip('"') for c in d.columns)+"\n");h["log2"]=lg;h["shape"]=X.shape
    except Exception as e: h["err"]=repr(e)[:200]
    return h
if __name__=="__main__":
    F=sorted(glob.glob(f"{P}/data/matrix/*.txt.gz"))
    with Pool(W) as p,open(f"{P}/data/hdr_full.jsonl","w") as o:
        for h in p.imap_unordered(one,F): o.write(json.dumps(h)+"\n")
    H=[json.loads(l) for l in open(f"{P}/data/hdr_full.jsonl")];print(len(F),"files; matrices",len(os.listdir(f"{P}/data/mat")),"need",len(need),"err",[(h["file"],h["err"]) for h in H if "err" in h][:10]);print("PARSE_DONE")
