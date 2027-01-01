#!/usr/bin/env python
"""gu43 U4b-2: MD5 of decompressed CEL files for the 60 G-b twin pairs (DupChecker-style check)."""
import sys,json,gzip,hashlib,time,urllib.request,pandas as pd,concurrent.futures as cf
P=sys.argv[1];T=pd.read_csv(f"{P}/results/a1_gb.tsv",sep="\t");need=set(T.a)|set(T.b);F={}
for l in open(f"{P}/data/a1_fp.jsonl"):
    x=json.loads(l)
    if x["gsm"] in need and "h" in x: F[x["gsm"]]=(x["f"],x["fmt"])
def g(s):
    f=F[s][0];u=f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{s[:-3]}nnn/{s}/suppl/{urllib.request.quote(f)}"
    for k in range(6):
        try:
            b=urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"research-client/1.0"}),timeout=120).read();return s,hashlib.md5(b).hexdigest(),hashlib.md5(gzip.decompress(b) if f.lower().endswith("gz") else b).hexdigest()
        except Exception as e: time.sleep(5*(k+1));er=e
    return s,None,None
with cf.ThreadPoolExecutor(2) as ex: M={a:(b,c) for a,b,c in ex.map(g,sorted(need))}
T["fmt_a"]=[F[x][1] for x in T.a];T["fmt_b"]=[F[x][1] for x in T.b];T["md5_same"]=[M[a][1] is not None and M[a][1]==M[b][1] for a,b in zip(T.a,T.b)];T["got"]=[M[a][1] is not None and M[b][1] is not None for a,b in zip(T.a,T.b)]
T.to_csv(f"{P}/results/u4b_md5.tsv",sep="\t",index=False);print("got",T.got.sum(),"md5 same",T.md5_same.sum(),"fmt differ",(T.fmt_a!=T.fmt_b).sum(),"md5 differ given same fmt",((~T.md5_same)&(T.fmt_a==T.fmt_b)&T.got).sum());print("MD5_DONE")
