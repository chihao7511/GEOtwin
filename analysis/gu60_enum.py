#!/usr/bin/env python
"""gu60: enumerate all human GEO series with CEL supplementary files (eutils gds). usage: P"""
import sys,requests,time,re,json
P=sys.argv[1];s=requests.Session();s.headers["User-Agent"]="research-client/1.0";B="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
def q(term):
    r=s.get(B+"esearch.fcgi",params={"db":"gds","term":term,"retmax":0,"usehistory":"y","retmode":"json"},timeout=60).json()["esearchresult"];return int(r["count"]),r["webenv"],r["querykey"]
for t in ['cel[suppFile] AND "Homo sapiens"[orgn] AND gse[ETYP]','cel[suppFile] AND "Homo sapiens"[orgn] AND "expression profiling by array"[gdsType] AND gse[ETYP]']:
    n,we,qk=q(t);print(t,n,flush=True);time.sleep(1)
out=open(f"{P}/data/b4_series_all.jsonl","w");k=0
for st in range(0,n,500):
    for a in range(8):
        try:
            r=s.get(B+"esummary.fcgi",params={"db":"gds","query_key":qk,"WebEnv":we,"retstart":st,"retmax":500,"retmode":"json"},timeout=120).json()["result"];break
        except Exception as e: time.sleep(3+2*a)
    for u in r.get("uids",[]):
        x=r[u];out.write(json.dumps({"gse":x.get("accession"),"gpl":x.get("gpl"),"n":x.get("n_samples"),"pdat":x.get("pdat"),"type":x.get("gdstype"),"taxon":x.get("taxon"),"pmids":x.get("pubmedids"),"title":x.get("title"),"supp":x.get("suppfile")})+"\n");k+=1
    time.sleep(0.4)
print("ENUM_DONE",k)
