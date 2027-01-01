#!/usr/bin/env python
"""gu40h: header-only fetch of all series matrices (stream until table begins)."""
import sys,re,os,time,json,zlib,csv,urllib.request,urllib.error,pandas as pd,concurrent.futures as cf
P,W=sys.argv[1],int(sys.argv[2]);OUT=f"{P}/data/hdr_b10.jsonl";hold=[0.]
def op(u):
    for k in range(8):
        time.sleep(max(0,hold[0]-time.time()))
        try: return urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"research-client/1.0"}),timeout=90)
        except urllib.error.HTTPError as x:
            if x.code==404: return None
            hold[0]=time.time()+8*(k+1)
        except Exception: time.sleep(3*(k+1))
    raise RuntimeError("get failed")
def head(u):
    for k in range(4):
        try:
            d=zlib.decompressobj(31);t=b""
            with op(u) as r:
                while (b:=r.read(65536)):
                    t+=d.decompress(b)
                    if b"!series_matrix_table_begin" in t: return t.split(b"!series_matrix_table_begin")[0].decode("utf8","replace")
            return t.decode("utf8","replace")
        except Exception as e: err=e;time.sleep(4)
    raise RuntimeError(str(err))
def one(g):
    R=[]
    try:
        b=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/matrix/";r=op(b)
        if r is None: return [{"file":g,"gse":g,"ser":{},"sam":[],"err":"404"}]
        for x in sorted(set(re.findall(r'href="([^"/]+_series_matrix\.txt\.gz)"',r.read().decode("utf8","replace")))):
            h={"file":x[:-len("_series_matrix.txt.gz")],"gse":g,"ser":{},"sam":[]}
            for l in head(b+x).split("\n"):
                if not l.startswith("!S"): continue
                q=next(csv.reader([l.rstrip("\r")],delimiter="\t"))
                if l.startswith("!Series_"): h["ser"].setdefault(q[0][8:],[]).append(" ".join(q[1:]))
                elif re.match(r"!Sample_(geo_accession|title|source|characteristics|relation|platform_id|description|data_processing)",l): h["sam"].append([q[0][8:],q[1:] if not l.startswith("!Sample_data_processing") else q[1:2]])
            R.append(h)
    except Exception as e: R.append({"file":g,"gse":g,"ser":{},"sam":[],"err":repr(e)[:120]})
    return R
S=[l.strip() for l in open(f"{P}/data/b10_hdr_series.txt")]
done=set()
if os.path.exists(OUT):
    K=[json.loads(l) for l in open(OUT)];bad={h["gse"] for h in K if h.get("err") not in(None,"404")};K=[h for h in K if h["gse"] not in bad];done={h["gse"] for h in K};open(OUT,"w").writelines(json.dumps(h)+"\n" for h in K)
t0=time.time()
with cf.ThreadPoolExecutor(W) as ex,open(OUT,"a") as o:
    for i,R in enumerate(ex.map(one,[g for g in S if g not in done])):
        for h in R: o.write(json.dumps(h)+"\n")
        o.flush()
        if i%50==0: print(i,round(time.time()-t0),flush=True)
K=[json.loads(l) for l in open(OUT)];print("series",len({h["gse"] for h in K}),"files",len(K),"err",[(h["gse"],h["err"]) for h in K if "err" in h][:20]);print("HDR_DONE")
