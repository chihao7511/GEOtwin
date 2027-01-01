#!/usr/bin/env python
"""gu40: download GEO series matrices for all series in twin pairs + candidate negatives; resumable."""
import sys,re,os,time,threading,urllib.request,urllib.error,pandas as pd,concurrent.futures as cf
P,W=sys.argv[1],int(sys.argv[2]);O=f"{P}/data/matrix";os.makedirs(O,exist_ok=True);hold=[0.]
def get(u,f=None):
    e=None
    for k in range(8):
        time.sleep(max(0,hold[0]-time.time()))
        try:
            with urllib.request.urlopen(urllib.request.Request(u,headers={"User-Agent":"research-client/1.0"}),timeout=120) as r:
                if f is None: return r.read().decode("utf8","replace")
                n=int(r.headers.get("Content-Length") or 0);t=f+".part2"
                with open(t,"wb") as o:
                    while (b:=r.read(1<<20)): o.write(b)
                if n and os.path.getsize(t)!=n: raise IOError("short")
                os.rename(t,f);return True
        except urllib.error.HTTPError as x:
            if x.code==404: return None
            e=x;hold[0]=time.time()+8*(k+1)
        except Exception as x: e=x;time.sleep(3*(k+1))
    raise RuntimeError(str(e))
def one(g):
    try:
        b=f"https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/matrix/";h=get(b)
        if h is None: return g,"404"
        F=sorted(set(re.findall(r'href="([^"/]+_series_matrix\.txt\.gz)"',h)))
        for x in F:
            if not os.path.exists(f"{O}/{x}"): get(b+x,f"{O}/{x}")
        return g,f"ok{len(F)}"
    except Exception as x: return g,"ERR "+str(x)[:80]
S=[l.strip() for l in open(f"{P}/data/matrix_need2.txt")];t0=time.time();st={}
with cf.ThreadPoolExecutor(W) as ex:
    for i,(g,s) in enumerate(ex.map(one,S)):
        st[g]=s
        if i%25==0: print(i,len(S),round(time.time()-t0),g,s,flush=True)
pd.Series(st).to_csv(f"{P}/data/matrix_status2.tsv",sep="\t",header=False);print(pd.Series(st).str[:3].value_counts().to_dict(),[g for g in st if st[g][:2]!="ok"][:30]);print("MATRIX_DONE")
