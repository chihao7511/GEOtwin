import sys, time, json, threading, collections, requests
from concurrent.futures import ThreadPoolExecutor
P=sys.argv[1]; ser=[l.strip() for l in open(f"{P}/data/a1_series.txt")][1500:1620]; T=threading.local()
def one(a):
    if not hasattr(T,"s"): T.s=requests.Session()
    t=time.time()
    try: r=T.s.get(f"https://ftp.ncbi.nlm.nih.gov/geo/series/{a[:-3]}nnn/{a}/suppl/filelist.txt",timeout=15); return r.status_code,time.time()-t
    except Exception as e: return type(e).__name__,time.time()-t
for n,sl in [(2,ser[:20]),(4,ser[20:60]),(8,ser[60:120])]:
    t=time.time()
    with ThreadPoolExecutor(n) as ex: o=list(ex.map(one,sl))
    print(n,"conn",round(len(sl)/(time.time()-t),2),"/s",collections.Counter(x[0] for x in o),"max",round(max(x[1] for x in o),1),flush=True)
