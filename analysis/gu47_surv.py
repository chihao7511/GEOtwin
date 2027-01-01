#!/usr/bin/env python
"""gu47 U5b: hard-coded survival label mapping -> data/surv.tsv (gsm, gse, end, time, event). OS and REL (relapse class)."""
import sys,json,re,pandas as pd,datetime as dt
P=sys.argv[1]
# series: {end:(time regex, event regex, event-positive regex, event-negative regex)}
A={
"GSE14333":{"REL":("DFS_Time","DFS_Cens",r"^0",r"^1")},
"GSE17536":{"OS":("overall survival follow-up time","overall_event",r"^death",r"^no death"),"REL":("dfs_time","dfs_event",r"^recur",r"^no rec")},
"GSE29621":{"OS":(r"overall survival \(os\)","os event",r"^dead",r"^alive"),"REL":("disease-free survival time","dfs event",r"^recur",r"^no rec")},
"GSE38832":{"REL":("dfs_time","dfs_event",r"^1",r"^0")},
"GSE39582":{"OS":("os.delay","os.event",r"^1",r"^0"),"REL":("rfs.delay","rfs.event",r"^1",r"^0")},
"GSE37642":{"OS":("overall survival","life status",r"^dead",r"^alive")},
"GSE28735":{"OS":("survival_month","cancer_death",r"^1",r"^0")},
"GSE62452":{"OS":("survival months","survival status",r"^1",r"^0")},
"GSE4922":{"REL":("DFS TIME","DFS EVENT",r"1$|^event",r"0$|^cens")},
"GSE6532":{"REL":("t.rfs","e.rfs",r"^1",r"^0")},
"GSE17705":{"REL":("event time","distant relapse",r"^1",r"^0")},
"GSE45255":{"REL":("dfs time","dfs event",r"^1",r"^0")},
"GSE14814":{"OS":("OS time","OS status",r"^dead",r"^alive")},
"GSE68465":{"OS":("months_to_last_contact_or_death","vital_status",r"^dead",r"^alive")},
"GSE162228":{"OS":(r"overall survival \(years\)","alive",r"^dead|^death|^died",r"^alive")},
"GSE48390":{"OS":("survival time","status",r"^dead|^death|^died",r"^alive")},
"GSE21653":{"REL":("dfs time","dfs evt",r"^1",r"^0")},
"GSE11121":{"REL":("t.dmfs","e.dmfs",r"^1",r"^0")},
"GSE19829":{"OS":(r"overall survival \(months\)",r"overall survival \(censored",r"^1",r"^0")},
"GSE31245":{"OS":(r"overall survival \(months\)",r"overall survival \(censored",r"^1",r"^0")},
"GSE25066":{"REL":("drfs_even_time","drfs_1_event",r"^1",r"^0")},
"GSE17907":{"REL":("mfsdel","mfs$",r"^1",r"^0")}}
for a,b in(("GSE17537","GSE17536"),("GSE17538","GSE17536"),("GSE29623","GSE29621"),("GSE183795","GSE62452"),("GSE78229","GSE62452"),("GSE48391","GSE48390"),("GSE31448","GSE21653"),("GSE158309","GSE11121")): A[a]=A[b]
D={"GSE37892":("REL","date at surgery","date at distant metastasis","date at last contact",None),"GSE39084":("OS","surgery.date","lastnews or death.date",None,"death$"),}
def day(x):
    try: return dt.date.fromisoformat(x.strip()[:10])
    except Exception: return None
fl=lambda x:float(x) if re.fullmatch(r"\s*[\d.]+(e-?\d+)?\s*(days|months|years)?\s*",x or "") and (x:=re.match(r"\s*([\d.]+)",x)[1]) else None
O=[]
for l in open(f"{P}/data/hdr.jsonl"):
    h=json.loads(l);g=h["gse"]
    if g not in A and g not in D and g!="GSE12417": continue
    G=next(v for k,v in h["sam"] if k=="geo_accession");F=[{} for _ in G];raw=[""]*len(G)
    for k,v in h["sam"]:
        if k.startswith("characteristics"):
            for i,x0 in enumerate(v):
              raw[i]+=" "+x0
              for x in (x0.split(";") if g=="GSE14333" else [x0]):
                x=x.strip()
                if ":" in x or "=" in x:
                    m=re.match(r"(.*\)\)?|[^:]*):\s*(.*)$",x) if ":" in x else re.match(r"(.*?)=(.*)$",x)
                    if m: F[i][m[1].strip()]=m[2].strip()
    for i,s in enumerate(G):
        f=F[i]
        if g=="GSE12417":
            m=re.search(r"OS\s*=\s*(\d+) days; status \(0=alive/1=dead\):\s*([01])",raw[i])
            if m: O.append((s,g,"OS",float(m[1]),int(m[2])))
            continue
        if g in D:
            e,s0,d1,d2,ev=D[g];q=lambda n:next((v for k,v in f.items() if re.search(n,k,re.I)),"");t0=day(q(s0))
            if g=="GSE37892": m,c=day(q(d1)),day(q(d2));t1=m or c;y=int(bool(m))
            else: t1=day(q(d1));y={"1":1,"0":0}.get(q("^death$"))
            if t0 and t1 and y is not None and (t1-t0).days>=0: O.append((s,g,e,(t1-t0).days,y))
            continue
        for e,(tr,er,p,n) in A[g].items():
            t=next((v for k,v in f.items() if re.match(tr,k,re.I)),None);y=next((v for k,v in f.items() if re.match(er,k,re.I)),None);t=fl(t) if t else None
            if t is None or y is None: continue
            y=y.strip();y=1 if re.search(p,y,re.I) and not re.search(n,y,re.I) else 0 if re.search(n,y,re.I) else None
            if y is not None: O.append((s,g,e,t,y))
X=pd.DataFrame(O,columns=["gsm","gse","end","time","event"]).drop_duplicates(["gsm","gse","end"]);X.to_csv(f"{P}/data/surv.tsv",sep="\t",index=False)
print(X.groupby(["gse","end"]).agg(n=("time","size"),ev=("event","sum"),med=("time","median")).to_string())
fp={}
for l in open(f"{P}/data/a1_fp.jsonl"):
    x=json.loads(l)
    if "h" in x: fp[x["gsm"]]=x["h"]
X["h"]=X.gsm.map(fp);T=pd.read_csv(f"{P}/results/u4_twin_pairs_papers.tsv",sep="\t")
for r in T.itertuples():
    a=X[X.gse==r.g1];b=X[X.gse==r.g2]
    for e in set(a.end)&set(b.end):
        m=a[(a.end==e)&a.h.notna()].merge(b[b.end==e],on="h");
        if len(m)>=5: print(r.g1,r.g2,e,"twins with labels",len(m),"event agree",round((m.event_x==m.event_y).mean(),3),"time ratio",round((m.time_x/m.time_y.where(m.time_y>0)).median(),3),"spearman",round(m.time_x.corr(m.time_y,method="spearman"),3))
print("SURV_DONE")
