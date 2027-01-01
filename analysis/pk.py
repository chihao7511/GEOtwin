import sys,json,re
P=sys.argv[1]
for l in open(f"{P}/data/hdr.jsonl"):
    h=json.loads(l)
    if h["gse"] in ("GSE39084","GSE37892","GSE12417","GSE17705","GSE17907","GSE19829","GSE31245","GSE4922","GSE68465","GSE14814","GSE158309"):
        print("\n",h["file"]);[print("  ",k,v[0][:90],"||",v[-1][:60]) for k,v in h["sam"] if k.startswith("char") or (h["gse"]=="GSE12417" and k in("description",))][:0]
