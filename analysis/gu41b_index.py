import sys,json,os,collections
P=sys.argv[1]
with open(f"{P}/data/fp_map.tsv","w") as o:
    o.write("gsm\th\n")
    for l in open(f"{P}/data/a1_fp.jsonl"):
        x=json.loads(l)
        if "h" in x and x["nu"]>=50: o.write(f"{x['gsm']}\t{x['h']}\n")
n=0
with open(f"{P}/data/mat_index.tsv","w") as o:
    o.write("file\tgse\tgpl\tn\tp\n")
    for l in open(f"{P}/data/hdr_full.jsonl"):
        h=json.loads(l)
        if not os.path.exists(f"{P}/data/mat/{h['file']}.bin"): continue
        g=collections.Counter(z for k,v in h["sam"] if k=="platform_id" for z in v).most_common(1)[0][0];a=sum(1 for _ in open(f"{P}/data/mat/{h['file']}.gsm"));b=sum(1 for _ in open(f"{P}/data/mat/{h['file']}.probe"));o.write(f"{h['file']}\t{h['gse']}\t{g}\t{a}\t{b}\n");n+=1
print("INDEX_DONE",n)
