#!/usr/bin/env python
"""gu50: report-only breakdown of A1: disease groups (keyword on GEO series titles/summaries), concentration, exposure, submitter relation."""
import sys,json,re,collections,pandas as pd
P=sys.argv[1];tx={}
for l in open(f"{P}/data/hdr.jsonl"):
    h=json.loads(l);tx[h["gse"]]=" ".join(" ".join(h["ser"].get(k,[])) for k in("title","summary","overall_design"));
ct=collections.defaultdict(set)
for l in open(f"{P}/data/hdr.jsonl"):
    h=json.loads(l)
    for k in("contributor","contact_institute"):
        for v in h["ser"].get(k,[]): ct[h["gse"]].add(re.sub(r"\W+"," ",v).strip().lower())
tt={};
for l in open(f"{P}/data/hdr.jsonl"): h=json.loads(l);tt[h["gse"]]=" ".join(h["ser"].get("title",[]))
K=[("colorectal cancer",r"colorectal|colon (cancer|adenoc|tumou?r)|rectal"),("breast cancer",r"breast|\bER\+"),("lung cancer",r"lung (cancer|adenoc|squam|tumou?r)|nsclc|non-small"),("pancreatic cancer",r"pancrea"),("leukaemia/lymphoma/myeloma",r"leuk|lymphom|\bAML\b|myelom|myelodys"),("glioma",r"gliom|glioblast|astrocyt"),("ovarian cancer",r"ovar"),("gastric/oesophageal cancer",r"gastric|stomach|esophag|oesophag"),("liver cancer",r"hepatocell|liver cancer|HCC"),("head and neck cancer",r"oral|head and neck|nasophar|laryn"),("prostate/bladder/kidney cancer",r"prostat|bladder|urothel|renal cell"),("sarcoma",r"sarcom"),("other cancer",r"cancer|tumou?r|carcinom|melanom|blastom|neoplas"),
("inflammatory bowel disease",r"colitis|crohn|bowel"),("sepsis",r"sepsis|septic|systemic inflammatory"),("rheumatic/autoimmune",r"rheumat|lupus|osteoarth|sj.gren|synovi|arthrit|sclerosis"),("periodontitis",r"gingiv|periodont"),("COPD/asthma/airway",r"copd|airway|asthma|smok|pulmonary fibro"),("cardiovascular/PAH",r"cardi|heart|infarct|pulmonary art|atheros|coronar|aneurysm"),("liver disease (non-cancer)",r"nash|steato|hepatitis|cirrh|liver"),("diabetes/kidney/transplant",r"diabet|kidney|renal|nephro|transplant|glomerul"),("neuro/psychiatric",r"alzheim|parkinson|brain|schizo|huntington|neuro"),("skin",r"psoria|dermat|skin|wound"),("muscle",r"muscle|dystroph"),("reproductive",r"endometri|sperm|azoosp|placent|preeclam|testi")]
def dis(g):
    for src in(tt.get(g,""),tx.get(g,"")):
        for n,r in K:
            if re.search(r,src,re.I): return n
    return "unclassified"
T=pd.read_csv(f"{P}/results/u4a_declared.tsv",sep="\t");T["disease"]=[dis(a) if dis(a)!="unclassified" else dis(b) for a,b in zip(T.g1,T.g2)];T["share_contributor"]=[bool(ct[a]&ct[b]) for a,b in zip(T.g1,T.g2)]
T.to_csv(f"{P}/results/a1_pairs_annot.tsv",sep="\t",index=False);d=dict(zip(T.g1+"|"+T.g2,T.disease));D=pd.read_csv(f"{P}/results/a1_papers.tsv",sep="\t",dtype=str);N=D[D.N=="True"].copy();N["ds"]=N.pairs.map(lambda s:sorted({d[z] for z in s.split(";")}));c=collections.Counter(x for s in N.ds for x in s)
print("papers by disease (paper may count twice)");[print("  ",k,v,round(v/len(N),3)) for k,v in c.most_common()]
print("pairs by disease",T.disease.value_counts().to_dict());print("non-cancer papers",N.ds.map(lambda s:any(not re.search("cancer|leuk|gliom|sarcom",x) for x in s)).mean())
print("shared contributor/institute among twin pairs",T.share_contributor.mean())
ser=set(T.g1)|set(T.g2);C=pd.read_csv(f"{P}/data/a1_cites.tsv",sep="\t",dtype=str);tc=C[C.acc.isin(ser)].ext.nunique();print("papers citing >=1 twinned series",tc,"of",D.shape[0],"| A1 numerator / exposed",len(N)/len(set(C[C.acc.isin(ser)].ext)&set(D.pmid)))
print("distinct series pairs behind numerator",N.pairs.str.split(";").explode().nunique(),"journals",N.journal.nunique());print("n pairs per hit paper",N.pairs.str.count(";").add(1).describe().to_dict())
X=N.pairs.str.split(";").explode().value_counts().cumsum()/len(N);u=N.assign(z=N.pairs.str.split(";")).explode("z");vc=u.z.value_counts();
for k in(5,10,20,50,100): print("top",k,"pairs cover",round(u[u.z.isin(vc.index[:k])].pmid.nunique()/len(N),3))
print("DIS_DONE")
