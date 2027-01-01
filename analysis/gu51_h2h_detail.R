# gu51: report-only detail of U4b (no new criteria): per-pair recall, FP provenance, missing pairs
source(file.path(commandArgs(TRUE)[1],"scripts/lib.R"))
Z<-fread(file.path(P,"results/u4b_h2h.tsv"));Z[,key:=paste(g1,g2)]
T<-fread(file.path(P,"results/u4_twin_pairs_papers.tsv"))[papers>=5]; N<-fread(file.path(P,"results/u4_neg_pairs.tsv"))
ok<-function(a,b){f<-files(a,b);if(is.null(f))return(NULL);f<-f[f1!=f2];f}
mk<-function(D,cls){L<-list();for(i in seq_len(nrow(D))){f<-ok(D$g1[i],D$g2[i]);if(is.null(f)||!nrow(f))next
  for(j in seq_len(nrow(f))){g1<-readLines(file.path(P,"data/mat",paste0(f$f1[j],".gsm")));g2<-readLines(file.path(P,"data/mat",paste0(f$f2[j],".gsm")));tw<-sum(!is.na(fph[g1])&fph[g1]%in%fph[g2]&!(g1%in%g2));if((cls=="pos"&&tw>0)||(cls=="neg"&&!any(g1%in%g2))){L[[length(L)+1]]<-data.table(cls=cls,g1=D$g1[i],g2=D$g2[i],f1=f$f1[j],f2=f$f2[j],gpl=f$gpl[j],n1=length(g1),n2=length(g2));break}}};rbindlist(L)}
A<-mk(T,"pos");B<-mk(N,"neg");set.seed(20261222);A<-A[sort(sample(.N,min(60,.N)))];B<-B[sort(sample(.N,min(60,.N)))];Q<-rbind(A,B)
cat("eligible pos",nrow(mk(T,"pos")),"neg",nrow(mk(N,"neg")),"\n");print(Q[c(30,97,115)])
p<-Z[cls=="pos"];p[,`:=`(r_dg=dg_tp/twins,r_c99=c99_tp/twins,r_c95=c95_tp/twins)]
cat("twins total",sum(p$twins),"pairs",nrow(p),"\n");print(summary(p$r_dg));print(table(cut(p$r_dg,c(-1,0,.5,.95,1))));print(table(cut(p$r_c99,c(-1,0,.5,.95,1))))
cat("medcor_twin quantiles\n");print(quantile(p$medcor_twin,c(0,.1,.25,.5,.75,.9,1)))
cat("recall dg by medcor_twin>=.99:\n");print(p[,.(n=.N,tw=sum(twins),dg=sum(dg_tp)/sum(twins),c99=sum(c99_tp)/sum(twins)),by=.(hi=medcor_twin>=.99)])
print(p[order(r_dg),.(g1,g2,gpl,n1,n2,twins,medcor_twin=round(medcor_twin,3),medcor_other=round(medcor_other,3),dg_tp,dg_fp,c99_tp,c99_fp,sec_dg=round(sec_dg))],nrows=70)
cat("FP rows\n");print(Z[dg_fp>0|c99_fp>0,.(cls,g1,g2,n1,n2,twins,dg_tp,dg_fp,c99_tp,c99_fp)])
cat("time: median sec dg",median(Z$sec_dg),"max",max(Z$sec_dg),"sum h",sum(Z$sec_dg)/3600,"| cor",median(Z$sec_cor),"\n");print(Z[order(-sec_dg)][1:6,.(g1,g2,n1,n2,p,sec_dg)])
