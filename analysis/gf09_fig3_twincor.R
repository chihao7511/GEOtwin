# gf09: per-twin correlations behind Fig. 3 (same preprocessing as gu66/u4b): author-processed matrices for the 59 positive pairs; before/after uniform reprocessing for the 12 pairs of B6
source(file.path(commandArgs(TRUE)[1],"scripts/lib.R"))
prep<-function(f1,f2){X<-rd(f1);Y<-rd(f2);s<-setdiff(colnames(X),colnames(Y));X<-X[,s,drop=FALSE];p<-intersect(rownames(X),rownames(Y));p<-p[!grepl("^AFFX",p)];X<-X[p,];Y<-Y[p,];keep<-apply(X,1,sd)>1e-6&apply(Y,1,sd)>1e-6;X<-X[keep,];Y<-Y[keep,];hx<-fph[colnames(X)];hy<-fph[colnames(Y)];tr<-outer(hx,hy,"==");tr[is.na(tr)]<-FALSE;list(X=X,Y=Y,tr=tr)}
Z<-fread(file.path(P,"results/u4b_h2h.tsv"));B6<-fread(file.path(P,"results/b6_pairs.tsv"))
J<-rbind(data.table(set="sub",g1=Z$g1,g2=Z$g2,f1=Z$f1,f2=Z$f2,cls=Z$cls),data.table(set="b6_sub",g1=B6$g1,g2=B6$g2,f1=B6$f1,f2=B6$f2,cls="pos"),data.table(set="b6_uni",g1=B6$g1,g2=B6$g2,f1=paste0("U",seq_len(nrow(B6))-1L,"_1"),f2=paste0("U",seq_len(nrow(B6))-1L,"_2"),cls="pos"))
J<-J[file.exists(file.path(P,"data/mat",paste0(f1,".bin")))&file.exists(file.path(P,"data/mat",paste0(f2,".bin")))];cat("jobs",nrow(J),"\n")
br<-c(-1,seq(0.5,1,by=0.01)+1e-9)
one<-function(j){r<-J[j];o<-tryCatch({d<-prep(r$f1,r$f2);C<-cor(d$X,d$Y);tw<-C[d$tr];ot<-C[!d$tr]
  list(tw=if(length(tw))data.table(set=r$set,cls=r$cls,g1=r$g1,g2=r$g2,r=round(tw,5)) else NULL,
       ot=data.table(set=r$set,cls=r$cls,g1=r$g1,g2=r$g2,n_other=length(ot),q50=median(ot),q99=quantile(ot,.99),q999=quantile(ot,.999),mx=max(ot),n99=sum(ot>=.99),n95=sum(ot>=.95)),
       hi=data.table(set=r$set,cls=r$cls,g1=r$g1,g2=r$g2,bin=seq_len(length(br)-1),n=as.integer(table(cut(ot,br)))))},error=function(e){cat("ERR",r$g1,r$g2,conditionMessage(e),"\n");NULL});cat(j,r$set,r$g1,r$g2,"\n");o}
L<-mclapply(seq_len(nrow(J)),one,mc.cores=4,mc.preschedule=FALSE)
fwrite(rbindlist(lapply(L,`[[`,"tw")),file.path(P,"results/figdata/f3_twincor.tsv"),sep="\t");fwrite(rbindlist(lapply(L,`[[`,"ot")),file.path(P,"results/figdata/f3_othercor.tsv"),sep="\t");fwrite(rbindlist(lapply(L,`[[`,"hi")),file.path(P,"results/figdata/f3_otherhist.tsv"),sep="\t")
T<-fread(file.path(P,"results/figdata/f3_twincor.tsv"));print(T[,.(pairs=uniqueN(paste(g1,g2)),twins=.N,med=median(r),ge99=mean(r>=.99)),by=set]);cat("GF09_DONE\n")
