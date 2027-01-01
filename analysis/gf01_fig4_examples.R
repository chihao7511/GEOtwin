# gf01: per-sample / per-gene values for the example panels of Fig. 4 (a, e, g); same code path and seeds as gu45 / gu64, no new criteria
source(file.path(commandArgs(TRUE)[1],"scripts/lib.R")); suppressMessages(library(glmnet)); O<-file.path(P,"results/figdata"); dir.create(O,showWarnings=FALSE)
pick<-function(a,b){f<-files(a,b);L<-list();for(j in seq_len(nrow(f))){g1<-readLines(file.path(P,"data/mat",paste0(f$f1[j],".gsm")));g2<-readLines(file.path(P,"data/mat",paste0(f$f2[j],".gsm")));g1<-g1[!is.na(fph[g1])];g2<-g2[!is.na(fph[g2])];d<-length(intersect(fph[g1],fph[g2]));m<-min(length(g1),length(g2));if(m>=40&&d/m>=.2&&!any(g1%in%g2))L[[length(L)+1]]<-data.table(f1=f$f1[j],f2=f$f2[j],m=m)};Q<-rbindlist(L);Q[order(-m)][1]}
z<-function(X){(X-rowMeans(X))/pmax(apply(X,1,sd),1e-6)}
auc<-function(s,y){r<-rank(s);n1<-sum(y);n0<-sum(!y);u<-sum(r[y==1])-n1*(n1+1)/2;u/n1/n0}
tt0<-function(X,y){a<-X[y==1,,drop=FALSE];b<-X[y==0,,drop=FALSE];na<-nrow(a);nb<-nrow(b);va<-colSums(sweep(a,2,colMeans(a))^2);vb<-colSums(sweep(b,2,colMeans(b))^2);s<-sqrt((va+vb)/(na+nb-2)*(1/na+1/nb));t<-(colMeans(a)-colMeans(b))/s;list(p=2*pt(-abs(t),na+nb-2),t=t)}
tt<-function(X,y)tt0(X,y)$p
fit<-function(X,y,V,scr){k<-if(scr)which(tt(X,y)<.05)else seq_len(ncol(X));if(length(k)<2)return(rep(0,nrow(V)));m<-cv.glmnet(X[,k],y,family="binomial",nfolds=5,standardize=FALSE);b<-as.numeric(coef(m,s="lambda.min"))[-1];as.numeric(V[,k]%*%b)}
prep<-function(fa,fv,keepA=TRUE){A<-rd(fa);V<-rd(fv);p<-intersect(rownames(A),rownames(V));p<-p[!grepl("^AFFX",p)];A<-A[p,!is.na(fph[colnames(A)])];V<-V[p,!is.na(fph[colnames(V)])];k<-order(-apply(A,1,var))[1:5000];list(A=t(z(A[k,])),V=t(z(V[k,])))}
## panel a: GSE14333 -> GSE17536, replicate 1 of gu45 (i from u5a_null.tsv)
U<-fread(file.path(P,"results/u5a_null.tsv"));r<-U[tr=="GSE14333"&va=="GSE17536"&rep==1];i<-r$i;set.seed(20261222+i)
D<-prep(r$ft,r$fv);A<-D$A;V<-D$V;ha<-fph[rownames(A)];hv<-fph[rownames(V)];dup<-hv%in%ha;Uq<-unique(c(ha,hv));du<-unique(hv[dup])
y<-setNames(sample(rep(0:1,length.out=length(Uq))),Uq);ya<-y[ha];yv<-y[hv];s1<-fit(A,ya,V,TRUE);fo<-setNames(sample(rep(1:10,length.out=length(du))),du);s2<-rep(NA,nrow(V));Sn<-matrix(0,sum(!dup),10)
for(q in 1:10){ho<-names(fo)[fo==q];kp<-!(ha%in%ho);s<-fit(A[kp,],ya[kp],V,TRUE);w<-hv%in%ho;s2[w]<-s[w];if(any(!dup))Sn[,q]<-s[!dup]};if(any(!dup))s2[!dup]<-rowMeans(Sn)
cat("panel a AUC as-is",auc(s1,yv),"stored",r$auc_as,"| dedup",auc(s2,yv),"stored",r$auc_dd,"\n")
fwrite(data.table(gsm=rownames(V),h=hv,dup=dup,y=yv,s_as=s1,s_dd=s2),file.path(O,"f4a_val.tsv"),sep="\t");fwrite(data.table(gsm=rownames(A),h=ha,y=ya,inval=ha%in%hv),file.path(O,"f4a_train.tsv"),sep="\t")
## panel e: pooled GSE28735 | GSE62452, 20 replicates of gu64
B<-fread(file.path(P,"results/b23_null.tsv"));one<-function(a,b){r<-B[g1==a&g2==b][1];i<-r$i;q<-pick(a,b);set.seed(20261225+i);D<-prep(q$f1,q$f2);A<-D$A;V<-D$V;ha<-fph[rownames(A)];hv<-fph[rownames(V)];Uq<-unique(c(ha,hv));X<-rbind(A,V);h<-c(ha,hv);ku<-!duplicated(h);list(i=i,A=A,V=V,ha=ha,hv=hv,Uq=Uq,X=X,h=h,ku=ku,r=B[g1==a&g2==b])}
E<-one("GSE28735","GSE62452");Pa<-matrix(0,5000,20);Pd<-Pa;for(b in 1:20){y<-setNames(sample(rep(0:1,length.out=length(E$Uq))),E$Uq);Pa[,b]<-tt(E$X,y[E$h]);Pd[,b]<-tt(E$X[E$ku,],y[E$h[E$ku]])}
cat("panel e p05 as-is",mean(Pa<.05),"stored",mean(E$r$p05_as),"| dedup",mean(Pd<.05),"stored",mean(E$r$p05_dd),"| n",nrow(E$X),sum(E$ku),"\n");fwrite(data.table(rep=rep(1:20,each=5000),p_as=as.numeric(Pa),p_dd=as.numeric(Pd)),file.path(O,"f4e_p.tsv"),sep="\t")
## panel g: parallel cohorts, GSE14333 | GSE17536 direction 2 (A = GSE17536, V = GSE14333), 20 replicates
G<-one("GSE14333","GSE17536");A<-G$V;V<-G$A;ha<-G$hv;hv<-G$ha;new<-!(hv%in%ha);L<-list();for(b in 1:20){y<-setNames(sample(rep(0:1,length.out=length(G$Uq))),G$Uq);ua<-tt0(A,y[ha]);uv<-tt0(V,y[hv]);un<-tt0(V[new,],y[hv[new]]);L[[b]]<-data.table(rep=b,tA=ua$t,tV=uv$t,tN=un$t,pA=ua$p,pV=uv$p,pN=un$p)}
R<-rbindlist(L);S<-R[,.(as=mean(pV[pA<.05]<.05&sign(tV[pA<.05])==sign(tA[pA<.05])),dd=mean(pN[pA<.05]<.05&sign(tN[pA<.05])==sign(tA[pA<.05]))),by=rep];cat("panel g replication as-is",mean(S$as),"stored",mean(G$r$repl_as2),"| dedup",mean(S$dd),"stored",mean(G$r$repl_dd2,na.rm=TRUE),"| n A",nrow(A),"V",nrow(V),"new",sum(new),"\n");fwrite(R,file.path(O,"f4g_t.tsv"),sep="\t");cat("GF01_DONE\n")
