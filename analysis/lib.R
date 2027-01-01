P<-commandArgs(TRUE)[1]; .libPaths(c(file.path(P,"Rlib"),.libPaths())); suppressMessages({library(parallel);library(data.table)})
fp<-fread(file.path(P,"data/fp_map.tsv")); fph<-setNames(fp$h,fp$gsm); M<-fread(file.path(P,"data/mat_index.tsv"))
rd<-function(f){b<-file.path(P,"data/mat",f);p<-readLines(paste0(b,".probe"));g<-readLines(paste0(b,".gsm"));matrix(readBin(paste0(b,".bin"),"double",length(p)*length(g),4,endian="little"),length(p),length(g),dimnames=list(p,g))}
files<-function(a,b){x<-merge(M[gse==a],M[gse==b],by="gpl",allow.cartesian=TRUE);if(nrow(x))data.table(gpl=x$gpl,f1=x$file.x,f2=x$file.y) else NULL}
