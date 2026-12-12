#!/usr/bin/env Rscript
# Run inside the project directory. Uses existing packages only.
setwd("mac_r_bundle")
z=qnorm(.975)
os=c("FinnGenR12_I9_AVBLOCK","MVP_AVB_GCST90475953")
getr=function(prefix,o)read.csv(sprintf("data/harmonised/%s__%s.csv",prefix,o))
uni=function(x){
 stopifnot(!anyDuplicated(x$rsid),all(x$sx>0),all(x$sy>0))
 w=1/x$sy^2; b=sum(w*x$bx*x$by)/sum(w*x$bx^2)
 q=sum(w*(x$by-b*x$bx)^2); se=sqrt(max(1,q/(nrow(x)-1))/sum(w*x$bx^2))
 t=TwoSampleMR::mr_ivw(x$bx,x$by,x$sx,x$sy)
 stopifnot(max(abs(c(b-t$b,se-t$se)))<1e-8)
 c(b=b,se=se,n=nrow(x))
}
pool=function(rows){
 d=do.call(rbind,rows); m=meta::metagen(TE=d[,1],seTE=d[,2],method.tau="DL")
 c(OR=exp(m$TE.random),L=exp(m$lower.random),U=exp(m$upper.random),P=m$pval.random,I2=m$I2,b=m$TE.random,se=m$seTE.random)
}
show=function(name,d){cat(name,"\n");print(do.call(rbind,d));print(pool(d))}
for(x in c("PDFF_ALL56","BMI_P5e-8","SBP_P5e-8","ApoB_P5e-8"))
 show(x,lapply(os,function(o)uni(getr(x,o))))
show("PDFF_unadjusted",lapply(os,function(o)uni(read.csv(sprintf("data_v4/harmonised/PDFFunadj_UNADJ__%s.csv",o)))))
a=read.csv("data/python_subtype_snp_table.csv")
rule=with(a,(TG_p<.05&TG_beta<0)|(ApoB_p<.05&ApoB_beta<0))
stopifnot(all(rule==(a$subtype=="Discordant_retention")))
print(table(a$subtype))
for(rm in list(character(), "rs58542926",subset(a, chr==19&pos>=18.88e6&pos<=19.88e6)$rsid)){
 g=lapply(unique(a$subtype),function(s)pool(lapply(os,function(o){
  d=getr("PDFF_ALL56",o); uni(d[d$rsid %in% a$rsid[a$subtype==s] & !d$rsid %in% rm,])
 })))
 b=g[[1]]["b"]-g[[2]]["b"]; se=sqrt(g[[1]]["se"]^2+g[[2]]["se"]^2)
 cat("TM6SF2 exclusion IDs:",paste(rm,collapse=","),"P-het",2*pnorm(-abs(b/se)),"\n")
}
S=as.matrix(read.csv("r_output_v3/S7_assumed_sensitivity_correlation_matrix.csv",row.names=1))
fs=c("data/MVMR_harmonised_D_PDFF_BMI_SBP_ApoB.csv","data/MVMR_harmonised_C_logOR_full.csv","data_v4/MVMR_harmonised_Dunadj_PDFFunadj_BMI_SBP_ApoB.csv")
for(f in fs){
 d=read.csv(f); ex=sub("^b_","",grep("^b_",names(d),value=TRUE))
 l=lapply(os,function(o){
  x=subset(d,outcome==o); X=as.matrix(x[,paste0("b_",ex)]); s=as.matrix(x[,paste0("se_",ex)])
  ff=MVMR::format_mvmr(BXGs=X,BYG=x$by,seBXGs=s,seBYG=x$sy,RSID=x$rsid)
  fit=suppressWarnings(MVMR::ivw_mvmr(ff))
  w=1/x$sy^2; b=solve(crossprod(X,X*w),crossprod(X,x$by*w))
  stopifnot(max(abs(b-fit[,1]))<1e-8)
  k=length(ex); n=nrow(x); F0=suppressWarnings(MVMR::strength_mvmr(ff,gencov=0))
  F1=MVMR::strength_mvmr(ff,gencov=MVMR::phenocov_mvmr(Pcov=S[ex,ex],seBXGs=s))
  q=suppressWarnings(MVMR::pleiotropy_mvmr(ff,gencov=0))
  cat(f,o,"SNPs",n,"PDFF cF old/new zero",as.numeric(F0[1,1]),as.numeric(F0[1,1])*n/(n-k+1),
      "PDFF cF old/new assumed cov",as.numeric(F1[1,1]),as.numeric(F1[1,1])*n/(n-k+1),
      "Q",q$Qstat,"p(old)",q$Qpval,"p(corrected df)",pchisq(q$Qstat,n-k,lower.tail=FALSE),"\n")
  as.matrix(fit)[,1:2]
 })
 print(setNames(lapply(seq_along(ex),function(i)pool(lapply(l,function(x)x[i,]))),ex))
}
