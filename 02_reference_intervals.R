q6 <- function(x,p) unname(quantile(x,p,type=6,na.rm=TRUE))
qci <- function(x,p,level=.90){
  x<-sort(x); n<-length(x); a<-(1-level)/2
  l<-qbinom(a,n,p); u<-qbinom(1-a,n,p)+1
  c(if(l>=1) x[l] else NA_real_, if(u<=n) x[u] else NA_real_)
}
ri_one <- function(z){
  x<-z$CYSC; n<-length(x)
  if(!n) return(data.frame())
  r<-data.frame(N=n, Median=q6(x,.5), P2_5=q6(x,.025), P97_5=q6(x,.975),
    Mean=mean(x), SD=sd(x), Min=min(x), Max=max(x), Below120=n<120)
  for(lv in c(.90,.95)) for(p in c(.025,.975)){
    a<-qci(x,p,lv); nm<-paste0(ifelse(p<.5,'Lower','Upper'),'_CI',round(lv*100))
    r[[paste0(nm,'_L')]]<-a[1];r[[paste0(nm,'_U')]]<-a[2]
  };r
}
scope_list <- function(z){
  ans<-list(Pooled=z)
  if(has_hospital) for(h in levels(d$HOSPITAL)) ans[[paste0('Hospital: ',h)]]<-z[z$HOSPITAL==h,,drop=FALSE]
  ans
}
ri_all <- function(z){
  ans<-list(); j<-0
  for(sc in names(scope_list(z))){
    a<-scope_list(z)[[sc]]
    for(g in c('Overall',group_levels)){
      b<-if(g=='Overall') a else a[a$GROUP==g,,drop=FALSE]
      if(!nrow(b)) next
      j<-j+1;ans[[j]]<-cbind(Scope=sc,Group=g,ri_one(b))
    }
  };dplyr::bind_rows(ans)
}
ri <- ri_all(d)
demo <- bind_rows(lapply(names(scope_list(d)),function(sc){
  z<-scope_list(d)[[sc]]
  bind_rows(lapply(c('Overall',group_levels),function(g){
    a<-if(g=='Overall') z else z[z$GROUP==g,,drop=FALSE]
    if(!nrow(a)) return(NULL)
    data.frame(Scope=sc,Group=g,N=nrow(a),Pct_within_scope=100*nrow(a)/nrow(z),
      Male_N=sum(a$GENDER==1),Female_N=sum(a$GENDER==0),
      Male_pct=100*mean(a$GENDER==1),Age60_N=sum(a$AGE>=60),Age60_pct=100*mean(a$AGE>=60),
      Age_mean=mean(a$AGE),Age_SD=sd(a$AGE),Age_median=median(a$AGE),
      Age_Q1=q6(a$AGE,.25),Age_Q3=q6(a$AGE,.75),Age_min=min(a$AGE),Age_max=max(a$AGE))
  }))
}))
wilson <- function(k,n){
  z<-qnorm(.975); p<-k/n; den<-1+z^2/n
  ci <- c((p+z^2/(2*n)-z*sqrt(p*(1-p)/n+z^2/(4*n^2)))/den,
    (p+z^2/(2*n)+z*sqrt(p*(1-p)/n+z^2/(4*n^2)))/den)
  pmin(1,pmax(0,ci))

}
coverage <- function(reference,evaluation){
exceed <- list(); counter<-0
limits <- list()
for(scheme in c('Unified','Sex_only','Age_only','Sex_age')){
  for(g in group_levels){
    target<-evaluation[evaluation$GROUP==g,,drop=FALSE]; ref<-reference
    if(scheme=='Sex_only') ref<-reference[reference$SEX==target$SEX[1],,drop=FALSE]
    if(scheme=='Age_only') ref<-reference[reference$AGE_GROUP==target$AGE_GROUP[1],,drop=FALSE]
    if(scheme=='Sex_age') ref<-reference[reference$GROUP==g,,drop=FALSE]
    key <- paste(scheme, switch(scheme, Unified='All', Sex_only=as.character(target$SEX[1]), Age_only=as.character(target$AGE_GROUP[1]), Sex_age=g))
    if(is.null(limits[[key]])) limits[[key]] <- q6(ref$CYSC,c(.025,.975))
    lim <- limits[[key]]
    for(sc in names(scope_list(target))){
      z<-scope_list(target)[[sc]]; if(!nrow(z)) next
      ks<-c(sum(z$CYSC<lim[1]),sum(z$CYSC>lim[2]),sum(z$CYSC<lim[1]|z$CYSC>lim[2]))
      for(t in seq_along(ks)){
        ci<-wilson(ks[t],nrow(z));counter<-counter+1
        exceed[[counter]]<-data.frame(Scope=sc,Scheme=scheme,Group=g,N=nrow(z),
          Lower=lim[1],Upper=lim[2],Tail=c('Below','Above','Outside')[t],
          Count=ks[t],Percent=100*ks[t]/nrow(z),CI95_L=100*ci[1],CI95_U=100*ci[2])
      }
    }
  }
}
bind_rows(exceed)
}
exceed <- coverage(d,d)

# Prespecified same-source holdout, stratified by center and age-sex group.
set.seed(20261217)
strata <- split(seq_len(nrow(d)), interaction(d$HOSPITAL,d$GROUP,drop=TRUE))
train_idx <- sort(unlist(lapply(strata,function(i) sample(i,floor(.7*length(i))))))
test_idx <- setdiff(seq_len(nrow(d)),train_idx)
stopifnot(!length(intersect(train_idx,test_idx)),length(c(train_idx,test_idx))==nrow(d))
development <- d[train_idx, ,drop=FALSE]
holdout <- d[test_idx, ,drop=FALSE]
holdout_coverage <- coverage(development,holdout)
split_counts <- bind_rows(transform(as.data.frame(table(development$HOSPITAL,development$GROUP)),Set="Development"),
 transform(as.data.frame(table(holdout$HOSPITAL,holdout$GROUP)),Set="Holdout"))
names(split_counts)[1:3] <- c("Center","Group","N")
