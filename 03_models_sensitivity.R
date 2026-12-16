age_term <- 'splines::ns(AGE, knots=c(40,60), Boundary.knots=c(25,75))'
form <- as.formula(paste('log(CYSC) ~',age_term,'* SEX',if(hospital_model) '+ HOSPITAL' else ''))
fit <- lm(form,data=d)
if(anyNA(coef(fit))) stop('Rank deficient model')
V <- sandwich::vcovHC(fit,type='HC3')
b <- coef(fit); se<-sqrt(diag(V))
coef_tab <- data.frame(Term=names(b),Beta=unname(b),HC3_SE=se,
  P=2*pnorm(-abs(b/se)),Exp_beta=exp(b),CI95_L=exp(b-1.96*se),CI95_U=exp(b+1.96*se),row.names=NULL)
joint_tests <- function(model,covariance){
  cf <- coef(model); X <- model.matrix(model)
  if(anyNA(cf) || any(!is.finite(covariance))) stop('Invalid model or covariance')
  factors <- attr(terms(model),'factors')
  find_variable <- function(label){
    ids <- which(rownames(factors)==label)
    if(length(ids)!=1L) stop(paste('Missing model variable:',label))
    ids
  }
  age_row <- which(vapply(rownames(factors),function(z)
    grepl('ns(AGE',z,fixed=TRUE),logical(1)))
  if(length(age_row)!=1L) stop('Age term not uniquely identified')
  sex_row <- find_variable('SEX'); hospital_row <- find_variable('HOSPITAL')
  age_terms <- which(factors[age_row,]>0)
  sex_terms <- which(factors[sex_row,]>0)
  interaction_terms <- intersect(age_terms,sex_terms)
  hospital_terms <- which(factors[hospital_row,]>0)
  ass <- attr(X,'assign')
  sets <- list(Age_including_interaction=which(ass %in% age_terms),
    Sex_including_interaction=which(ass %in% sex_terms),
    Age_by_sex=which(ass %in% interaction_terms),
    Hospital=which(ass %in% hospital_terms))
  stopifnot(length(sets$Age_including_interaction)==6L,
    length(sets$Sex_including_interaction)==4L,
    length(sets$Age_by_sex)==3L,length(sets$Hospital)==2L)
  tab <- bind_rows(lapply(names(sets),function(nm){
    ii<-sets[[nm]];vv<-covariance[ii,ii,drop=FALSE]
    stat<-as.numeric(crossprod(cf[ii],solve(vv,cf[ii])))
    lp<-pchisq(stat,df=length(ii),lower.tail=FALSE,log.p=TRUE)
    data.frame(Term=nm,DF=length(ii),Wald=stat,P=exp(lp),
      Neg_log10_P=-lp/log(10),Selected_coefficients=paste(names(cf)[ii],collapse=' | '))
  }))
  tab$P_Holm<-p.adjust(tab$P,method='holm')
  tab$P_display<-ifelse(tab$P<.001,'<0.001',sprintf('%.4f',tab$P))
  tab$P_Holm_display<-ifelse(tab$P_Holm<.001,'<0.001',sprintf('%.4f',tab$P_Holm))
  tab
}
tests <- joint_tests(fit,V)
coef_tab$P_display <- ifelse(coef_tab$P<.001,'<0.001',sprintf('%.4f',coef_tab$P))
coef_tab$Interpretation <- ifelse(grepl('HOSPITAL',coef_tab$Term,fixed=TRUE),
 'Adjusted geometric-mean ratio vs Center_A; common hospital effect assumed',
 'Basis-dependent coefficient; use joint tests and planned contrasts for interpretation')
mm <- function(nd) model.matrix(delete.response(terms(fit)),nd,contrasts.arg=fit$contrasts,xlev=fit$xlevels)
weights_h <- prop.table(table(d$HOSPITAL))
avg_design <- function(age,sex){
  nd<-data.frame(AGE=age,SEX=factor(sex,levels=levels(d$SEX)),
    HOSPITAL=factor(names(weights_h),levels=levels(d$HOSPITAL)))
  colSums(mm(nd)*as.numeric(weights_h))
}
pred <- bind_rows(lapply(levels(d$SEX),function(s) bind_rows(lapply(seq(20,79,by=.5),function(a){
  x<-avg_design(a,s);mu<-sum(x*b);ss<-sqrt(as.numeric(t(x)%*%V%*%x))
  data.frame(AGE=a,SEX=s,Geometric_mean=exp(mu),CI95_L=exp(mu-1.96*ss),CI95_U=exp(mu+1.96*ss))
}))))
contrast_result <- function(label,cvec){
  est<-sum(cvec*b);ss<-sqrt(as.numeric(t(cvec)%*%V%*%cvec))
  data.frame(Contrast=label,Ratio=exp(est),CI95_L=exp(est-1.96*ss),
    CI95_U=exp(est+1.96*ss),P=2*pnorm(-abs(est/ss)))
}
contrasts_tab <- bind_rows(lapply(c(40,60,70),function(a)
  contrast_result(paste0('Male/Female at age ',a),avg_design(a,'Male')-avg_design(a,'Female'))),
  lapply(c('Female','Male'),function(s)
    contrast_result(paste0('Age70/Age40: ',s),avg_design(70,s)-avg_design(40,s))))

sens_data <- d %>% group_by(HOSPITAL,GROUP) %>% mutate(
  Log_Q1=quantile(log(CYSC),.25,type=7),Log_Q3=quantile(log(CYSC),.75,type=7),
  Log_IQR=Log_Q3-Log_Q1,
  Statistical_outlier=ifelse(Log_IQR>0,
    log(CYSC)<Log_Q1-1.5*Log_IQR | log(CYSC)>Log_Q3+1.5*Log_IQR,FALSE)) %>% ungroup()
sens_n <- sens_data %>% group_by(HOSPITAL,GROUP) %>% summarise(N=n(),
  Flagged=sum(Statistical_outlier),Flagged_pct=100*mean(Statistical_outlier),.groups='drop')
sens_ri <- ri_all(sens_data[!sens_data$Statistical_outlier,,drop=FALSE])
sensitivity <- merge(ri[,c('Scope','Group','N','P2_5','P97_5')],
  sens_ri[,c('Scope','Group','N','P2_5','P97_5')],by=c('Scope','Group'),
  suffixes=c('_Main','_Sensitivity'),all.x=TRUE)
sensitivity$Delta_lower <- sensitivity$P2_5_Sensitivity-sensitivity$P2_5_Main
sensitivity$Delta_upper <- sensitivity$P97_5_Sensitivity-sensitivity$P97_5_Main

sens_fit <- lm(form,data=as.data.frame(sens_data[!sens_data$Statistical_outlier,]))
if(anyNA(coef(sens_fit))) stop('Rank deficient sensitivity model')
sens_V <- sandwich::vcovHC(sens_fit,type='HC3')
sens_tests <- joint_tests(sens_fit,sens_V)
bs <- coef(sens_fit);ses <- sqrt(diag(sens_V))
sens_coef <- data.frame(Term=names(bs),Beta=unname(bs),HC3_SE=ses,
  P=2*pnorm(-abs(bs/ses)),Exp_beta=exp(bs),CI95_L=exp(bs-1.96*ses),CI95_U=exp(bs+1.96*ses),row.names=NULL)
sens_coef$P_display<-ifelse(sens_coef$P<.001,'<0.001',sprintf('%.4f',sens_coef$P))
sens_contrasts <- bind_rows(lapply(seq_len(nrow(contrasts_tab)),function(i){
  if(i<=3){a<-c(40,60,70)[i];cv<-avg_design(a,'Male')-avg_design(a,'Female')}
  else {sx<-c('Female','Male')[i-3];cv<-avg_design(70,sx)-avg_design(40,sx)}
  stopifnot(identical(names(bs),names(b)))
  est<-sum(cv*bs);ss<-sqrt(as.numeric(t(cv)%*%sens_V%*%cv))
  data.frame(Contrast=contrasts_tab$Contrast[i],Ratio=exp(est),
    CI95_L=exp(est-1.96*ss),CI95_U=exp(est+1.96*ss),P=2*pnorm(-abs(est/ss)))
}))
contrasts_tab$P_display<-ifelse(contrasts_tab$P<.001,'<0.001',sprintf('%.4f',contrasts_tab$P))
regression_compare <- merge(contrasts_tab,sens_contrasts,by='Contrast',suffixes=c('_Main','_Sensitivity'))
