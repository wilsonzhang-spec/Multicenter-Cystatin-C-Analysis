pal <- c('Male <60'='#0072B2','Male >=60'='#009E73','Female <60'='#CC79A7','Female >=60'='#D55E00')
sex_pal <- c(Female='#CC79A7',Male='#0072B2')
theme_set(theme_bw(base_size=12)+theme(panel.grid.minor=element_blank(),
  plot.title=element_text(face='bold'),legend.position='bottom',
  plot.caption=element_text(size=9,hjust=0),strip.background=element_rect(fill='#EAF0F5')))
plots <- list()
plots$Age_distribution <- ggplot(d,aes(AGE,fill=SEX))+geom_histogram(binwidth=5,boundary=20,
  position='identity',alpha=.55,color='white')+scale_fill_manual(values=sex_pal)+
  labs(title='Synthetic: age distribution',x='Age (years)',y='Record count',fill='Sex')
plots$Group_counts <- ggplot(d,aes(GROUP,fill=GROUP))+geom_bar(width=.65)+
  geom_text(stat='count',aes(label=after_stat(count)),vjust=-.4)+scale_fill_manual(values=pal)+
  scale_y_continuous(expand=expansion(mult=c(0,.12)))+labs(title='Synthetic: subgroup sample sizes',x=NULL,y='Record count')+
  theme(legend.position='none')
plots$CYSC_distribution <- ggplot(d,aes(CYSC,fill=GROUP))+geom_histogram(binwidth=.05,
  boundary=0,color='white')+facet_wrap(~GROUP,ncol=2)+scale_fill_manual(values=pal)+
  labs(title='Synthetic: CYSC distributions',x='CYSC (mg/L)',y='Record count',
    caption='All valid values retained; no tail truncation.')+theme(legend.position='none')
plots$CYSC_boxplot <- ggplot(d,aes(GROUP,CYSC,fill=GROUP))+geom_boxplot(width=.55,
  outlier.alpha=.35,outlier.size=1)+scale_fill_manual(values=pal)+
  labs(title='Synthetic: CYSC by sex and age group',x=NULL,y='CYSC (mg/L)',
    caption='Box: IQR; middle: median; whiskers: 1.5 IQR. Points are retained observations.')+
  theme(legend.position='none')
rr<-ri[ri$Scope=='Pooled' & ri$Group!='Overall',];rr$Group<-factor(rr$Group,levels=group_levels)
plots$Reference_intervals <- ggplot(rr,aes(Group,color=Group))+
  geom_linerange(aes(ymin=P2_5,ymax=P97_5),linewidth=1.4)+geom_point(aes(y=Median),size=3)+
  geom_errorbar(aes(y=P2_5,ymin=Lower_CI90_L,ymax=Lower_CI90_U),width=.16,linewidth=.8)+
  geom_errorbar(aes(y=P97_5,ymin=Upper_CI90_L,ymax=Upper_CI90_U),width=.16,linewidth=.8)+
  scale_color_manual(values=pal)+labs(title='Synthetic: candidate 95% reference intervals',x=NULL,y='CYSC (mg/L)',
    caption='Vertical span: P2.5-P97.5; dot: median; capped bars: 90% CI for each limit.')+
  theme(legend.position='none')
plots$Age_sex_model <- ggplot(pred,aes(AGE,Geometric_mean,color=SEX,fill=SEX))+
  geom_ribbon(aes(ymin=CI95_L,ymax=CI95_U),alpha=.18,color=NA)+geom_line(linewidth=1)+
  scale_color_manual(values=sex_pal)+scale_fill_manual(values=sex_pal)+
  labs(title='Synthetic: age-by-sex association',x='Age (years)',y='Predicted geometric mean CYSC (mg/L)',
    color='Sex',fill='Sex',caption=paste('HC3 pointwise 95% CI. Not a reference interval.',
      if(hospital_model) 'Standardized over observed hospital weights.' else 'Hospital not available; unadjusted for hospital.'))
ep<-exceed[exceed$Scope=='Pooled',];ep$Group<-factor(ep$Group,levels=group_levels)
ep$Scheme<-factor(ep$Scheme,levels=c('Unified','Sex_only','Age_only','Sex_age'))
target<-data.frame(Tail=c('Below','Above','Outside'),Target=c(2.5,2.5,5))
plots$Partition_coverage <- ggplot(ep,aes(Scheme,Percent,color=Group,group=Group))+
  geom_hline(data=target,aes(yintercept=Target),linetype=2,color='grey40')+
  geom_point(position=position_dodge(width=.6),size=2)+
  geom_errorbar(aes(ymin=CI95_L,ymax=CI95_U),position=position_dodge(width=.6),width=.15)+
  facet_wrap(~Tail,ncol=1)+scale_color_manual(values=pal)+
  labs(title='Synthetic: apparent subgroup coverage across partition schemes',x=NULL,y='Outside proportion (%)',
    caption='Dashed lines: nominal targets. Wilson 95% CI treats estimated limits as fixed; not independent validation.')
sp<-bind_rows(transform(rr[,c('Group','P2_5','P97_5')],Analysis='Main'),
  transform(sens_ri[sens_ri$Scope=='Pooled' & sens_ri$Group!='Overall',c('Group','P2_5','P97_5')],Analysis='Sensitivity'))
sp<-pivot_longer(sp,cols=c(P2_5,P97_5),names_to='Limit',values_to='Value')
sp$Group<-factor(sp$Group,levels=group_levels)
plots$Sensitivity <- ggplot(sp,aes(Group,Value,color=Analysis,group=Analysis))+
  geom_point(position=position_dodge(.4),size=3)+facet_wrap(~Limit,scales='free_y')+
  scale_color_manual(values=c(Main='#0072B2',Sensitivity='#D55E00'))+
  labs(title='Synthetic: sensitivity to statistical outlier exclusion',x=NULL,y='CYSC limit (mg/L)',
    caption='Main retains all valid values. Sensitivity excludes log-scale 1.5 IQR flags within strata.')
diag_d <- data.frame(Fitted=fitted(fit),Residual=residuals(fit),Sex=d$SEX)
plots$Residuals <- ggplot(diag_d,aes(Fitted,Residual,color=Sex))+geom_point(alpha=.12,size=.6)+
  geom_hline(yintercept=0,linetype=2)+scale_color_manual(values=sex_pal)+
  labs(title='Model diagnostics: residuals vs fitted',x='Fitted log(CYSC)',y='Residual')
plots$Residual_QQ <- ggplot(diag_d,aes(sample=Residual))+stat_qq(alpha=.3,color='#0072B2')+
  stat_qq_line(color='#D55E00')+labs(title='Model diagnostics: residual Q-Q plot')
if(has_hospital){
  plots$Hospital_distribution <- ggplot(d,aes(GROUP,CYSC,fill=GROUP))+geom_boxplot(outlier.alpha=.2)+
    facet_wrap(~HOSPITAL)+scale_fill_manual(values=pal)+
    labs(title='Synthetic: CYSC by hospital and subgroup',x=NULL,y='CYSC (mg/L)')+
    theme(axis.text.x=element_text(angle=30,hjust=1),legend.position='none')
}

hr <- ri[ri$Scope!='Pooled' & ri$Group!='Overall',]
hr$Group <- factor(hr$Group,levels=group_levels)
plots$Hospital_reference_intervals <- ggplot(hr,aes(Group,color=Group))+
  geom_linerange(aes(ymin=P2_5,ymax=P97_5),linewidth=1.2)+
  geom_point(aes(y=Median),size=2.5)+
  geom_errorbar(aes(ymin=Lower_CI90_L,ymax=Lower_CI90_U),width=.18)+
  geom_errorbar(aes(ymin=Upper_CI90_L,ymax=Upper_CI90_U),width=.18)+
  facet_wrap(~Scope,ncol=1)+scale_color_manual(values=pal)+
  labs(title='Synthetic: hospital-specific candidate reference intervals',x=NULL,y='CYSC (mg/L)',
    caption='Span: P2.5-P97.5; dot: median; capped bars: 90% confidence intervals for limits.')+
  theme(legend.position='none')
plots$Hospital_sample_composition <- ggplot(d,aes(HOSPITAL,fill=GROUP))+
  geom_bar(position='fill')+scale_fill_manual(values=pal)+
  scale_y_continuous(labels=function(x) paste0(round(100*x),'%'))+
  labs(title='Synthetic: age-sex composition by hospital',x='Hospital',y='Within-hospital proportion',fill='Group')

hp <- holdout_coverage[holdout_coverage$Scope=="Pooled",]
hp$Scheme <- factor(hp$Scheme,levels=c("Unified","Sex_only","Age_only","Sex_age"))
plots$Holdout_coverage <- ggplot(hp,aes(Scheme,Percent,color=Group))+
  geom_hline(data=target,aes(yintercept=Target),linetype=2)+
  geom_point(position=position_dodge(.6))+
  geom_errorbar(aes(ymin=CI95_L,ymax=CI95_U),position=position_dodge(.6),width=.15)+
  facet_wrap(~Tail,ncol=1)+scale_color_manual(values=pal)+
  labs(title="Same-source holdout coverage",y="Outside proportion (%)",x=NULL,
       caption="Limits estimated on development records only; Wilson intervals conditional on limits.")
for(nm in names(plots)) ggsave(file.path(fig_dir,paste0(nm,".png")),plots[[nm]],width=10,
 height=if(nm %in% c("Partition_coverage","Holdout_coverage","Hospital_reference_intervals")) 9 else 6,dpi=180,bg="white")
