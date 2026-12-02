#!/usr/bin/env Rscript
# November H1–H4. Rerun the October model hierarchy on the current object definitions.
suppressPackageStartupMessages({library(lmerTest);library(emmeans)})
options(warn=1);emm_options(lmerTest.limit=10000)
base='output/app_hypotheses_20261104/h1_h4'; data_dir=file.path(base,'data'); out=file.path(base,'statistics')
levels_disease=c('ND','Aab+','T1D')
save_table=function(x,name)write.csv(x,file.path(out,paste0(name,'.csv')),row.names=FALSE,na='')
within_z=function(x,g)ave(x,g,FUN=function(z){s=sd(z);if(is.finite(s)&&s>1e-12)(z-mean(z))/s else rep(0,length(z))})
rank_tests=function(dat,column){
  d=dat[is.finite(dat[[column]]),]; k=kruskal.test(d[[column]],d$donor_status)
  pairs=do.call(rbind,lapply(combn(levels_disease,2,simplify=FALSE),function(gs){
    x=d[d$donor_status==gs[1],column];y=d[d$donor_status==gs[2],column]
    fit=wilcox.test(x,y,exact=anyDuplicated(c(x,y))==0,correct=TRUE)
    data.frame(group_1=gs[1],group_2=gs[2],donors_1=length(x),donors_2=length(y),statistic=unname(fit$statistic),p_value=fit$p.value)
  }));pairs$p_BH=p.adjust(pairs$p_value,'BH');list(global=k,pairs=pairs)
}
conditional_t=function(donors){
  rows=lapply(levels_disease,function(g){
    z=donors[donors$donor_status==g & is.finite(donors$standardized_beta),];b=z$standardized_beta
    t=if(length(b)>1&&sd(b)>0)t.test(b) else NULL
    data.frame(donor_status=g,estimate=mean(b),SE=sd(b)/sqrt(length(b)),df=length(b)-1,
               lower=if(is.null(t))NA else t$conf.int[1],upper=if(is.null(t))NA else t$conf.int[2],
               p_value=if(is.null(t))NA else t$p.value,n_donors=length(b),n_objects=sum(z$n_objects),method='Equal-donor mean adjusted coefficient; one-sample t test')})
  z=do.call(rbind,rows);z$p_BH=p.adjust(z$p_value,'BH');z
}
fit_association=function(raw,hyp,variant,exposure,response,covariates){
  keep=complete.cases(raw[,c(exposure,response,covariates,'object_class')]);d=droplevels(raw[keep,])
  d$case_id=factor(d$case_id);d$donor_status=factor(d$donor_status,levels=levels_disease);d$object_class=factor(d$object_class)
  d$response_z=as.numeric(scale(d[[response]]));d$exposure_z=within_z(d[[exposure]],d$case_id)
  for(v in covariates)d[[paste0(v,'_z')]]=within_z(d[[v]],d$case_id)
  zvars=paste0(covariates,'_z'); formula_fixed=paste('response_z ~ exposure_z * donor_status +',paste(c(zvars,'object_class'),collapse=' + '))
  prefix=paste0(tolower(hyp),'_',variant); donor=lapply(levels(d$case_id),function(id){
    a=droplevels(d[d$case_id==id,]);controls=zvars[vapply(zvars,function(v)sd(a[[v]])>0,logical(1))]
    if(nlevels(a$object_class)>1)controls=c(controls,'object_class');eq=reformulate(c('exposure_z',controls),response='response_z'); fit=lm(eq,a)
    denom=nrow(a); bt=coef(summary(fit)); estimable= 'exposure_z' %in% rownames(bt) && df.residual(fit)>0 && fit$rank==ncol(model.matrix(fit))
    if(estimable){b=bt['exposure_z',]; ci=confint(fit,'exposure_z'); }else{b=rep(NA_real_,4);ci=c(NA_real_,NA_real_)}
    data.frame(case_id=id,donor_status=as.character(a$donor_status[1]),n_objects=denom,standardized_beta=b[1],SE=b[2],lower=ci[1],upper=ci[2],p_value=b[4],residual_df=df.residual(fit),estimable=estimable,formula=deparse1(eq))})
  donor=do.call(rbind,donor);save_table(donor,paste0(prefix,'_donor_coefficients'));if(variant=='primary')save_table(donor,paste0(tolower(hyp),'_donor_coefficients'))
  diagnostics=list();chosen=NULL
  for(struct in c('correlated','independent')){
    random=if(struct=='correlated')'(1+exposure_z|case_id)' else '(1+exposure_z||case_id)'
    formula=as.formula(paste(formula_fixed,'+',random));warn=character()
    fit=tryCatch(withCallingHandlers(lmer(formula,d,REML=TRUE,control=lmerControl(optimizer='bobyqa',optCtrl=list(maxfun=200000))),warning=function(w){warn<<-c(warn,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e)e)
    if(inherits(fit,'error')){diagnostics[[struct]]=data.frame(structure=struct,singular=NA,slope_sd=NA,messages=conditionMessage(fit),formula=deparse1(formula));next}
    saveRDS(fit,file.path(out,paste0(prefix,'_',struct,'.rds')))
    vc=as.data.frame(VarCorr(fit));slope_sd=vc$sdcor[!is.na(vc$var1)&vc$var1=='exposure_z'&is.na(vc$var2)][1];messages=fit@optinfo$conv$lme4$messages
    diagnostics[[struct]]=data.frame(structure=struct,singular=isSingular(fit),slope_sd=slope_sd,messages=paste(c(warn,messages),collapse=' | '),formula=deparse1(formula))
    if(!isSingular(fit)&&is.finite(slope_sd)&&slope_sd>1e-6&&length(messages)==0){chosen=fit;method=paste(struct,'donor random intercept and slope');break}
  }
  save_table(do.call(rbind,diagnostics),paste0(prefix,'_diagnostics'))
  if(is.null(chosen)){
    rank=rank_tests(donor,'standardized_beta');grp=conditional_t(donor);pairs=rank$pairs;how='Kruskal–Wallis on individually adjusted donor coefficients';stat=unname(rank$global$statistic);p=rank$global$p.value
    n_donors=sum(donor$estimable);n_objects=sum(donor$n_objects[donor$estimable]); status='donor coefficients following singular or unavailable mixed slopes'
  }else{
    a=as.data.frame(anova(chosen,type=3,ddf='Satterthwaite'));a$term=rownames(a);save_table(a,paste0(prefix,'_anova'))
    q=a[grepl('exposure_z:donor_status|donor_status:exposure_z',a$term),];p=q[['Pr(>F)']];stat=q[['F value']];how='Satterthwaite F test for disease-by-exposure interaction';status=method
    tr=emtrends(chosen,~donor_status,var='exposure_z',lmer.df='satterthwaite');g=as.data.frame(summary(tr,infer=c(TRUE,TRUE),adjust='none'))
    grp=data.frame(donor_status=g$donor_status,estimate=g$exposure_z.trend,SE=g$SE,df=g$df,lower=g$lower.CL,upper=g$upper.CL,p_value=g$p.value,
      n_donors=as.integer(tapply(d$case_id,d$donor_status,function(x)length(unique(x)))[g$donor_status]),n_objects=as.integer(table(d$donor_status)[g$donor_status]),method=method);grp$p_BH=NA_real_
    pair=as.data.frame(summary(pairs(tr,adjust='none'),infer=c(TRUE,TRUE),adjust='none'));pairs=data.frame(group_1=gsub('[()]','',sub(' - .*$','',pair$contrast)),group_2=gsub('[()]','',sub('^.* - ','',pair$contrast)),estimate=pair$estimate,lower=pair$lower.CL,upper=pair$upper.CL,p_value=pair$p.value);pairs$p_BH=p.adjust(pairs$p_value,'BH');n_donors=nlevels(d$case_id);n_objects=nrow(d)
  }
  save_table(grp,paste0(prefix,'_conditional_slopes'));save_table(pairs,paste0(prefix,'_pairwise'))
  data.frame(hypothesis=hyp,variant=variant,comparison=switch(hyp,H1='ND vs Aab+ vs T1D: core immune localization and Beta-density association',H2='ND vs Aab+ vs T1D: boundary ColIV coverage and core immune-density association',H4='ND vs Aab+ vs T1D: LGALS3-positive macrophage share and Beta-density association'),test=how,statistic=stat,p_value=p,n_donors=n_donors,n_objects=n_objects,status=status)
}
results=list();d=read.csv(file.path(data_dir,'h1_analysis_objects.csv'))
results[['h1']]=fit_association(d,'H1','primary','immune_localization_fraction','beta_density_mm2',c('log_area','log_area_ratio','log_nearby','log_field'))
d=read.csv(file.path(data_dir,'h2_analysis_objects.csv'))
for(w in c(2,5))for(y in c('core_density','log_density')){
  v=if(w==2&&y=='core_density')'primary' else paste0('band',w,'_',y); results[[paste('h2',v)]]=fit_association(d,'H2',v,paste0('coliv_coverage_',w,'um'),y,c('peri_density_log','log_area','log_perimeter','log_edge_distance','capillary_core_area_fraction'))
}
d=read.csv(file.path(data_dir,'h3_donor_compartments.csv'));h3_group=list()
for(w in c(10,5,20)){
  z=d[d$width_um==w,];r=rank_tests(z,'difference_density_mm2');save_table(r$pairs,paste0('h3_width',w,'_pairwise'))
  results[[paste0('h3_',w)]]=data.frame(hypothesis='H3',variant=if(w==10)'primary' else paste0('width',w),comparison='ND vs Aab+ vs T1D: donor near-minus-reference immune density',test='Kruskal–Wallis on paired donor density differences',statistic=unname(r$global$statistic),p_value=r$global$p.value,n_donors=nrow(z),n_objects=sum(z$objects),status='estimated')
  q=do.call(rbind,lapply(c('Pooled',levels_disease),function(g){t=if(g=='Pooled')z else z[z$donor_status==g,]; delta=t$difference_density_mm2;fit=if(all(delta==0))NULL else wilcox.test(delta,mu=0,exact=all(delta!=0)&&anyDuplicated(abs(delta))==0,correct=FALSE);data.frame(width_um=w,donor_status=g,donors=nrow(t),objects=sum(t$objects),median_difference=median(delta),mean_difference=mean(delta),p_value=if(is.null(fit))1 else fit$p.value)}));q$p_BH=p.adjust(q$p_value,'BH');h3_group[[as.character(w)]]=q
};save_table(do.call(rbind,h3_group),'h3_paired_tests')
d=read.csv(file.path(data_dir,'h4_analysis_objects.csv'))
for(v in c('primary','CK19','all_exocrine'))results[[paste('h4',v)]]=fit_association(d[d$variant==v,],'H4',v,'myeloid_fraction','beta_density_mm2',c('positive_pool_density_mm2','myeloid_density_mm2','epithelial_density_mm2','immune_density_mm2','core_area_um2'))
table=do.call(rbind,results);save_table(table,'all_comparison_tests');write.csv(table[table$variant=='primary',],file.path(base,'primary_comparisons.csv'),row.names=FALSE,na='');print(table[table$variant=='primary',])
