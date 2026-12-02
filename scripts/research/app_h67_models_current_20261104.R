#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(lmerTest);library(emmeans);library(jsonlite)})
options(warn=1);emm_options(lmerTest.limit=12000)
out <- 'output/app_hypotheses_20261104/h6_h8'
stopifnot(file.exists(file.path(out,'protocol_before_fit.json')))
modeldir <- file.path(out,'models');args <- commandArgs(trailingOnly=TRUE);hypothesis <- args[1]
stopifnot(hypothesis %in% c('H6','H7'))
measurements <- read.csv(file.path(out,'data',paste0(tolower(hypothesis),'_model_cohort.csv')),stringsAsFactors=FALSE)
groups <- c('ND','Aab+','T1D');measurements$case_id <- factor(measurements$case_id)
measurements$donor_status <- factor(measurements$donor_status,levels=groups)
if(hypothesis=='H6'){
  specifications <- c(primary='combined_excess');response <- 'beta_density_mm2'
  controls <- c('beta_fraction','delta_fraction','other_endocrine_fraction','log_core_area','log_nearby_immune','log_core_immune')
}else{
  specifications <- c(primary='nerve_near_cd31_20um',distance_10um='nerve_near_cd31_10um',distance_5um='nerve_near_cd31_5um',overlap='nerve_vessel_overlap',historical_B3TUBB='image_nerve_near_cd31_20um',historical_GAP43='image_gap43_nerve_near_cd31_20um')
  response <- 'log1p_beta_density';controls <- c('nerve_area_fraction','cd31_area_fraction','log_core_area','log_perimeter','log_nearby_immune_density')
}
within_z <- function(x,group) ave(x,group,FUN=function(v) if(length(v)>1 && sd(v)>1e-12) (v-mean(v))/sd(v) else rep(0,length(v)))
rows <- list();slopes <- list();pairs_out <- list();donor_est <- list();diagnostics <- list()
for(name in names(specifications)){
  expo <- unname(specifications[name]);ctl <- controls
  if(startsWith(name,'historical'))ctl[1:2] <- paste0('image_',ctl[1:2])
  cols <- c(expo,response,ctl);z <- droplevels(measurements[Reduce(`&`,lapply(measurements[cols],is.finite)),])
  z$exposure_z <- within_z(z[[expo]],z$case_id);z$response_z <- as.numeric(scale(z[[response]]));cn <- paste0(ctl,'_z')
  for(k in seq_along(ctl))z[[cn[k]]] <- within_z(z[[ctl[k]]],z$case_id)
  write.csv(z[,c('islet_id','case_id','donor_status','n_beta_core',cols,'exposure_z','response_z',cn)],file.path(modeldir,paste0(hypothesis,'_',name,'_objects.csv')),row.names=FALSE)
  donor <- lapply(levels(measurements$case_id),function(case){
    dz <- z[z$case_id==case,];state <- as.character(measurements$donor_status[measurements$case_id==case][1]);estimate <- NA_real_;reason <- 'insufficient observations'
    if(nrow(dz)>length(cn)+2){
      fit <- lm(reformulate(c('exposure_z',cn),'response_z'),dz)
      if(sd(dz$exposure_z)>1e-12 && fit$rank==ncol(model.matrix(fit)) && df.residual(fit)>0){
        estimate <- if(sd(dz$response_z)<1e-12) 0 else coef(fit)['exposure_z'];reason <- 'estimated'
      }else reason <- 'rank, residual df or exposure variance insufficient'
    }
    data.frame(model=name,case_id=case,donor_status=state,n_objects=nrow(dz),estimate=estimate,status=reason)
  });donor <- do.call(rbind,donor);donor_est[[name]] <- donor
  fixed <- paste('response_z ~ exposure_z * donor_status +',paste(cn,collapse=' + '));chosen <- NULL
  for(covariance in c('correlated','independent')){
    random <- if(covariance=='correlated') '(1+exposure_z|case_id)' else '(1+exposure_z||case_id)'
    warnings <- character();model <- tryCatch(withCallingHandlers(lmer(as.formula(paste(fixed,'+',random)),z,REML=TRUE,control=lmerControl(optimizer='bobyqa',optCtrl=list(maxfun=200000))),warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e)e)
    key <- paste(name,covariance,sep='_');if(inherits(model,'error')){diagnostics[[key]]<-list(error=conditionMessage(model));next}
    saveRDS(model,file.path(modeldir,paste0(hypothesis,'_',key,'.rds')))
    diagnostics[[key]]<-list(singular=isSingular(model),optimizer=model@optinfo$conv$opt,messages=model@optinfo$conv$lme4$messages,warnings=warnings,variance=as.data.frame(VarCorr(model)),formula=paste(deparse(formula(model)),collapse=' '))
    if(!isSingular(model)&&model@optinfo$conv$opt==0&&!length(model@optinfo$conv$lme4$messages)){chosen<-model;break}
  }
  n <- nrow(z);nd <- nlevels(z$case_id);status <- 'estimated'
  extract <- function(m,spec,method){
    t <- emtrends(m,~donor_status,var='exposure_z',lmer.df='satterthwaite');s <- as.data.frame(summary(t,infer=c(TRUE,TRUE),adjust='none'))
    p <- as.data.frame(summary(pairs(t),infer=c(TRUE,TRUE),adjust='none'));a <- as.data.frame(anova(m,type=3,ddf='Satterthwaite'))
    list(slopes=data.frame(model=spec,method=method,donor_status=s$donor_status,estimate=s$exposure_z.trend,SE=s$SE,lower=s$lower.CL,upper=s$upper.CL,p_value=s$p.value,p_bh=p.adjust(s$p.value,'BH'),n_donors=nd,n_objects=n),
         pairs=data.frame(model=spec,method=method,comparison=p$contrast,estimate=p$estimate,lower=p$lower.CL,upper=p$upper.CL,p_value=p$p.value,p_bh=p.adjust(p$p.value,'BH'),n_donors=nd,n_objects=n),
         global=data.frame(model=spec,test='Satterthwaite F test of exposure-by-disease interaction',method=method,p_value=a['exposure_z:donor_status','Pr(>F)'],n_donors=nd,n_objects=n,status='estimated'))
  }
  if(!is.null(chosen)){
    x<-extract(chosen,name,paste0('donor random slope, ',covariance));slopes[[name]]<-x$slopes;pairs_out[[name]]<-x$pairs;rows[[name]]<-x$global
  }else{
    dz<-donor[is.finite(donor$estimate),];dz$donor_status<-factor(dz$donor_status,levels=groups)
    estimable<-all(table(dz$donor_status)>=2);kw<-if(estimable)kruskal.test(estimate~donor_status,dz) else NULL
    rows[[name]]<-data.frame(model=name,test='Kruskal–Wallis on independent donor coefficients',method='independent donor coefficients',p_value=if(is.null(kw))NA else kw$p.value,n_donors=nrow(dz),n_objects=sum(dz$n_objects),status=if(estimable)'estimated'else'fewer than two estimable donors in at least one disease state')
    sr<-lapply(groups,function(g){v<-dz$estimate[dz$donor_status==g];tt<-if(length(v)>=2&&sd(v)>1e-12)t.test(v)else NULL;data.frame(model=name,method='independent donor coefficients',donor_status=g,estimate=if(length(v))mean(v)else NA,SE=if(length(v)>1)sd(v)/sqrt(length(v))else NA,lower=if(is.null(tt))NA else tt$conf.int[1],upper=if(is.null(tt))NA else tt$conf.int[2],p_value=if(is.null(tt))NA else tt$p.value,n_donors=length(v),n_objects=sum(dz$n_objects[dz$donor_status==g]))});sr<-do.call(rbind,sr);sr$p_bh<-p.adjust(sr$p_value,'BH',n=3);slopes[[name]]<-sr
    pr<-lapply(combn(groups,2,simplify=FALSE),function(g){a<-dz$estimate[dz$donor_status==g[1]];b<-dz$estimate[dz$donor_status==g[2]];pv<-if(length(a)>=2&&length(b)>=2)wilcox.test(a,b,exact=!anyDuplicated(c(a,b)),correct=TRUE)$p.value else NA;data.frame(model=name,method='independent donor coefficients',comparison=paste(g,collapse=' - '),estimate=mean(a)-mean(b),lower=NA,upper=NA,p_value=pv,n_donors=length(a)+length(b),n_objects=sum(dz$n_objects[dz$donor_status%in%g]))});pr<-do.call(rbind,pr);pr$p_bh<-p.adjust(pr$p_value,'BH',n=3);pairs_out[[name]]<-pr
    ri<-lmer(as.formula(paste(fixed,'+(1|case_id)')),z,REML=TRUE,control=lmerControl(optimizer='bobyqa'));key<-paste0(name,'_intercept_supporting');saveRDS(ri,file.path(modeldir,paste0(hypothesis,'_',key,'.rds')));x<-extract(ri,key,'supporting donor intercept only');slopes[[key]]<-x$slopes;pairs_out[[key]]<-x$pairs;rows[[key]]<-x$global
  }
}
all <- do.call(rbind,rows);all$sensitivity_global_bh <- NA_real_;ix<-!startsWith(all$model,'primary') & !grepl('supporting',all$model);all$sensitivity_global_bh[ix]<-p.adjust(all$p_value[ix],'BH')
for(k in c('global','slopes','pairs','donors')){
 d <- switch(k,global=all,slopes=do.call(rbind,slopes),pairs=do.call(rbind,pairs_out),donors=do.call(rbind,donor_est));write.csv(d,file.path(modeldir,paste0(hypothesis,'_',k,'.csv')),row.names=FALSE)
}
write_json(diagnostics,file.path(modeldir,paste0(hypothesis,'_diagnostics.json')),pretty=TRUE,auto_unbox=TRUE,na='null',digits=16);print(all)
