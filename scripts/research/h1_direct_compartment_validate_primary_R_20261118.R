#!/usr/bin/env Rscript
# Independent base-R reproduction of the new direct-density primary families.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=1L)stop('Usage: Rscript h1_direct_compartment_validate_primary_R_20261118.R STATISTICS_ROOT')
root <- args[1]
d <- read.csv(file.path(root,'statistics/donor_densities.csv'),colClasses=c(case_id='character'))
d <- d[d$scope=='primary' & d$n_objects>0L & is.finite(d$mean_density),]
endpoints <- unique(d[,c('object_class','subtype_id','compartment')])
if(nrow(endpoints)!=8L)stop('Primary endpoint grid is not the eight declared density endpoints')
rows <- list()
for(i in seq_len(nrow(endpoints))) {
 e <- endpoints[i,]
 a <- d[d$object_class==e$object_class & d$subtype_id==e$subtype_id & d$compartment==e$compartment,]
 samples <- lapply(c('ND','Aab+','T1D'),function(g)a$mean_density[a$donor_status==g])
 if(any(lengths(samples)<2L) || any(vapply(samples,var,numeric(1))<=0))stop('Unexpected unsupported primary omnibus')
 global <- oneway.test(mean_density~donor_status,a,var.equal=FALSE)
 rows[[length(rows)+1L]] <- data.frame(e,test='Welch ANOVA',comparison='ND vs Aab+ vs T1D',p_R=global$p.value,
  statistic_R=unname(global$statistic),df_num_R=unname(global$parameter[1]),df_den_R=unname(global$parameter[2]),mean_A_minus_B_R=NA_real_,ci_lower_R=NA_real_,ci_upper_R=NA_real_)
 for(pair in combn(c('ND','Aab+','T1D'),2L,simplify=FALSE)) {
  x <- a$mean_density[a$donor_status==pair[1]];y <- a$mean_density[a$donor_status==pair[2]]
  fit <- t.test(x,y,var.equal=FALSE,alternative='two.sided')
  rows[[length(rows)+1L]] <- data.frame(e,test='Welch t-test',comparison=paste(pair,collapse=' minus '),p_R=fit$p.value,
   statistic_R=unname(fit$statistic),df_num_R=1,df_den_R=unname(fit$parameter),mean_A_minus_B_R=mean(x)-mean(y),ci_lower_R=unname(fit$conf.int[1]),ci_upper_R=unname(fit$conf.int[2]))
 }
}
out <- do.call(rbind,rows)
out$q_R <- NA_real_
for(test in unique(out$test)) {
 use <- out$test==test
 out$q_R[use] <- p.adjust(out$p_R[use],method='BH')
}
write.csv(out,file.path(root,'audit/independent_R_primary_density_comparisons.csv'),row.names=FALSE)
cat(nrow(out),'primary direct-density comparisons independently calculated in base R\n')
