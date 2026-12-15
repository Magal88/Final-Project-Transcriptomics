#!/usr/bin/env Rscript
# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 20_DESeq2_outlier_and_precision.R
# === BINF-6430 ACADEMIC HEADER END ===
options(stringsAsFactors=FALSE)
set.seed(6430)
.libPaths(unique(c(path.expand('~/R/binf6430-library'),path.expand('~/R/srebf2-library'),.libPaths())))
suppressPackageStartupMessages({library(DESeq2);library(BiocParallel);library(ggplot2)})
BiocParallel::register(BiocParallel::SerialParam())
alpha <- .05
out <- 'tables/reviewer_validation/DESeq2_diagnostics'
fig <- 'figures/reviewer_validation/DESeq2_diagnostics'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dir.create(fig,recursive=TRUE,showWarnings=FALSE)
write_tab <- function(x,n) write.csv(x,file.path(out,n),row.names=FALSE)
input <- 'data/processed/bottomly_filtered.rds'
obj <- readRDS(input)
x <- as.matrix(obj$counts); meta <- as.data.frame(obj$pheno)
stopifnot(identical(colnames(x),rownames(meta)),nrow(x)==11870,ncol(x)==21, !anyDuplicated(rownames(x)),!anyDuplicated(colnames(x)),all(is.finite(x)),all(x>=0),all(x==round(x)),all(rowSums(x)>=10),all(colSums(x)>0))
storage.mode(x) <- 'integer'
meta$strain <- factor(meta$strain,levels=c('C57BL/6J','DBA/2J'),labels=c('B6','D2'))
meta$batch <- factor(meta$experiment.number)
stopifnot(!anyNA(meta$strain),!anyNA(meta$batch),nlevels(meta$batch)==3)
fit <- function(f) {
 d <- model.matrix(f,meta); stopifnot(qr(d)$rank==ncol(d))
 DESeq(DESeqDataSetFromMatrix(x,meta,f),quiet=TRUE,parallel=FALSE)
}
u <- fit(~strain); a <- fit(~batch+strain)
extract <- function(d,ifilt=TRUE,nocook=FALSE) {
 args <- list(object=d,contrast=c('strain','D2','B6'),alpha=alpha,independentFiltering=ifilt)
 if(nocook) args$cooksCutoff <- FALSE
 r <- as.data.frame(do.call(DESeq2::results,args));stopifnot(identical(rownames(r),rownames(x)));r
}
ru <- extract(u); ra <- extract(a); nu <- extract(u,FALSE); na <- extract(a,FALSE); cu <- extract(u,FALSE,TRUE); ca <- extract(a,FALSE,TRUE)
models <- list(Unadjusted=list(dds=u,r=ru,noif=nu,nocook=cu),Adjusted=list(dds=a,r=ra,noif=na,nocook=ca))
finite <- function(z) z[is.finite(z)]
med <- function(z) if(length(finite(z))) median(finite(z)) else NA_real_
reduced <- function(z) if(length(finite(z))) 100*mean(finite(z)<1) else NA_real_
ratio <- function(a,b) ifelse(is.finite(a)&is.finite(b)&b>0,a/b,NA_real_)
filter_summary <- do.call(rbind,lapply(names(models),function(m){
 z <- models[[m]]
 do.call(rbind,lapply(c('r','noif','nocook'),function(k){r<-z[[k]];data.frame(model=m,setting=switch(k,r='Default',noif='No independent filtering',nocook='No IF or Cook filtering'),input_genes=nrow(r),available_pvalues=sum(is.finite(r$pvalue)),unavailable_pvalues=sum(!is.finite(r$pvalue)),eligible_genes=sum(is.finite(r$padj)),significant_genes=sum(r$padj<=alpha,na.rm=TRUE))}))
}))
write_tab(filter_summary,'filtering_sensitivity.csv')
cook_table <- function(m){
 d <- models[[m]]$dds; c <- assays(d)[['cooks']]; stopifnot(identical(rownames(c),rownames(x)))
 p <- ncol(model.matrix(design(d),meta)); cutoff <- qf(.99,p,ncol(x)-p)
 data.frame(gene=rownames(x),model=m,max_Cooks_distance=apply(c,1,function(v) if(length(finite(v))) max(finite(v)) else NA_real_),max_Cooks_sample=apply(c,1,function(v){i<-which(is.finite(v));if(length(i)) colnames(c)[i[which.max(v[i])]] else NA_character_}),reference_cutoff=cutoff)
}
ct <- do.call(rbind,lapply(names(models),cook_table));write_tab(ct,'gene_Cooks_distance.csv')
missing <- do.call(rbind,lapply(names(models),function(m){z<-models[[m]];i<-which(!is.finite(z$r$pvalue));c<-ct[ct$model==m,];restored<-is.finite(z$nocook$pvalue[i]);data.frame(gene=rownames(x)[i],model=rep(m,length(i)),baseMean=z$r$baseMean[i],default_pvalue=z$r$pvalue[i],noIF_pvalue=z$noif$pvalue[i],noCook_pvalue=z$nocook$pvalue[i],max_Cooks_distance=c$max_Cooks_distance[i],max_Cooks_sample=c$max_Cooks_sample[i],reference_cutoff=c$reference_cutoff[i],pvalue_restored_without_Cooks=restored,classification=ifelse(restored,'Cook-filter-sensitive','Unresolved'))}))
write_tab(missing,'missing_pvalue_audit.csv')
p <- data.frame(gene=rownames(x),dispersion_unadjusted=dispersions(u),dispersion_adjusted=dispersions(a),log2FC_unadjusted=ru$log2FoldChange,log2FC_adjusted=ra$log2FoldChange,SE_unadjusted=ru$lfcSE,SE_adjusted=ra$lfcSE,Wald_unadjusted=ru$stat,Wald_adjusted=ra$stat,pvalue_unadjusted=ru$pvalue,pvalue_adjusted=ra$pvalue,padj_unadjusted=ru$padj,padj_adjusted=ra$padj)
p$dispersion_ratio<-ratio(p$dispersion_adjusted,p$dispersion_unadjusted);p$SE_ratio<-ratio(p$SE_adjusted,p$SE_unadjusted);p$SE_percent_change<-100*(p$SE_ratio-1);p$absolute_log2FC_change<-abs(p$log2FC_adjusted-p$log2FC_unadjusted)
p$Wald_fixed_effect<-ratio(p$log2FC_unadjusted,p$SE_adjusted);p$Wald_SE_component<-p$Wald_fixed_effect-p$Wald_unadjusted;p$Wald_effect_component<-p$Wald_adjusted-p$Wald_fixed_effect
status<-function(v) ifelse(!is.finite(v),'Unavailable',ifelse(v<=alpha,'Significant','Not significant'))
p$transition<-paste(status(ru$padj),status(ra$padj),sep=' -> ');write_tab(p,'gene_precision_comparison.csv')
trans<-do.call(rbind,lapply(split(p,p$transition),function(d)data.frame(transition=d$transition[1],genes=nrow(d),finite_SE_pairs=sum(is.finite(d$SE_ratio)),median_SE_ratio=med(d$SE_ratio),median_SE_percent_change=med(d$SE_percent_change),percent_with_reduced_SE=reduced(d$SE_ratio),median_dispersion_ratio=med(d$dispersion_ratio),median_absolute_log2FC_change=med(d$absolute_log2FC_change))))
stopifnot(sum(trans$genes)==nrow(x));write_tab(trans,'precision_transition_summary.csv')
summary_values<-c('Input genes'=nrow(x),'Biological samples'=ncol(x),'Missing p-values unadjusted'=sum(!is.finite(ru$pvalue)),'Missing p-values adjusted'=sum(!is.finite(ra$pvalue)),'Missing p-values restored without Cook filtering'=sum(missing$pvalue_restored_without_Cooks),'Finite dispersion pairs'=sum(is.finite(p$dispersion_ratio)),'Median adjusted/unadjusted dispersion'=med(p$dispersion_ratio),'Percent genes with reduced dispersion'=reduced(p$dispersion_ratio),'Finite Wald SE pairs'=sum(is.finite(p$SE_ratio)),'Median adjusted/unadjusted Wald SE'=med(p$SE_ratio),'Median percent change in Wald SE'=med(p$SE_percent_change),'Percent genes with reduced Wald SE'=reduced(p$SE_ratio),'Median absolute log2FC change'=med(p$absolute_log2FC_change),'Pearson log2FC correlation'=cor(p$log2FC_unadjusted,p$log2FC_adjusted,use='complete.obs'),'Spearman log2FC correlation'=cor(p$log2FC_unadjusted,p$log2FC_adjusted,use='complete.obs',method='spearman'),'Unadjusted discoveries'=sum(ru$padj<=alpha,na.rm=TRUE),'Adjusted discoveries'=sum(ra$padj<=alpha,na.rm=TRUE))
summ<-data.frame(metric=names(summary_values),value=unname(summary_values));write_tab(summ,'DESeq2_diagnostics_summary.csv')
check<-data.frame(model=names(models),script20_discoveries=c(sum(ru$padj<=alpha,na.rm=TRUE),sum(ra$padj<=alpha,na.rm=TRUE)),script18_discoveries=NA_integer_)
prev<-'tables/reviewer_validation/batch_DE/DE_discovery_summary.csv'
if(file.exists(prev)){old<-subset(read.csv(prev),method=='DESeq2');check$script18_discoveries<-old$significant[match(check$model,old$model)]} else warning('Script 18 summary not found')
check$exact_match<-check$script20_discoveries==check$script18_discoveries;write_tab(check,'script18_consistency_check.csv');if(!all(check$exact_match %in% TRUE)) warning('Script 18 agreement not established')
theme_set(theme_bw(base_size=12))
save_plot<-function(g,n,w=8,h=6){ggsave(file.path(fig,paste0(n,'.png')),g,width=w,height=h,dpi=300,bg='white');ggsave(file.path(fig,paste0(n,'.pdf')),g,width=w,height=h)}
save_plot(ggplot(subset(ct,is.finite(max_Cooks_distance)&max_Cooks_distance>0),aes(max_Cooks_distance))+geom_histogram(bins=60,fill='#4477AA')+geom_vline(data=unique(ct[c('model','reference_cutoff')]),aes(xintercept=reference_cutoff),linetype=2,color='#CC6677')+scale_x_log10()+facet_wrap(~model)+labs(x="Maximum Cook's distance",y='Genes'),'Figure_01_Cooks_distance')
scatter<-function(d,x,y,log=TRUE){g<-ggplot(d,aes(x=.data[[x]],y=.data[[y]]))+geom_point(alpha=.15,size=.6,color='#4477AA')+geom_abline(slope=1,intercept=0,linetype=2,color='#CC6677')+coord_equal();if(log)g<-g+scale_x_log10()+scale_y_log10();g}
save_plot(scatter(subset(p,is.finite(dispersion_ratio)&dispersion_ratio>0),'dispersion_unadjusted','dispersion_adjusted'),'Figure_02_dispersion_comparison')
save_plot(scatter(subset(p,is.finite(SE_ratio)&SE_ratio>0),'SE_unadjusted','SE_adjusted'),'Figure_03_Wald_standard_errors')
save_plot(ggplot(subset(p,is.finite(SE_ratio)&SE_ratio>0),aes(transition,log2(SE_ratio)))+geom_boxplot(outlier.alpha=.15)+geom_hline(yintercept=0,linetype=2)+coord_flip()+labs(x=NULL,y='log2(adjusted SE / unadjusted SE)'),'Figure_04_precision_transitions',11,7)
save_plot(scatter(p,'log2FC_unadjusted','log2FC_adjusted',FALSE),'Figure_05_log2FC_concordance')
save_plot(ggplot(filter_summary,aes(setting,significant_genes,fill=model))+geom_col(position='dodge')+coord_flip()+labs(x=NULL,y='Significant genes'),'Figure_06_filtering_sensitivity',10,6)
if(nrow(missing)){
 affected<-do.call(rbind,lapply(unique(missing$gene),function(g)data.frame(gene=g,sample=colnames(x),strain=meta$strain,batch=meta$batch,raw_count=x[g,],normalized_count_unadjusted=counts(u,normalized=TRUE)[g,],normalized_count_adjusted=counts(a,normalized=TRUE)[g,],Cooks_unadjusted=assays(u)[['cooks']][g,],Cooks_adjusted=assays(a)[['cooks']][g,])))
 write_tab(affected,'affected_gene_sample_counts.csv')
 save_plot(ggplot(affected,aes(strain,normalized_count_adjusted,color=batch))+geom_point(position=position_jitter(width=.12,height=0,seed=6430),size=3)+scale_y_continuous(trans='log1p')+facet_wrap(~gene,scales='free_y')+labs(y='Normalized counts (log1p scale)'),'Figure_07_affected_gene_expression',10,6)
}
packages<-c('DESeq2','BiocParallel','ggplot2');write_tab(data.frame(package=packages,version=vapply(packages,function(z)as.character(packageVersion(z)),character(1))),'package_versions.csv')
write_tab(data.frame(input=input,md5=unname(tools::md5sum(input))),'input_checksum.csv')
writeLines(trimws(capture.output(sessionInfo()),which='right'),file.path(out,'sessionInfo.txt'))
writeLines(c('Primary inference: default DESeq2 Wald tests, alpha 0.05, D2 versus B6.','No Cook filtering is sensitivity only; does not reverse any replacement during fitting.','Raw maximum Cook distances are descriptive, not exact internal exclusion rules.','Wald decomposition is signed, order-dependent and descriptive.','Finite SE comparisons include genes unavailable for significance testing.','Reduced SE does not establish accuracy.','Script 18 check compares counts only.'),file.path(out,'diagnostic_parameters.txt'))
print(summ,row.names=FALSE);print(missing,row.names=FALSE);print(filter_summary,row.names=FALSE);print(trans,row.names=FALSE);print(check,row.names=FALSE)
cat('\n===== DESEQ2 DIAGNOSTICS COMPLETED =====\nTables:',out,'\nFigures:',fig,'\n')
