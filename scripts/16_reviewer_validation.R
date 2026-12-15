#!/usr/bin/env Rscript
# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 16_reviewer_validation.R
# === BINF-6430 ACADEMIC HEADER END ===
# Reviewer validation: run AFTER the existing simulations, without rerunning DE.
# Usage: Rscript scripts/16_reviewer_validation.R [project_root]
args <- commandArgs(trailingOnly=TRUE)
root <- if (length(args)) args[[1]] else getwd()
setwd(root)
outdir <- file.path("tables", "reviewer_validation")
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
input_dir <- file.path("data","processed","results_sim")
stopifnot(dir.exists(input_dir))
files <- list.files(input_dir, pattern="\\.rds$", full.names=TRUE)
if (!length(files)) stop("No replicate-level result .rds files in ", input_dir)
chunks <- lapply(files, function(f) {
  tryCatch({ z<-readRDS(f);z$source_file<-basename(f);z },
           error=function(e) {warning(basename(f),": ",conditionMessage(e));NULL})
})
z <- do.call(rbind, Filter(Negate(is.null), chunks))
if (is.null(z) || !nrow(z)) stop("No readable result rows")
required <- c("dataset","simulator","n","prop_de","method","cutoff","calls","FDR","TPR","failed")
stopifnot(all(required %in% names(z)))
z$failed <- as.logical(z$failed)
z$cutoff <- as.numeric(z$cutoff)
z$FDR <- as.numeric(z$FDR)
z$TPR <- as.numeric(z$TPR)
z$replicate_key <- paste(z$dataset,z$method,sep="::")
# Failed method runs are encoded as a single row with NA cutoff.
# For each scenario, expected method-by-replicate counts are inferred from observed rows,
# not from assumptions about a complete design grid.
index <- !is.na(z$cutoff) & abs(z$cutoff - 0.05) < 1e-8
r <- z[index | is.na(z$cutoff), ,drop=FALSE]
keys <- c("simulator","n","prop_de","method")
r$scenario_key <- do.call(paste,c(r[keys],sep="|"))
summary_one <- function(v) {
 attempted <- length(unique(v$dataset))
 fail <- unique(v$dataset[v$failed | is.na(v$failed)])
 ok <- v[!v$failed & !is.na(v$failed) & !is.na(v$cutoff),,drop=FALSE]
 # Each successful dataset-method should have exactly one selected cutoff.
 if (anyDuplicated(ok$dataset)) warning("Duplicate successful dataset-method records in scenario ",v$scenario_key[1])
 x<-ok$FDR[is.finite(ok$FDR)]
 y<-ok$TPR[is.finite(ok$TPR)]
 n<-length(x)
 sd_fdp<-if (n>1) sd(x) else NA_real_
 mcse<-if(n>1)sd_fdp/sqrt(n) else NA_real_
 mean_fdr<-if(n)mean(x) else NA_real_
 data.frame(simulator=v$simulator[1],n=v$n[1],prop_de=v$prop_de[1],
  method=v$method[1],attempted=attempted,successful_FDR=n,
  failed_reported=length(fail),mean_FDR=mean_fdr,FDP_SD=sd_fdp,MCSE_FDR=mcse,
  CI95_low=if(is.finite(mcse))max(0,mean_fdr-1.96*mcse) else NA_real_,
  CI95_high=if(is.finite(mcse))min(1,mean_fdr+1.96*mcse) else NA_real_,
  successful_TPR=length(y),mean_TPR=if(length(y))mean(y) else NA_real_,
  MCSE_TPR=if(length(y)>1)sd(y)/sqrt(length(y)) else NA_real_,
  zero_discovery_reps=sum(ok$calls==0,na.rm=TRUE))
}
ans <- do.call(rbind,lapply(split(r,r$scenario_key),summary_one))
ans <- ans[order(ans$simulator,ans$n,ans$prop_de,ans$method),]
write.csv(ans,file.path(outdir,"FDR_TPR_MCSE_by_scenario.csv"),row.names=FALSE)
write.csv(z[z$failed | is.na(z$failed),,drop=FALSE],
          file.path(outdir,"failed_method_records.csv"),row.names=FALSE)
write.csv(data.frame(input_file=basename(files)),
          file.path(outdir,"available_result_files.csv"),row.names=FALSE)
# Check metadata group-by-batch rank, if a processed Bottomly object exists.
dat_path <- file.path("data","processed","bottomly_filtered.rds")
if (file.exists(dat_path)) {
 dat<-readRDS(dat_path)
 pheno<-dat$pheno
 if (all(c("strain","experiment.number") %in% colnames(pheno))) {
  tab<-as.data.frame.matrix(table(strain=pheno$strain,batch=pheno$experiment.number))
  write.csv(tab,file.path(outdir,"strain_by_batch.csv"),row.names=TRUE)
  design<-model.matrix(~ factor(experiment.number)+factor(strain),data=pheno)
  audit<-data.frame(model="~ batch + strain",samples=nrow(design),columns=ncol(design),
                    rank=qr(design)$rank,full_rank=qr(design)$rank==ncol(design))
  write.csv(audit,file.path(outdir,"design_identifiability.csv"),row.names=FALSE)
 }
}
writeLines(capture.output(sessionInfo()),file.path(outdir,"sessionInfo_validation.txt"))
cat("Saved validation summaries to",normalizePath(outdir),"\n")
cat("IMPORTANT: TPR in prior outputs is conditional on retained genes. Original-universe power requires individual truth labels and discovery IDs.\n")
