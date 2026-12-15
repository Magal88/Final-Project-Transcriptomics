# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 06_real_data.R
# === BINF-6430 ACADEMIC HEADER END ===
# Real data analyses: batch in the design and null comparisons (D2 vs D2)

base <- "/scratch/eisik.m/rnaseq-de-benchmark"
setwd(base)
source("scripts/03_de_methods.R")

dat <- readRDS("data/processed/bottomly_filtered.rds")
counts <- as.matrix(dat$counts)
storage.mode(counts) <- "double"
pheno <- as.data.frame(dat$pheno)
print(dim(counts))

# Strain and batch
strain <- factor(ifelse(grepl("DBA", pheno$strain), "D2", "B6"), levels = c("B6", "D2"))
batch <- factor(pheno$experiment.number)
print(table(strain, batch))
stopifnot(length(strain) == ncol(counts), length(batch) == ncol(counts))

# Turn each methods_list entry into a function (it may be stored as a name or inside a list)
str(methods_list[1:2])
get_fun <- function(f) {
  if (is.function(f)) return(f)
  if (is.character(f)) return(get(f))
  if (is.list(f)) return(f[[which(sapply(f, is.function))[1]]])
  stop("Unknown method format")
}

# Run every method, count DE genes at padj <= 0.05 and keep the error message
run_methods <- function(cnt, grp, bat = NULL, methods = names(methods_list)) {
  do.call(rbind, lapply(methods, function(m) {
    t0 <- Sys.time()
    r <- tryCatch(get_fun(methods_list[[m]])(cnt, grp, bat), error = function(e) conditionMessage(e))
    sec <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    if (is.character(r)) {
      message(m, " failed: ", r)
      return(data.frame(method = m, calls = NA, seconds = sec, error = r, genes = I(list(character(0)))))
    }
    sig <- r$gene[!is.na(r$padj) & r$padj <= 0.05]
    data.frame(method = m, calls = length(sig), seconds = sec, error = "", genes = I(list(sig)))
  }))
}

# Quick check with one method before running everything
test <- run_methods(counts, strain, methods = "edgeR_exact")
print(test[, c("method", "calls", "error")])
if (is.na(test$calls)) stop("edgeR_exact failed, check the error above")

# Part 1: real data with and without batch
no_batch <- run_methods(counts, strain)
with_batch <- run_methods(counts, strain, batch)
overlap <- mapply(function(a, b) length(intersect(a, b)), no_batch$genes, with_batch$genes)
batch_table <- data.frame(method = no_batch$method,
                          calls_no_batch = no_batch$calls,
                          calls_with_batch = with_batch$calls,
                          overlap = overlap)
write.csv(batch_table, "tables/real_batch_design.csv", row.names = FALSE)
print(batch_table)

# Part 2: null comparisons using only D2 samples
d2 <- which(strain == "D2")
cnt_d2 <- counts[, d2]
bat_d2 <- droplevels(batch[d2])
null_methods <- setdiff(names(methods_list), "baySeq")   # baySeq is too slow for 20 reps

# Balanced: random splits of D2 into two groups
set.seed(2026)
balanced <- do.call(rbind, lapply(1:20, function(i) {
  grp <- factor(sample(rep(c("A", "B"), length.out = length(d2))))
  x <- run_methods(cnt_d2, grp, methods = null_methods)
  data.frame(rep = i, method = x$method, false_pos = x$calls)
}))

# Confounded: one batch against the others
big <- names(which.max(table(bat_d2)))
grp_conf <- factor(ifelse(bat_d2 == big, "A", "B"))
print(table(grp_conf, bat_d2))
conf <- run_methods(cnt_d2, grp_conf, methods = null_methods)

null_table <- data.frame(
  method = null_methods,
  balanced_mean_FP = tapply(balanced$false_pos, balanced$method, mean, na.rm = TRUE)[null_methods],
  balanced_max_FP = tapply(balanced$false_pos, balanced$method, max, na.rm = TRUE)[null_methods],
  confounded_FP = conf$calls)
write.csv(balanced, "tables/null_balanced_all_reps.csv", row.names = FALSE)
write.csv(null_table, "tables/null_comparisons.csv", row.names = FALSE)
print(null_table)

writeLines(capture.output(sessionInfo()), "tables/sessionInfo_real_data.txt")
