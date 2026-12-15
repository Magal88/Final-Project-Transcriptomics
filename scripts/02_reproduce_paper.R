# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 02_reproduce_paper.R
# === BINF-6430 ACADEMIC HEADER END ===
# Reproduce Li et al. 2022 with the authors code

base <- "/scratch/eisik.m/rnaseq-de-benchmark"
setwd(base)
dir.create("data/processed/authors_output", showWarnings = FALSE)

# Read the authors' script
x <- sub("\r$", "", readLines("external/Li2022_code/RNASeq_examples.R", warn = FALSE))

# Table to record every change we make
dev <- data.frame(change = character(), reason = character())
log_dev <- function(change, reason) dev[nrow(dev) + 1, ] <<- c(change, reason)

# 1. Keep only the analysis part (drop the plots)
x <- x[seq_len(grep("^## Check correlation", x)[1] - 1)]
log_dev("Dropped plotting sections", "Plots use DESeq objects")

# 2. Remove old installer and DESeq
i <- grep("biocLite", x); x[i] <- paste("#", x[i])
log_dev("Commented out biocLite", "Deprecated installer")
x <- sub("^library\\(DESeq\\)$", "# library(DESeq)", x)
s <- grep("^## DESeq\\s", x)[1]; e <- grep("^## DESeq2", x)[1] - 1
x[s:e] <- paste("#", x[s:e])
log_dev("Removed DESeq", "Removed from Bioconductor")

# 3. Fix file paths
x <- gsub("D:/Dongmei/Research/Multiple_testing_procedures/new_MTP/new_MTP_examples/",
          file.path(base, "data/raw/"), x, fixed = TRUE)
x <- gsub("D:/Dongmei/Research/NGS/RNASeq_examples/",
          file.path(base, "data/processed/authors_output/"), x, fixed = TRUE)
i <- grep("bottomly_id <- read.table", x); x[i] <- paste("#", x[i])
log_dev("Fixed paths, skipped bottomly_id_table.txt", "Local Windows paths; file not provided")

# 4. Define bottomly.norm before it is used
i <- grep("^design <- cbind", x)[1]
x <- append(x, "bottomly.norm <- round(as.matrix(bottomly_countnew[, -1]), 0)", after = i)
log_dev("Defined bottomly.norm earlier", "Used before being defined")

# 5. Replace baySeq and EBSeq blocks
s <- grep("^## baySeq", x)[1]; e <- grep("^## SAMSeq", x)[1] - 1
x <- c(x[seq_len(s - 1)], readLines("scripts/02a_patch_bayseq_ebseq.R"), x[e:length(x)][-1])
log_dev("Replaced baySeq and EBSeq result extraction", "Output format changed in new versions")

# 6. Fix voom table
x <- sub("cbind(bottomly_countnew, Voom.ebayes, Voom.adjp)", "cbind(bottomly_countnew, Voom.adjp)", x, fixed = TRUE)
log_dev("Simplified voom table", "Fails with current limma")

# Run the fixed script
writeLines(x, "external/Li2022_patched.R")
source("external/Li2022_patched.R")

# Significant genes per method
sig <- list(edgeR_exact = edgeR.sig.gene, edgeR_GLM = edgeR.glm.sig.gene, DESeq2 = DESeq2.sig.gene,
            baySeq = baySeq.sig.gene, EBSeq = EBSeq.sig.gene, SAMseq = SAMSeq.sig.gene,
            NOISeq = NOISeq.sig.gene, voom = Voom.sig.gene)
saveRDS(sig, "data/processed/authors_sig_genes.rds")

# Compare with the authors' numbers
author <- c(edgeR_exact = 1235, edgeR_GLM = 1262, DESeq = 598, DESeq2 = 1314, baySeq = 521,
            EBSeq = 378, SAMseq = 1968, NOISeq = 409, voom = 1037)
ours <- c(sapply(sig, length), DESeq = NA)[names(author)]
repro <- data.frame(method = names(author), authors = author, ours = ours,
                    diff_pct = round(100 * (ours - author) / author, 1))
repro$status <- ifelse(is.na(ours), "not reproducible",
                ifelse(repro$diff_pct == 0, "identical",
                ifelse(abs(repro$diff_pct) <= 5, "within 5%", "differs > 5%")))

# Print and sa
print(repro, row.names = FALSE)
print(dev)
write.csv(repro, "tables/reproduction_table.csv", row.names = FALSE)
write.csv(dev, "tables/reproduction_deviations.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "tables/sessionInfo_reproduce.txt")
