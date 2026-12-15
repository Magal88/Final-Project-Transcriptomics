# === BINF-6430 ACADEMIC HEADER BEGIN ===
# Project     : RNA-seq Differential Expression Methods Benchmark
# Course      : BINF-6430 - Transcriptomics
# Authors     : Magali Eisik and Md Tariqul Islam
# University  : Northeastern University
# Department  : Bioinformatics Department
# Date        : Dec 13, 2026
# Repository  : https://github.com/mtariqi/Final-Project-Transcriptomics
# Script      : 02a_patch_bayseq_ebseq.R
# === BINF-6430 ACADEMIC HEADER END ===
## baySeq
library(parallel)
cl <- makeCluster(4)
baySeq.CD <- new("countData", data = bottomly.norm, replicates = label,
                 groups = list(NDE = rep(1, 21), DE = label))
libsizes(baySeq.CD) <- getLibsizes(baySeq.CD, estimationType = "edgeR")
baySeq.CD <- getPriors.NB(baySeq.CD, samplesize = 5000, equalDispersions = TRUE,
                          estimation = "QL", cl = cl)
baySeq.CD <- getLikelihoods(baySeq.CD, cl = cl, verbose = FALSE)
stopCluster(cl)
baySeq.posteriors.DE <- exp(baySeq.CD@posteriors[, 2])
ord <- order(baySeq.posteriors.DE, decreasing = TRUE)
baySeq.FDR <- numeric(length(ord))
baySeq.FDR[ord] <- cumsum(1 - baySeq.posteriors.DE[ord]) / seq_along(ord)
baySeq.sig.gene <- as.numeric(rownames(bottomly.norm)[which(baySeq.FDR <= 0.05)])

## EBSeq
sizes <- MedianNorm(bottomly.norm)
EBSeq.out <- EBTest(Data = bottomly.norm, Conditions = factor(label),
                    sizeFactors = sizes, maxround = 5)
EBSeq.res <- GetDEResults(EBSeq.out, FDR = 0.05)
EBSeq.status <- EBSeq.res$Status[rownames(bottomly.norm)]
EBSeq.status[is.na(EBSeq.status)] <- "EE"
EBSeq.pp   <- GetPPMat(EBSeq.out)
EBSeq.adjp <- 1 - EBSeq.pp[match(rownames(bottomly.norm), rownames(EBSeq.pp)), "PPDE"]
EBSeq.sig.gene <- as.numeric(rownames(bottomly.norm)[which(EBSeq.status == "DE")])
